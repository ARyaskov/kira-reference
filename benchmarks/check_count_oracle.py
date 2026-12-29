"""Compare direct and KCI counts to a SAMtools-decoded exon-overlap oracle."""
import argparse
from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

from compare_panel import digest


BIN_WIDTH = 4096
GENE_ID = re.compile(r'(?:^|;)\s*gene_id\s+"([^"]+)"\s*(?=;|$)')
CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
ALIGNMENT_OPTIONS = (
    "--unit", "alignment", "--stranded", "unstranded", "--mode", "union",
    "--nonunique", "none", "--min-mapq", "0", "--missing-nh", "include",
    "--secondary", "score", "--supplementary", "score",
)
ANNOTATION_OPTIONS = ("--feature-type", "exon", "--group-by", "gene_id", "--group-values", "strict")
SUMMARY_KEYS = ("total_records", "total_units", "assigned", "unassigned", "ambiguous",
                "multimapping", "filtered", "missing_nh")


def exon_buckets(lines):
    genes = set()
    bins = defaultdict(list)
    for line in lines:
        if not line.strip() or line.startswith("#"):
            continue
        fields = line.rstrip("\n").split("\t")
        if fields[2] != "exon":
            continue
        labels = set(GENE_ID.findall(fields[8]))
        if len(labels) != 1:
            raise ValueError(f"expected one gene_id on each selected exon: {line.rstrip()}")
        gene = labels.pop()
        genes.add(gene)
        lo, hi = int(fields[3]) - 1, int(fields[4])
        if not 0 <= lo < hi:
            raise ValueError(f"invalid exon coordinates: {line.rstrip()}")
        for bucket in range(lo // BIN_WIDTH, (hi - 1) // BIN_WIDTH + 1):
            bins[fields[0], bucket].append((lo, hi, gene))
    if not genes:
        raise ValueError("annotation has no exon groups")
    return genes, bins


def aligned_spans(cigar, start):
    if cigar == "*":
        return
    operations = CIGAR.findall(cigar)
    if "".join(n + op for n, op in operations) != cigar or start < 0:
        raise ValueError(f"invalid CIGAR or position: {cigar} at {start + 1}")
    for size, op in operations:
        n = int(size)
        if n <= 0:
            raise ValueError(f"zero CIGAR operation in {cigar}")
        if op in "M=X":
            yield start, start + n
        if op in "MDN=X":
            start += n


def count_alignments(records, genes, bins):
    counts = dict.fromkeys(genes, 0)
    status = Counter()
    for line in records:
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 11:
            raise ValueError("incomplete SAM record")
        status["total_records"] += 1
        status["total_units"] += 1
        if int(fields[1]) & 4:
            status["unmapped"] += 1
            continue
        nh = [int(tag[5:]) for tag in fields[11:] if tag.startswith("NH:i:")]
        if len(nh) > 1:
            raise ValueError("multiple NH tags on one alignment")
        if nh and nh[0] > 1:
            status["multimapping"] += 1
            continue
        if not nh:
            status["missing_nh"] += 1
        overlap = set()
        for begin, end in aligned_spans(fields[5], int(fields[3]) - 1):
            for bucket in range(begin // BIN_WIDTH, (end - 1) // BIN_WIDTH + 1):
                overlap.update(gene for lo, hi, gene in bins.get((fields[2], bucket), ())
                               if lo < end and begin < hi)
        if len(overlap) == 1:
            counts[overlap.pop()] += 1
            status["assigned"] += 1
        elif overlap:
            status["ambiguous"] += 1
        else:
            status["no_feature"] += 1
    status["unassigned"] = status["total_units"] - status["assigned"]
    return counts, dict(status)


def verify_count_output(output, counts):
    observed = {}
    for row in output.splitlines():
        group, count = row.split("\t")
        if group in observed:
            raise ValueError(f"repeated count group: {group}")
        observed[group] = int(count)
    if observed != counts:
        differences = [name for name in sorted(counts.keys() | observed.keys())
                       if observed.get(name) != counts.get(name)]
        preview = [(name, counts.get(name), observed.get(name)) for name in differences[:5]]
        raise ValueError(f"{len(differences)} named counts differ (gene, expected, actual): {preview}")


def decode_and_count(samtools, alignment, fasta, genes, bins):
    with subprocess.Popen([samtools, "view", "-T", fasta, alignment],
                          stdout=subprocess.PIPE, text=True) as process:
        result = count_alignments(process.stdout, genes, bins)
        if process.wait():
            raise ValueError(f"SAMtools could not decode {alignment}")
    return result


def compare(args):
    read_annotation = gzip.open if args.annotation.suffix == ".gz" else open
    with read_annotation(args.annotation, "rt", encoding="utf-8") as stream:
        genes, bins = exon_buckets(stream)
    counts, status = decode_and_count(args.samtools, args.bam, args.fasta, genes, bins)
    if (counts, status) != decode_and_count(args.samtools, args.cram, args.fasta, genes, bins):
        raise ValueError("SAMtools-decoded BAM and CRAM produced different oracle counts")
    if not status.get("assigned"):
        raise ValueError("no positive assignments in the independent oracle")

    runs = {}
    with TemporaryDirectory(prefix="count-oracle-") as temp:
        directory = Path(temp)
        for side in ("before", "after"):
            binary = getattr(args, side)
            command = [binary, "--threads", "1", "--quiet"]
            index = directory / f"{side}.kci"
            subprocess.run([*command, "index", "--annotation", args.annotation, "--output",
                            index, *ANNOTATION_OPTIONS], check=True)
            for source in ("bam", "cram"):
                for mode in ("annotation", "index"):
                    name = f"{side}-{source}-{mode}"
                    source_options = (["--annotation", args.annotation, *ANNOTATION_OPTIONS]
                                      if mode == "annotation" else ["--index", index])
                    run_dir = directory / name
                    subprocess.run([*command, "run", "--out-dir", run_dir, "--bam", getattr(args, source),
                                    *ALIGNMENT_OPTIONS, *source_options],
                                   check=True)
                    path = run_dir / "counts.tsv"
                    verify_count_output(path.read_text(), counts)
                    summary = json.loads((run_dir / "summary.json").read_text())
                    observed = {key: summary[key] for key in SUMMARY_KEYS}
                    expected = {key: status.get(key, 0) for key in SUMMARY_KEYS}
                    if observed != expected:
                        raise ValueError(f"{name} summary disagrees with oracle: {observed} != {expected}")
                    runs[name] = {"named_counts_sha256": digest(path), "summary": observed}

    named_counts = sorted(((value, gene) for gene, value in counts.items() if value), reverse=True)
    return {
        "samtools": subprocess.check_output([args.samtools, "--version"], text=True).splitlines()[0],
        "inputs": {key: digest(getattr(args, key)) for key in ("annotation", "bam", "cram", "fasta")},
        "tools": {side: digest(getattr(args, side)) for side in ("before", "after")},
        "profile": {"alignment": ALIGNMENT_OPTIONS, "annotation": ANNOTATION_OPTIONS},
        "groups": len(counts), "positive_groups": len(named_counts),
        "examples": dict((gene, value) for value, gene in named_counts[:5]),
        "oracle_status": status, "runs": runs,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("before", "after", "annotation", "bam", "cram", "fasta", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--samtools", default="samtools")
    args = parser.parse_args()
    args.output.write_text(json.dumps(compare(args), indent=2, sort_keys=True) + "\n")
