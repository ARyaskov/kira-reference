"""Measure streaming recalibration on a fixed human BAM and CRAM slice."""
import argparse
from collections import Counter
from dataclasses import dataclass
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile

SPILL_LINE = re.compile(
    r"(\d+) calibrated cells, (\d+) peak pending sites, (\d+) peak pending entries, (\d+) spill runs"
    r"(?:, (\d+) spill bytes read, (\d+) spill bytes written)?"
)
COUNTERS = (
    "calibrated_cells", "peak_sites", "peak_entries", "spill_runs",
    "logical_spill_bytes_read", "logical_spill_bytes_written",
)


@dataclass(frozen=True)
class Depths:
    reference: str
    alternatives: tuple[str, ...]
    site_depth: int
    sample_depth: int
    allele_depths: tuple[int, ...]


def vcf_depths(line):
    chrom, pos, _, ref, alt, _, _, info, fmt, sample = line.decode().split("\t")
    tags = dict(value.split("=", 1) for value in info.split(";") if "=" in value)
    fields = dict(zip(fmt.split(":"), sample.split(":"), strict=True))
    return (chrom, int(pos)), Depths(
        ref, () if alt == "." else tuple(alt.split(",")),
        int(tags["DP"]), int(fields["DP"]), tuple(map(int, fields["AD"].split(","))),
    )


def query_depths(line):
    chrom, pos, ref, alt, dp, sample_dp, ad = line.decode().split("\t")
    return (chrom, int(pos)), Depths(
        ref, () if alt == "." else tuple(alt.split(",")),
        int(dp), int(sample_dp), tuple(map(int, ad.split(","))),
    )


def samtools_depths(lines):
    """Keep sites containing only ACGT observations, with no gaps or indel events."""
    for line in lines:
        chrom, pos, ref, dp, bases, _ = line.rstrip(b"\n").decode().split("\t")
        if ref not in "ACGT" or not re.fullmatch(r"[.,ACGTacgt]+", bases):
            continue
        if len(bases) != int(dp):
            raise ValueError(f"invalid SAMtools pileup depth at {chrom}:{pos}")
        counts = Counter(bases.upper().replace(".", ref).replace(",", ref))
        yield (chrom, int(pos)), (ref, int(dp), counts)


def pileup_oracle(samtools, alignment, fasta):
    # An explicit mask matches the native layout. At Q=0, an overlapping
    # mate whose quality was zeroed still contributes a base observation.
    # Disable overlap adjustment and BAQ in the depth-only oracle, as
    # neither calculation changes observed bases or site membership at Q=0.
    command = [
        samtools, "mpileup", "-A", "-B", "-d", "10000", "-Q", "0", "-x",
        "--ff", "0xf04", "--no-output-ends", "-f", fasta, alignment,
    ]
    with subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL) as process:
        expected = dict(samtools_depths(process.stdout))
        if process.wait():
            raise ValueError(f"SAMtools mpileup failed for {alignment}")
    if not expected:
        raise ValueError(f"SAMtools mpileup found no clean ACGT sites for {alignment}")
    return expected


def check_depths(output, body, bcftools, expected):
    if not body:
        raise ValueError("empty VCF body")
    raw = [vcf_depths(line) for line in body]
    observed = subprocess.run(
        [bcftools, "query", "-f", r"%CHROM\t%POS\t%REF\t%ALT\t%INFO/DP[\t%DP\t%AD]\n", output],
        capture_output=True, check=True,
    )
    if raw != [query_depths(line) for line in observed.stdout.splitlines()]:
        raise ValueError("BCFtools did not preserve the VCF site or sample fields")
    return compare_to_pileup(raw, expected)


def compare_to_pileup(vcf, expected):
    seen = set()
    snv_sites = 0
    examples = []
    for site, values in vcf:
        if site not in expected:
            continue
        ref, depth, counts = expected[site]
        alleles = (values.reference, *values.alternatives)
        if site in seen or any(allele not in "ACGT" or len(allele) != 1 for allele in alleles):
            raise ValueError(f"duplicate or non-SNV output at clean site {site}")
        if (values.reference != ref or values.site_depth != depth or values.sample_depth != depth
                or values.allele_depths != tuple(counts[allele] for allele in alleles)
                or any(counts[allele] == 0 for allele in values.alternatives)):
            raise ValueError(f"VCF REF/DP/AD disagrees with SAMtools at {site}: {values} != {expected[site]}")
        seen.add(site)
        if values.alternatives:
            snv_sites += 1
            if len(examples) < 5:
                examples.append(dict(contig=site[0], position=site[1], reference=ref,
                                     alternatives=values.alternatives, depth=depth,
                                     allele_depths=values.allele_depths))
    if missing := expected.keys() - seen:
        raise ValueError(f"VCF omitted {len(missing)} clean sites, including {min(missing)}")
    if not snv_sites:
        raise ValueError("no clean sites with positive alternate allele depths")
    return {"clean_sites": len(seen), "snv_sites": snv_sites, "examples": examples}


def measure(binary, alignment, fasta, bcftools, pending, directory, expected):
    command = [
        "/usr/bin/time", "-l", str(binary), "mpileup", str(alignment), "--",
        "--native-layout", "--stream", "--recal", "--recal-pending-entries",
        str(pending), "--recal-spill-dir", str(directory), "-I", "-Q", "0",
        "-d", "10000", "-f", str(fasta),
    ]
    env = dict(os.environ, KIRA_BT_TIMING="1", KIRA_BT_NO_PROGRESS="1")
    output = directory / "output.vcf"
    with output.open("wb") as stream:
        process = subprocess.run(command, env=env, stdout=stream, stderr=subprocess.PIPE, text=True)
    if process.returncode:
        raise ValueError(process.stderr)
    body = [row for row in output.read_bytes().splitlines() if not row.startswith(b"#")]
    depths = check_depths(output, body, bcftools, expected)
    stats = SPILL_LINE.search(process.stderr)
    if not stats or not int(stats[1]):
        raise ValueError(f"missing spill counters or empty calibration\n{process.stderr}")
    output.unlink()
    if list(directory.iterdir()):
        raise ValueError("temporary recalibration runs were not cleaned up")
    spill_io = re.search(r"recalibration spill I/O: (\d+) bytes read, (\d+) bytes written", process.stderr)
    counters = tuple(stats.groups()[:4]) + (spill_io.groups() if spill_io else tuple(stats.groups()[4:]))
    return {
        "body_sha256": hashlib.sha256(b"\n".join(body) + b"\n").hexdigest(),
        "records": len(body),
        "depth_check": depths,
        "seconds": float(re.search(r"(\d+\.\d+) real", process.stderr)[1]),
        "user_seconds": float(re.search(r"(\d+\.\d+) user", process.stderr)[1]),
        "system_seconds": float(re.search(r"(\d+\.\d+) sys", process.stderr)[1]),
        "rss_bytes": int(re.search(r"(\d+)\s+maximum resident set size", process.stderr)[1]),
        "block_output_operations": int(re.search(r"(\d+)\s+block output operations", process.stderr)[1]),
        **{name: int(value) for name, value in zip(COUNTERS, counters, strict=True)
           if value is not None},
    }

def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()

def summarize(records):
    """Report observed 1-based closed alignment bounds, not the slice request."""
    spans = {}
    core = hashlib.sha256()
    count = unmapped = 0
    for record in records:
        fields = record.rstrip(b"\n").split(b"\t")
        if len(fields) < 11:
            raise ValueError("incomplete SAM record")
        # Template length sign is not used by this recalibration comparison.
        fields[8] = str(abs(int(fields[8]))).encode("ascii")
        core.update(b"\t".join(fields[:11]) + b"\n")
        count += 1
        if int(fields[1]) & 4:
            unmapped += 1
            continue
        contig = fields[2].decode("ascii")
        pos = int(fields[3])
        size = sum(int(n) for n in re.findall(rb"(\d+)[MDN=X]", fields[5]))
        if pos <= 0 or not size:
            raise ValueError("invalid aligned span")
        last = pos + size - 1
        lo, hi = spans.get(contig, (pos, last))
        spans[contig] = [min(pos, lo), max(hi, last)]
    if not spans:
        raise ValueError("empty alignment panel")
    return dict(alignment_records=count, unmapped_records=unmapped, observed_closed_spans=spans,
                core_sha256_ignoring_tlen_sign=core.hexdigest())


def describe(samtools, fasta, path):
    with subprocess.Popen([samtools, "view", "-T", fasta, path], stdout=subprocess.PIPE) as reader:
        result = summarize(reader.stdout)
        if reader.wait():
            raise ValueError(f"cannot decode {path}")
        return result


def main():
    parser = argparse.ArgumentParser()
    for name in ["before", "after", "fasta", "bam", "cram", "bcftools", "output"]:
        parser.add_argument(name, type=Path)
    parser.add_argument("--candidate-reference", type=Path,
                        help="Equivalent KREF for the candidate. External tools use FASTA.")
    parser.add_argument("--pairs", type=int, default=3)
    parser.add_argument("--pending", type=int, default=1024)
    parser.add_argument("--samtools", default=os.environ.get("SAMTOOLS", "samtools"))
    args = parser.parse_args()
    if args.pairs < 1 or args.pending < 1:
        parser.error("positive --pairs and --pending are required")
    summary = describe(args.samtools, args.fasta, args.bam)
    if summary != describe(args.samtools, args.fasta, args.cram):
        raise ValueError("BAM and CRAM alignment content differs")
    expected = pileup_oracle(args.samtools, args.bam, args.fasta)
    if expected != pileup_oracle(args.samtools, args.cram, args.fasta):
        raise ValueError("BAM and CRAM SAMtools depth oracles disagree")
    results = {
        "samtools": subprocess.check_output([args.samtools, "--version"], text=True, errors="replace").splitlines()[0],
        "bcftools": subprocess.check_output([args.bcftools, "--version"], text=True).splitlines()[0],
        "input": {**summary,
                  "sha256": {key: digest(getattr(args, key)) for key in ("fasta", "bam", "cram")}},
        "tools": {key: digest(getattr(args, key)) for key in ("before", "after", "bcftools")},
        "pending": args.pending,
        "pairs": [],
    }
    if args.candidate_reference:
        results["input"]["candidate_reference_sha256"] = digest(args.candidate_reference)
    for pair in range(args.pairs):
        current = {}
        for source in ("bam", "cram"):
            rows = current[source] = {}
            for side in (("before", "after") if pair % 2 == 0 else ("after", "before")):
                with tempfile.TemporaryDirectory(prefix="recal-") as directory:
                    row = measure(
                        getattr(args, side), getattr(args, source),
                        args.candidate_reference if side == "after" and args.candidate_reference else args.fasta,
                        args.bcftools, args.pending, Path(directory), expected,
                    )
                rows[side] = row
                print(f"{pair + 1} {source} {side} {row}", flush=True)
        values = [row for by_side in current.values() for row in by_side.values()]
        for field in ("body_sha256", "calibrated_cells", "records"):
            if len({row[field] for row in values}) != 1:
                raise ValueError(f"recalibrated VCF differs across revisions or formats: {field}")
        results["pairs"].append(current)
        args.output.write_text(json.dumps(results, sort_keys=True, indent=2) + "\n")

if __name__ == "__main__":
    main()
