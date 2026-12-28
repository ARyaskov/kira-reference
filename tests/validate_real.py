#!/usr/bin/env python3
"""Validate a human chromosome KREF against its original GTF and FASTA."""

import argparse
from collections import Counter, defaultdict
from dataclasses import dataclass
import gzip
import hashlib
import json
from pathlib import Path
import shlex
import subprocess


COMPLEMENT = bytes.maketrans(
    b"ACGTRYKMSWBDHVNacgtrykmswbdhvn",
    b"TGCAYRMKSWVHDBNtgcayrmkswvhdbn",
)


@dataclass(frozen=True)
class Record:
    contig: str
    source: str
    kind: str
    begin: int
    end: int
    strand: str
    score: float | None
    phase: int | None
    gene: str
    transcript: str
    attrs: tuple

    def signature(self):
        return (self.contig, self.source, self.kind, self.begin, self.end,
                self.strand, self.score, self.phase, self.gene, self.transcript)


def digest(path):
    with path.open("rb") as reader:
        return hashlib.file_digest(reader, "sha256").hexdigest()


def read_gtf(path):
    rows = []
    with path.open(encoding="ascii") as reader:
        for line in reader:
            if not line.strip() or line.startswith("#"):
                continue
            contig, source, kind, start, end, score, strand, phase, attrs = line.rstrip("\n").split("\t")
            lexer = shlex.shlex(attrs, posix=True, punctuation_chars=";")
            lexer.whitespace_split = True
            tokens = [token for token in lexer if token != ";"]
            attributes = tuple(zip(tokens[::2], tokens[1::2], strict=True))
            attr = dict(attributes)
            rows.append(Record(
                contig, source, kind, int(start) - 1, int(end), strand,
                None if score == "." else float(score),
                None if phase == "." else int(phase),
                attr.get("gene_id", ""), attr.get("transcript_id", ""), attributes,
            ))
    return rows


def read_single_contig(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as reader:
        header = reader.readline()
        if not header.startswith(b">"):
            raise ValueError("expected FASTA header")
        name = header[1:].split()[0].decode("ascii")
        genome = bytearray()
        for line in reader:
            if line.startswith(b">"):
                raise ValueError("expected a single chromosome in FASTA")
            genome.extend(line.rstrip())
        return name, genome


def json_signature(record):
    attrs = {attr["key"]: attr["values"][0] for attr in record["attributes"]}
    return (record["contig"], record["source"], record["type"],
            record["start"], record["end"], record["strand"],
            record["score"], record["phase"], attrs.get("gene_id", ""),
            attrs.get("transcript_id", ""))


def compare_counts(observed, expected, label):
    if observed != expected:
        missing = (expected - observed).most_common(3)
        extra = (observed - expected).most_common(3)
        raise AssertionError(f"{label} differs; missing={missing}, extra={extra}")


def splice(genome, rows, strand):
    oriented = sorted(rows, key=lambda row: (row.begin, row.end), reverse=strand == "-")
    return b"".join(
        genome[row.begin:row.end] if strand == "+"
        else genome[row.begin:row.end].translate(COMPLEMENT)[::-1]
        for row in oriented
    )


def nonoverlap(rows):
    ordered = sorted(rows, key=lambda row: (row.begin, row.end))
    return all(a.end <= b.begin for a, b in zip(ordered, ordered[1:]))


# Grouped by amino acid rather than by codon table position.
STANDARD_CODE = {
    codon.encode("ascii"): amino_acid
    for amino_acid, group in {
        "A": "GCT GCC GCA GCG", "C": "TGT TGC", "D": "GAT GAC", "E": "GAA GAG",
        "F": "TTT TTC", "G": "GGT GGC GGA GGG", "H": "CAT CAC", "I": "ATT ATC ATA",
        "K": "AAA AAG", "L": "TTA TTG CTT CTC CTA CTG", "M": "ATG", "N": "AAT AAC",
        "P": "CCT CCC CCA CCG", "Q": "CAA CAG", "R": "CGT CGC CGA CGG AGA AGG",
        "S": "TCT TCC TCA TCG AGT AGC", "T": "ACT ACC ACA ACG", "V": "GTT GTC GTA GTG",
        "W": "TGG", "Y": "TAT TAC", "*": "TAA TAG TGA",
    }.items()
    for codon in group.split()
}


def translation(sequence):
    return "".join(STANDARD_CODE[sequence[i:i + 3]] for i in range(0, len(sequence), 3))


def mismatch(got, expected, label):
    if got != expected:
        point = next((idx for idx, (a, b) in enumerate(zip(got, expected)) if a != b),
                     min(len(got), len(expected)))
        raise AssertionError(f"{label} differs at position {point + 1}; "
                             f"expected length {len(expected)}, observed length {len(got)}")


def validate(args):
    binary = args.binary.resolve()

    def command(operation, *options):
        result = subprocess.run(
            [binary, "--mmap-immutable", operation, args.reference, *options],
            capture_output=True,
            text=True,
            check=False,
        )
        if result.returncode:
            raise RuntimeError(f"{operation} {options} exited {result.returncode}: {result.stderr}")
        return result.stdout

    def sequence_output(operation, label, *options):
        header, *lines = command(operation, *options).splitlines()
        mismatch(header, f">{label}", f"{operation} FASTA header")
        return "".join(lines).encode("ascii")

    records = read_gtf(args.gtf)
    contig, genome = read_single_contig(args.fasta)
    assert records and genome, "expected nonempty chromosome data"
    assert {row.contig for row in records} == {contig}, "GTF and FASTA contig names differ"
    expected_map = {(row.transcript, row.gene) for row in records if row.transcript and row.gene}
    mapping = command("gene-map", "--transcript-key", "transcript_id", "--gene-key", "gene_id")
    compare_counts(
        Counter(tuple(line.split("\t")) for line in mapping.splitlines()),
        Counter(expected_map),
        "transcript-to-gene map",
    )

    exported = command("features", "--format", "jsonl")
    compare_counts(
        Counter(json_signature(row) for row in map(json.loads, exported.splitlines())
                if row["source"] != "kira-reference"),
        Counter(row.signature() for row in records),
        "original annotation records",
    )
    del exported
    first = min(row.begin for row in records)
    last = max(row.end for row in records)
    assert last <= len(genome), "annotation exceeds FASTA length"
    windows = {
        (0, 1),
        (len(genome) - 1, len(genome)),
        (max(first - 1, 0), min(first + 4096, len(genome))),
        (max(last - 4096, 0), min(last + 1, len(genome))),
        (len(genome) // 2 - 1024, len(genome) // 2 + 1024),
        (max(first - 1, 0), first + 1),
        (last - 1, last),
    }
    # Include windows anchored in covered loci even when chromosome edges have no features.
    for q in [1, 2, 3, 4, 5, 6, 7]:
        row = records[q * len(records) // 8]
        windows.add((row.begin, min(row.begin + 2749, len(genome))))
    comparisons = []
    nonempty_regions = 0
    compared_bases = 0
    for begin, end in sorted(windows):
        region = f"{contig}:{begin + 1}-{end}"
        expected = Counter(
            row.signature() for row in records if row.begin < end and begin < row.end
        )
        result = command("region", "--region", region, "--format", "jsonl")
        observed = Counter(
            json_signature(row) for row in map(json.loads, result.splitlines())
            if row["source"] != "kira-reference"
        )
        compare_counts(observed, expected, region)
        observed_seq = sequence_output("sequence", region, "--region", region)
        mismatch(observed_seq, genome[begin:end], f"{region} reference sequence")
        nonempty_regions += bool(expected)
        compared_bases += end - begin
        comparisons.append({"region": region, "original_rows": expected.total()})
    assert nonempty_regions >= 5, "region fixtures must exercise nonempty results"

    models = defaultdict(list)
    for row in records:
        if row.transcript:
            models[row.transcript].append(row)
    selected = {"+": [], "-": []}
    skipped = Counter()
    for transcript_id, rows in sorted(models.items()):
        declared = [row for row in rows if row.kind == "transcript"]
        exons = [row for row in rows if row.kind == "exon"]
        cds = [row for row in rows if row.kind == "CDS"]
        if len(declared) != 1 or len(exons) < 2 or len(cds) < 2:
            skipped["missing_unique_transcript_or_multiple_segments"] += 1
            continue
        transcript = declared[0]
        strand = transcript.strand
        if strand not in selected or len(selected[strand]) == 12:
            continue
        if any(
            key in {"exception", "transl_except", "transl_table", "partial", "start_range", "end_range"}
            or (key == "tag" and value in {"cds_start_NF", "cds_end_NF"})
            for row in rows
            for key, value in row.attrs
        ) or any(row.kind.lower() == "selenocysteine" for row in rows):
            skipped["annotated_exception"] += 1
            continue
        if (
            any(row.strand != strand or row.begin < transcript.begin or row.end > transcript.end
                for row in exons + cds)
            or not nonoverlap(exons)
            or not nonoverlap(cds)
            or any(not any(exon.begin <= row.begin and exon.end >= row.end for exon in exons)
                   for row in cds)
        ):
            skipped["incompatible_segment_geometry"] += 1
            continue
        ordered = sorted(cds, key=lambda row: (row.begin, row.end), reverse=strand == "-")
        offset = 0
        for row in ordered:
            if row.phase != (-offset) % 3:
                break
            offset += row.end - row.begin
        else:
            cds_dna = splice(genome, cds, strand)
            upper_cds = cds_dna.upper()
            if len(upper_cds) % 3 or set(upper_cds) - set(b"ACGT") or not upper_cds.startswith(b"ATG"):
                skipped["ambiguous_or_incomplete_cds"] += 1
                continue
            protein = translation(upper_cds)
            if "*" in protein[:-1]:
                skipped["internal_stop"] += 1
                continue
            tx_dna = splice(genome, exons, strand)
            # The imported original label and structural ID differ only when equal to the gene label.
            identifier = f"transcript:{transcript_id}" if transcript_id == transcript.gene else transcript_id
            mismatch(sequence_output("transcript-sequence", identifier, "--id", identifier),
                     tx_dna, f"{identifier} spliced transcript")
            mismatch(sequence_output("cds", identifier, "--id", identifier),
                     cds_dna, f"{identifier} spliced CDS")
            mismatch(sequence_output("translate", identifier, "--id", identifier, "--genetic-code", "1"),
                     protein.encode("ascii"), f"{identifier} standard-code translation")
            selected[strand].append({
                "id": transcript_id, "exons": len(exons), "cds_segments": len(cds),
                "transcript_bases": len(tx_dna), "cds_bases": len(cds_dna),
                "protein_symbols": len(protein),
            })
            if all(len(models) == 12 for models in selected.values()):
                break
            continue
        skipped["phase_mismatch"] += 1
    if any(len(models) != 12 for models in selected.values()):
        raise AssertionError(f"needed twelve complete models per strand; selected={selected}, skipped={skipped}")

    print(json.dumps({
        "contig": contig, "reference_bases": len(genome),
        "original_annotation_rows": len(records), "unique_transcript_gene_pairs": len(expected_map),
        "reference_bases_compared": compared_bases, "nonempty_regions": nonempty_regions,
        "region_comparisons": comparisons,
        "verified_transcripts": selected, "skipped_while_selecting": skipped,
        "sha256": {"kref": digest(args.reference), "gtf": digest(args.gtf), "fasta": digest(args.fasta)},
    }, sort_keys=True))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ["binary", "reference", "gtf", "fasta"]:
        parser.add_argument(name, type=Path)
    validate(parser.parse_args())


if __name__ == "__main__":
    main()
