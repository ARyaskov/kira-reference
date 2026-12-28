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


MITO_CODE = STANDARD_CODE | {b"ATA": "M", b"TGA": "W", b"AGA": "*", b"AGG": "*"}
CODES = {
    1: (STANDARD_CODE, {b"ATG", b"CTG", b"TTG"}),
    2: (MITO_CODE, {b"ATT", b"ATC", b"ATA", b"ATG", b"GTG"}),
}
VALID_BASES = set(b"ACGTRYKMSWBDHVNacgtrykmswbdhvn")


def fasta_records(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="ascii") as reader:
        name, chunks = None, []
        for line in reader:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name, chunks = line[1:].split()[0].split("|")[0], []
            elif name is not None:
                chunks.append(line.strip())
        if name is not None:
            yield name, "".join(chunks)


def canonicalize_provider(sequences, *, protein):
    seen = {}
    for name, sequence in sequences:
        sequence = sequence.upper()
        sequence = sequence.removesuffix("*") if protein else sequence
        if name in seen and seen[name] != sequence:
            raise ValueError(f"provider FASTA has conflicting records for {name}")
        seen[name] = sequence
    return seen


def resolve_triplet(code, codon):
    from itertools import product
    choices = dict(zip(b"TCAGYWMHKSBRDVN",
                       (b"T", b"C", b"A", b"G", b"TC", b"TA", b"CA", b"TCA",
                        b"TG", b"CG", b"TCG", b"AG", b"TAG", b"CAG", b"TCAG")))
    amino = {code[bytes(bases)] for bases in product(*(choices[b] for b in codon))}
    return amino.pop() if len(amino) == 1 else "X"


def expected_model(genome, rows, genetic_code=None):
    declared = [row for row in rows if row.kind in {"transcript", "mRNA", "lnc_RNA", "ncRNA", "tRNA", "rRNA"}]
    if len(declared) != 1:
        raise ValueError(f"all-model GTF audit requires a unique transcript row for {rows[0].transcript}")
    tx = declared[0]
    exon_by_span = {(row.begin, row.end): row for row in rows if row.kind == "exon"}
    exons = list(exon_by_span.values())
    cds_rows = [row for row in rows if row.kind == "CDS"]

    def in_locus(row):
        return row.contig == tx.contig and row.strand == tx.strand and tx.begin <= row.begin < row.end <= tx.end

    exon_ok = tx.strand in {"+", "-"} and bool(exons) and all(in_locus(row) for row in exons) and nonoverlap(exons)
    transcript = splice(genome, exons, tx.strand) if exon_ok else None
    if transcript is not None and set(transcript) - VALID_BASES:
        transcript = None
    result = {"transcript": (transcript, "exon_geometry_or_bases")}
    if not cds_rows:
        return result | {"cds": (None, "noncoding"), "protein": (None, "noncoding")}
    protein_ids = {dict(row.attrs).get("protein_id") for row in cds_rows}
    if len(protein_ids) != 1:
        return result | {"cds": (None, "ambiguous_coding_models"), "protein": (None, "ambiguous_coding_models")}
    segments_ok = tx.strand in {"+", "-"} and all(map(in_locus, cds_rows)) and nonoverlap(cds_rows)
    if not segments_ok or (exons and (not exon_ok or not all(
        any(exon.begin <= row.begin and exon.end >= row.end for exon in exons) for row in cds_rows
    ))):
        return result | {"cds": (None, "cds_geometry"), "protein": (None, "cds_geometry")}
    ordered = sorted(cds_rows, key=lambda row: (row.begin, row.end), reverse=tx.strand == "-")
    # Inside the coding extent, every exonic base must be covered exactly once.
    first = min(r.begin for r in ordered)
    last = max(r.end for r in ordered)
    exonic = sum(max(0, min(last, e.end) - max(first, e.begin)) for e in exons)
    if exons and exonic != sum(r.end - r.begin for r in ordered):
        return result | {"cds": (None, "cds_internal_gap"), "protein": (None, "cds_internal_gap")}
    phase = ordered[0].phase
    offset = -(phase or 0)
    for row in ordered:
        if row.phase != (-offset) % 3:
            return result | {"cds": (None, "cds_phase"), "protein": (None, "cds_phase")}
        offset += row.end - row.begin

    codes = {value for row in [tx, *ordered] for key, value in row.attrs if key == "transl_table"}
    if genetic_code is not None:
        codes.add(str(genetic_code))
    if len(codes) > 1 or any(value not in {"1", "2"} for value in codes):
        return result | {"cds": (None, "unsupported_code"), "protein": (None, "unsupported_code")}
    code, starts = CODES[int(next(iter(codes), "1"))]
    cds = splice(genome, ordered, tx.strand)
    if set(cds) - VALID_BASES:
        return result | {"cds": (None, "invalid_bases"), "protein": (None, "invalid_bases")}
    result["cds"] = (cds, "")
    trimmed = cds[phase:].upper()
    tags = {value for row in [tx, *ordered] for key, value in row.attrs if key == "tag"}
    partial = any(
        key in {"start_range", "end_range"} or (key == "partial" and value == "true")
        for row in [tx, *ordered] for key, value in row.attrs
    ) or bool(tags & {"cds_start_NF", "cds_end_NF"})
    recoded = any(key in {"exception", "transl_except"} for row in [tx, *ordered] for key, _ in row.attrs)
    recoded |= any(row.kind.lower() in {"selenocysteine", "so:0001455"} for row in rows)
    triplets = [trimmed[i:i + 3] for i in range(0, len(trimmed), 3)]
    if recoded:
        result["protein"] = None, "annotated_exception"
    elif phase or partial or len(trimmed) % 3 or not triplets:
        result["protein"] = None, "partial_cds"
    elif triplets[0] not in starts:
        result["protein"] = None, "unsupported_start"
    else:
        protein = "M" + "".join(code.get(codon) or resolve_triplet(code, codon) for codon in triplets[1:])
        result["protein"] = (None, "internal_stop") if "*" in protein[:-1] else (protein.encode("ascii"), "")
    return result


# Historical examples did not emit codes. Only accept these complete messages
# when comparing to a pre-change executable, never a substring or a catch-all.
LEGACY = {
    "transcript has no direct CDS segments": "noncoding",
    "partial CDS requires explicit allow_partial": "partial_cds",
    "complete CDS does not begin with a supported start codon": "unsupported_start",
    "CDS translation contains an internal stop codon": "internal_stop",
    "annotated recoding exception requires a dedicated interpreter": "annotated_exception",
}
REJECTIONS = set(LEGACY.values()) | {
    "cds_geometry", "cds_phase", "cds_internal_gap", "ambiguous_coding_models",
    "unsupported_code", "invalid_bases", "exon_geometry_or_bases",
}


def rejected_as_expected(outcome, reason, legacy=False):
    error = outcome.get("error")
    if "sequence" in outcome or not isinstance(error, str) or not error:
        return False
    code = outcome.get("code")
    if legacy and "code" not in outcome:
        code = LEGACY.get(error)
    return reason in REJECTIONS and code == reason


def provider_id(rows, op):
    prefix = "transcript" if op == "transcript" else "protein"
    ids = set()
    for row in rows:
        attrs = dict(row.attrs)
        name = attrs.get(prefix + "_id")
        if name:
            version = attrs.get(prefix + "_version")
            ids.add(f"{name}.{version}" if version and "." not in name else name)
    if not ids and op == "protein" and rows[0].transcript.startswith("YP_"):
        ids.add(rows[0].transcript)
    return next(iter(ids)) if len(ids) == 1 else None


def audit_models(args, genome, records, sequence_output):
    annotated = defaultdict(list)
    for row in records:
        if row.transcript:
            annotated[row.transcript].append(row)
    counts = {op: Counter() for op in ("transcript", "cds", "protein")}
    provider = {
        op: canonicalize_provider(fasta_records(path), protein=op == "protein")
        for op, path in [("transcript", args.provider_transcripts), ("protein", args.provider_proteins)]
        if path is not None
    }
    provider_counts = {op: Counter() for op in provider}
    differences = []
    observed_ids = set()
    cli_strands = set()
    with subprocess.Popen([args.batch.resolve(), args.reference], stdout=subprocess.PIPE, text=True) as proc:
        for line in proc.stdout:
            observed = json.loads(line)
            tx = observed["id"]
            if tx in observed_ids or tx not in annotated:
                differences.append(f"unexpected or repeated transcript {tx}")
                continue
            observed_ids.add(tx)
            expected = expected_model(genome, annotated[tx], args.genetic_code)
            for op, (sequence, reason) in expected.items():
                outcome = observed[op]
                counts[op]["examined"] += 1
                got = outcome.get("sequence")
                if sequence is None and rejected_as_expected(outcome, reason, args.legacy_errors):
                    counts[op]["expected_rejection"] += 1
                    counts[op][reason] += 1
                elif sequence is not None and "error" not in outcome and got is not None and got.encode("ascii") == sequence:
                    counts[op]["matched"] += 1
                else:
                    counts[op]["differences"] += 1
                    differences.append(f"{tx} {op}: expected {reason or str(len(sequence)) + ' bases/symbols'}, got "
                                       f"{outcome.get('error') if got is None else str(len(got)) + ' bases/symbols'}")
                if op in provider:
                    identifier = provider_id(annotated[tx], op)
                    if identifier is None and reason == "noncoding":
                        continue
                    if identifier not in provider[op]:
                        provider_counts[op]["missing_provider_id" if got is not None else "missing_rejected_id"] += 1
                        continue
                    if got is None:
                        provider_counts[op]["provider_available_but_rejected"] += 1
                        continue
                    observed_seq = got.upper().removesuffix("*") if op == "protein" else got.upper()
                    status = "matched" if observed_seq == provider[op][identifier] else "different"
                    provider_counts[op][status] += 1
                    if status == "different":
                        differences.append(f"{tx} {op}: differs from provider {identifier}")
            strand = annotated[tx][0].strand
            if strand not in cli_strands and all(observed[op].get("sequence") is not None for op in expected) and all(sequence is not None for sequence, _ in expected.values()):
                structural = observed["structural_id"]
                for op, command in [("transcript", "transcript-sequence"), ("cds", "cds"), ("protein", "translate")]:
                    mismatch(sequence_output(command, structural, "--id", structural), observed[op]["sequence"].encode("ascii"), f"{tx} CLI {op}")
                cli_strands.add(strand)
        if proc.wait():
            raise RuntimeError("transcript audit example failed")
    if missing := set(annotated) - observed_ids:
        differences.append(f"{len(missing)} missing transcripts, first {sorted(missing)[:3]}")
    if not observed_ids:
        differences.append("no transcript models observed")
    for op, values in provider_counts.items():
        if not (values["matched"] + values["different"]) or values["missing_provider_id"]:
            differences.append(f"{op}: incomplete provider comparison: {dict(values)}")
    return counts, provider_counts, differences, sorted(cli_strands)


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
    mapping = command("gene-map")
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

    models, provider, differences, cli_strands = audit_models(args, genome, records, sequence_output)

    print(json.dumps({
        "contig": contig, "reference_bases": len(genome),
        "original_annotation_rows": len(records), "unique_transcript_gene_pairs": len(expected_map),
        "reference_bases_compared": compared_bases, "nonempty_regions": nonempty_regions,
        "region_comparisons": comparisons,
        "models": models, "provider": provider, "cli_strands": cli_strands,
        "difference_examples": differences[:20],
        "sha256": {"kref": digest(args.reference), "gtf": digest(args.gtf), "fasta": digest(args.fasta)},
    }, sort_keys=True))
    if differences:
        raise SystemExit("source-based transcript audit found differences")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ["binary", "reference", "gtf", "fasta"]:
        parser.add_argument(name, type=Path)
    parser.add_argument("--batch", type=Path, required=True, help="path to the transcript_audit example binary")
    parser.add_argument("--provider-transcripts", type=Path, help="optional same-release transcript FASTA")
    parser.add_argument("--provider-proteins", type=Path, help="optional same-release protein FASTA")
    parser.add_argument("--genetic-code", type=int, choices=sorted(CODES))
    parser.add_argument("--legacy-errors", action="store_true", help="compare historical observations without error codes")
    validate(parser.parse_args())


if __name__ == "__main__":
    main()
