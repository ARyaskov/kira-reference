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
                self.strand, self.score, self.phase, self.gene, self.transcript, source_attributes(self.attrs))


def source_attributes(attributes):
    # Structural graph fields are synthesized by the GTF reader.
    return tuple(sorted((key, value) for key, value in attributes if key not in {"ID", "Parent"}))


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


def read_genomes(path):
    opener = gzip.open if path.suffix == ".gz" else open
    genomes = {}
    with opener(path, "rb") as reader:
        for line in reader:
            if line.startswith(b">"):
                name = line[1:].split()[0].decode("ascii")
                if name in genomes:
                    raise ValueError(f"duplicate FASTA contig {name}")
                genomes[name] = genome = bytearray()
            elif genomes:
                genome.extend(line.rstrip())
            else:
                raise ValueError("expected FASTA header")
    return genomes


def json_signature(record):
    attrs = {attr["key"]: attr["values"][0] for attr in record["attributes"]}
    return (record["contig"], record["source"], record["type"],
            record["start"], record["end"], record["strand"],
            record["score"], record["phase"], attrs.get("gene_id", ""),
            attrs.get("transcript_id", ""),
            source_attributes((attr["key"], value) for attr in record["attributes"]
                              for value in attr["values"]))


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
# NCBI translation tables 4 and 11 have different initiation sets.
# https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi
BACTERIAL_STARTS = {b"TTG", b"CTG", b"ATT", b"ATC", b"ATA", b"ATG", b"GTG"}
CODES = {
    1: (STANDARD_CODE, {b"ATG", b"CTG", b"TTG"}),
    2: (MITO_CODE, {b"ATT", b"ATC", b"ATA", b"ATG", b"GTG"}),
    4: (STANDARD_CODE | {b"TGA": "W"}, BACTERIAL_STARTS | {b"TTA"}),
    11: (STANDARD_CODE, BACTERIAL_STARTS),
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


def triplet_expansions(codon):
    from itertools import product
    choices = dict(zip(b"TCAGYWMHKSBRDVN",
                       (b"T", b"C", b"A", b"G", b"TC", b"TA", b"CA", b"TCA",
                        b"TG", b"CG", b"TCG", b"AG", b"TAG", b"CAG", b"TCAG")))
    return (bytes(bases) for bases in product(*(choices[b] for b in codon)))


def resolve_triplet(code, codon):
    amino = {code[bases] for bases in triplet_expansions(codon)}
    return amino.pop() if len(amino) == 1 else "X"


TRANSCRIPTS = {"transcript", "mRNA", "lnc_RNA", "ncRNA", "tRNA", "rRNA"}


def coding_key(row):
    attrs = dict(row.attrs)
    return attrs.get("kref_cds_id") or attrs.get("protein_id")


def group_loci(records):
    grouped = defaultdict(list)
    genes = defaultdict(list)
    for row in records:
        if row.gene and row.kind in {"gene", "pseudogene", "SO:0000336"}:
            genes[row.gene, row.contig, row.strand].append(row)
        elif row.transcript:
            grouped[row.transcript, row.contig, row.strand].append(row)
    result = {}
    for prefix, rows in grouped.items():
        declared = [row for row in rows if row.kind in TRANSCRIPTS]
        if not declared:
            raise ValueError(f"missing declaration for {prefix}")
        for owner in declared:
            key = (*prefix, owner.begin, owner.end)
            if key in result:
                raise ValueError(f"duplicate declaration for {key}")
            result[key] = [owner] + [
                gene for gene in genes[owner.gene, owner.contig, owner.strand]
                if gene.begin <= owner.begin and owner.end <= gene.end
            ]
        for row in rows:
            if row.kind in TRANSCRIPTS:
                continue
            owners = declared if len(declared) == 1 else [
                tx for tx in declared if tx.begin <= row.begin and row.end <= tx.end]
            if len(owners) != 1:
                raise ValueError(f"unresolved declaration for {prefix}")
            owner = owners[0]
            result[*prefix, owner.begin, owner.end].append(row)
    return result


def terminal_stop_location(tx, exons, model_rows, all_cds, stop_rows):
    """Classify a uniquely assigned stop using offsets in the spliced RNA."""
    if not stop_rows or any(dict(row.attrs).get("kref_cds_stop_unknown") for row in model_rows):
        return "unknown"

    # Offset increases in transcription order. In the absence of an exon
    # chain, the only observable adjacency is within the physical locus.
    offsets = []
    start = 0
    for row in sorted(exons or [tx], key=lambda exon: exon.begin, reverse=tx.strand == "-"):
        offsets.append((row.begin, row.end, start))
        start += row.end - row.begin

    def span(row):
        if row.contig != tx.contig or row.strand != tx.strand:
            return None
        for left, right, offset in offsets:
            if left <= row.begin < row.end <= right:
                if tx.strand == "+":
                    return offset + row.begin - left, offset + row.end - left
                return offset + right - row.end, offset + right - row.begin
        return None

    groups = defaultdict(list)
    for row in all_cds:
        groups[coding_key(row)].append(row)
    ends = {}
    for key, members in groups.items():
        coding = [extent for row in members if (extent := span(row))]
        if coding:
            ends[key] = max(stop for _, stop in coding)
    key = coding_key(model_rows[0])
    if key not in ends:
        return "unknown"

    stop_intervals = []
    unresolved = False
    for row in stop_rows:
        location = span(row)
        if location is None or row.end - row.begin > 3:
            continue
        first, last = location
        attrs = dict(row.attrs)
        if identity := attrs.get("kref_codon_cds_id"):
            candidates = {identity} & groups.keys()
        elif protein := attrs.get("protein_id"):
            candidates = {label for label, members in groups.items()
                          if label == protein
                          or any(("protein_id", protein) in member.attrs for member in members)}
        elif len(groups) == 1:
            candidates = {key}
        elif not exons:
            candidates = set()
        else:
            candidates = {label for label, end in ends.items()
                          if (end - 3 <= first and last <= end) or (end <= first and last <= end + 3)}
        if key in candidates:
            if len(candidates) == 1:
                stop_intervals.append((first, last))
            else:
                unresolved = True

    def covers(first, last):
        bases = Counter(pos for begin, end in stop_intervals if first <= begin < end <= last
                        for pos in range(begin, end))
        return all(bases[pos] == 1 for pos in range(first, last))

    end = ends[key]
    included = covers(end - 3, end)
    separate = covers(end, end + 3)
    if unresolved or included == separate:
        return "unknown"
    return "included" if included else "separate"


def expected_model(genome, rows, genetic_code=None, *, legacy_policy=False, all_cds=None):
    declared = [row for row in rows if row.kind in TRANSCRIPTS]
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
    protein_ids = {coding_key(row) for row in cds_rows}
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

    genes = [row for row in rows if row.kind in {"gene", "pseudogene", "SO:0000336"}]
    owners = [tx, *ordered] if legacy_policy else [*genes, tx, *ordered]
    codes = {value for row in owners for key, value in row.attrs if key == "transl_table"}
    if genetic_code is not None:
        codes.add(str(genetic_code))
    if len(codes) > 1 or any(value not in {str(number) for number in CODES} for value in codes):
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
        for row in ordered for key, value in row.attrs
    ) or bool(tags & {"cds_start_NF", "cds_end_NF"})
    recoded = any(
        key == "exception" and value not in {"", "false"}
        or key == "transl_except" and bool(value)
        for row in owners for key, value in row.attrs
    )
    evidence = [tx, *ordered, *genes]
    recoded |= any(row.kind in {"pseudogene", "SO:0000336"} for row in evidence)
    recoded |= any(
        (key == "pseudo" and value == "true")
        or (key == "pseudogene" and value not in {"", ".", "false"})
        or (key in {"gene_type", "gene_biotype"} and value.split("_")[-1] == "pseudogene")
        for row in evidence for key, value in row.attrs
    )
    recoded |= any(row.kind.lower() in {"selenocysteine", "so:0001455"} for row in rows)
    triplets = [trimmed[i:i + 3] for i in range(0, len(trimmed), 3)]
    if recoded:
        result["protein"] = None, "annotated_exception"
    elif phase or partial or len(trimmed) % 3 or not triplets:
        result["protein"] = None, "partial_cds"
    elif not all(start in starts for start in triplet_expansions(triplets[0])):
        result["protein"] = None, "unsupported_start"
    else:
        protein = "M" + "".join(code.get(codon) or resolve_triplet(code, codon) for codon in triplets[1:])
        terminal = "unknown" if legacy_policy else terminal_stop_location(
            tx, exons, ordered, all_cds or ordered,
            [row for row in rows if row.kind == "stop_codon"],
        )
        internal = protein if terminal == "separate" else protein[:-1]
        result["protein"] = (None, "internal_stop") if "*" in internal else (protein.encode("ascii"), "")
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


def compare_alternatives(observed, genome, rows, genetic_code, differences, *, legacy_policy=False):
    ids = {coding_key(row) for row in rows if row.kind == "CDS"}
    alternatives = observed.get("alternatives", {})
    expected = ids if len(ids) > 1 else set()
    if set(alternatives) != expected:
        differences.append(f"{observed['id']}: coding model identifiers differ")
        return
    for key, products in alternatives.items():
        selected = [row for row in rows if row.kind != "CDS" or coding_key(row) == key]
        reference = expected_model(
            genome, selected, genetic_code, legacy_policy=legacy_policy,
            all_cds=[row for row in rows if row.kind == "CDS"],
        )
        for op in ("cds", "protein"):
            sequence, reason = reference[op]
            if sequence is None:
                ok = rejected_as_expected(products[op], reason)
            else:
                ok = products[op].get("sequence") == sequence.decode("ascii")
            if not ok:
                differences.append(f"{observed['id']} {key}: incorrect {op}")


def alternative_observations(locus, observed):
    """Bind outcomes to the locus and coding model, including failed products."""
    for model_id, products in observed.get("alternatives", {}).items():
        for op in ("cds", "protein"):
            outcome = products[op]
            sequence = outcome.get("sequence")
            digest = hashlib.sha256(sequence.encode("ascii")).hexdigest() if sequence is not None else None
            yield locus, model_id, op, outcome.get("code", ""), digest


def outcome_digest(rows):
    return hashlib.sha256(json.dumps(sorted(rows), separators=(",", ":")).encode()).hexdigest()


def audit_models(args, genomes, records, sequence_output):
    annotated = group_loci(records)
    by_name = defaultdict(list)
    for key in annotated:
        by_name[key[0]].append(key)
    counts = {op: Counter() for op in ("transcript", "cds", "protein")}
    provider = {
        op: canonicalize_provider(fasta_records(path), protein=op == "protein")
        for op, path in [("transcript", args.provider_transcripts), ("protein", args.provider_proteins)]
        if path is not None
    }
    provider_counts = {op: Counter() for op in provider}
    differences = []
    observations = []
    alternatives = []
    observed_ids = set()
    cli_strands = set()
    with subprocess.Popen([args.batch.resolve(), args.reference], stdout=subprocess.PIPE, text=True) as proc:
        for line in proc.stdout:
            observed = json.loads(line)
            name = observed["id"]
            if "contig" in observed:
                tx = tuple(observed[k] for k in ("id", "contig", "strand", "begin", "end"))
            elif len(by_name[name]) == 1:
                tx = by_name[name][0]
            else:
                raise ValueError(f"historical audit cannot resolve locus for {name}")
            if tx in observed_ids or tx not in annotated:
                differences.append(f"unexpected or repeated transcript {tx}")
                continue
            observed_ids.add(tx)
            genome = genomes[tx[1]]
            alternatives.extend(alternative_observations(tx, observed))
            compare_alternatives(
                observed, genome, annotated[tx], args.genetic_code, differences,
                legacy_policy=args.legacy_coding_policy,
            )
            expected = expected_model(
                genome, annotated[tx], args.genetic_code, legacy_policy=args.legacy_coding_policy,
            )
            for op, (sequence, reason) in expected.items():
                outcome = observed[op]
                counts[op]["examined"] += 1
                got = outcome.get("sequence")
                observations.append((tx, op, outcome.get("code", ""),
                                     hashlib.sha256(got.encode("ascii")).hexdigest() if got is not None else None))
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
    return (counts, provider_counts, differences, sorted(cli_strands), outcome_digest(observations),
            {"count": len(alternatives) // 2, "sha256": outcome_digest(alternatives)})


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
    genomes = read_genomes(args.fasta)
    assert records and genomes and all(genomes.values()), "expected nonempty chromosome data"
    assert {row.contig for row in records} == set(genomes), "GTF and FASTA contig names differ"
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
    comparisons = []
    nonempty_regions = 0
    compared_bases = 0
    for contig, genome in genomes.items():
        local = [row for row in records if row.contig == contig]
        first = min(row.begin for row in local)
        last = max(row.end for row in local)
        assert last <= len(genome), "annotation exceeds FASTA length"
        windows = {
            (0, 1),
            (len(genome) - 1, len(genome)),
            (max(first - 1, 0), min(first + 4096, len(genome))),
            (max(last - 4096, 0), min(last + 1, len(genome))),
            (max(0, len(genome) // 2 - 1024), min(len(genome), len(genome) // 2 + 1024)),
            (max(first - 1, 0), first + 1),
            (last - 1, last),
        }
        # Include windows anchored in covered loci even when chromosome edges have no features.
        for q in [1, 2, 3, 4, 5, 6, 7]:
            row = local[q * len(local) // 8]
            windows.add((row.begin, min(row.begin + 2749, len(genome))))
        for begin, end in sorted(windows):
            region = f"{contig}:{begin + 1}-{end}"
            expected = Counter(
                row.signature() for row in local if row.begin < end and begin < row.end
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


    assert nonempty_regions >= min(5, len(comparisons)), "insufficient regional coverage"
    models, provider, differences, cli_strands, fingerprint, alternatives = audit_models(args, genomes, records, sequence_output)

    print(json.dumps({
        "contig": contig if len(genomes) == 1 else sorted(genomes), "reference_bases": sum(map(len, genomes.values())),
        "original_annotation_rows": len(records), "unique_transcript_gene_pairs": len(expected_map),
        "reference_bases_compared": compared_bases, "nonempty_regions": nonempty_regions,
        "region_comparisons": comparisons,
        "alternative_outcomes": alternatives, "model_outcomes_sha256": fingerprint, "models": models, "provider": provider, "cli_strands": cli_strands,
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
    parser.add_argument("--legacy-coding-policy", action="store_true",
                        help="compare a pre-boundary-change binary against its historical policy")
    validate(parser.parse_args())


if __name__ == "__main__":
    main()
