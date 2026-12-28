"""Check complete UCSC RefSeq genePredExt models against GRCh38 DNA and protein FASTA."""

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import refseq

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tests"))
from validate_real import COMPLEMENT, STANDARD_CODE, digest, fasta_records, read_genomes


def transcript_order(chunks, strand):
    sequence = b"".join(chunks)
    return sequence if strand == "+" else sequence.translate(COMPLEMENT)[::-1]


def read_expected(path, genome):
    expected = {}
    for line in path.read_text().splitlines():
        name, contig, strand, lo, hi, cds_lo, cds_hi, count, starts, ends, _, gene, start, end, frames = line.split("\t")
        if name in expected or contig != "chr22" or strand not in ("+", "-"):
            raise ValueError(f"unexpected accession or chromosome in the UCSC chr22 panel: {name}")
        lo, hi, cds_lo, cds_hi = map(int, (lo, hi, cds_lo, cds_hi))
        if not 0 <= lo <= cds_lo <= cds_hi <= hi <= len(genome):
            raise ValueError(f"invalid transcript or CDS bounds: {name}")
        columns = [list(map(int, column.rstrip(",").split(","))) for column in (starts, ends, frames)]
        if not all(len(column) == int(count) for column in columns):
            raise ValueError(f"inconsistent exon arrays: {name}")
        blocks = list(zip(*columns, strict=True))
        if blocks[0][0] != lo or blocks[-1][1] != hi or any(
            not lo <= begin < finish <= hi or (i and begin < blocks[i - 1][1])
            for i, (begin, finish, _) in enumerate(blocks)
        ):
            raise ValueError(f"invalid exon coordinates: {name}")

        row = {
            "gene": gene,
            "strand": strand,
            "transcript": transcript_order((genome[a:b] for a, b, _ in blocks), strand),
        }
        expected[name] = row
        if cds_lo == cds_hi:
            if (start, end) != ("none", "none") or any(frame != -1 for _, _, frame in blocks):
                raise ValueError(f"invalid noncoding frame evidence: {name}")
            continue
        if (start, end) != ("cmpl", "cmpl"):
            raise ValueError(f"the complete-CDS panel contains a partial model: {name}")

        pieces = []
        coding_bases = 0
        for a, b, frame in blocks if strand == "+" else reversed(blocks):
            begin, finish = max(a, cds_lo), min(b, cds_hi)
            if begin >= finish:
                if frame != -1:
                    raise ValueError(f"noncoding exon has a frame: {name}")
                continue
            if frame != coding_bases % 3:
                raise ValueError(f"inconsistent coding exon frame: {name}")
            coding_bases += finish - begin
            pieces.append(genome[begin:finish])
        if strand == "-":
            pieces.reverse()
        dna = transcript_order(pieces, strand)
        upper = dna.upper()
        if len(upper) < 6 or len(upper) % 3 or upper[:3] != b"ATG":
            raise ValueError(f"complete CDS has an unexpected length or start codon: {name}")
        protein = "".join(STANDARD_CODE[upper[i:i + 3]] for i in range(0, len(upper), 3))
        if not protein.endswith("*") or "*" in protein[:-1]:
            raise ValueError(f"complete CDS has an unexpected stop codon: {name}")
        row.update(cds=dna, protein=protein.encode("ascii"))
    strands = {row["strand"] for row in expected.values() if "cds" in row}
    if strands != {"+", "-"} or all("cds" in row for row in expected.values()):
        raise ValueError("the panel must cover coding models on both strands and noncoding models")
    return expected


def run_sequence(command, accession, fasta):
    result = subprocess.run(command, capture_output=True, check=False)
    if result.returncode:
        return None, result.stderr.decode().strip()
    if not fasta:
        return json.loads(result.stdout), None
    header, *body = result.stdout.splitlines()
    if header != b">" + accession.encode("ascii"):
        raise ValueError(f"unexpected FASTA header for {accession}: {header!r}")
    return b"".join(body), None


def difference(expected, observed):
    if expected == observed:
        return None
    position = next(
        (i for i, (a, b) in enumerate(zip(expected, observed)) if a != b),
        min(len(expected), len(observed)),
    )
    return {
        "position": position + 1,
        "expected": expected[position:position + 1].decode("ascii"),
        "observed": observed[position:position + 1].decode("ascii"),
        "expected_length": len(expected),
        "observed_length": len(observed),
    }


def read_transcripts(path, expected):
    records = {}
    for name, sequence in fasta_records(path):
        if name in records or not sequence:
            raise ValueError(f"duplicate or empty RefSeq transcript: {name}")
        records[name] = sequence.upper().encode("ascii")
    if records.keys() != expected.keys():
        raise ValueError("versioned transcript set differs from the genePredExt panel")
    return records


def audit(binary, annotation, fasta, expected, provider, transcripts):
    counts = Counter()
    differences = []
    observations = []
    proteins = []
    with tempfile.TemporaryDirectory() as directory:
        db = Path(directory) / "chr22.kref"
        subprocess.run(
            [binary, "build", "--annotation", annotation, "--fasta", fasta, "--out", db],
            check=True,
        )
        subprocess.run([binary, "verify", db, "--level", "semantic", "--fasta", fasta],
                       check=True, stdout=subprocess.DEVNULL)
        for accession, row in expected.items():
            evidence = {"id": accession, "gene": row["gene"], "strand": row["strand"]}
            for label, command, flags in (
                ("transcript", "transcript-sequence", []),
                ("cds", "cds", []),
                ("protein", "translate", ["--genetic-code", "1", "--require-annotated-phase", "--json"]),
            ):
                observed, error = run_sequence(
                    [binary, command, db, "--mmap-immutable", "--id", accession, *flags],
                    accession,
                    fasta=label != "protein",
                )
                if label not in row and error and "noncoding" in error:
                    counts[f"{label}_noncoding"] += 1
                    evidence[label] = {"outcome": "noncoding"}
                    continue
                if label == "protein":
                    if error is None:
                        report = observed
                        observed = report["protein"].encode("ascii")
                        proteins.append({"id": accession, "protein": {"sequence": report["protein"]}})
                        if report["phase"] != 0 or report["phase_source"] != "annotated" or report["partial"]:
                            differences.append({"id": accession, "label": label, "unexpected_report": report})
                    else:
                        proteins.append({"id": accession, "protein": {"code": "rejected"}})
                if error is not None:
                    outcome = {"outcome": "rejected", "error": error}
                    differences.append({"id": accession, "label": label, **outcome})
                elif label not in row:
                    outcome = {"outcome": "unexpected_sequence", "length": len(observed)}
                    differences.append({"id": accession, "label": label, **outcome})
                else:
                    if label == "transcript" and transcripts is not None:
                        external = difference(transcripts[accession], observed.upper())
                        if external:
                            differences.append({"id": accession, "label": "refseq_rna", **external})
                        else:
                            counts["refseq_rna_matched"] += 1
                    detail = difference(row[label], observed)
                    outcome = {
                        "outcome": "different" if detail else "matched",
                        "length": len(observed),
                        "sha256": hashlib.sha256(observed).hexdigest(),
                    }
                    if detail:
                        differences.append({"id": accession, "label": label, **detail})
                evidence[label] = outcome
                counts[f"{label}_{outcome['outcome']}"] += 1
            observations.append(evidence)
        result = {
            "binary_sha256": digest(binary),
            "db_sha256": digest(db),
            "counts": dict(counts),
            "semantic_verify": "passed",
            "differences": differences,
            "observations": observations,
        }
    if provider:
        links, products = provider
        result["refseq"] = refseq.compare(proteins, links, products)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("before", "after", "annotation", "fasta", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--refseq-links", type=Path)
    parser.add_argument("--refseq-proteins", type=Path)
    parser.add_argument("--refseq-transcripts", type=Path)
    args = parser.parse_args()
    if bool(args.refseq_links) != bool(args.refseq_proteins):
        parser.error("supply both RefSeq inputs together")
    expected = read_expected(args.annotation, read_genomes(args.fasta)["chr22"])
    inputs = {field: digest(getattr(args, field)) for field in ("annotation", "fasta")}
    transcripts = None
    if args.refseq_transcripts:
        transcripts = read_transcripts(args.refseq_transcripts, expected)
        inputs["refseq_transcripts"] = digest(args.refseq_transcripts)
    provider = None
    if args.refseq_links:
        links = refseq.read_links(args.refseq_links)
        wanted = {links.get(accession) for accession in expected}
        proteins = [(name, seq) for name, seq in fasta_records(args.refseq_proteins) if name in wanted]
        provider = (links, proteins)
        inputs["refseq_links"] = digest(args.refseq_links)
        inputs["refseq_proteins"] = digest(args.refseq_proteins)
    coverage = Counter(f"{'coding' if 'cds' in row else 'noncoding'}:{row['strand']}" for row in expected.values())
    result = {"inputs": inputs, "coverage": dict(coverage)}
    for side in ("before", "after"):
        result[side] = audit(getattr(args, side), args.annotation, args.fasta, expected, provider, transcripts)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    for side in ("before", "after"):
        report = result[side]
        if report["differences"]:
            return True
        if provider and report["refseq"]["counts"] != {"matched": sum("cds" in r for r in expected.values())}:
            return True
    return False


if __name__ == "__main__":
    raise SystemExit(main())
