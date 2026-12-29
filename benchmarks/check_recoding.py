"""Compare explicit chr22 recoding with versioned RefSeq protein products."""

import argparse
import json
from pathlib import Path
import re
import subprocess
import tempfile

from check_refseq_models import (
    build,
    digest,
    genomic_products,
    protein_fasta_products,
    read_products,
    reviewed_rejections,
)


def location(positions, strand):
    """Encode transcript-ordered genomic positions as a local INSDC location."""
    ordered = positions if strand == "+" else positions[::-1]
    spans = []
    for position in ordered:
        if spans and position == spans[-1][1] + 1:
            spans[-1][1] = position
        else:
            spans.append([position, position])
    pieces = [str(left) if left == right else f"{left}..{right}" for left, right in spans]
    result = pieces[0] if len(pieces) == 1 else f"join({','.join(pieces)})"
    return result if strand == "+" else f"complement({result})"


def annotate_subset(gtf, output, genomic):
    """Add only the independently projected GenBank qualifiers to chr22 models."""
    patched = set()
    transcript_id = re.compile(r'(?:^|;)\s*transcript_id "([^"]+)";')
    with gtf.open(encoding="ascii") as source, output.open("w", encoding="ascii") as sink:
        for line in source:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            match = transcript_id.search(fields[8])
            if match is None or match[1] not in genomic:
                continue
            transcript = match[1]
            annotation = genomic[transcript]
            codon = annotation["codon_evidence"]
            positions = codon["chr22_positions"]
            if fields[2] == "CDS" and int(fields[3]) <= positions[0] <= int(fields[4]):
                if transcript in patched or "transl_except" in fields[8]:
                    raise ValueError(f"ambiguous target CDS for {transcript}")
                if fields[6] != annotation["strand"]:
                    raise ValueError(f"strand differs for {transcript}")
                amino_acid = {"M": "Met", "U": "Sec"}[codon["provider_residue"]]
                position = location(positions, fields[6])
                fields[8] += f' transl_except "(pos:{position},aa:{amino_acid})";'
                patched.add(transcript)
            sink.write("\t".join(fields) + "\n")
    if patched != genomic.keys():
        raise ValueError(f"no target CDS for {sorted(genomic.keys() - patched)}")


def audit(binary, annotation, fasta, db, genomic, products, expect_recoding):
    build(binary, annotation, fasta, db)
    outcomes = {}
    for transcript, evidence in sorted(genomic.items()):
        result = subprocess.run(
            [binary, "translate", db, "--mmap-immutable", "--id", transcript,
             "--genetic-code", "1", "--require-annotated-phase", "--json"],
            capture_output=True,
            check=False,
        )
        report = json.loads(result.stdout)
        if report.get("id") != transcript:
            raise ValueError(f"unexpected translation report for {transcript}")
        if not expect_recoding:
            if not result.returncode or report.get("error") != "annotated_exception":
                raise ValueError(f"baseline did not reject the explicit annotation for {transcript}")
            outcomes[transcript] = {"status": report["error"]}
            continue

        product = products[transcript]
        if result.returncode or report.get("protein") != product.protein:
            raise ValueError(f"candidate differs from the provider product for {transcript}")
        codon = evidence["codon_evidence"]
        overrides = report.get("codon_overrides", [])
        if len(overrides) != 1:
            raise ValueError(f"expected one applied codon override for {transcript}")
        item = overrides[0]
        if (
            item["codon"] != codon["codon_position"]
            or item["genomic_positions"] != codon["chr22_positions"]
            or item["amino_acid"] != codon["provider_residue"]
            or len(item["annotation_rows"]) != 1
        ):
            raise ValueError(f"incorrect override evidence for {transcript}")
        outcomes[transcript] = {
            "status": "provider_match",
            "protein": product.accession,
            "residues": len(product.protein),
            "override": item,
        }
    return {
        "binary_sha256": digest(binary),
        "kref_sha256": digest(db),
        "provider_matches": sum(row["status"] == "provider_match" for row in outcomes.values()),
        "outcomes": outcomes,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("before", "after", "panel_dir", "review_gb", "output_json"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    reviewed = reviewed_rejections()
    products = read_products(args.review_gb, set(reviewed))
    protein_fasta_products(args.panel_dir, products)
    genomic = genomic_products(args.panel_dir, reviewed, products)
    fasta = args.panel_dir / "chr22.fa.gz"
    with tempfile.TemporaryDirectory(prefix="kref-recoding-") as directory:
        path = Path(directory)
        source = args.panel_dir / "chr22.gtf"
        annotation = path / "annotated.gtf"
        annotate_subset(source, annotation, genomic)
        evidence = {
            "inputs": {
                "original_gtf_sha256": digest(source),
                "augmented_gtf_sha256": digest(annotation),
                "fasta_sha256": digest(fasta),
                "protein_fasta_sha256": digest(args.panel_dir / "full.faa.gz"),
                "genbank_sha256": digest(args.review_gb),
            },
            "genomic_evidence": genomic,
            "before": audit(args.before, annotation, fasta, path / "before.kref",
                            genomic, products, expect_recoding=False),
            "after": audit(args.after, annotation, fasta, path / "after.kref",
                           genomic, products, expect_recoding=True),
        }
    args.output_json.write_text(json.dumps(evidence, sort_keys=True, indent=2) + "\n", encoding="ascii")


if __name__ == "__main__":
    main()
