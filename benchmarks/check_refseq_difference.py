"""Trace the reviewed chr22 protein difference to a versioned human RefSeq RNA."""

import argparse
import json
from pathlib import Path
import re
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tests"))
from validate_real import STANDARD_CODE, digest, read_genomes, read_gtf


def compare(annotation, genome, record):
    text = record.read_text(encoding="ascii")
    if not re.search(r"^VERSION +NM_001396027\.1$", text, re.MULTILINE):
        raise ValueError("unexpected transcript version")
    if not re.search(r"^     CDS +1\.\.696$", text, re.MULTILINE) or '/protein_id="NP_001382956.1"' not in text:
        raise ValueError("unexpected CDS or protein accession")
    rna = re.sub(r"[\d\s]", "", text.split("\nORIGIN", 1)[1].split("//", 1)[0]).upper().encode("ascii")
    protein = "".join(text.split('/translation="', 1)[1].split('"', 1)[0].split())
    exons = sorted((row for row in read_gtf(annotation)
                    if row.transcript == "NM_001396027.1" and row.kind == "exon"), key=lambda r: r.begin)
    if len(exons) != 3 or any(row.strand != "+" or row.contig != "chr22" for row in exons):
        raise ValueError("unexpected reference exon chain")
    positions = [pos for exon in exons for pos in range(exon.begin, exon.end)]
    reference = bytes(genome[i] for i in positions).upper()
    if len(reference) != 696 or len(rna) != len(reference):
        raise ValueError("unexpected transcript length")
    differences = [i for i, pair in enumerate(zip(reference, rna)) if pair[0] != pair[1]]
    if differences != [9] or positions[9] != 19029532:
        raise ValueError("unexpected substitution map")

    def translate(seq):
        return "".join(STANDARD_CODE[seq[i:i + 3]] for i in range(0, len(seq), 3))

    reconstructed = translate(reference)
    if translate(rna) != protein + "*" or reconstructed != protein[:3] + "P" + protein[4:] + "*":
        raise ValueError("unexpected protein difference")
    if reference[9:12] != b"CCC" or rna[9:12] != b"TCC" or protein[3] != "S":
        raise ValueError("unexpected codon identity")
    return dict(transcript="NM_001396027.1", protein="NP_001382956.1", contig="chr22",
                genomic_position_1based=positions[9] + 1, transcript_position_1based=10,
                compared_bases=len(reference), compared_residues=len(protein),
                reference_codon=reference[9:12].decode(), provider_codon=rna[9:12].decode(),
                residue_1based=4, reference_residue=reconstructed[3], provider_residue=protein[3])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("gtf", "fasta", "genbank", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    result = compare(args.gtf, read_genomes(args.fasta)["chr22"], args.genbank)
    result["inputs"] = {key: digest(getattr(args, key)) for key in ("gtf", "fasta", "genbank")}
    args.output.write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
