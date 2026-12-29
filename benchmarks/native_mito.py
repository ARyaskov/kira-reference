"""Audit native human RefSeq GFF3 against KREF rows, DNA and independent peptides."""

import json
import subprocess
import tempfile
from pathlib import Path
from urllib.parse import unquote

SHA256 = "75530b1d12c5fd11f5fe2af0c493896b46ef253a2bae34589fe8b43ee0f70340"


def audit(binary, annotation, genome, products):
    from validate_real import CODES, COMPLEMENT
    contig = "NC_012920.1"
    code, starts = CODES[2]
    expected = {}
    for line in annotation.read_text().splitlines():
        fields = line.split("\t")
        if len(fields) != 9 or fields[2] != "CDS":
            continue
        attrs = dict(item.split("=", 1) for item in fields[8].split(";"))
        name = attrs["protein_id"]
        if fields[0] != contig or name in expected or fields[7] != "0" or attrs["transl_table"] != "2":
            raise ValueError("unexpected native RefSeq annotation")
        expected[name] = (int(fields[3]) - 1, int(fields[4]), fields[6], unquote(attrs.get("transl_except", "")))
    if set(expected) != set(products) or len(expected) != 13:
        raise ValueError("incomplete native mitochondrial panel")
    with tempfile.TemporaryDirectory() as tmp:
        db, fasta = Path(tmp) / "m.kref", Path(tmp) / "m.fa"
        fasta.write_bytes(b">NC_012920.1\n" + genome + b"\n")
        policy = ["--contig-genetic-code", contig + "=2"]
        subprocess.run([binary, "build", "--annotation", annotation, "--fasta", fasta,
                        "--out", db, *policy], check=True)
        subprocess.check_output([binary, "verify", db, "--level", "semantic", "--fasta", fasta])
        report = json.loads(subprocess.check_output([binary, "validate", annotation, "--profile", "ncbi",
                            "--report", "-", "--fasta", fasta, *policy], stderr=subprocess.PIPE))
        if report["errors"] or report["warnings"] != 6 or any(
                item["code"] != "coding_exception" for item in report["diagnostics"]):
            raise ValueError("unexpected native diagnostics")
        region = ["--region", f"{contig}:1-{len(genome)}"]
        rows = subprocess.check_output([binary, "region", db, *region, "--type", "CDS", "--format", "jsonl"])
        sequence = b"".join(subprocess.check_output([binary, "sequence", db, *region]).splitlines()[1:]).upper()
        if sequence != genome.upper():
            raise ValueError("native sequence mismatch")
        observed = {}
        for row in map(json.loads, rows.splitlines()):
            attrs = {a["key"]: a["values"] for a in row["attributes"]}
            name, = attrs["protein_id"]
            start, end, strand = row["start"], row["end"], row["strand"]
            exception, = attrs.get("transl_except", [""])
            if (name in observed or row["phase"] != 0 or attrs["transl_table"] != ["2"]
                    or expected[name] != (start, end, strand, exception)):
                raise ValueError("native CDS coordinates or identity changed")
            dna = sequence[start:end]
            if strand == "-":
                dna = dna.translate(COMPLEMENT)[::-1]
            if dna[:3] not in starts or bool(len(dna) % 3) != bool(exception):
                raise ValueError("unexpected initiation or truncated stop")
            # Only the explicit terminal exception permits transcript-end completion.
            if exception:
                if "aa:TERM" not in exception or dna[-(len(dna) % 3):] not in (b"T", b"TA"):
                    raise ValueError("unexpected stop exception")
                dna += b"A" * (-len(dna) % 3)
            peptide = "M" + "".join(code[dna[i:i + 3]] for i in range(3, len(dna), 3))
            if peptide != products[name].removesuffix("*") + "*":
                raise ValueError(f"native product mismatch: {name}")
            observed[name] = dict(strand=strand, completed_stop=bool(exception), residues=len(peptide) - 1)
        if set(observed) != set(expected):
            raise ValueError("missing native product")
        return dict(products=observed, warnings=report["warnings"], sha256=SHA256,
                    checked_models=report["checks"].get("coding_models_with_sequence", 0),
                    checked_overrides=report["checks"].get("codon_override_sequence", 0))
