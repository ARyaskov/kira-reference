"""Run audited negative-control inputs against two reference executables."""

import argparse
import json
from pathlib import Path
import subprocess
import tempfile


def witness(binary, path, *, strict=False):
    def run(*args, good=True):
        result = subprocess.run([binary, *args], cwd=path, capture_output=True, text=True)
        if good and result.returncode:
            raise ValueError(result.stderr)
        return result

    def write(name, contents):
        (path / name).write_text(contents)

    def translate(db, name):
        proc = run("translate", db, "--id", name, "--json", good=False)
        return {"exit": proc.returncode, "report": json.loads(proc.stdout) if proc.stdout else None}

    results = {}
    write("ref.fa", ">c\nATGAAATAA\n")
    attrs = 'gene_id "g"; transcript_id "t";'
    parts = [("exon", 1, 6, "."), ("exon", 7, 9, "."), ("CDS", 1, 6, "0"), ("stop_codon", 7, 9, "0")]
    write("source.gtf", "".join(f"c\ts\t{k}\t{a}\t{b}\t.\t+\t{phase}\t{attrs}\n" for k, a, b, phase in parts))
    run("build", "--annotation", "source.gtf", "--fasta", "ref.fa", "--out", "source.kref")
    gff = run("features", "source.kref", "--format", "gff3").stdout
    results["adjacent_exons"] = [row.split("\t")[3:5] for row in gff.splitlines() if "\tCDS\t" in row]

    write("unknown.gff3", "##gff-version 3\nc\ts\tmRNA\t1\t9\t.\t?\t.\tID=t\nc\ts\tCDS\t1\t9\t.\t?\t0\tParent=t\n")
    proc = run("validate", "unknown.gff3", "--profile", "biological", "--fasta", "ref.fa", "--report", "-", good=False)
    report = json.loads(proc.stdout)
    results["unknown_strand"] = {"exit": proc.returncode,
        "sequence_checks": report["rule_coverage"]["coding_models_with_sequence"],
        "diagnostics": report["diagnostic_counts"]}

    def source_gff(end):
        return ("##gff-version 3\n"
                f"c\ts\tgene\t1\t{end}\t.\t+\t.\tID=g\n"
                f"c\ts\tmRNA\t1\t{end}\t.\t+\t.\tID=t;Parent=g\n"
                f"c\ts\texon\t1\t{end}\t.\t+\t.\tParent=t\n"
                f"c\ts\tCDS\t1\t{end}\t.\t+\t0\tID=cd;Parent=t\n")

    write("missing.gff3", source_gff(6))
    run("build", "--annotation", "missing.gff3", "--fasta", "ref.fa", "--out", "missing.kref")
    write("missing.gtf", run("features", "missing.kref", "--format", "gtf").stdout)
    run("build", "--annotation", "missing.gtf", "--fasta", "ref.fa", "--out", "converted.kref")
    results["missing_stop"] = {"source": translate("missing.kref", "t"), "converted": translate("converted.kref", "t")}

    write("models.genePredExt", "gpe\tc\t+\t0\t6\t0\t6\t1\t0,\t6,\t0\tG\tcmpl\tcmpl\t0,\n")
    run("build", "--annotation", "models.genePredExt", "--fasta", "ref.fa", "--out", "extended.kref")
    results["gene_pred_ext"] = translate("extended.kref", "gpe")

    write("split.gff3", source_gff(9) + "c\ts\tstop_codon\t7\t7\t.\t+\t0\tParent=cd\nc\ts\tstop_codon\t8\t9\t.\t+\t2\tParent=cd\n")
    run("build", "--annotation", "split.gff3", "--fasta", "ref.fa", "--out", "split.kref")
    gtf = run("features", "split.kref", "--format", "gtf").stdout
    results["fragmented_stop"] = [row.split("\t")[3:5] for row in gtf.splitlines() if "\tstop_codon\t" in row]

    write("models.genePred", "gp\tc\t+\t0\t9\t0\t9\t1\t0,\t9,\n")
    run("build", "--annotation", "models.genePred", "--fasta", "ref.fa", "--out", "basic.kref")
    results["basic_gene_pred"] = translate("basic.kref", "gp")
    if strict:
        run("build", "--annotation", "models.genePredExt", "--fasta", "ref.fa",
            "--gene-pred-stop-policy", "separate", "--out", "separate.kref")
        results["separate_end"] = translate("separate.kref", "gpe")
        for code in (4, 11):
            write("table.fa", ">c\nATGTGATAA\n" if code == 4 else ">c\nGTGAAATAA\n")
            name = f"table{code}.kref"
            run("build", "--annotation", "models.genePred", "--fasta", "table.fa",
                "--out", name, "--contig-genetic-code", f"c={code}")
            results[f"table_{code}"] = translate(name, "gp")
    return results


def verify_controls(row):
    if row["adjacent_exons"] != [["1", "6"], ["7", "9"]]:
        raise ValueError("merged adjacent exons")
    if row["fragmented_stop"] != [["7", "7"], ["8", "9"]]:
        raise ValueError("duplicate or missing stop coverage")
    if not row["unknown_strand"]["exit"] or row["unknown_strand"]["sequence_checks"]["checked"]:
        raise ValueError("interpreted an unstranded model")
    for product in [row["gene_pred_ext"], *row["missing_stop"].values()]:
        if not product["exit"] or product["report"]["code"] != "missing_terminal_stop":
            raise ValueError("failed to preserve an included stop requirement")
    if row["basic_gene_pred"]["report"]["cds_ends"] != ["unknown", "unknown"]:
        raise ValueError("annotated completeness was invented")
    for key, protein in (("separate_end", "MK"), ("table_4", "MW*"), ("table_11", "MK*")):
        if row[key]["exit"] or row[key]["report"]["protein"] != protein:
            raise ValueError(f"unexpected product for {key}: {row[key]}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("before", "after", "report"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    states = {}
    for name in ("before", "after"):
        with tempfile.TemporaryDirectory() as temp:
            states[name] = witness(getattr(args, name).resolve(), Path(temp), strict=name == "after")
    verify_controls(states["after"])
    args.report.write_text(json.dumps(states, indent=2, sort_keys=True) + "\n")
