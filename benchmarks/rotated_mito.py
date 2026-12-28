"""Move the chrM origin inside each single-segment CDS without changing its bases."""

from pathlib import Path
import subprocess
import tempfile

from validate_panel import check_mito_panel


def audit(binary, genome, rows, proteins):
    check_mito_panel(proteins)
    targets = dict(proteins)
    observed = {}
    length = len(genome)
    with tempfile.TemporaryDirectory() as temp:
        root = Path(temp)
        fasta, gff, db = (root / name for name in ("rotated.fa", "rotated.gff3", "rotated.kref"))
        for row in rows:
            if row.kind != "CDS":
                continue
            tx = row.transcript
            if tx in observed or row.phase != 0 or row.strand not in {"+", "-"}:
                raise ValueError(f"unexpected chrM CDS for {tx}")
            # GTF excludes an annotated stop from the CDS, GFF3 includes it.
            begin, finish = row.begin, row.end
            for stop in rows:
                if stop.transcript != tx or stop.kind != "stop_codon":
                    continue
                if stop.end - stop.begin != 3 or stop.strand != row.strand:
                    raise ValueError(f"invalid stop for {tx}")
                if row.strand == "+" and stop.begin == finish:
                    finish = stop.end
                elif row.strand == "-" and stop.end == begin:
                    begin = stop.begin
                else:
                    raise ValueError(f"nonadjacent stop for {tx}")
            cut = begin + 4
            if not begin < cut < finish <= length:
                raise ValueError("cannot rotate CDS")
            fasta.write_bytes(b">chrM\n" + genome[cut:] + genome[:cut] + b"\n")
            start, end = length + begin - cut + 1, length + finish - cut
            landmark = f"chrM\ttest\tregion\t1\t{length}\t.\t+\t.\tID=chrM;Is_circular=true\n"
            features = "".join(
                f"chrM\ttest\t{kind}\t{start}\t{end}\t.\t{row.strand}\t{phase}\t{attrs}\n"
                for kind, phase, attrs in [
                    ("gene", ".", "ID=g"), ("mRNA", ".", f"ID={tx};Parent=g"),
                    ("exon", ".", f"Parent={tx}"), ("CDS", "0", f"ID=c;Parent={tx}"),
                ])
            early = len(observed) % 2 == 0
            gff.write_text("##gff-version 3\n" + (landmark + features if early else features + landmark))
            subprocess.run([binary, "build", "--out", db, "--annotation", gff, "--fasta", fasta,
                            "--contig-genetic-code", "chrM=2"], check=True, stdout=subprocess.DEVNULL)
            subprocess.run([binary, "verify", db, "--level", "semantic", "--fasta", fasta],
                           check=True, stdout=subprocess.DEVNULL)
            product = subprocess.check_output([binary, "translate", db, "--id", tx, "--allow-partial"],
                                              text=True)
            if "".join(product.splitlines()[1:]).removesuffix("*") != targets[tx]:
                raise ValueError(f"rotated protein mismatch for {tx}")
            observed[tx] = dict(cut=cut, strand=row.strand, early_landmark=early)
            db.unlink()
    if observed.keys() != targets.keys():
        raise ValueError("incomplete rotated chrM panel")
    return observed
