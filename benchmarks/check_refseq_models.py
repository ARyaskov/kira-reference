"""Verify reviewed RefSeq translation exceptions and bicistronic CDS selection."""

import argparse
from collections import defaultdict
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tests"))
from validate_real import STANDARD_CODE, digest, fasta_records, read_genomes, read_gtf, splice


ALTERNATIVE_TRANSCRIPTS = ("NM_003097.6", "NM_005678.5")
TRANSCRIPT_ID = "SNURF-SNRPN"


@dataclass(frozen=True)
class Product:
    transcript: str
    accession: str
    begin: int
    end: int
    rna: bytes
    protein: str
    exception: tuple[int, int, str] | None

    @property
    def cds(self):
        return self.rna[self.begin:self.end]


def required_match(pattern, text, label):
    match = re.search(pattern, text, re.MULTILINE)
    if match is None:
        raise ValueError(f"missing or unsupported RefSeq {label}")
    return match


def read_products(path, accessions):
    products = {}
    for record in path.read_text(encoding="ascii").split("\n//"):
        if not record.strip():
            continue
        transcript = required_match(r"^VERSION\s+(NM_\d+\.\d+)\s*$", record, "version")[1]
        if transcript not in accessions:
            continue
        if transcript in products:
            raise ValueError(f"duplicate RefSeq transcript {transcript}")
        features = re.findall(r"^     CDS +(\d+)\.\.(\d+)\s*\n((?: {21}[^\n]*\n)+)", record, re.MULTILINE)
        if len(features) != 1:
            raise ValueError(f"{transcript} requires one simple provider CDS span")
        begin, end, qualifiers = features[0]
        origin = required_match(r"^ORIGIN *\n([\d a-z\n]+)$", record, f"RNA sequence for {transcript}")[1]
        rna = "".join(re.findall("[a-z]+", origin)).upper().encode("ascii")
        accession = required_match(r'/protein_id="(NP_\d+\.\d+)"', qualifiers, f"protein ID for {transcript}")[1]
        protein = "".join(required_match(r'/translation="([A-Z\n ]+)"', qualifiers, f"translation for {transcript}")[1].split())
        if not (1 <= int(begin) <= int(end) <= len(rna)):
            raise ValueError(f"invalid RefSeq CDS bounds for {transcript}")
        exception = None
        if "/transl_except=" in qualifiers:
            exceptions = re.findall(r"/transl_except=\(pos:(\d+)\.\.(\d+),aa:(Met|Sec)\)", qualifiers)
            if len(exceptions) != 1 or qualifiers.count("/transl_except=") != 1:
                raise ValueError(f"unsupported RefSeq translation exceptions for {transcript}")
            left, right, residue = exceptions[0]
            exception = (int(left) - 1, int(right), residue)
        products[transcript] = Product(transcript, accession, int(begin) - 1, int(end), rna, protein, exception)
    if products.keys() != accessions:
        raise ValueError(f"missing RefSeq transcripts: {sorted(accessions - products.keys())}")
    return products


def review_cds(product, cds):
    if cds != product.cds:
        raise ValueError(f"genomic CDS differs from the RefSeq RNA for {product.transcript}")
    if len(cds) < 6 or len(cds) % 3:
        raise ValueError(f"invalid complete CDS length for {product.transcript}")
    codons = [cds[i:i + 3] for i in range(0, len(cds), 3)]
    residues = [STANDARD_CODE[codon] for codon in codons]
    observation = {"error": None}
    if product.exception:
        left, right, residue = product.exception
        offset = left - product.begin
        if offset < 0 or offset % 3 or right != left + 3 or right > product.end - 3:
            raise ValueError(f"exception is outside an aligned internal or first codon for {product.transcript}")
        index = offset // 3
        codon = codons[index]
        if residue == "Met" and index == 0 and codon == b"GTG":
            error, translated = "unsupported_start", "M"
        elif residue == "Sec" and index > 0 and codon == b"TGA":
            error, translated = "internal_stop", "U"
        else:
            raise ValueError(f"exception codon or position differs for {product.transcript}")
        residues[index] = translated
        observation.update(error=error, codon=codon.decode(), codon_position=index + 1,
                           rna_span=[left + 1, right], provider_residue=translated)
    if residues[-1] != "*" or "".join(residues[:-1]) != product.protein:
        raise ValueError(f"independent CDS translation differs for {product.accession}")
    return observation


def reviewed_rejections():
    path = Path(__file__).with_name("validation-round8.json")
    review = json.loads(path.read_text())["datasets"]["chr22"]["after"]["refseq"]["unresolved"]
    expected = {row["transcript"]: row for row in review if row["provider"] == "present"}
    if len(expected) != 9:
        raise ValueError("expected nine reviewed linked protein rejections")
    return expected


def genomic_codon_positions(cds_rows, strand, codon_position):
    first = (codon_position - 1) * 3
    wanted = range(first, first + 3)
    positions = []
    offset = 0
    for row in sorted(cds_rows, key=lambda row: row.begin, reverse=strand == "-"):
        length = row.end - row.begin
        for base in wanted:
            if offset <= base < offset + length:
                within = base - offset
                positions.append(row.begin + within + 1 if strand == "+" else row.end - within)
        offset += length
    if len(positions) != 3:
        raise ValueError("exception does not map to three genomic CDS bases")
    return positions


def genomic_products(panel, reviewed, products):
    genome = read_genomes(panel / "chr22.fa.gz")["chr22"]
    by_transcript = defaultdict(list)
    for row in read_gtf(panel / "chr22.gtf"):
        if row.transcript in reviewed:
            by_transcript[row.transcript].append(row)
    observed = {}
    for transcript, review in sorted(reviewed.items()):
        product = products[transcript]
        rows = by_transcript[transcript]
        loci = {(row.contig, row.strand) for row in rows}
        if len(loci) != 1 or product.accession != review["protein"]:
            raise ValueError(f"provider product or locus differs for {transcript}")
        contig, strand = next(iter(loci))
        if contig != "chr22" or strand not in {"+", "-"}:
            raise ValueError(f"unexpected genomic context for {transcript}")
        tx = splice(genome, [row for row in rows if row.kind == "exon"], strand).upper()
        cds_rows = [row for row in rows if row.kind == "CDS"]
        cds = splice(genome, cds_rows, strand).upper()
        stop = splice(genome, [row for row in rows if row.kind == "stop_codon"], strand).upper()
        if tx != product.rna or len(stop) != 3:
            raise ValueError(f"genomic transcript or annotated stop does not match RNA for {transcript}")
        evidence = review_cds(product, cds + stop)
        if evidence["error"] != review["observed"]:
            raise ValueError(f"provider exception does not explain the rejection for {transcript}")
        evidence["chr22_positions"] = genomic_codon_positions(
            cds_rows, strand, evidence["codon_position"]
        )
        observed[transcript] = {
            "protein": product.accession,
            "strand": strand,
            "transcript_match": True,
            "cds_match": True,
            "protein_match_with_exception": True,
            "codon_evidence": evidence,
        }
    return observed


def protein_fasta_products(panel, products):
    expected = {product.accession: product.protein for product in products.values()}
    observed = {}
    for accession, peptide in fasta_records(panel / "full.faa.gz"):
        if accession in expected and observed.setdefault(accession, peptide.removesuffix("*")) != peptide.removesuffix("*"):
            raise ValueError(f"conflicting provider FASTA peptides for {accession}")
    for accession, peptide in expected.items():
        if observed.get(accession) != peptide:
            raise ValueError(f"protein FASTA differs from GenBank product for {accession}")


def write_alternatives(path, products):
    first, second = (products[name] for name in ALTERNATIVE_TRANSCRIPTS)
    if first.rna != second.rna or len(first.rna) != 1468 or first.accession == second.accession:
        raise ValueError("versioned RefSeq transcripts do not describe the same bicistronic RNA")
    if first.cds == second.cds or first.protein == second.protein:
        raise ValueError("the bicistronic controls require distinct DNA and protein products")
    path.write_bytes(b">rna\n" + first.rna + b"\n")
    annotation = path.with_suffix(".gff3")
    length = len(first.rna)
    rows = [
        "##gff-version 3",
        f"rna\tRefSeq\tmRNA\t1\t{length}\t.\t+\t.\tID={TRANSCRIPT_ID}",
        f"rna\tRefSeq\texon\t1\t{length}\t.\t+\t.\tParent={TRANSCRIPT_ID}",
    ]
    expected = {}
    for product in (first, second):
        if review_cds(product, product.cds)["error"] is not None:
            raise ValueError("unexpected recoding in bicistronic control")
        rows.append(f"rna\tRefSeq\tCDS\t{product.begin + 1}\t{product.end}\t.\t+\t0\t"
                    f"ID={product.accession};Parent={TRANSCRIPT_ID}")
        expected[product.accession] = (product.cds, product.protein + "*")
    annotation.write_text("\n".join(rows) + "\n", encoding="ascii")
    return annotation, expected


def require_models(expected, observed):
    if observed.keys() != expected.keys():
        raise ValueError("observed CDS identifiers differ from the provider products")
    evidence = {}
    for accession, (cds, protein) in expected.items():
        observed_cds, observed_protein = observed[accession]
        if observed_cds != cds or observed_protein != protein:
            raise ValueError(f"selected model differs from its bound RefSeq product for {accession}")
        evidence[accession] = {"cds_bases": len(cds), "protein_residues": len(protein.removesuffix("*")),
                               "cds_sha256": hashlib.sha256(cds).hexdigest(),
                               "protein_sha256": hashlib.sha256(protein.encode("ascii")).hexdigest()}
    return evidence


def build(binary, annotation, fasta, db):
    subprocess.run([binary, "build", "--annotation", annotation, "--fasta", fasta, "--out", db],
                   check=True, stdout=subprocess.DEVNULL)
    subprocess.run([binary, "verify", db, "--level", "semantic"], check=True, stdout=subprocess.DEVNULL)


def translation(binary, db, transcript, model=None):
    args = [binary, "translate", db, "--mmap-immutable", "--id", transcript,
            "--genetic-code", "1", "--require-annotated-phase", "--json"]
    if model is not None:
        args += ["--cds-id", model]
    result = subprocess.run(args, capture_output=True, check=False)
    report = json.loads(result.stdout)
    if report.get("id") != (model or transcript):
        raise ValueError(f"translation report identity differs for {transcript}")
    if result.returncode == 0 and report.get("status") == "ok":
        return report["protein"], None
    if result.returncode and report.get("status") == "error":
        return None, report["error"]
    raise ValueError(f"inconsistent translation exit status for {transcript}")


def audit(binary, panel, products, genomic):
    with tempfile.TemporaryDirectory() as temp:
        directory = Path(temp)
        chromosome = directory / "chromosome.kref"
        build(binary, panel / "chr22.gtf", panel / "chr22.fa.gz", chromosome)
        rejections = {}
        for transcript, evidence in genomic.items():
            protein, error = translation(binary, chromosome, transcript)
            if protein is not None or error != evidence["codon_evidence"]["error"]:
                raise ValueError(f"unexpected KREF outcome for {transcript}: {error}")
            rejections[transcript] = error

        rna = directory / "bicistronic.fa"
        annotation, expected = write_alternatives(rna, products)
        db = directory / "bicistronic.kref"
        build(binary, annotation, rna, db)
        if translation(binary, db, TRANSCRIPT_ID) != (None, "ambiguous_coding_models"):
            raise ValueError("the bicistronic transcript requires explicit model selection")
        observed = {}
        for accession in expected:
            sequence = subprocess.check_output([binary, "cds", db, "--mmap-immutable", "--id",
                                                TRANSCRIPT_ID, "--cds-id", accession]).splitlines()
            protein, error = translation(binary, db, TRANSCRIPT_ID, accession)
            if not sequence or sequence[0] != b">" + accession.encode("ascii") or error is not None:
                raise ValueError(f"failed to select bicistronic model {accession}")
            observed[accession] = (b"".join(sequence[1:]), protein)
        return {"binary_sha256": digest(binary), "rejections": rejections,
                "selected": require_models(expected, observed),
                "unselected": "ambiguous_coding_models"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("before", "after", "panel_dir", "review_gb", "output_json"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    reviewed = reviewed_rejections()
    products = read_products(args.review_gb, set(reviewed) | set(ALTERNATIVE_TRANSCRIPTS))
    protein_fasta_products(args.panel_dir, products)
    genomic = genomic_products(args.panel_dir, reviewed, products)
    results = {
        "inputs": {"genbank": digest(args.review_gb),
                   **{name: digest(args.panel_dir / name)
                      for name in ("chr22.gtf", "chr22.fa.gz", "full.faa.gz")}},
        "genomic_evidence": genomic,
        "bicistronic_rna": {
            "accessions": ALTERNATIVE_TRANSCRIPTS,
            "bases": 1468,
            "coordinate_space": "RefSeq RNA",
        },
        "before": audit(args.before, args.panel_dir, products, genomic),
        "after": audit(args.after, args.panel_dir, products, genomic),
    }
    args.output_json.write_text(json.dumps(results, sort_keys=True, indent=2) + "\n", encoding="ascii")


if __name__ == "__main__":
    main()
