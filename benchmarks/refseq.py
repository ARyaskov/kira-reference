"""Compare versioned UCSC transcript links to independent NCBI protein records."""

from collections import Counter
import hashlib
import gzip
import json
import re
import subprocess

ACCESSION = re.compile(r"[NX][MP]_[0-9]+\.[0-9]+")


def read_links(path):
    links = {}
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        for line in stream:
            tx, _, _, _, mrna, protein, *_ = line.rstrip("\n").split("\t")
            if not protein or tx != mrna:
                continue
            if not (ACCESSION.fullmatch(tx) and ACCESSION.fullmatch(protein)):
                continue
            if links.setdefault(tx, protein) != protein:
                raise ValueError(f"conflicting RefSeq links for {tx}")
    return links


def sequence_hash(sequence):
    return None if sequence is None else hashlib.sha256(sequence.encode("ascii")).hexdigest()


def compare(records, links, fasta):
    observations = [(row["id"], row["protein"]) for row in records
                    if row["protein"].get("code") != "noncoding"]
    needed = {links.get(tx) for tx, _ in observations}
    products = {}
    for name, seq in fasta:
        if name in needed:
            seq = seq.upper().removesuffix("*")
            if not seq or products.setdefault(name, seq) != seq:
                raise ValueError(f"invalid RefSeq product for {name}")
    totals = Counter()
    differences = []
    bindings = []
    unresolved = []
    for tx, outcome in observations:
        protein = links.get(tx)
        expected = products.get(protein)
        bindings.append(json.dumps([
            tx, protein, outcome.get("code"), sequence_hash(outcome.get("sequence")), sequence_hash(expected),
        ], separators=(",", ":")))
        if expected is None or "sequence" not in outcome:
            unresolved.append(dict(transcript=tx, protein=protein,
                                   provider="no_link" if protein is None else
                                   "missing_version" if expected is None else "present",
                                   observed=outcome.get("code", "emitted")))
        if expected is None:
            totals["missing_emitted" if "sequence" in outcome else "missing_rejected"] += 1
        elif "sequence" not in outcome:
            totals["rejected_with_product"] += 1
        else:
            observed = outcome["sequence"].upper().removesuffix("*")
            if observed == expected:
                totals["matched"] += 1
            else:
                totals["different"] += 1
                pos = next((i for i, (a, b) in enumerate(zip(observed, expected)) if a != b),
                           min(len(observed), len(expected)))
                differences.append(dict(transcript=tx, protein=protein, first_difference=pos + 1,
                                         observed_length=len(observed), provider_length=len(expected),
                                         observed=observed[pos:pos + 1], expected=expected[pos:pos + 1]))
    if not totals["matched"] + totals["different"]:
        raise ValueError("no comparable versioned RefSeq products")
    digest = hashlib.sha256("\n".join(sorted(bindings)).encode("ascii")).hexdigest()
    return dict(counts=dict(totals), coding_loci=len(observations), differences=differences,
                linked_outcomes_sha256=digest, unresolved=sorted(unresolved, key=lambda row: row["transcript"]))


def audit(batch, db, links, proteins, fasta_records):
    lookup = read_links(links)
    with subprocess.Popen([batch, db], stdout=subprocess.PIPE, text=True) as proc:
        report = compare(map(json.loads, proc.stdout), lookup, fasta_records(proteins))
        if proc.wait():
            raise ValueError("batch RefSeq observation failed")
    return report


def require_reviewed_panel(panel, *, require_details=False):
    """Freeze independent outcomes as well as requiring before/after parity."""
    from pathlib import Path
    reviewed = json.loads(Path(__file__).with_name("validation-round5.json").read_text())
    for key in ("inputs", "refseq_inputs"):
        if panel.get(key) != reviewed[key]:
            raise ValueError(f"unreviewed {key}")
    bindings = json.loads(Path(__file__).with_name("reviewed-models.json").read_text())
    details = None
    if require_details:
        details = json.loads(Path(__file__).with_name("validation-round8.json").read_text())["datasets"]
    for name, prior in reviewed["datasets"].items():
        expected = prior["after"]
        for side in ("before", "after"):
            current = panel["datasets"][name][side]
            if details:
                reference = details[name]["after"]
                if current["audit"].get("alternative_outcomes") != reference["audit"]["alternative_outcomes"]:
                    raise ValueError(f"unreviewed alternative products for {name}/{side}")
                if name == "chr22" and current["refseq"].get("unresolved") != reference["refseq"]["unresolved"]:
                    raise ValueError(f"unreviewed RefSeq exclusions for {side}")
            if current["audit"].get("model_outcomes_sha256") != bindings[name]:
                raise ValueError(f"unreviewed model outcomes for {name}/{side}")
            if name == "chr22" and current.get("refseq", {}).get("linked_outcomes_sha256") != bindings["links"]:
                raise ValueError(f"unreviewed RefSeq links for {side}")
            for key in ("refseq", "rotated"):
                value = current.get(key)
                if key == "refseq" and value is not None:
                    value = {k: v for k, v in value.items() if k not in ("linked_outcomes_sha256", "unresolved")}
                if value != expected.get(key):
                    raise ValueError(f"unreviewed {name}/{side}/{key}")
            for key in ("models", "provider", "region_comparisons"):
                if current["audit"][key] != expected["audit"][key]:
                    raise ValueError(f"unreviewed {name}/{side}/{key}")
