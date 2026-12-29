"""Compare release KCI build, inspection, validation, and named counts."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from hashlib import file_digest, sha256
import json
import os
from pathlib import Path
import re
import subprocess
import statistics
import sys
from tempfile import TemporaryDirectory, TemporaryFile
from time import perf_counter

LENGTHS = {"chr22": 50818468, "22": 50818468, "chrM": 16569}


def digest(path):
    with path.open("rb") as handle:
        return file_digest(handle, "sha256").hexdigest()


def create_reads(gtf, sam):
    contig = None
    events = defaultdict(Counter)
    genes = set()
    for line in gtf.read_text(encoding="ascii").splitlines():
        if not line or line.startswith("#"):
            continue
        fields = line.split("\t")
        if fields[2] != "exon":
            continue
        gene = re.search(r'(?:^|;\s*)gene_id "([^"]+)"', fields[8]).group(1)
        genes.add(gene)
        contig = contig or fields[0]
        assert contig == fields[0]
        events[int(fields[3])][gene] += 1
        events[int(fields[4]) + 1][gene] -= 1
    active = Counter()
    chosen = {}
    positions = sorted(events)
    for start, end in zip(positions, positions[1:]):
        active.update(events[start])
        active = +active
        if len(active) == 1 and end - start >= 3:
            gene = next(iter(active))
            if gene not in chosen:
                chosen[gene] = start
    oracle = dict.fromkeys(genes, 0)
    with sam.open("w", encoding="ascii") as out:
        out.write(f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:{contig}\tLN:{LENGTHS[contig]}\n")
        for i, (gene, start) in enumerate(sorted(chosen.items(), key=lambda row: row[1]), 1):
            oracle[gene] += 1
            out.write(f"r{i}\t0\t{contig}\t{start}\t60\t3M\t*\t0\t0\tAAA\tIII\n")
    assert chosen
    return oracle


def execute(command):
    with TemporaryFile() as out, TemporaryFile() as err:
        start = perf_counter()
        child = subprocess.Popen(command, stdout=out, stderr=err)
        _, status, usage = os.wait4(child.pid, 0)
        child.returncode = os.waitstatus_to_exitcode(status)
        elapsed = perf_counter() - start
        if child.returncode:
            err.seek(0)
            raise RuntimeError(f"{command}: {err.read().decode()}")
        out.seek(0)
        output = out.read()
        mib = usage.ru_maxrss / (1048576 if sys.platform == "darwin" else 1024)
        return output, dict(ms=round(elapsed * 1000, 3), peak_mib=round(mib, 3),
                            cpu_ms=round(1000 * (usage.ru_utime + usage.ru_stime), 3),
                            block_inputs=usage.ru_inblock, block_outputs=usage.ru_oublock,
                            stdout_sha256=sha256(output).hexdigest())


def compare(before, after, panel, pairs):
    binaries = [before, after]
    result = {"binaries": dict(before=digest(before), after=digest(after)), "datasets": {}}
    if result["binaries"]["before"] == result["binaries"]["after"]:
        raise ValueError("expected two distinct release binaries")
    with TemporaryDirectory() as temp:
        root = Path(temp)
        for subject in ("chr22", "chrM", "gencode", "ensembl"):
            src = panel / f"{subject}.gtf"
            sam = root / f"{subject}.sam"
            oracle = create_reads(src, sam)
            row = dict(gtf_sha256=digest(src), sam_sha256=digest(sam), genes=len(oracle),
                       uniquely_assigned_reads=sum(oracle.values()), pairs=[])
            result["datasets"][subject] = row
            for i in range(pairs):
                record = {}
                for side in ([0, 1] if i % 2 == 0 else [1, 0]):
                    kci = root / f"{subject}-{i}-{side}.kci"
                    exe = binaries[side]
                    outputs = record.setdefault(["before", "after"][side], {})
                    _, outputs["index"] = execute([exe, "--quiet", "index", "--annotation", src, "--output", kci])
                    outputs["index"]["kci_sha256"] = digest(kci)
                    inspected, outputs["inspect"] = execute([exe, "inspect", "--index", kci])
                    assert b"validation: ok" in inspected and b"build provenance " in inspected
                    _, outputs["validate"] = execute([exe, "validate", "--index", kci])
                    counts, outputs["count"] = execute([exe, "--threads", "1", "--quiet", "count", "--bam", sam, "--index", kci, "--unit", "alignment"])
                    parsed = {name: int(value) for name, value in (line.split("\t") for line in counts.decode().splitlines())}
                    if parsed != oracle:
                        raise AssertionError((subject, side, [(name, amount, parsed.get(name))
                                                             for name, amount in oracle.items()
                                                             if parsed.get(name) != amount][:10]))
                    kci.unlink()
                for workload in ("index", "inspect", "validate", "count"):
                    assert record["before"][workload]["stdout_sha256"] == record["after"][workload]["stdout_sha256"]
                assert record["before"]["index"]["kci_sha256"] == record["after"]["index"]["kci_sha256"]
                row["pairs"].append(record)
            row["median"] = {
                side: {
                    workload: {
                        key: statistics.median(pair[side][workload][key] for pair in row["pairs"])
                        for key in ("ms", "peak_mib")
                    }
                    for workload in ("index", "inspect", "validate", "count")
                }
                for side in ("before", "after")
            }
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    for arg in ("before", "after", "panel", "output"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--pairs", type=int, default=5)
    args = parser.parse_args()
    args.output.write_text(json.dumps(compare(args.before, args.after, args.panel, args.pairs), indent=2, sort_keys=True) + "\n")
