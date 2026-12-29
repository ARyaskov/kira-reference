"""Measure streaming recalibration on a fixed human BAM and CRAM slice."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile

SPILL_LINE = re.compile(
    r"(\d+) calibrated cells, (\d+) peak pending sites, (\d+) peak pending entries, (\d+) spill runs"
    r"(?:, (\d+) spill bytes read, (\d+) spill bytes written)?"
)
COUNTERS = (
    "calibrated_cells", "peak_sites", "peak_entries", "spill_runs",
    "logical_spill_bytes_read", "logical_spill_bytes_written",
)

def measure(binary, alignment, fasta, bcftools, pending, directory):
    command = [
        "/usr/bin/time", "-l", str(binary), "mpileup", str(alignment), "--",
        "--native-layout", "--stream", "--recal", "--recal-pending-entries",
        str(pending), "--recal-spill-dir", str(directory), "-I", "-Q", "0",
        "-d", "10000", "-f", str(fasta),
    ]
    env = dict(os.environ, KIRA_BT_TIMING="1", KIRA_BT_NO_PROGRESS="1")
    output = directory / "output.vcf"
    with output.open("wb") as stream:
        process = subprocess.run(command, env=env, stdout=stream, stderr=subprocess.PIPE, text=True)
    if process.returncode:
        raise ValueError(process.stderr)
    body = [row for row in output.read_bytes().splitlines() if not row.startswith(b"#")]
    observed = subprocess.run([bcftools, "view", "-H", str(output)], capture_output=True, check=True)
    expected_positions = [(row.split(b"\t", 2)[0], row.split(b"\t", 2)[1]) for row in body]
    oracle_positions = [(row.split(b"\t", 2)[0], row.split(b"\t", 2)[1])
                        for row in observed.stdout.splitlines()]
    if expected_positions != oracle_positions:
        raise ValueError("BCFtools did not preserve the VCF coordinate stream")
    stats = SPILL_LINE.search(process.stderr)
    if not stats:
        raise ValueError(f"missing spill counters\n{process.stderr}")
    output.unlink()
    if list(directory.iterdir()):
        raise ValueError("temporary recalibration runs were not cleaned up")
    spill_io = re.search(r"recalibration spill I/O: (\d+) bytes read, (\d+) bytes written", process.stderr)
    counters = tuple(stats.groups()[:4]) + (spill_io.groups() if spill_io else tuple(stats.groups()[4:]))
    return {
        "body_sha256": hashlib.sha256(b"\n".join(body) + b"\n").hexdigest(),
        "records": len(body),
        "seconds": float(re.search(r"(\d+\.\d+) real", process.stderr)[1]),
        "user_seconds": float(re.search(r"(\d+\.\d+) user", process.stderr)[1]),
        "system_seconds": float(re.search(r"(\d+\.\d+) sys", process.stderr)[1]),
        "rss_bytes": int(re.search(r"(\d+)\s+maximum resident set size", process.stderr)[1]),
        "block_output_operations": int(re.search(r"(\d+)\s+block output operations", process.stderr)[1]),
        **{name: int(value) for name, value in zip(COUNTERS, counters, strict=True)
           if value is not None},
    }

def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()

def summarize(records):
    """Report observed 1-based closed alignment bounds, not the slice request."""
    spans = {}
    core = hashlib.sha256()
    count = unmapped = 0
    for record in records:
        fields = record.rstrip(b"\n").split(b"\t")
        if len(fields) < 11:
            raise ValueError("incomplete SAM record")
        # Template length sign is not used by this recalibration comparison.
        fields[8] = str(abs(int(fields[8]))).encode("ascii")
        core.update(b"\t".join(fields[:11]) + b"\n")
        count += 1
        if int(fields[1]) & 4:
            unmapped += 1
            continue
        contig = fields[2].decode("ascii")
        pos = int(fields[3])
        size = sum(int(n) for n in re.findall(rb"(\d+)[MDN=X]", fields[5]))
        if pos <= 0 or not size:
            raise ValueError("invalid aligned span")
        last = pos + size - 1
        lo, hi = spans.get(contig, (pos, last))
        spans[contig] = [min(pos, lo), max(hi, last)]
    if not spans:
        raise ValueError("empty alignment panel")
    return dict(alignment_records=count, unmapped_records=unmapped, observed_closed_spans=spans,
                core_sha256_ignoring_tlen_sign=core.hexdigest())


def describe(samtools, fasta, path):
    with subprocess.Popen([samtools, "view", "-T", fasta, path], stdout=subprocess.PIPE) as reader:
        result = summarize(reader.stdout)
        if reader.wait():
            raise ValueError(f"cannot decode {path}")
        return result


def main():
    parser = argparse.ArgumentParser()
    for name in ["before", "after", "fasta", "bam", "cram", "bcftools", "output"]:
        parser.add_argument(name, type=Path)
    parser.add_argument("--pairs", type=int, default=3)
    parser.add_argument("--pending", type=int, default=1024)
    parser.add_argument("--samtools", default=os.environ.get("SAMTOOLS", "samtools"))
    args = parser.parse_args()
    if args.pairs < 1 or args.pending < 1:
        parser.error("positive --pairs and --pending are required")
    summary = describe(args.samtools, args.fasta, args.bam)
    if summary != describe(args.samtools, args.fasta, args.cram):
        raise ValueError("BAM and CRAM alignment content differs")
    results = {
        "samtools": subprocess.check_output([args.samtools, "--version"], text=True, errors="replace").splitlines()[0],
        "input": {**summary,
                  "sha256": {key: digest(getattr(args, key)) for key in ("fasta", "bam", "cram")}},
        "tools": {key: digest(getattr(args, key)) for key in ("before", "after", "bcftools")},
        "pending": args.pending,
        "pairs": [],
    }
    for pair in range(args.pairs):
        current = {}
        for source in ("bam", "cram"):
            rows = current[source] = {}
            for side in (("before", "after") if pair % 2 == 0 else ("after", "before")):
                with tempfile.TemporaryDirectory(prefix="recal-") as directory:
                    row = measure(
                        getattr(args, side), getattr(args, source), args.fasta,
                        args.bcftools, args.pending, Path(directory),
                    )
                rows[side] = row
                print(f"{pair + 1} {source} {side} {row}", flush=True)
        values = [row for by_side in current.values() for row in by_side.values()]
        for field in ("body_sha256", "calibrated_cells", "records"):
            if len({row[field] for row in values}) != 1:
                raise ValueError(f"recalibrated VCF differs across revisions or formats: {field}")
        results["pairs"].append(current)
        args.output.write_text(json.dumps(results, sort_keys=True, indent=2) + "\n")

if __name__ == "__main__":
    main()
