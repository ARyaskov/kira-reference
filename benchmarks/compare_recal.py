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

def main():
    parser = argparse.ArgumentParser()
    for name in ["before", "after", "fasta", "bam", "cram", "bcftools", "output"]:
        parser.add_argument(name, type=Path)
    parser.add_argument("--pairs", type=int, default=3)
    parser.add_argument("--pending", type=int, default=1024)
    args = parser.parse_args()
    results = {
        "input": {"region": "chr22:20000001-20100000",
                  "hg002_bam_range": "115077746347-115083788019",
                  "hg002_source": ("https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/"
                                   "AshkenazimTrio/HG002_NA24385_son/NIST_Illumina_2x250bps/"
                                   "novoalign_bams/HG002.GRCh38.2x250.bam"),
                  "alignment_records": 28548,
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
