"""Move a complete KREF source bundle before executing its integration tests."""
import argparse
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from prepare import PROJECTS, REFERENCE

SUITES = {
    "kira-count": ["--test", "kref", "--test", "indexed_and_cram"],
    "kira-bam": ["--test", "reference_concordance", "cram_uses_kref"],
    "kira-ls-aligner": ["--test", "kref"],
    "kira-bio-tools": ["--test", "kref", "--test", "mpileup_indel_regressions",
                       "--test", "solid_depth_windows"],
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", choices=PROJECTS)
    parser.add_argument("--projects", type=Path, default=REFERENCE.parent)
    parser.add_argument("--offline", action="store_true")
    args = parser.parse_args()
    flags = ["--offline"] if args.offline else []
    with tempfile.TemporaryDirectory() as temp:
        source = Path(temp) / "bundle"
        moved = Path(temp) / "relocated"
        subprocess.run([sys.executable, "-B", Path(__file__).with_name("prepare.py"),
                        source, args.project, "--registry-manifests", "--projects", args.projects, *flags], check=True)
        source.rename(moved)
        package = moved / args.project
        env = os.environ.copy()
        if "CARGO_TARGET_DIR" in env:
            env["CARGO_TARGET_DIR"] = str(Path(env["CARGO_TARGET_DIR"]).resolve())
        for command in (["check", "--no-default-features", "--lib"],
                        ["check", "--no-default-features", "--features", "kref", "--lib"],
                        ["test", "--features", "kref", *SUITES[args.project]]):
            subprocess.run(["cargo", command[0], "--locked", *flags, *command[1:]],
                           cwd=package, env=env, check=True)


if __name__ == "__main__":
    main()
