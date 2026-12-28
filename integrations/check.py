"""Move a complete KREF source bundle before executing its integration tests."""
import argparse
import json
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
    parser.add_argument("--published", action="store_true")
    parser.add_argument("--locked-consumers", action="store_true")
    parser.add_argument("--offline", action="store_true")
    args = parser.parse_args()
    if args.locked_consumers:
        revisions = json.loads(Path(__file__).with_name("consumers.json").read_text())
        child = {"kira-count": "kira-bam", "kira-bio-tools": "kira-ls-aligner"}.get(args.project)
        for project in [args.project] + ([child] if child else []):
            rev = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=args.projects / project,
                                          text=True).strip()
            if subprocess.check_output(["git", "status", "--porcelain"], cwd=args.projects / project):
                raise ValueError(f"{project}: locked consumer has local changes")
            if rev != revisions[project]:
                raise ValueError(f"{project}: unexpected consumer revision {rev}")
    flags = ["--offline"] if args.offline else []
    with tempfile.TemporaryDirectory() as temp:
        source = Path(temp) / "bundle"
        moved = Path(temp) / "relocated"
        subprocess.run([sys.executable, "-B", Path(__file__).with_name("prepare.py"),
                        source, args.project, "--published" if args.published else "--registry-manifests", "--projects", args.projects, *flags], check=True)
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
