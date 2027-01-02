"""Move a complete KREF source bundle before executing its integration tests."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from prepare import ADAPTERS, PROJECTS, REFERENCE

SUITES = {
    "kira-count": ["--test", "kref", "--test", "indexed_and_cram", "--test", "cli_integration",
                   "--test", "transcript_assignment"],
    "kira-bam": ["--test", "reference_concordance", "cram_uses_kref"],
    "kira-ls-aligner": ["--test", "kref", "--test", "umi_hits"],
    "kira-bio-tools": ["--test", "kref", "--test", "mpileup_indel_regressions",
                       "--test", "solid_depth_windows", "--test", "molecular"],
}


REQUIRED_TESTS = {
    "kira-count": {"pbmc_cram_resolves_complete_star_solo_hits",
                   "pbmc_matches_named_star_solo_genes_through_the_cli"},
    "kira-bam": {"cram_uses_kref_as_direct_reference_for_encoding_and_decoding"},
    "kira-ls-aligner": {"pbmc_complete_hits_preserve_barcodes_and_all_loci"},
    "kira-bio-tools": {"pbmc_consensus_reaches_mpileup_and_solid"},
}

EXTERNAL_TESTS = {
    "uncapped_window_duplicate_depth_matches_bcftools",
    "cross_window_depth_and_allele_depth_match_bcftools",
    "exported_bam_survives_independent_md_and_cram_checks",
}


def check_results(output, required, label):
    passed = {line.split()[1] for line in output.splitlines()
              if line.startswith("test ") and line.endswith(" ... ok")}
    missing = required - passed
    if missing:
        raise ValueError(f"missing {label}: {sorted(missing)}")


def check_external_results(output):
    check_results(output, EXTERNAL_TESTS, "independent comparisons")


def run_suite(package, project, flags, env):
    command = ["cargo", "test", "--locked", *flags, "--features", "kref",
               *SUITES[project], "--", "--format", "pretty"]
    result = subprocess.run(command, cwd=package, env=env, text=True, stdout=subprocess.PIPE)
    print(result.stdout, flush=True)
    result.check_returncode()
    check_results(result.stdout, REQUIRED_TESTS[project], f"{project} integration tests")


def run_external(package, flags, env):
    for name in ("samtools", "bcftools"):
        command = env.get(name.upper(), name)
        version = subprocess.check_output([command, "--version"], text=True, errors="replace")
        print(version.splitlines()[0], flush=True)
    command = ["cargo", "test", "--locked", *flags, "--features", "kref",
               "--test", "solid_depth_windows", "--", "--ignored", "--exact",
               "--format", "pretty", *sorted(EXTERNAL_TESTS)]
    output = subprocess.check_output(command, cwd=package, env=env, text=True)
    print(output, flush=True)
    check_external_results(output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", choices=PROJECTS)
    parser.add_argument("--projects", type=Path, default=REFERENCE.parent)
    parser.add_argument("--published", action="store_true")
    parser.add_argument("--locked-consumers", action="store_true")
    parser.add_argument("--offline", action="store_true")
    parser.add_argument("--external-tools", action="store_true",
                        help="require the independent SAMtools and BCFtools checks for kira-bio-tools")
    args = parser.parse_args()
    if args.external_tools and args.project != "kira-bio-tools":
        parser.error("--external-tools applies to kira-bio-tools only")
    if args.locked_consumers:
        revisions = json.loads(Path(__file__).with_name("consumers.json").read_text())
        child = ADAPTERS.get(args.project)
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
                        ["check", "--no-default-features", "--features", "kref", "--lib"]):
            subprocess.run(["cargo", command[0], "--locked", *flags, *command[1:]],
                           cwd=package, env=env, check=True)
        run_suite(package, args.project, flags, env)
        if args.external_tools:
            run_external(package, flags, env)


if __name__ == "__main__":
    main()
