#!/usr/bin/env python3
"""Create standalone KREF integration builds without editing the source checkouts."""

import argparse
import json
from pathlib import Path
import re
import shutil
import subprocess
import tomllib

REFERENCE = Path(__file__).resolve().parents[1]
PROJECTS = ("kira-bam", "kira-count", "kira-ls-aligner", "kira-bio-tools")


def prepare(root, projects, name):
    src = projects / name
    dst = root / name
    if dst.exists():
        return dst
    manifest = (src / "Cargo.toml").read_text()
    settings = tomllib.loads(manifest)["package"]["metadata"]["kref"]
    required = tomllib.loads((REFERENCE / "Cargo.toml").read_text())["package"]["rust-version"]
    if settings["rust-version"] != required:
        raise ValueError(f"{name}: inconsistent minimum Rust version for KREF")
    dependency = ('kira-reference = { path = ' + json.dumps(str(REFERENCE))
                  + ', version = "' + settings["reference"] + '", optional = true }')
    manifest = re.sub(r'^rust-version = .+$', f'rust-version = "{required}"', manifest, count=1, flags=re.M)
    manifest = manifest.replace("[dependencies]\n", f"[dependencies]\n{dependency}\n", 1)
    features = ["dep:kira-reference"]
    # Weak feature forwarding preserves --no-default-features on both CLIs.
    child = {"kira-count": "kira-bam", "kira-bio-tools": "kira-ls-aligner"}.get(name)
    if child:
        prepare(root, projects, child)
        pattern = rf'^({child} = {{ )'
        manifest, changes = re.subn(pattern, rf'\1path = "../{child}", ', manifest, flags=re.M)
        if changes != 1:
            raise ValueError(f"{name}: expected one optional dependency on {child}")
        features.append(f"{child}?/kref")
    manifest = manifest.replace("[features]\n", "[features]\nkref = " + json.dumps(features) + "\n", 1)
    parsed = tomllib.loads(manifest)
    assert parsed["features"]["kref"] == features
    dst.mkdir()
    for item in ("Cargo.lock", "build.rs", "README.md", "src", "tests", "benches", "examples"):
        path = src / item
        if path.is_file():
            shutil.copyfile(path, dst / item)
        elif path.is_dir():
            shutil.copytree(path, dst / item, ignore=shutil.ignore_patterns("target", "__pycache__"))
    (dst / "Cargo.toml").write_text(manifest)
    return dst


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path, help="new integration directory")
    parser.add_argument("project", choices=PROJECTS)
    parser.add_argument("--projects", type=Path, default=REFERENCE.parent)
    parser.add_argument("--offline", action="store_true")
    args = parser.parse_args()
    root = args.destination.resolve()
    root.mkdir(parents=True, exist_ok=False)
    dst = prepare(root, args.projects, args.project)
    manifest = dst / "Cargo.toml"
    # Resolve the local paths once. Subsequent builds can and should use --locked.
    subprocess.run(["cargo", "tree", "--manifest-path", manifest, "--features", "kref", "--depth", "0",
                    *(["--offline"] if args.offline else [])], check=True)
    print(manifest)


if __name__ == "__main__":
    main()
