#!/usr/bin/env python3
"""Attach release assets without overwriting a different existing file."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile


def gh(*args, capture=False):
    return subprocess.run(["gh", *args], check=True, capture_output=capture, text=True).stdout


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").digest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--tag", required=True)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    paths = sorted(path for path in args.directory.iterdir() if path.is_file())
    if not any(path.suffix in {".zip", ".gz"} for path in paths):
        parser.error("no release archives found")
    for path in paths:
        if path.suffix in {".zip", ".gz"}:
            expected, name = (args.directory / f"{path.name}.sha256").read_text().strip().split("  ", 1)
            if name != path.name or digest(path).hex() != expected:
                raise ValueError(f"archive checksum mismatch: {path.name}")

    # Query the release list before creating a draft. An API error is fatal.
    records = json.loads(gh("release", "list", "--limit", "100", "--json", "tagName", capture=True))
    if not any(record["tagName"] == args.tag for record in records):
        gh("release", "create", args.tag, "--verify-tag", "--draft", "--generate-notes")
    release = json.loads(gh("release", "view", args.tag, "--json", "assets,isDraft", capture=True))
    existing = {asset["name"] for asset in release["assets"]}
    with tempfile.TemporaryDirectory() as directory:
        for path in paths:
            if path.name in existing:
                old = Path(directory) / path.name
                gh("release", "download", args.tag, "--pattern", path.name, "--output", str(old))
                if digest(path) != digest(old):
                    raise ValueError(f"release already contains different bytes: {path.name}")
            else:
                gh("release", "upload", args.tag, str(path))
    if release["isDraft"]:
        gh("release", "edit", args.tag, "--draft=false")


if __name__ == "__main__":
    main()
