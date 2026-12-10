#!/usr/bin/env python3
"""Create a release archive with stable entry order and a detached checksum."""

import argparse
import gzip
import hashlib
import io
from pathlib import Path
import re
import tarfile
import tomllib
import zipfile


def package(binary, target, tag, output):
    with Path("Cargo.toml").open("rb") as manifest:
        version = tomllib.load(manifest)["package"]["version"]
    if not re.fullmatch(r"v(0|[1-9]\d*)\.(0|[1-9]\d*)\.(0|[1-9]\d*)", tag) or tag != f"v{version}":
        raise ValueError(f"release tag {tag!r} does not match package version {version}")
    if not re.fullmatch(r"(x86_64|aarch64)-[a-z0-9-]+", target):
        raise ValueError(f"invalid release target: {target}")
    windows = target.endswith("-windows-msvc")
    platform = "windows" if windows else "macos" if target.endswith("-apple-darwin") else "linux"
    arch = target.split("-", 1)[0]
    backend = {"x86_64": "avx2", "aarch64": "neon"}[arch]
    libc = "-musl" if target.endswith("-musl") else ""
    name = f"kira-reference-{tag}-{platform}-{arch}-{backend}{libc}"
    files = [(binary, "kira-reference.exe" if windows else "kira-reference", 0o755)]
    files.extend((Path(path), path, 0o644) for path in ["README.md", "LICENSE", "CHANGELOG.md"])
    output.mkdir(parents=True, exist_ok=True)
    if windows:
        archive = output / f"{name}.zip"
        with zipfile.ZipFile(archive, "x") as file:
            for source, filename, mode in files:
                record = zipfile.ZipInfo(f"{name}/{filename}")
                record.create_system = 3
                record.external_attr = (0o100000 | mode) << 16
                file.writestr(record, source.read_bytes(), compress_type=zipfile.ZIP_DEFLATED)
    else:
        archive = output / f"{name}.tar.gz"
        with archive.open("xb") as raw, gzip.GzipFile(fileobj=raw, filename="", mode="wb", mtime=0) as compressed:
            with tarfile.open(fileobj=compressed, mode="w|") as file:
                for source, filename, mode in files:
                    data = source.read_bytes()
                    record = tarfile.TarInfo(f"{name}/{filename}")
                    record.mode = mode
                    record.size = len(data)
                    file.addfile(record, io.BytesIO(data))
    with archive.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    with (output / f"{archive.name}.sha256").open("x", encoding="ascii", newline="\n") as checksum:
        checksum.write(f"{digest}  {archive.name}\n")
    return archive


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--target", required=True)
    parser.add_argument("--tag", required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    print(package(args.binary, args.target, args.tag, args.output))


if __name__ == "__main__":
    main()
