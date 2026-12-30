"""Build all four local KREF consumers with the registry crate or promote a release manifest."""
import argparse
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import tomllib

from check import SUITES
from prepare import PROJECTS, REFERENCE, prepare


ADAPTERS = {"kira-count": "kira-bam", "kira-bio-tools": "kira-ls-aligner"}
REGISTRY = "registry+https://github.com/rust-lang/crates.io-index"
PACKAGE = tomllib.loads((REFERENCE / "Cargo.toml").read_text())["package"]
VERSION = PACKAGE["version"]
MINIMUM = PACKAGE["rust-version"]


def convert(text, name, *, version=None, adapter_version=None):
    """Convert a generated source manifest while retaining weak feature forwarding."""
    info = tomllib.loads(text)
    child = ADAPTERS.get(name)
    if version:
        if bool(child) != bool(adapter_version):
            raise ValueError("supply --adapter-version only for kira-count and kira-bio-tools")
        old = info["package"]["version"]
        if tuple(map(int, version.split("."))) <= tuple(map(int, old.split("."))):
            raise ValueError(f"{name}: release version must exceed {old}")
        text = text.replace(f'\nversion = "{old}"', f'\nversion = "{version}"', 1)
        if child:
            old_dep = info["dependencies"][child]
            prefix = f'{child} = {{ path = "../{child}", version = "{old_dep["version"]}", '
            text = text.replace(prefix, f'{child} = {{ version = "={adapter_version}", ', 1)
        marker = "# Cargo resolves even disabled path dependencies. Keep unpublished packages"
        head, sep, tail = text.partition(marker)
        if not sep or tail.strip() != f"""
# outside the standalone dependency graph.
[package.metadata.kref]
reference = "={VERSION}"
rust-version = "{info['package']['metadata']['kref']['rust-version']}"

[lints.rust]
unexpected_cfgs = {{ level = "warn", check-cfg = ['cfg(feature, values("kref"))'] }}
""".strip():
            raise ValueError(f"{name}: unexpected legacy metadata")
        text = head.rstrip() + "\n"
    parsed = tomllib.loads(text)
    deps = parsed["dependencies"]
    if deps["kira-reference"] != dict(version="=" + VERSION, optional=True):
        raise ValueError(f"{name}: expected an exact optional registry dependency")
    if version and (parsed["package"]["version"] != version or
                    (child and deps[child] != dict(version="=" + adapter_version, optional=True))):
        raise ValueError(f"{name}: failed to prepare release dependencies")
    return text


def verify(metadata, name, adapter_version):
    expected = {"kira-reference": VERSION}
    if adapter_version:
        expected[ADAPTERS[name]] = adapter_version
    for package, version in expected.items():
        found = [(p["source"], p["version"]) for p in metadata["packages"] if p["name"] == package]
        if found != [(REGISTRY, version)]:
            raise ValueError(f"expected exactly one {package} {version} from crates.io")
    if name in ADAPTERS:
        ids = {p["id"] for p in metadata["packages"] if p["name"] == ADAPTERS[name]}
        if not any(n["id"] in ids and "kref" in n["features"] for n in metadata["resolve"]["nodes"]):
            raise ValueError(f"{name}: adapter did not enable kref")


def build(root, projects, names, version=None, adapter_version=None):
    root.mkdir(parents=True)
    shutil.copyfile(REFERENCE / "rust-toolchain.toml", root / "rust-toolchain.toml")
    for name in names:
        package = prepare(root, projects, name, registry_reference=True, release_manifest=bool(version))
        manifest = package / "Cargo.toml"
        manifest.write_text(convert(manifest.read_text(), name, version=version,
                                    adapter_version=adapter_version))
    env = dict(os.environ)
    env.setdefault("CARGO_TARGET_DIR", str(root / "target"))
    for name in names:
        cwd = root / name
        result = subprocess.check_output(["cargo", "metadata", "--format-version", "1",
                                          "--features", "kref"], cwd=cwd, env=env)
        verify(json.loads(result), name, adapter_version)
        binary = ["check"] if version else ["build", "--release"]
        for args in (["check", "--no-default-features", "--lib"],
                     ["test", "--features", "kref", *SUITES[name]],
                     [*binary, "--features", "kref", "--bins"]):
            subprocess.run(["cargo", args[0], "--locked", *args[1:]], cwd=cwd, env=env, check=True)


def promote(projects, name, version, adapter_version):
    repo = projects / name

    def clean():
        if subprocess.check_output(["git", "status", "--porcelain"], cwd=repo):
            raise ValueError(f"{name}: clean checkout required")
        return subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=repo)

    head = clean()
    with tempfile.TemporaryDirectory() as temp:
        root = Path(temp) / "release"
        build(root, projects, [name], version, adapter_version)
        doc = repo / "KREF.md"
        title, body = doc.read_text().split("\n\n", 1)
        intro, _, rest = body.partition("\n\n")
        if title != "# Local KREF support" or "package.metadata.kref" not in intro:
            raise ValueError(f"{name}: unexpected KREF instructions")
        changes = {item: (root / name / item).read_bytes() for item in ("Cargo.toml", "Cargo.lock")}
        changes["KREF.md"] = (f"# KREF support\n\nBuild with `cargo build --locked --features kref` "
                              f"with Rust {MINIMUM} or later to use kira-reference {VERSION} "
                              "from crates.io.\n\n" + rest).rstrip().encode() + b"\n"
        if name == "kira-count":
            old = tomllib.loads((repo / "Cargo.toml").read_text())["package"]["version"]
            for file, template in (("CITATION.cff", "version: {}\n"),
                                   ("fuzz/Cargo.lock", 'name = "kira-count"\nversion = "{}"\n')):
                text = (repo / file).read_text()
                if text.count(template.format(old)) != 1:
                    raise ValueError(f"{name}: unexpected version in {file}")
                changes[file] = text.replace(template.format(old), template.format(version)).encode()
        if clean() != head:
            raise ValueError(f"{name}: checkout changed during verification")
        originals = {item: (repo / item).read_bytes() for item in changes}
        try:
            for item, data in changes.items():
                (repo / item).write_bytes(data)
        except OSError:
            for item, data in originals.items():
                (repo / item).write_bytes(data)
            raise


def release(value):
    if not re.fullmatch(r"(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)", value):
        raise argparse.ArgumentTypeError("expected a stable x.y.z release")
    return value


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--projects", type=Path, default=REFERENCE.parent)
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("build").add_argument("destination", type=Path)
    update = commands.add_parser("promote", help="update one clean checkout after registry checks")
    update.add_argument("project", choices=PROJECTS)
    update.add_argument("version", type=release)
    update.add_argument("--adapter-version", type=release)
    args = parser.parse_args()
    if args.command == "build":
        build(args.destination.resolve(), args.projects, PROJECTS)
    else:
        promote(args.projects, args.project, args.version, args.adapter_version)
