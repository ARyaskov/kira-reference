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
ADAPTERS = {"kira-count": "kira-bam", "kira-bio-tools": "kira-ls-aligner"}
PROJECTS = ("kira-bam", "kira-count", "kira-ls-aligner", "kira-bio-tools")


def bundle_reference(root):
    """Include the exact KREF source so the prepared package can be moved."""
    target = root / "kira-reference"
    target.mkdir()
    for name in ("Cargo.toml", "Cargo.lock", "LICENSE", "README.md", "rust-toolchain.toml"):
        shutil.copyfile(REFERENCE / name, target / name)
    for name in ("src", "benches"):
        shutil.copytree(REFERENCE / name, target / name)
    return target


def native_manifest(text, name, version, child, reference_path):
    """Keep the consumer's real feature graph intact when switching sources."""
    info = tomllib.loads(text)
    deps = info["dependencies"]
    if deps.get("kira-reference") != dict(version="=" + version, optional=True):
        raise ValueError(f"{name}: expected an exact optional registry dependency on kira-reference {version}")
    expected = ["dep:kira-reference"]
    if child:
        expected.append(f"{child}?/kref")
        adapter = deps.get(child, {})
        if not adapter.get("optional") or not adapter.get("version"):
            raise ValueError(f"{name}: missing optional versioned dependency on {child}")
        if adapter.get("path") not in (None, "../" + child):
            raise ValueError(f"{name}: unexpected adapter path")
    if info.get("features", {}).get("kref") != expected:
        raise ValueError(f"{name}: unexpected KREF feature forwarding")
    if reference_path is None:
        return text
    prefix = "kira-reference = { "
    if text.count(prefix) != 1:
        raise ValueError(f"{name}: cannot redirect the reference dependency")
    return text.replace(prefix, prefix + f"path = {json.dumps(reference_path)}, ", 1)


def legacy_manifest(manifest, root, projects, name, bundled, registry_reference, release_manifest):
    """Support snapshots pinned before consumers declared their own KREF feature."""
    settings = tomllib.loads(manifest)["package"]["metadata"]["kref"]
    required = tomllib.loads((REFERENCE / "Cargo.toml").read_text())["package"]["rust-version"]
    if settings["rust-version"] != required:
        raise ValueError(f"{name}: inconsistent minimum Rust version for KREF")
    relative = "../kira-reference" if bundled else str(REFERENCE)
    if bundled or registry_reference:
        reference = REFERENCE if registry_reference else root / "kira-reference"
        package = tomllib.loads((reference / "Cargo.toml").read_text())["package"]
        if settings["reference"] != "=" + package["version"]:
            raise ValueError(f"{name}: KREF source does not match the required version")
    path = "" if registry_reference else f"path = {json.dumps(relative)}, "
    dependency = 'kira-reference = { ' + path + 'version = "' + settings["reference"] + '", optional = true }'
    if not release_manifest:
        manifest = re.sub(r'^rust-version = .+$', f'rust-version = "{required}"', manifest, count=1, flags=re.M)
    manifest = manifest.replace("[dependencies]\n", f"[dependencies]\n{dependency}\n", 1)
    features = ["dep:kira-reference"]
    # Weak feature forwarding preserves --no-default-features on both CLIs.
    child = ADAPTERS.get(name)
    if child:
        if not release_manifest:
            prepare(root, projects, child, bundled=bundled, registry_reference=registry_reference)
        pattern = rf'^({child} = {{ )'
        manifest, changes = re.subn(pattern, rf'\1path = "../{child}", ', manifest, flags=re.M)
        if changes != 1:
            raise ValueError(f"{name}: expected one optional dependency on {child}")
        features.append(f"{child}?/kref")
    manifest = manifest.replace("[features]\n", "[features]\nkref = " + json.dumps(features) + "\n", 1)
    parsed = tomllib.loads(manifest)
    if parsed["features"].get("kref") != features or "kira-reference" not in parsed["dependencies"]:
        raise ValueError(f"{name}: unable to install the KREF feature")
    return manifest


def prepare(root, projects, name, *, bundled=False, registry_reference=False, release_manifest=False):
    src = projects / name
    dst = root / name
    if dst.exists():
        return dst
    manifest = (src / "Cargo.toml").read_text()
    info = tomllib.loads(manifest)
    if "kira-reference" in info.get("dependencies", {}) or "kref" in info.get("features", {}):
        if release_manifest:
            raise ValueError(f"{name}: already migrated to the registry reference")
        reference = root / "kira-reference" if bundled else REFERENCE
        version = tomllib.loads((reference / "Cargo.toml").read_text())["package"]["version"]
        path = None if registry_reference else ("../kira-reference" if bundled else str(REFERENCE))
        child = ADAPTERS.get(name)
        manifest = native_manifest(manifest, name, version, child, path)
        if child and (not registry_reference or "path" in info["dependencies"][child]):
            prepare(root, projects, child, bundled=bundled, registry_reference=registry_reference)
            if "path" not in info["dependencies"][child]:
                prefix = f"{child} = {{ "
                manifest = manifest.replace(prefix, prefix + f'path = "../{child}", ', 1)
    else:
        manifest = legacy_manifest(manifest, root, projects, name, bundled, registry_reference, release_manifest)
    dst.mkdir()
    for item in ("Cargo.lock", "build.rs", "README.md", "LICENSE", "LICENSE-APACHE", "LICENSES", "src", "tests", "benches", "examples"):
        path = src / item
        if path.is_file():
            shutil.copyfile(path, dst / item)
        elif path.is_dir():
            shutil.copytree(path, dst / item, ignore=shutil.ignore_patterns("target", "__pycache__"))
    (dst / "Cargo.toml").write_text(manifest)
    return dst


def registry_manifests(root, name, *, published=False):
    """Use normal registry dependencies and isolate unpublished overrides."""
    child = ADAPTERS.get(name)
    projects = [name] + ([child] if child else [])
    for project in projects:
        path = root / project / "Cargo.toml"
        text = path.read_text()
        for dependency in ["kira-reference"] + ([child] if child and project == name else []):
            prefix = f'{dependency} = {{ path = "../{dependency}", '
            if text.count(prefix) != 1:
                raise ValueError(f"{project}: missing versioned path for {dependency}")
            text = text.replace(prefix, dependency + " = { ", 1)
            dep = tomllib.loads(text)["dependencies"][dependency]
            if not dep.get("optional") or not dep.get("version") or "path" in dep:
                raise ValueError(f"{project}: invalid optional registry dependency")
        path.write_text(text)
    if published:
        # Cargo must resolve every forwarded feature without a workspace patch.
        (root / name / "Cargo.lock").unlink(missing_ok=True)
        return
    config = root / ".cargo"
    config.mkdir()
    overrides = ["kira-reference"] + ([child] if child else [])
    (config / "config.toml").write_text("[patch.crates-io]\n" + "".join(
        f'{package} = {{ path = "{package}" }}\n' for package in overrides))


def check_registry_sources(metadata, project):
    required = {"kira-reference"}
    # The aligner and SOLID also use the BAM library without forwarding kref.
    if project in ("kira-ls-aligner", "kira-bio-tools"):
        required.add("kira-bam")
    child = ADAPTERS.get(project)
    if child:
        required.add(child)
    for name in required:
        sources = [p["source"] for p in metadata["packages"] if p["name"] == name]
        if sources != ["registry+https://github.com/rust-lang/crates.io-index"]:
            raise ValueError(f"{name}: expected exactly one published crates.io package")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path, help="new integration directory")
    parser.add_argument("project", choices=PROJECTS)
    parser.add_argument("--projects", type=Path, default=REFERENCE.parent)
    parser.add_argument("--bundle", action="store_true", help="ship a relocatable, version-checked source tree")
    parser.add_argument("--registry-manifests", action="store_true",
                        help="stage ordinary versioned dependencies with a local Cargo override")
    parser.add_argument("--published", action="store_true",
                        help="require crates.io resolution without local patches")
    parser.add_argument("--offline", action="store_true")
    args = parser.parse_args()
    if args.published:
        args.registry_manifests = True
    if args.registry_manifests:
        args.bundle = True
    root = args.destination.resolve()
    root.mkdir(parents=True, exist_ok=False)
    if args.bundle:
        bundle_reference(root)
    dst = prepare(root, args.projects, args.project, bundled=args.bundle)
    if args.registry_manifests:
        registry_manifests(root, args.project, published=args.published)
    manifest = dst / "Cargo.toml"
    # Resolve the local paths once. Subsequent builds can and should use --locked.
    subprocess.run(["cargo", "tree", "--manifest-path", manifest, "--features", "kref", "--depth", "0",
                    *(["--offline"] if args.offline else [])], check=True, cwd=dst)
    if args.published:
        resolved = subprocess.check_output(["cargo", "metadata", "--locked", "--format-version", "1",
                                           "--features", "kref", *(["--offline"] if args.offline else [])], cwd=dst)
        check_registry_sources(json.loads(resolved), args.project)
    if args.bundle:
        # Each selected project is a standalone consumer entry point.
        (root / "rust-toolchain.toml").write_bytes((REFERENCE / "rust-toolchain.toml").read_bytes())
        metadata = subprocess.check_output(["cargo", "metadata", "--locked", "--no-deps", "--format-version", "1",
                                            "--manifest-path", manifest, "--features", "kref"], cwd=dst)
        if not any("kref" in p["features"] for p in json.loads(metadata)["packages"]):
            raise ValueError("Cargo did not expose the KREF feature")
    print(manifest)


if __name__ == "__main__":
    main()
