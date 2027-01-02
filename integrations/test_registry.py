"""Exercise the transition from unpublished adapters to versioned registry releases."""
from pathlib import Path
import subprocess
import tempfile
import tomllib
import unittest
from unittest.mock import patch

from prepare import PROJECTS, prepare
from registry import ADAPTERS, MINIMUM, REGISTRY, VERSION, convert, promote, verify


def source(name):
    child = ADAPTERS.get(name)
    dependency = f'{child} = {{ version = "=0.1.0", optional = true }}' if child else ""
    return f"""[package]
name = "{name}"
version = "0.1.0"
rust-version = "1.95"
[dependencies]
{dependency}
[features]
default = []

# Cargo resolves even disabled path dependencies. Keep unpublished packages
# outside the standalone dependency graph.
[package.metadata.kref]
reference = "={VERSION}"
rust-version = "{MINIMUM}"

[lints.rust]
unexpected_cfgs = {{ level = "warn", check-cfg = ['cfg(feature, values("kref"))'] }}
"""


class Registry(unittest.TestCase):
    def test_four_consumers_and_both_release_stages(self):
        with tempfile.TemporaryDirectory() as temp:
            projects = Path(temp)
            for name in PROJECTS:
                (projects / name).mkdir()
                (projects / name / "Cargo.toml").write_text(source(name))
            for permanent in (False, True):
                root = projects / str(permanent)
                root.mkdir()
                for name in PROJECTS:
                    child = ADAPTERS.get(name)
                    dst = prepare(root, projects, name, registry_reference=True, release_manifest=permanent)
                    text = (dst / "Cargo.toml").read_text()
                    converted = convert(text, name, version="0.1.1" if permanent else None,
                                        adapter_version="0.1.1" if child and permanent else None)
                    package = tomllib.loads(converted)
                    self.assertEqual(package["package"]["rust-version"], "1.95" if permanent else MINIMUM)
                    self.assertEqual(package["dependencies"]["kira-reference"],
                                     dict(version="=" + VERSION, optional=True))
                    self.assertEqual(package["features"]["default"], [])
                    self.assertEqual("metadata" in package["package"], not permanent)
                    if child:
                        self.assertIn(child + "?/kref", package["features"]["kref"])
                        dep = package["dependencies"][child]
                        self.assertEqual(dep.get("path"), None if permanent else "../" + child)
                        self.assertEqual(dep["version"], "=0.1.1" if permanent else "=0.1.0")
                    if permanent:
                        with self.assertRaises(ValueError):
                            convert(text + "[other]\n", name, version="0.1.1",
                                    adapter_version="0.1.1" if child else None)
                    self.assertEqual((projects / name / "Cargo.toml").read_text(), source(name))
                self.assertFalse((root / "kira-reference").exists())

    def test_registry_and_forwarding_are_required(self):
        reference = dict(name="kira-reference", version=VERSION, source=REGISTRY)
        adapter = dict(name="kira-bam", version="0.6.5", id="bam", source=REGISTRY)
        node = dict(id="bam", features=["kref"])
        meta = dict(packages=[reference, adapter], resolve=dict(nodes=[node]))
        verify(meta, "kira-count", "0.6.5")
        for bad in [dict(reference, source=None), dict(reference, version="0.1.1")]:
            with self.assertRaises(ValueError):
                verify(dict(meta, packages=[bad, adapter]), "kira-count", "0.6.5")
        adapter["source"] = None
        verify(meta, "kira-count", None)
        with self.assertRaises(ValueError):
            verify(meta, "kira-count", "0.6.5")
        node["features"] = []
        with self.assertRaises(ValueError):
            verify(meta, "kira-count", None)

    def test_dirty_checkout_remains_untouched(self):
        with tempfile.TemporaryDirectory() as temp:
            repo = Path(temp) / "kira-bam"
            subprocess.run(["git", "init", "-q", repo], check=True)
            manifest = repo / "Cargo.toml"
            manifest.write_text("local changes")
            with patch("registry.build") as build, self.assertRaisesRegex(ValueError, "clean checkout"):
                promote(Path(temp), repo.name, "0.6.5", None)
            build.assert_not_called()
            self.assertEqual(manifest.read_text(), "local changes")


class PublishedReference(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.projects = Path(tmp.name)
        self.out = self.projects / "out"
        self.out.mkdir()
        for name in PROJECTS:
            repo = self.projects / name
            repo.mkdir()
            child = ADAPTERS.get(name)
            adapter = f'{child} = {{ path = "../{child}", version = "=0.1.0", optional = true }}' if child else ""
            forward = f', "{child}?/kref"' if child else ""
            (repo / "Cargo.toml").write_text(f"""[package]
name = "{name}"
version = "0.1.0"
rust-version = "1.95"
[dependencies]
kira-reference = {{ version = "={VERSION}", optional = true }}
{adapter}
[features]
kref = ["dep:kira-reference"{forward}]
default = []
""")

    def test_published_reference_keeps_real_manifests_and_weak_forwarding(self):
        for name in reversed(PROJECTS):
            dst = prepare(self.out, self.projects, name, registry_reference=True)
            self.assertEqual((dst / "Cargo.toml").read_bytes(),
                             (self.projects / name / "Cargo.toml").read_bytes())
        self.assertFalse((self.out / "kira-reference").exists())

    def test_registry_consumers_keep_their_lockfiles_without_sibling_adapters(self):
        for name, child in ADAPTERS.items():
            with self.subTest(consumer=name):
                (self.projects / child).rename(self.projects / f"unused-{child}")
                manifest = self.projects / name / "Cargo.toml"
                text = manifest.read_text().replace(f'path = "../{child}", ', "")
                manifest.write_text(text)
                lock = self.projects / name / "Cargo.lock"
                lock.write_text("version = 4\n")
                dst = prepare(self.out, self.projects, name, registry_reference=True)
                self.assertEqual((dst / "Cargo.toml").read_text(), text)
                self.assertEqual((dst / "Cargo.lock").read_bytes(), lock.read_bytes())
                self.assertFalse((self.out / child).exists())

    def test_bundle_replaces_only_the_source_and_can_rehearse_registry_resolution(self):
        from prepare import registry_manifests
        reference = self.out / "kira-reference"
        reference.mkdir()
        (reference / "Cargo.toml").write_text(f'[package]\nversion = "{VERSION}"\n')
        prepare(self.out, self.projects, "kira-count", bundled=True)
        for name in ("kira-count", "kira-bam"):
            dep = tomllib.loads((self.out / name / "Cargo.toml").read_text())["dependencies"]
            self.assertEqual(dep["kira-reference"]["path"], "../kira-reference")
        registry_manifests(self.out, "kira-count")
        self.assertTrue((self.out / ".cargo/config.toml").exists())
        deps = tomllib.loads((self.out / "kira-count/Cargo.toml").read_text())["dependencies"]
        self.assertTrue(all("path" not in dep for dep in deps.values()))

    def test_invalid_native_manifest_is_rejected_instead_of_repaired(self):
        manifest = self.projects / "kira-count" / "Cargo.toml"
        text = manifest.read_text()
        for before, after in [(f'={VERSION}', '=9.0.0'), ('kira-bam?/kref', 'kira-bam/kref'),
                              ('optional = true', 'optional = false')]:
            manifest.write_text(text.replace(before, after, 1))
            with self.assertRaises(ValueError):
                prepare(self.out, self.projects, "kira-count", registry_reference=True)
