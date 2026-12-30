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
        adapter = dict(name="kira-bam", version="0.6.4", id="bam", source=REGISTRY)
        node = dict(id="bam", features=["kref"])
        meta = dict(packages=[reference, adapter], resolve=dict(nodes=[node]))
        verify(meta, "kira-count", "0.6.4")
        for bad in [dict(reference, source=None), dict(reference, version="0.1.1")]:
            with self.assertRaises(ValueError):
                verify(dict(meta, packages=[bad, adapter]), "kira-count", "0.6.4")
        adapter["source"] = None
        verify(meta, "kira-count", None)
        with self.assertRaises(ValueError):
            verify(meta, "kira-count", "0.6.4")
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
                promote(Path(temp), repo.name, "0.6.4", None)
            build.assert_not_called()
            self.assertEqual(manifest.read_text(), "local changes")
