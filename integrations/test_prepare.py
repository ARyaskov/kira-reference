from pathlib import Path
import tempfile
import tomllib
import unittest

from prepare import prepare


class IntegrationManifest(unittest.TestCase):
    def test_source_is_unchanged_and_minimum_is_explicit(self):
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            consumer = base / "app"
            consumer.mkdir()
            output = base / "out"
            output.mkdir()
            original = """[package]
name = "app"
rust-version = "1.98"
[dependencies]
[features]
[package.metadata.kref]
reference = "=0.1.0"
rust-version = "1.100.1"
"""
            (consumer / "Cargo.toml").write_text(original)
            target = prepare(output, base, "app")
            manifest = tomllib.loads((target / "Cargo.toml").read_text())
            self.assertEqual(manifest["package"]["rust-version"], "1.100.1")
            self.assertEqual(manifest["features"]["kref"], ["dep:kira-reference"])
            self.assertTrue(manifest["dependencies"]["kira-reference"]["optional"])
            self.assertEqual((consumer / "Cargo.toml").read_text(), original)


if __name__ == "__main__":
    unittest.main()
