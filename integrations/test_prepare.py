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

            for parent, child in (("kira-count", "kira-bam"), ("kira-bio-tools", "kira-ls-aligner")):
                (base / parent).mkdir()
                (base / child).mkdir()
                (base / child / "Cargo.toml").write_text(original)
                dependency = f'{child} = {{ version = "1", optional = true }}'
                (base / parent / "Cargo.toml").write_text(
                    original.replace("[dependencies]", "[dependencies]\n" + dependency))
                target = prepare(output, base, parent)
                manifest = tomllib.loads((target / "Cargo.toml").read_text())
                self.assertIn(child + "?/kref", manifest["features"]["kref"])
                self.assertEqual(manifest["dependencies"][child]["path"], "../" + child)
                self.assertTrue(manifest["dependencies"][child]["optional"])
                self.assertTrue((output / child / "Cargo.toml").exists())


if __name__ == "__main__":
    unittest.main()


class RelocatableBundle(unittest.TestCase):
    def test_feature_works_without_the_original_reference_path(self):
        from prepare import bundle_reference
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            app = base / "app"
            app.mkdir()
            root = base / "bundle"
            root.mkdir()
            bundle_reference(root)
            manifest = """[package]
name = "app"
rust-version = "1.98"
[dependencies]
[features]
[package.metadata.kref]
reference = "=0.1.0"
rust-version = "1.100.1"
"""
            (app / "Cargo.toml").write_text(manifest.replace("=0.1.0", "=0.2.0"))
            with self.assertRaisesRegex(ValueError, "required version"):
                prepare(root, base, "app", bundled=True)
            (app / "Cargo.toml").write_text(manifest)
            prepare(root, base, "app", bundled=True)
            moved = base / "independent"
            root.rename(moved)
            product = tomllib.loads((moved / "app/Cargo.toml").read_text())
            dep = product["dependencies"]["kira-reference"]
            self.assertEqual(dep["path"], "../kira-reference")
            self.assertTrue((moved / "app" / dep["path"] / "src/lib.rs").is_file())
            self.assertEqual(product["features"]["kref"], ["dep:kira-reference"])
