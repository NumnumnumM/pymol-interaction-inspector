"""Portable release checks: shipping a plugin also ships its exact license."""

from contextlib import redirect_stdout
import importlib.util
import io
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
from zipfile import ZipFile


ROOT = Path(__file__).resolve().parents[1]
_SPEC = importlib.util.spec_from_file_location("ii_distribution_builder", ROOT / "tools/build_plugin.py")
builder = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(builder)


class DistributionTests(unittest.TestCase):
    def setUp(self):
        self.temporary = TemporaryDirectory()
        self.root = Path(self.temporary.name)
        self.package = self.root / "interaction_inspector"
        self.package.mkdir()
        self.initializer = b'__version__ = "1.2.3"\r\n'
        self.plugin = b'"""A release fixture, not a live PyMOL plugin."""\r\nVALUE = 7\r\n'
        (self.package / "__init__.py").write_bytes(self.initializer)
        (self.package / "plugin.py").write_bytes(self.plugin)
        self.license = (ROOT / "LICENSE").read_bytes()
        (self.root / "LICENSE").write_bytes(self.license)
        self.patched = patch.multiple(builder, ROOT=self.root, PACKAGE=self.package,
                                      LICENSE=self.root / "LICENSE")
        self.patched.start()
        self.output = self.root / "dist"

    def tearDown(self):
        self.patched.stop()
        self.temporary.cleanup()

    def build(self):
        with redirect_stdout(io.StringIO()):
            return builder.build(self.output)

    def test_archive_ships_exact_license_and_modules_without_unrelated_artifacts(self):
        # A release must not pick up structures or local cache files merely
        # because they sit beside plugin code in a developer's checkout.
        (self.package / "private_structure.pdb").write_bytes(b"not distributable")
        (self.package / "session.pse").write_bytes(b"not distributable")
        (self.package / "__pycache__").mkdir()
        (self.package / "__pycache__/plugin.pyc").write_bytes(b"cache")
        artifact = self.build()
        self.assertEqual(artifact.name, "interaction_inspector-1.2.3.zip")
        with ZipFile(artifact) as archive:
            self.assertIsNone(archive.testzip())
            self.assertEqual(set(archive.namelist()), {
                "interaction_inspector/__init__.py",
                "interaction_inspector/plugin.py",
                "interaction_inspector/LICENSE",
            })
            self.assertEqual(archive.read("interaction_inspector/LICENSE"), self.license)
            self.assertEqual(archive.read("interaction_inspector/__init__.py"), self.initializer)
            self.assertEqual(archive.read("interaction_inspector/plugin.py"), self.plugin)

    def test_missing_license_refuses_build_and_preserves_previous_archive(self):
        (self.root / "LICENSE").unlink()
        self.output.mkdir()
        previous = self.output / "interaction_inspector-1.2.3.zip"
        previous.write_bytes(b"previous release")
        with self.assertRaisesRegex(ValueError, "LICENSE"):
            self.build()
        self.assertEqual(previous.read_bytes(), b"previous release")
        self.assertEqual(list(self.output.iterdir()), [previous])

    def test_whitespace_license_refuses_to_create_a_release(self):
        (self.root / "LICENSE").write_bytes(b" \r\n\t")
        with self.assertRaisesRegex(ValueError, "LICENSE"):
            self.build()
        self.assertFalse(self.output.exists())

    def test_archive_includes_locale_json_files_and_skips_other_locale_junk(self):
        locales = self.package / "locales"
        locales.mkdir()
        en_payload = b'{"_meta": {"code": "en_US"}, "exact": {}}\n'
        (locales / "en_US.json").write_bytes(en_payload)
        (locales / "notes.txt").write_bytes(b"ignore me")
        artifact = self.build()
        with ZipFile(artifact) as archive:
            self.assertIsNone(archive.testzip())
            self.assertEqual(set(archive.namelist()), {
                "interaction_inspector/__init__.py",
                "interaction_inspector/plugin.py",
                "interaction_inspector/locales/en_US.json",
                "interaction_inspector/LICENSE",
            })
            self.assertEqual(archive.read("interaction_inspector/locales/en_US.json"), en_payload)


if __name__ == "__main__":
    unittest.main()
