"""Publication requires matching passing evidence and swaps only a symlink."""

import json
import hashlib
from pathlib import Path
import tempfile
import unittest

from publish_master_inputs import publish_release


class MasterPublicationTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(prefix="master-publish-")
        self.root = Path(self.temporary.name)
        self.releases = self.root / "releases"
        self.releases.mkdir()
        self.release = self.releases / "release-1"
        (self.release / "all").mkdir(parents=True)
        (self.release / "splitByPt").mkdir()
        self._write_evidence("passed")

    def tearDown(self):
        self.temporary.cleanup()

    def _write_evidence(self, status):
        release_root = str(self.release.resolve())
        validation = json.dumps({
            "release_root": release_root,
            "status": status,
        })
        (self.release / "validation.json").write_text(validation)
        (self.release / "manifest.json").write_text(json.dumps({
            "release_root": release_root,
            "validation_status": status,
            "validation_report_sha256": hashlib.sha256(validation.encode()).hexdigest(),
        }))

    def test_passed_release_is_atomically_published_and_replaced(self):
        old = self.releases / "old"
        old.mkdir()
        master = self.root / "master"
        master.symlink_to("releases/old")

        result = publish_release(self.release, input_root=self.root)

        self.assertEqual(result, master)
        self.assertTrue(master.is_symlink())
        self.assertEqual(master.resolve(), self.release.resolve())

    def test_failed_validation_is_never_published(self):
        self._write_evidence("failed")
        with self.assertRaisesRegex(ValueError, "unvalidated"):
            publish_release(self.release, input_root=self.root)
        self.assertFalse((self.root / "master").exists())

    def test_real_master_directory_is_not_replaced(self):
        (self.root / "master").mkdir()
        with self.assertRaisesRegex(FileExistsError, "non-symlink"):
            publish_release(self.release, input_root=self.root)

    def test_manifest_must_match_validation_report(self):
        (self.release / "validation.json").write_text(
            (self.release / "validation.json").read_text() + "\n"
        )
        with self.assertRaisesRegex(ValueError, "does not identify"):
            publish_release(self.release, input_root=self.root)


if __name__ == "__main__":
    unittest.main()
