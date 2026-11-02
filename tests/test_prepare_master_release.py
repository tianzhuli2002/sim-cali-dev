"""Release evidence is written only after complete configured checks pass."""

import hashlib
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOTDIR = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOTDIR), str(ROOTDIR / "Postprocess")]

from prepare_master_release import (
    DEFAULT_CONFIG,
    _expected_inventory,
    prepare_release,
)
from postprocess_context import load_context


class PrepareMasterReleaseTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(prefix="master-release-")
        self.input_root = Path(self.temporary.name)
        self.releases = self.input_root / "releases"
        self.release = self.releases / "release-1"
        (self.release / "all").mkdir(parents=True)
        (self.release / "splitByPt").mkdir()
        context = load_context(DEFAULT_CONFIG, output_root_override=self.release)
        expected, _ = _expected_inventory(context)
        for directory, names in expected.items():
            for name in names:
                (self.release / directory / name).touch()

    def tearDown(self):
        self.temporary.cleanup()

    def _fake_check(self, context, topology, options):
        if options.stage == "merged":
            return {
                "checked": len(context.merge_output_names(topology)),
                "variations": ["NOSYS"] if topology == "ttbar" else [],
                "systematic_status": "nominal_only" if topology == "ttbar" else "not_applicable",
            }
        validation_reports = {}
        for name in context.split_files(topology):
            closure = {"closure_checks": 1}
            if (
                topology == "zll"
                and name in context.split_settings("zll")["joint_hier3"]["parent_files"]
            ):
                closure["joint_hier3"] = {
                    "histograms": 48,
                    "categories": 4,
                }
            validation_reports[name] = {"compact_closure": closure}
        return {
            "checked": len(context.split_files(topology)),
            "validation_reports": validation_reports,
            "variations": ["NOSYS"] if topology == "ttbar" else [],
            "systematic_status": "nominal_only" if topology == "ttbar" else "not_applicable",
        }

    def test_passing_checks_write_hash_bound_evidence(self):
        with (
            patch("prepare_master_release._check_outputs", side_effect=self._fake_check),
            patch(
                "prepare_master_release.require_shared_zll_binning",
                return_value={
                    "algorithm": "maximum_number_of_contiguous_nonnegative_bins",
                    "source_files": ["all configured Zll files"],
                    "negative_input_bins": 1,
                    "edges_by_parent": {"parent": [0.0, 1.0]},
                },
            ),
            patch(
                "prepare_master_release.validate_mapped_file",
                return_value={"parents": 1, "fit_histograms": 2},
            ),
        ):
            manifest_path, validation_path = prepare_release(
                self.release, input_root=self.input_root
            )

        manifest = json.loads(manifest_path.read_text())
        validation = json.loads(validation_path.read_text())
        self.assertEqual(manifest["validation_status"], "passed")
        self.assertEqual(validation["status"], "passed")
        self.assertEqual(
            manifest["validation_report_sha256"],
            hashlib.sha256(validation_path.read_bytes()).hexdigest(),
        )
        self.assertEqual(manifest["hier3_provenance"]["checks"][
            "Zll_Z_jets_Powheg_Pythia_run3.root"
        ]["histograms"], 48)
        self.assertTrue(manifest["repository"]["commit"])

    def test_failed_check_writes_no_pass_evidence(self):
        with patch(
            "prepare_master_release._check_outputs",
            side_effect=RuntimeError("physics closure failed"),
        ):
            with self.assertRaisesRegex(RuntimeError, "closure failed"):
                prepare_release(self.release, input_root=self.input_root)
        self.assertFalse((self.release / "manifest.json").exists())
        self.assertFalse((self.release / "validation.json").exists())

    def test_extra_root_file_fails_exact_inventory_before_checks(self):
        (self.release / "splitByPt" / "stale.root").touch()
        with patch("prepare_master_release._check_outputs") as check:
            with self.assertRaisesRegex(ValueError, "inventory differs"):
                prepare_release(self.release, input_root=self.input_root)
        check.assert_not_called()
        self.assertFalse((self.release / "manifest.json").exists())
        self.assertFalse((self.release / "validation.json").exists())


if __name__ == "__main__":
    unittest.main()
