"""Numerical parent-yield and conditional-template contracts; uses tiny real ROOT files."""

from pathlib import Path
import json
import sys
import tempfile
import unittest
import math
from types import SimpleNamespace

ROOTDIR = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOTDIR), str(ROOTDIR / "Postprocess")]
try:
    import ROOT
except ImportError:
    ROOT = None
from mapped_templates import map_file, parent_path, run_mapping, validate_mapped_file

REGION = "Zll_basic_final_GN2v01_passPCBTWP90_c"
PARENT = f"pTSplits/{REGION}/jet1_SV_mass_pt20to40_{REGION}"
LOW = f"pTSplits/{REGION}/jet1_SV_mass_pt20to40_C_low_t0p90_{REGION}"
HIGH = f"pTSplits/{REGION}/jet1_SV_mass_pt20to40_C_high_t0p90_{REGION}"


@unittest.skipIf(
    ROOT is None, "Requires the project ROOT environment (source Fit/setup.sh)"
)
class MappedTemplateTests(unittest.TestCase):
    def create(
        self,
        path,
        *,
        yield_owner=False,
        negative=False,
        missing=False,
        template_error_scale=1.0,
    ):
        f = ROOT.TFile.Open(str(path), "RECREATE")
        d = f.mkdir("pTSplits").mkdir(REGION)
        d.cd()
        total = 100 if yield_owner else 40
        for key, frac in [
            (PARENT, 1.0),
            (LOW, 0.9 if yield_owner else 0.2),
            (HIGH, 0.1 if yield_owner else 0.8),
        ]:
            if missing and key == PARENT:
                continue
            h = ROOT.TH1D(key.rsplit("/", 1)[-1], "", 3, -1000, 6000)
            h.Sumw2()
            for i, p in enumerate([0.1, 0.3, 0.6], 1):
                h.SetBinContent(i, total * frac * p)
                sumw2 = 20 if yield_owner else 10 * template_error_scale
                h.SetBinError(i, math.sqrt(sumw2 * frac * p))
            if negative and key == LOW:
                h.SetBinContent(1, -1.0)
            h.Write()
        f.Close()

    def test_parent_integral_and_sumw2_close_but_auxiliary_shape_belongs_to_template(
        self,
    ):
        with tempfile.TemporaryDirectory() as folder:
            p = Path(folder)
            a, b, o = p / "shape.root", p / "yield.root", p / "mapped.root"
            self.create(a, template_error_scale=2.0)
            self.create(b, yield_owner=True)
            result = map_file(a, b, o)
            self.assertEqual(result["parents"], 1)
            f = ROOT.TFile.Open(str(o))
            n = f.Get(PARENT)
            lo = f.Get(LOW)
            hi = f.Get(HIGH)
            self.assertAlmostEqual(n.Integral(), 100.0)
            self.assertAlmostEqual(lo.Integral(), 20.0)
            self.assertAlmostEqual(hi.Integral(), 80.0)
            self.assertAlmostEqual(sum(n.GetBinError(i) ** 2 for i in range(5)), 20.0)
            self.assertAlmostEqual(
                sum(lo.GetBinError(i) ** 2 + hi.GetBinError(i) ** 2 for i in range(5)),
                20.0,
            )
            expected = [lo.GetBinContent(i) for i in range(5)]
            expected_parent_errors = [0.0, math.sqrt(2.0), math.sqrt(6.0), math.sqrt(12.0), 0.0]
            self.assertEqual(
                [n.GetBinError(i) for i in range(5)], expected_parent_errors
            )
            metadata = f.Get("template_mapping").GetString().Data()
            self.assertIn("yield_source_parent_sumw2_allocated_by_normalized_template_bin_yield", metadata)
            f.Close()
            # The mapped statistical uncertainty is independent of Sherpa
            # Sumw2; changing only template errors leaves the ROOT errors fixed.
            self.create(a, template_error_scale=19.0)
            map_file(a, b, o, overwrite=True)
            f = ROOT.TFile.Open(str(o))
            self.assertEqual(expected, [f.Get(LOW).GetBinContent(i) for i in range(5)])
            self.assertEqual(
                expected_parent_errors,
                [f.Get(PARENT).GetBinError(i) for i in range(5)],
            )
            f.Close()

    def test_missing_parent_fails_and_does_not_replace_output(self):
        with tempfile.TemporaryDirectory() as folder:
            p = Path(folder)
            a, b, o = p / "shape.root", p / "yield.root", p / "mapped.root"
            self.create(a)
            self.create(b, yield_owner=True)
            map_file(a, b, o)
            before = o.read_bytes()
            self.create(b, yield_owner=True, missing=True)
            with self.assertRaisesRegex(ValueError, "missing or wrong class"):
                map_file(a, b, o, overwrite=True)
            self.assertEqual(before, o.read_bytes())

    def test_independent_mapped_validation_rejects_changed_content(self):
        with tempfile.TemporaryDirectory() as folder:
            p = Path(folder)
            a, b, o = p / "shape.root", p / "yield.root", p / "mapped.root"
            self.create(a)
            self.create(b, yield_owner=True)
            report = map_file(a, b, o)
            self.assertEqual(report["validation"]["parents"], 1)
            self.assertEqual(report["validation"]["fit_histograms"], 3)

            f = ROOT.TFile.Open(str(o), "UPDATE")
            h = f.Get(LOW)
            h.SetBinContent(1, h.GetBinContent(1) + 1.0)
            f.cd("pTSplits/" + REGION)
            h.Write(h.GetName(), ROOT.TObject.kOverwrite)
            f.Close()

            with self.assertRaisesRegex(ValueError, "does not close"):
                validate_mapped_file(a, b, o)

    def test_master_validation_requires_shared_binning_metadata(self):
        with tempfile.TemporaryDirectory() as folder:
            p = Path(folder)
            a, b, o = p / "shape.root", p / "yield.root", p / "mapped.root"
            self.create(a)
            self.create(b, yield_owner=True)
            map_file(a, b, o)
            with self.assertRaisesRegex(ValueError, "provenance is missing"):
                validate_mapped_file(a, b, o, require_binning=True)

    def test_negative_and_nonfinite_inputs_fail(self):
        with tempfile.TemporaryDirectory() as folder:
            p = Path(folder)
            a, b, o = p / "shape.root", p / "yield.root", p / "mapped.root"
            self.create(a, negative=True)
            self.create(b, yield_owner=True)
            with self.assertRaisesRegex(ValueError, "invalid/negative"):
                map_file(a, b, o)
            self.assertFalse(o.exists())
            self.create(a)
            f = ROOT.TFile.Open(str(a), "UPDATE")
            h = f.Get(LOW)
            h.SetBinContent(1, float("nan"))
            f.cd("pTSplits/" + REGION)
            h.Write(h.GetName(), ROOT.TObject.kOverwrite)
            f.Close()
            with self.assertRaisesRegex(ValueError, "invalid/negative"):
                map_file(a, b, o)
            self.assertFalse(o.exists())

    def test_nonempty_histogram_without_sumw2_is_rejected_even_with_zero_entries(self):
        with tempfile.TemporaryDirectory() as folder:
            p = Path(folder)
            a, b, o = p / "shape.root", p / "yield.root", p / "mapped.root"
            self.create(a)
            self.create(b, yield_owner=True)
            f = ROOT.TFile.Open(str(a), "UPDATE")
            h = f.Get(PARENT)
            h.Sumw2(False)
            h.SetEntries(0)
            f.cd("pTSplits/" + REGION)
            h.Write(h.GetName(), ROOT.TObject.kOverwrite)
            f.Close()
            with self.assertRaisesRegex(ValueError, "missing Sumw2"):
                map_file(a, b, o)
            self.assertFalse(o.exists())

    def test_incompatible_parent_axes_fail(self):
        with tempfile.TemporaryDirectory() as folder:
            p = Path(folder)
            a, b, o = p / "shape.root", p / "yield.root", p / "mapped.root"
            self.create(a)
            self.create(b, yield_owner=True)
            f = ROOT.TFile.Open(str(b), "UPDATE")
            h = f.Get(PARENT)
            h.GetXaxis().SetLimits(-1000, 7000)
            f.cd("pTSplits/" + REGION)
            h.Write(h.GetName(), ROOT.TObject.kOverwrite)
            f.Close()
            with self.assertRaisesRegex(ValueError, "axes differ"):
                map_file(a, b, o)
            self.assertFalse(o.exists())

    def test_zero_denominator_does_not_become_yield_source_shape(self):
        with tempfile.TemporaryDirectory() as folder:
            p = Path(folder)
            a, b, o = p / "shape.root", p / "yield.root", p / "mapped.root"
            self.create(a)
            self.create(b, yield_owner=True)
            f = ROOT.TFile.Open(str(a), "UPDATE")
            h = f.Get(PARENT)
            h.Reset()
            f.cd("pTSplits/" + REGION)
            h.Write(h.GetName(), ROOT.TObject.kOverwrite)
            f.Close()
            with self.assertRaisesRegex(ValueError, "denominator"):
                map_file(a, b, o)
            self.assertFalse(o.exists())

    def test_shared_binning_metadata_is_carried_into_mapped_product(self):
        with tempfile.TemporaryDirectory() as folder:
            p = Path(folder)
            a, b, o = p / "shape.root", p / "yield.root", p / "mapped.root"
            self.create(a)
            self.create(b, yield_owner=True)
            metadata = {
                "version": 1,
                "source_files": ["shape.root", "yield.root"],
                "edges_by_parent": {
                    PARENT: [-1000.0, 1333.3333333333333, 3666.6666666666665, 6000.0]
                },
            }
            root_file = ROOT.TFile.Open(str(a), "UPDATE")
            root_file.cd()
            ROOT.TObjString(json.dumps(metadata)).Write("zll_sv_binning")
            root_file.Close()

            map_file(a, b, o)

            root_file = ROOT.TFile.Open(str(o), "READ")
            copied = root_file.Get("zll_sv_binning")
            self.assertIsNotNone(copied)
            self.assertEqual(json.loads(copied.GetString().Data()), metadata)
            root_file.Close()

    def test_mapping_job_requires_shared_binning_for_its_full_inventory(self):
        with tempfile.TemporaryDirectory() as folder:
            p = Path(folder)
            self.create(p / "shape.root")
            self.create(p / "yield.root", yield_owner=True)

            class Context:
                data = {
                    "mappings": {
                        "zll_madgraph_sherpa": {
                            "topology": "zll",
                            "yields": "yield",
                            "templates": "shape",
                            "periods": ["run3"],
                        }
                    }
                }

                def split_output_dir(self, topology):
                    self.assert_topology = topology
                    return p

                def split_files(self, topology):
                    self.assert_topology = topology
                    return ("shape.root", "yield.root")

            options = SimpleNamespace(only=None, dry_run=False, force=False)
            with self.assertRaisesRegex(ValueError, "complete configured inventory"):
                run_mapping(Context(), "zll", options)
            self.assertFalse((p / "Zll_Z_jets_SherpaShape_MadGraphYield_run3.root").exists())


class MappingIdentityTests(unittest.TestCase):
    def test_exact_parent_names(self):
        self.assertEqual(parent_path(LOW), PARENT)
        self.assertEqual(
            parent_path(
                "pTSplits/Zll_basic_final_GN2Flip_passPCBTWP65_pcbt65_raw_gn2/"
                "jet1_SV_mass_pt60to140_GN2ge3p5_pcbt65_raw_gn2_"
                "Zll_basic_final_GN2Flip_passPCBTWP65_pcbt65_raw_gn2"
            ),
            "pTSplits/Zll_basic_final_GN2Flip_passPCBTWP65/"
            "jet1_SV_mass_pt60to140_Zll_basic_final_GN2Flip_passPCBTWP65",
        )
        self.assertEqual(
            parent_path(
                "pTSplits/Zll_basic_final_GN2Flip_passPCBTWP65_pcbt65_raw_gn2_c/"
                "jet1_SV_mass_pt60to140_GN2lt3p5_pcbt65_raw_gn2_"
                "Zll_basic_final_GN2Flip_passPCBTWP65_pcbt65_raw_gn2_c"
            ),
            "pTSplits/Zll_basic_final_GN2Flip_passPCBTWP65_c/"
            "jet1_SV_mass_pt60to140_Zll_basic_final_GN2Flip_passPCBTWP65_c",
        )
        self.assertIn(
            "passPCBTWP65_b",
            parent_path(
                "pTSplits/ZllCalibrationJoint65/jet1_SV_mass_pt60to140_RAW_LOW_C_HIGH_b"
            ),
        )
        with self.assertRaises(ValueError):
            parent_path("typo.root")


if __name__ == "__main__":
    unittest.main(verbosity=2)
