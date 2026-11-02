"""Zll SV binning retains the finest shared physically valid mass bins."""

from array import array
import math
from pathlib import Path
import sys
import tempfile
import unittest

ROOTDIR = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOTDIR), str(ROOTDIR / "Postprocess")]
try:
    import ROOT
except ImportError:
    ROOT = None

from zll_shape_binning import (
    maximal_nonnegative_partition,
    read_zll_binning,
    rebin_zll_files,
    require_shared_zll_binning,
)


class NonnegativePartitionTests(unittest.TestCase):
    def test_keeps_the_maximum_number_of_shared_nonnegative_bins(self):
        edges = (0.0, 1.0, 2.0, 3.0, 4.0)
        result = maximal_nonnegative_partition(
            edges,
            (
                ("signal", (2.0, -1.0, 2.0, -1.0)),
                ("background", (1.0, 2.0, -3.0, 1.0)),
            ),
            context="test parent",
        )
        self.assertEqual(result, (0.0, 1.0, 4.0))

    def test_fails_when_parent_total_cannot_be_nonnegative(self):
        with self.assertRaisesRegex(ValueError, "No non-negative contiguous"):
            maximal_nonnegative_partition(
                (0.0, 1.0, 2.0),
                (("negative parent", (1.0, -2.0)),),
                context="test parent",
            )


@unittest.skipIf(
    ROOT is None, "Requires the project ROOT environment (source Fit/setup.sh)"
)
class RootBinningTests(unittest.TestCase):
    region = "Zll_basic_final_GN2v01_passPCBTWP90"
    histogram_name = f"jet1_SV_mass_pt20to40_{region}"
    histogram_path = f"pTSplits/{region}/{histogram_name}"
    input_edges = (0.0, 1.0, 2.0, 3.0, 4.0)

    def create(self, path, values):
        root_file = ROOT.TFile.Open(str(path), "RECREATE")
        directory = root_file.mkdir("pTSplits").mkdir(self.region)
        directory.cd()
        histogram = ROOT.TH1D(
            self.histogram_name,
            "",
            len(self.input_edges) - 1,
            array("d", self.input_edges),
        )
        histogram.Sumw2()
        for index, value in enumerate(values, 1):
            histogram.SetBinContent(index, value)
            histogram.SetBinError(index, math.sqrt(abs(value) + 1.0))
        histogram.Write()
        root_file.Close()

    def test_staged_rebinning_preserves_parent_yield_and_sumw2(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            files = (root / "signal.root", root / "background.root")
            self.create(files[0], (2.0, -1.0, 2.0, -1.0))
            self.create(files[1], (1.0, 2.0, -3.0, 1.0))
            before = []
            for path in files:
                root_file = ROOT.TFile.Open(str(path), "READ")
                histogram = root_file.Get(self.histogram_path)
                before.append(
                    (
                        sum(histogram.GetBinContent(i) for i in range(6)),
                        sum(histogram.GetBinError(i) ** 2 for i in range(6)),
                    )
                )
                root_file.Close()

            with self.assertRaisesRegex(ValueError, "complete configured inventory"):
                require_shared_zll_binning(files)
            report = rebin_zll_files(files)
            self.assertEqual(report["status"], "validated_and_published")
            self.assertGreater(report["negative_input_bins"], 0)
            metadata = [read_zll_binning(path) for path in files]
            self.assertEqual(metadata[0], metadata[1])
            self.assertEqual(require_shared_zll_binning(files), metadata[0])
            renamed_source = Path(folder) / "renamed_signal.root"
            renamed_source.write_bytes(files[0].read_bytes())
            with self.assertRaisesRegex(ValueError, "expected"):
                require_shared_zll_binning((files[1], renamed_source))
            for position, path in enumerate(files):
                root_file = ROOT.TFile.Open(str(path), "READ")
                histogram = root_file.Get(self.histogram_path)
                edges = tuple(
                    histogram.GetXaxis().GetBinLowEdge(i)
                    for i in range(1, histogram.GetNbinsX() + 2)
                )
                self.assertEqual(edges, (0.0, 1.0, 4.0))
                after = (
                    sum(histogram.GetBinContent(i) for i in range(4)),
                    sum(histogram.GetBinError(i) ** 2 for i in range(4)),
                )
                self.assertAlmostEqual(after[0], before[position][0])
                self.assertAlmostEqual(after[1], before[position][1])
                self.assertTrue(
                    all(histogram.GetBinContent(i) >= 0 for i in range(4))
                )
                root_file.Close()
            self.assertEqual(rebin_zll_files(files)["status"], "already_validated")


if __name__ == "__main__":
    unittest.main(verbosity=2)
