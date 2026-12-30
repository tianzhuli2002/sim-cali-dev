"""W-pair dijet-mass and correct/wrong projections: synthetic parents on the axes of the FastFrames configuration,
closure on the unsplit templates, and the configuration checks."""
import copy
import itertools
import random
import sys
import tempfile
import unittest
from array import array
from pathlib import Path

import yaml

try:
    import ROOT
except ImportError:
    ROOT = None

REPO = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(REPO / "Postprocess"), str(REPO)]

from production.context import ConfigError, load_context                                              # noqa: E402

CONFIG = REPO / "Postprocess/configs/postprocess.yml"
FRAME = REPO / "FastFramesConfig/TtbarSingleLeptonCalibration.yml"
PT_EDGES = (20, 40, 60, 140, 400)
SPLIT = {"edges": [65, 95], "correct_pair_files": ["ttbar_nonallhad_run3.root"]}
RAW_PAIRS = (("65", "100"), ("100", "65"))


def synthetic_events():
    """(values by axis name, weight): every pT cell and ordered PCBT pair, with flavours, matching, dijet mass (with
    values beyond the last edge) and raw D_b on both sides of 6."""
    rng = random.Random(1)
    events = []
    cells = [(a, b) for a, b in itertools.combinations_with_replacement((30, 50, 100, 200), 2)]
    for (low, high), rank1, rank2, flavour in itertools.product(cells, range(1, 7), range(1, 7), (0, 4, 8)):
        for correct, mass, score in itertools.product((0, 1), (30, 65, 80, 95, 20000), (-20, 2, 6, 9)):
            events.append(({"average_SV_mass_Wjets_HyPER": rng.choice((-500, 3000, 15000)), "jet_W1_HyPER_pt": high,
                            "jet_W2_HyPER_pt": low, "jet_W1_HyPER_PCBT_rank": rank1,
                            "jet_W2_HyPER_PCBT_rank": rank2, "W_HyPER_mjj": mass, "probe_W1_HyPER_GN2": score,
                            "probe_W2_HyPER_GN2": score, "jet_W_HyPER_ordered_fit_flavour": flavour,
                            "W_HyPER_pair_correct": correct}, rng.uniform(0.5, 1.5)))
    return events


def write_parent(path, region_name, events):
    """One compact parent with the binning and axis order of the FastFrames region."""
    region = next(r for r in yaml.safe_load(FRAME.read_text())["regions"] if r["name"] == region_name)
    variables = {v["name"]: v for v in region["variables"]}
    names = region["histograms_nd"][0]["variables"]
    edges = []
    for name in names:
        binning = variables[name]["binning"]
        if "bin_edges" in binning:
            edges.append([float(e) for e in binning["bin_edges"]])
        else:
            n, low, high = binning["number_of_bins"], binning["min"], binning["max"]
            edges.append([low + i * (high - low) / n for i in range(n + 1)])
    title = "hist_nd_" + "_vs_".join(names)
    histogram = ROOT.THnSparseD(title, title, len(names), array("i", [len(e) - 1 for e in edges]))
    for axis, values in enumerate(edges):
        histogram.SetBinEdges(axis, array("d", values))
    histogram.Sumw2()
    for values, weight in events:
        histogram.Fill(array("d", [values.get(name, 0) for name in names]), weight)
    from projections.core import _histogram_name

    handle = ROOT.TFile.Open(str(path), "UPDATE")
    handle.mkdir(f"NOSYS/{region_name}", "", True).cd()
    histogram.Write(_histogram_name(region_name, tuple(names)))
    handle.Close()


def total(output, region, name):
    histogram = output.Get(f"pTSplits/{region}/{name}")
    return sum(histogram.GetBinContent(i) for i in range(histogram.GetNbinsX() + 2))


@unittest.skipIf(ROOT is None, "needs PyROOT")
class Projection(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.events = synthetic_events()
        cls.folder = tempfile.TemporaryDirectory()
        cls.source = Path(cls.folder.name) / "ttbar_nonallhad_run3.root"
        for name in ("MuonCalibrationTruthParent", "MuonCalibrationMassTruthParent",
                     "MuonCalibrationRawGN2TruthParent"):
            write_parent(cls.source, name, cls.events)

    @classmethod
    def tearDownClass(cls):
        cls.folder.cleanup()

    def project(self, matched):
        from projections.compact import _validate_ttbar_w_pairs
        from projections.ttbar import _ttbar_w, _ttbar_w_auxiliary, _ttbar_w_pairs

        path = Path(self.folder.name) / f"output_{matched}.root"
        source = ROOT.TFile.Open(str(self.source))
        output = ROOT.TFile.Open(str(path), "RECREATE")
        _ttbar_w_auxiliary(source, output, PT_EDGES, False, raw_pair_tokens=("65x100", "100x65"), lepton="muon")
        _ttbar_w(source, output, PT_EDGES, False, "muon")
        written = _ttbar_w_pairs(source, output, PT_EDGES, False, "muon", SPLIT["edges"], matched, RAW_PAIRS)
        output.Close()
        source.Close()
        output = ROOT.TFile.Open(str(path))
        checks = _validate_ttbar_w_pairs(output, PT_EDGES, False, RAW_PAIRS, "muon", SPLIT["edges"])
        return output, written, checks

    def test_categories_and_matching_close(self):
        output, written, checks = self.project(True)
        # per pT cell: 100-90 x 100-90: 10 flavour sets x 3 categories + 3 flavours x 3 x 2; 35 other pairs: 3 x 2;
        # raw-D_b children of 2 pairs: 3 flavours x 2 states x 2
        self.assertEqual(written, 10 * (10 * 3 + 3 * 3 * 2 + 35 * 3 * 2 + 2 * 3 * 2 * 2))
        self.assertGreater(checks, 0)
        region = "Muon_basic_final_HyPER_B_PCBTWP100_PCBTWP100_ll"
        stem = "jet_bLep_SV_mass_ptW1_20to40_ptW2_20to40"
        cell = [(v, w) for v, w in self.events if v["jet_W1_HyPER_pt"] == 30 and v["jet_W2_HyPER_pt"] == 30
                and v["jet_W1_HyPER_PCBT_rank"] == 1 and v["jet_W2_HyPER_PCBT_rank"] == 1
                and v["jet_W_HyPER_ordered_fit_flavour"] == 0]
        for suffix, low, high in (("0to65", -1e9, 65), ("65to95", 65, 95), ("95toinf", 95, 1e9)):
            for tag, flag in (("correct", 1), ("wrong", 0)):
                expected = sum(w for v, w in cell if low <= v["W_HyPER_mjj"] < high and v["W_HyPER_pair_correct"] == flag)
                self.assertGreater(expected, 0)
                self.assertAlmostEqual(total(output, region, f"{stem}_mjj_{suffix}_{tag}_{region}"), expected)
        output.Close()

    def test_background_pairs_are_all_wrong(self):
        output, _, _ = self.project(False)
        region = "Muon_basic_final_HyPER_B_PCBTWP65_PCBTWP100_lc"
        stem = "average_SV_mass_Wjets_HyPER_ptW1_40to60_ptW2_20to40_GN2_ge6"
        self.assertEqual(total(output, region, f"{stem}_correct_{region}"), 0)
        self.assertAlmostEqual(total(output, region, f"{stem}_wrong_{region}"),
                               total(output, region, f"{stem}_{region}"))
        output.Close()


@unittest.skipIf(ROOT is None, "needs PyROOT")
class Data(unittest.TestCase):
    def test_data_categories(self):
        """Data: the dijet-mass categories only, closing on the unsplit templates."""
        from projections.compact import _validate_ttbar_w_pairs
        from projections.ttbar import _ttbar_w, _ttbar_w_pairs

        events = synthetic_events()
        with tempfile.TemporaryDirectory() as folder:
            path, out = Path(folder) / "data_run3.root", Path(folder) / "output.root"
            for name in ("MuonCalibrationParent", "MuonCalibrationMassParent"):
                write_parent(path, name, events)
            source = ROOT.TFile.Open(str(path))
            output = ROOT.TFile.Open(str(out), "RECREATE")
            _ttbar_w(source, output, PT_EDGES, True, "muon")
            written = _ttbar_w_pairs(source, output, PT_EDGES, True, "muon", SPLIT["edges"], False, RAW_PAIRS)
            output.Close()
            source.Close()
            self.assertEqual(written, 10 * 3)
            output = ROOT.TFile.Open(str(out))
            self.assertEqual(_validate_ttbar_w_pairs(output, PT_EDGES, True, RAW_PAIRS, "muon", SPLIT["edges"]), 10)
            output.Close()


@unittest.skipIf(ROOT is None, "needs PyROOT")
class Configuration(unittest.TestCase):
    def load(self, split):
        config = yaml.safe_load(CONFIG.read_text())
        config["projections"]["ttbar"]["wprobe_mass_split"] = split
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "postprocess.yml"
            path.write_text(yaml.safe_dump(config))
            return load_context(path)

    def test_option(self):
        self.assertEqual(self.load(SPLIT).split_settings("ttbar")["wprobe_mass_split"], SPLIT)

    def test_wrong_options_fail(self):
        for change in ({"edges": [95, 65]}, {"edges": []}, {"correct_pair_files": []},
                       {"correct_pair_files": ["nothing.root"]}, {"extra": 1}):
            split = copy.deepcopy(SPLIT)
            split.update(change)
            with self.assertRaises(ConfigError, msg=str(change)):
                self.load(split)


if __name__ == "__main__":
    unittest.main()
