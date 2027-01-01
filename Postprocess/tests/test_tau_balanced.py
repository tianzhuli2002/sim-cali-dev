"""Hadronic-tau parts of the light templates and the balanced-selection Z parents: synthetic parents on the axes of the
FastFrames configurations, closures, the choice of the Z parent per pT bin and the configuration checks."""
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
TTBAR = REPO / "FastFramesConfig/TtbarSingleLeptonCalibration.yml"
ZLL = REPO / "FastFramesConfig/ZllCalibration.yml"
PT_EDGES = (20, 40, 60, 140, 400)
MASS_SPLIT = {"edges": [65, 95], "correct_pair_files": ["ttbar_nonallhad_run3.root"]}
RAW_PAIRS = (("65", "100"), ("100", "65"))
BALANCED = ((20.0, 40.0), (40.0, 60.0))


def write_parent(path, frame, region_name, events):
    """One compact parent with the binning and axis order of the FastFrames region; events: ({variable: value}, weight)."""
    from projections.core import _histogram_name

    region = next(r for r in yaml.safe_load(frame.read_text())["regions"] if r["name"] == region_name)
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
        histogram.Fill(array("d", [values[name] for name in names]), weight)
    handle = ROOT.TFile.Open(str(path), "UPDATE")
    handle.mkdir(f"NOSYS/{region_name}", "", True).cd()
    histogram.Write(_histogram_name(region_name, tuple(names)))
    handle.Close()


def total(handle, path):
    histogram = handle.Get(f"pTSplits/{path}")
    return sum(histogram.GetBinContent(i) for i in range(histogram.GetNbinsX() + 2))


def w_events():
    """Every pT cell, PCBT pair and flavour pair; a light jet (code 0 of the pair) is a tau in part of the events."""
    rng = random.Random(1)
    events = []
    cells = list(itertools.combinations_with_replacement((30, 50, 100, 200), 2))
    for (low, high), rank1, rank2, flavour in itertools.product(cells, range(1, 7), range(1, 7), range(9)):
        taus = (0, 1) if flavour // 3 == 0 else (0,), (0, 1) if flavour % 3 == 0 else (0,)
        for (tau1, tau2), correct, mass, score in itertools.product(itertools.product(*taus), (0, 1), (30, 80, 120),
                                                                    (2, 9)):
            events.append(({"average_SV_mass_Wjets_HyPER": rng.choice((-500, 3000, 15000)), "jet_W1_HyPER_pt": high,
                            "jet_W2_HyPER_pt": low, "jet_W1_HyPER_PCBT_rank": rank1,
                            "jet_W2_HyPER_PCBT_rank": rank2, "W_HyPER_mjj": mass, "probe_W1_HyPER_GN2": score,
                            "probe_W2_HyPER_GN2": score, "jet_W_HyPER_ordered_fit_flavour": flavour,
                            "W_HyPER_pair_correct": correct, "jet_W_HyPER_tau_state": tau1 + 2 * tau2},
                           rng.uniform(0.5, 1.5)))
    return events


def blep_events():
    rng = random.Random(2)
    return [({"jet_bLep_HyPER_SV_mass": rng.choice((-500, 300, 3000)), "jet_bLep_HyPER_pt": pt,
              "jet_bLep_HyPER_GN2_quantile": rank, "max_W_HyPER_GN2_WP_rank": wmax, "probe_HyPER_m_lb": mlb,
              "jet_bLep_HyPER_fit_flavour": flavour, "jet_bLep_HyPER_GN2_b_discriminant_child": score,
              "jet_bLep_HyPER_is_tau": tau}, rng.uniform(0.5, 1.5))
            for pt, rank, wmax, mlb, flavour, score, tau in itertools.product(
                (30, 50, 100, 200), range(1, 7), (0, 1), (30, 80, 120, 200), (0, 2), (1, 5, 8), (0, 1))]


@unittest.skipIf(ROOT is None, "needs PyROOT")
class Tau(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.folder = tempfile.TemporaryDirectory()
        cls.source = Path(cls.folder.name) / "ttbar_nonallhad_run3.root"
        cls.w = w_events()
        for name in ("MuonCalibrationTruthParent", "MuonCalibrationMassTruthParent",
                     "MuonCalibrationRawGN2TruthParent", "MuonCalibrationTauTruthParent"):
            events = cls.w
            if name == "MuonCalibrationRawGN2TruthParent":
                other = [v["name"] for v in next(r for r in yaml.safe_load(TTBAR.read_text())["regions"]
                                                 if r["name"] == name)["variables"]]
                events = [({**dict.fromkeys(other, 0), **values}, weight) for values, weight in cls.w]
            write_parent(cls.source, TTBAR, name, events)
        cls.blep = blep_events()
        for name in ("ElectronCalibrationTruthParent", "ElectronCalibrationTauTruthParent"):
            write_parent(cls.source, TTBAR, name, cls.blep)

    @classmethod
    def tearDownClass(cls):
        cls.folder.cleanup()

    def test_parts_close_on_the_templates(self):
        from projections.compact import _validate_ttbar_tau
        from projections.ttbar import (_ttbar_blep_tau, _ttbar_electron, _ttbar_w, _ttbar_w_auxiliary,
                                       _ttbar_w_pairs, _ttbar_w_tau)

        path = Path(self.folder.name) / "output.root"
        source = ROOT.TFile.Open(str(self.source))
        output = ROOT.TFile.Open(str(path), "RECREATE")
        _ttbar_w_auxiliary(source, output, PT_EDGES, False, raw_pair_tokens=("65x100", "100x65"), lepton="muon")
        _ttbar_w(source, output, PT_EDGES, False, "muon")
        _ttbar_w_pairs(source, output, PT_EDGES, False, "muon", MASS_SPLIT["edges"], True, RAW_PAIRS)
        _ttbar_electron(source, output, PT_EDGES, False, ("WAnti90",))
        _ttbar_w_tau(source, output, PT_EDGES, "muon", MASS_SPLIT["edges"], True, RAW_PAIRS)
        _ttbar_blep_tau(source, output, PT_EDGES, ("WAnti90",), False)
        output.Close()
        source.Close()
        output = ROOT.TFile.Open(str(path))
        self.assertGreater(_validate_ttbar_tau(output, PT_EDGES, ("muon",), MASS_SPLIT["edges"], RAW_PAIRS,
                                               ("WAnti90",), False), 0)
        # tau on both W jets, counted directly
        region = "Muon_basic_final_HyPER_B_PCBTWP90_PCBTWP85_ll"
        expected = sum(w for v, w in self.w if v["jet_W1_HyPER_pt"] == 50 and v["jet_W2_HyPER_pt"] == 30
                       and v["jet_W1_HyPER_PCBT_rank"] == 2 and v["jet_W2_HyPER_PCBT_rank"] == 3
                       and v["jet_W_HyPER_ordered_fit_flavour"] == 0 and v["jet_W_HyPER_tau_state"] == 3)
        self.assertGreater(expected, 0)
        self.assertAlmostEqual(total(output, f"{region}/jet_bLep_SV_mass_ptW1_40to60_ptW2_20to40_tau12_{region}"),
                               expected)
        region = "Electron_basic_final_HyPER_B_WAnti90_passPCBTWP85_l"
        expected = sum(w for v, w in self.blep if v["jet_bLep_HyPER_pt"] == 50 and v["jet_bLep_HyPER_GN2_quantile"] == 3
                       and v["max_W_HyPER_GN2_WP_rank"] == 0 and v["jet_bLep_HyPER_fit_flavour"] == 0
                       and v["jet_bLep_HyPER_is_tau"] == 1)
        self.assertGreater(expected, 0)
        self.assertAlmostEqual(total(output, f"{region}/jet_bLep_SV_mass_pt40to60_tau_{region}"), expected)
        output.Close()


@unittest.skipIf(ROOT is None, "needs PyROOT")
class Balanced(unittest.TestCase):
    def test_data_parents_by_pt_bin(self):
        """Data: the listed bins come from the balanced parents (here weight 2), the others from the nominal ones."""
        from projections.compact import _validate_direct_zll
        from projections.zll import _direct_zll
        from projections.zll_hier3 import project_hier3_data_parent, validate_hier3_data_parent

        events = [{"jet1_SV_mass": sv, "jet1_pt": pt, "jet_Zll_probe_GN2_pcbt_rank": rank,
                   "jet_Zll_probe_GN2_b_discriminant": score, "jet_Zll_probe_GN2_c_vs_light": c,
                   "jet_Zll_probe_GN2_probability_status": 0}
                  for sv, pt, rank, score, c in itertools.product((-500, 2000, 4000), (30, 50, 100, 200), range(1, 7),
                                                                   (1, 5), (0.5, 0.95))]
        schemes = load_context(CONFIG).split_schemes("zll")
        with tempfile.TemporaryDirectory() as folder:
            source_path, out = Path(folder) / "Zll_data_run3.root", Path(folder) / "output.root"
            for stem in ("ZllCalibrationGN2NominalPt", "ZllCalibrationGN2NominalPtJoint"):
                write_parent(source_path, ZLL, stem + "Reco", [(values, 1.0) for values in events])
                write_parent(source_path, ZLL, stem + "BalancedReco", [(values, 2.0) for values in events])
            source = ROOT.TFile.Open(str(source_path))
            output = ROOT.TFile.Open(str(out), "RECREATE")
            output.mkdir("pTSplits")
            _direct_zll(source, output, schemes, True, scheme_name="common", balanced_pt_bins=BALANCED)
            output.Close()
            source.Close()
            bins = tuple(zip(PT_EDGES, PT_EDGES[1:]))
            project_hier3_data_parent(source_path, out, bins, BALANCED)
            validate_hier3_data_parent(source_path, out, bins, BALANCED)
            source = ROOT.TFile.Open(str(source_path))
            output = ROOT.TFile.Open(str(out))
            self.assertEqual(_validate_direct_zll(source, output, schemes, True, "common", BALANCED),
                             {"closure_checks": 4})
            region = "Zll_basic_final_GN2v01_passPCBTWP65"
            for low, high in bins:
                weight = 2 if (low, high) in BALANCED else 1
                self.assertEqual(total(output, f"{region}/jet1_SV_mass_pt{low}to{high}_{region}"), weight * 12)
                self.assertEqual(total(output, f"ZllCalibrationJoint65/jet1_SV_mass_pt{low}to{high}_RAW_HIGH"),
                                 weight * 6)
            output.Close()
            source.Close()


@unittest.skipIf(ROOT is None, "needs PyROOT")
class Configuration(unittest.TestCase):
    def load(self, topology, **settings):
        config = yaml.safe_load(CONFIG.read_text())
        config["projections"][topology].update(settings)
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "postprocess.yml"
            path.write_text(yaml.safe_dump(config))
            return load_context(path)

    def test_options(self):
        self.assertTrue(self.load("ttbar", tau_split=True).split_settings("ttbar")["tau_split"])
        self.assertEqual(self.load("zll", balanced_pt_bins=[[20, 40], [40, 60]]).split_balanced_pt_bins("zll"), BALANCED)
        self.assertEqual(load_context(CONFIG).split_balanced_pt_bins("zll"), ())

    def test_wrong_options_fail(self):
        for topology, settings in (("ttbar", {"tau_split": 1}), ("zll", {"tau_split": True}),
                                   ("ttbar", {"balanced_pt_bins": [[20, 40]]}), ("zll", {"balanced_pt_bins": []}),
                                   ("zll", {"balanced_pt_bins": [[20, 50]]}),
                                   ("zll", {"balanced_pt_bins": [[20, 40], [20, 40]]})):
            with self.assertRaises(ConfigError, msg=f"{topology} {settings}"):
                self.load(topology, **settings)


if __name__ == "__main__":
    unittest.main()
