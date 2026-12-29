"""W+c Postprocess: synthetic parents on the axes of the FastFrames configuration, projected and published by
make-inputs (every region of the contract, closure, the generator_factors products), and the configuration checks."""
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
from projections.wc import FLAVOURS, LEPTONS, PCBT_RANK, SIGNS, TAGGED, interval_factors           # noqa: E402

CONFIG = REPO / "Postprocess/configs/postprocess.yml"
FRAME = REPO / "FastFramesConfig/WcSoftMuonCalibration.yml"
SOURCE = "Wc_W_jets_Sherpa_run3.root"
PRODUCTS = ("Wc_W_jets_Sherpa_toPythia8_run3.root", "Wc_W_jets_Sherpa_toHerwig7_run3.root")
PT = ((20, 40), (40, 60), (60, 140), (140, 400))
CHANNELS = list(itertools.product(SIGNS, LEPTONS, ("SR", "CR"), PT))


def settings():
    return yaml.safe_load(CONFIG.read_text())


def synthetic_events():
    """(values by axis name, weight). other: 0 and 2 are SR, 3 and 4 neither, 5 and 6 CR; mT 45, four jets and probe
    pT 450 are outside the selection."""
    rng = random.Random(1)
    events = []
    for pt, rank, sign, lepton, flavour, other in itertools.product(
            (30, 50, 100, 200, 450), range(1, 7), (1, -1), (0, 1), range(5), (0, 2, 3, 4, 5, 6)):
        for mt, njets, sv in ((70, 1, -500), (90, 3, 4000), (2000, 2, 20000), (45, 2, 1500), (70, 4, 1500)):
            weight = rng.uniform(0.5, 1.5) * (20.0 if rank == 1 else 1.0)
            events.append(({"Wc_probe_SV_mass": sv, "Wc_probe_pt": pt, "Wc_probe_GN2_pcbt_rank": rank,
                            "Wc_sign": sign, "Wc_channel": lepton, "Wc_mT": mt, "Wc_MET": 50, "Wc_njets_axis": njets,
                            "Wc_max_other_rank": other, "Wc_probe_truth_category": flavour, "Wc_softmu_origin": 1},
                           weight))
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
        histogram.Fill(array("d", [values[name] for name in names]), weight)
    from projections.core import _histogram_name

    handle = ROOT.TFile.Open(str(path), "UPDATE")
    handle.mkdir(f"NOSYS/{region_name}", "", True).cd()
    histogram.Write(_histogram_name(region_name, tuple(names)))
    handle.Close()


def read(path, sign, lepton, region, pt, wp, flavour=None):
    directory = f"Wc_{sign}_{lepton}_{region}_passPCBTWP{wp}" + ("" if flavour is None else f"_{flavour}")
    handle = ROOT.TFile.Open(str(path), "READ")
    histogram = handle.Get(f"pTSplits/{directory}/jet_Wc_SV_mass_pt{pt[0]}to{pt[1]}_{directory}")
    values = [histogram.GetBinContent(i) for i in range(histogram.GetNbinsX() + 2)]
    handle.Close()
    return values


def expected(events, sign, lepton, region, pt, wp, flavour=None):
    """The same template from the events, with the selection of the contract written out."""
    sums = [0.0] * 6                                   # underflow, four SV-mass bins (overflow in the last), overflow
    for values, weight in events:
        other = values["Wc_max_other_rank"]
        if (values["Wc_sign"] != SIGNS[sign] or values["Wc_channel"] != LEPTONS[lepton]
                or not pt[0] <= values["Wc_probe_pt"] < pt[1] or values["Wc_probe_GN2_pcbt_rank"] != PCBT_RANK[wp]
                or values["Wc_mT"] < 60 or values["Wc_njets_axis"] > 3
                or not (other < 3 if region == "SR" else other >= 5)
                or (flavour is not None and values["Wc_probe_truth_category"] != FLAVOURS.index(flavour))):
            continue
        sv = values["Wc_probe_SV_mass"]
        sums[1 if sv < 0 else 2 if sv < 3000 else 3 if sv < 6000 else 4] += weight
    return sums


class Factors(unittest.TestCase):
    def test_yield_is_conserved(self):
        yields = {"100": 40.0, "90": 10.0, "85": 9.0, "77": 8.0, "70": 7.0, "65": 26.0}
        scale = interval_factors(yields, [1.05, 1.06, 1.04, 0.95, 1.02], "cell")
        self.assertAlmostEqual(sum(scale[wp] * yields[wp] for wp in PCBT_RANK), sum(yields.values()), places=10)
        efficiency = {wp: value / sum(yields.values()) for wp, value in yields.items()}
        self.assertAlmostEqual(
            scale["100"], (1 - sum(efficiency[wp] * scale[wp] for wp in TAGGED)) / efficiency["100"], places=12)

    def test_empty_and_negative_cells(self):
        empty = {wp: 0.0 for wp in PCBT_RANK}
        self.assertEqual(interval_factors(empty, [1.1] * 5, "cell")["100"], 1.0)
        self.assertEqual(interval_factors({**empty, "100": -19.0}, [0.9] * 5, "cell")["100"], 1.0)

    def test_undefined_or_negative_factor_fails(self):
        for yields in ({"100": 1.0, "90": 100.0, "85": 0.0, "77": 0.0, "70": 0.0, "65": 0.0},
                       {"100": 0.0, "90": 100.0, "85": 0.0, "77": 0.0, "70": 0.0, "65": 0.0}):
            with self.assertRaisesRegex(RuntimeError, "undefined or <= 0"):
                interval_factors(yields, [1.1] * 5, "cell")


class Configuration(unittest.TestCase):
    def check(self, change, message):
        data = copy.deepcopy(settings())
        change(data["projections"]["wc"])
        with tempfile.NamedTemporaryFile("w", suffix=".yml", dir=CONFIG.parent) as handle:
            yaml.safe_dump(data, handle)
            handle.flush()
            with self.assertRaisesRegex(ConfigError, message):
                load_context(handle.name)

    def test_repository_configuration(self):
        context = load_context(CONFIG)
        self.assertEqual(tuple(context.split_factor_products("wc", SOURCE)), PRODUCTS)
        self.assertEqual(context.split_settings("wc")["selection"],
                         {"mt_min": 60, "max_jets": 3, "veto_rank": 3, "control_rank": 5})

    def test_invalid_settings_fail(self):
        self.check(lambda wc: wc.pop("generator_factors"), "generator_factors")
        self.check(lambda wc: wc["selection"].pop("control_rank"), "missing required")
        self.check(lambda wc: wc["selection"].update(control_rank=2), "both SR and CR")
        first = lambda wc: wc["generator_factors"][SOURCE][PRODUCTS[0]]
        self.check(lambda wc: first(wc).pop("b"), "flavours c, b and l")
        self.check(lambda wc: first(wc)["c"].pop("20to40"), "pT bins")
        self.check(lambda wc: first(wc)["c"]["20to40"].pop(), "five positive factors")


@unittest.skipIf(ROOT is None, "needs ROOT")
class MakeInputs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from production.split import run_split

        cls.directory = tempfile.TemporaryDirectory()
        root = Path(cls.directory.name)
        (root / "all").mkdir()
        cls.events = synthetic_events()
        write_parent(root / "all" / SOURCE, "WcTruthParent", cls.events)
        write_parent(root / "all/Wc_data_run3.root", "WcParent", cls.events)
        data = settings()
        data["output_root"] = str(root)
        data["samples"]["wc"]["outputs"] = {name: data["samples"]["wc"]["outputs"][name]
                                            for name in (SOURCE, "Wc_data_run3.root")}
        config = root / "postprocess.yml"
        config.write_text(yaml.safe_dump(data, sort_keys=False))
        cls.context = load_context(config, required_job="split", required_topology="wc")
        run_split(cls.context, "wc")                    # closure and product checks run before publication
        cls.out = root / "splitByPt"

    @classmethod
    def tearDownClass(cls):
        cls.directory.cleanup()

    def assert_close(self, got, want):
        for a, b in zip(got, want):
            self.assertAlmostEqual(a, b, delta=1e-9 * max(1.0, abs(b)))

    def test_every_region(self):
        for channel in CHANNELS:
            for wp in PCBT_RANK:
                for flavour in (None, *FLAVOURS):
                    self.assert_close(read(self.out / SOURCE, *channel, wp, flavour),
                                      expected(self.events, *channel, wp, flavour))
                self.assert_close(read(self.out / "Wc_data_run3.root", *channel, wp),
                                  expected(self.events, *channel, wp))

    def test_products(self):
        factors = settings()["projections"]["wc"]["generator_factors"][SOURCE]
        for product in PRODUCTS:
            for channel in CHANNELS:
                sign, lepton, region, pt = channel
                for flavour in FLAVOURS:
                    table = ([1.0] * 5 if flavour == "p"
                             else factors[product][{"cc": "c"}.get(flavour, flavour)][f"{pt[0]}to{pt[1]}"])
                    old = [sum(read(self.out / SOURCE, *channel, wp, flavour)) for wp in PCBT_RANK]
                    new = [sum(read(self.out / product, *channel, wp, flavour)) for wp in PCBT_RANK]
                    self.assertAlmostEqual(sum(new) / sum(old), 1.0, delta=1e-9)
                    for k, before, after in zip(table, old[1:], new[1:]):
                        self.assertAlmostEqual((after / sum(new)) / (before / sum(old)) / k, 1.0, delta=1e-9)
                for wp in PCBT_RANK:
                    parts = [read(self.out / product, *channel, wp, flavour) for flavour in FLAVOURS]
                    self.assert_close(read(self.out / product, *channel, wp), [sum(v) for v in zip(*parts)])

    def test_existing_and_missing_products(self):
        from production.split import describe_split, run_split

        with self.assertRaises(FileExistsError):
            run_split(self.context, "wc")
        missing = self.out / PRODUCTS[0]
        missing.unlink()
        plan = describe_split(self.context, "wc", resume=True, inspect_existing=True)
        self.assertEqual(plan["files_to_process"], [str(self.context.split_input_dir("wc") / SOURCE)])
        run_split(self.context, "wc", resume=True)
        self.assertTrue(missing.is_file())


if __name__ == "__main__":
    unittest.main()
