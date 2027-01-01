"""Hadronic taus as own parts of the ttbar light templates and the loose-SF transfer factors: settings, sample names,
NormFactors and Tau, AntiSFs, conservation of region yields, truth references and errors."""
import random
from collections import defaultdict
from pathlib import Path

import pytest

from config_tools.efficiency import antisf, drop_empty_tau_parts, truth_sf
from config_tools.model import build_model, mc_parent_histogram
from config_tools.normfactor_semantics import describe_normfactor
from config_tools.parameters import loose_transfer_blocks, scale_factor_blocks
from config_tools.settings import SettingsError, read_settings

REPO = Path(__file__).resolve().parents[2]
BASE = REPO / "Fit/settings/mc-mc/combined/tt-PP8_to_PH7__Z-ShxMG__KW/combined.ini"
TAU = """
[response.tau]
scale = fixed
"""
LIGHT = """
[response.ttbar_light]
regions = wprobe, blep
loose = 20-40: 7.3%, 40-60: 4%, 60-140: 3%, 140-400: 3%
"""
BOTTOM = """
[response.wprobe_bottom]
loose = 20-40: 5%, 40-60: 5%, 60-140: 5%, 140-400: 9%
"""


def settings(tmp_path, extra="", base=None):
    path = tmp_path / "fit.ini"
    path.write_text((base or BASE.read_text()) + extra)
    return read_settings(path, postprocess_root=tmp_path, output_root=tmp_path / "out")


class Parts:
    """Histograms of parts that add up to their parent: a fixed share per part of a random parent yield."""

    SHARE = {"_tau0": 0.8, "_tau1": 0.08, "_tau2": 0.07, "_tau12": 0.05}

    def integral(self, stem, path):
        directory = path.split("/")[1]
        stripped = path[:-len(directory) - 1]
        share = 1.0
        for child, value in (("_tau12", None), ("_tau0", None), ("_tau1", None), ("_tau2", None), ("_tau", None)):
            if stripped.endswith(child):
                light = [flavour for flavour in directory.rsplit("_", 1)[1] if flavour == "l"]
                if child == "_tau0":
                    share = 0.8 if len(light) == 1 else 0.6
                elif child == "_tau":
                    share = 0.2
                elif len(light) == 1:
                    share = 0.2
                else:
                    share = {"_tau1": 0.2, "_tau2": 0.15, "_tau12": 0.05}[child]
                stripped = stripped[:-len(child)]
                break
        value = share * (1.0 + random.Random(stem + stripped + directory).random() * 100)
        return value, value

    def fitted_yield(self, sample):
        return sum(self.integral(stem, path)[0] for stem in sample.files for path in sample.histograms)


class Eff:
    def __init__(self, fit, model):
        self.fit, self.model, self.histograms = fit, model, Parts()

    def antisf(self, flavour, pt, populations):
        return antisf(self.fit, self.model, self.histograms, populations, flavour, pt)


def test_without_the_blocks_nothing_changes(tmp_path):
    fit = settings(tmp_path)
    assert not fit.tau and fit.ttbar_light is None and fit.wprobe_bottom is None
    model = build_model(fit)
    assert not any("_tau" in name for s in model.samples for name in (s.name, *s.histograms))
    assert not any(p.tau for s in model.samples for p in s.probes)
    assert not any(n["NormFactor"].startswith(("T_tt", "T_W", "SquaredT"))
                   for n in scale_factor_blocks(fit, model, Eff(fit, model)))


def test_tau_samples(tmp_path):
    fit = settings(tmp_path, TAU)
    model = build_model(fit)
    samples = {s.name: s for s in model.samples}
    d = "Muon_basic_final_HyPER_B_PCBTWP100_PCBTWP100_ll"
    parent = f"pTSplits/{d}/jet_bLep_SV_mass_ptW1_20to40_ptW2_20to40"
    for name, child, taus in (("clenh_PCBT100_PCBT100_mjj_65_95_ll_correct_2040_2040", "_tau0", (False, False)),
                              ("clenh_PCBT100_PCBT100_mjj_65_95_ll_correct_2040_2040_tau1", "_tau1", (True, False)),
                              ("clenh_PCBT100_PCBT100_mjj_65_95_ll_correct_2040_2040_tau2", "_tau2", (False, True)),
                              ("clenh_PCBT100_PCBT100_mjj_65_95_ll_correct_2040_2040_tau12", "_tau12", (True, True))):
        sample = samples[name]
        assert sample.histograms == (f"{parent}_mjj_65to95_correct{child}_{d}",)
        assert tuple(p.tau for p in sample.probes) == taus and sample.tau_child == child
        assert mc_parent_histogram(fit, sample) == f"{parent}{child}_{d}"
    assert "clenh_PCBT90_PCBT85_lb_2040_2040_tau1" in samples
    assert "clenh_PCBT90_PCBT85_lb_2040_2040_tau2" not in samples           # the b leg cannot be a tau
    assert not any(n.startswith("clenh_PCBT90_PCBT85_bb") and "_tau" in n for n in samples)
    real, tau = samples["light_jets_pass_pcbt90_20_40"], samples["light_jets_pass_pcbt90_20_40_tau"]
    assert real.histograms[0].split("/")[-1].count("_tau0_") == 1
    assert tau.probes[0].tau and not real.probes[0].tau and tau.histograms[0].split("/")[-1].count("_tau_") == 1
    child = samples["light_jets_fail_split_mLB_0_60_20_40_tau"]
    assert "_mLB_0to60_tau_" in child.histograms[0] and mc_parent_histogram(fit, child) == child.histograms[0]
    assert not any(s.probes[0].tau for s in model.mc("zll"))
    data = [s for s in model.samples if s.is_data]
    assert data and not any("_tau" in h for s in data for h in s.histograms)


def test_tau_legs_have_no_sf_and_no_efficiency(tmp_path):
    fit = settings(tmp_path, TAU)
    model = build_model(fit)
    blocks = {b["NormFactor"]: b["Samples"].split(", ") for b in scale_factor_blocks(fit, model, Eff(fit, model))}
    tau_light = {s.name for s in model.mc() for p in s.probes if p.tau}
    for name, attached in blocks.items():
        if name.startswith(("SFl_", "SquaredSFl_", "AntiSFl_")):
            for sample in attached:
                probes = next(s for s in model.mc() if s.name == sample).probes
                assert any(p.flavour == "l" and not p.tau for p in probes), (name, sample)
    assert tau_light and blocks["SFl_pcbt90_20_40"]
    assert antisf(fit, model, Parts(), ("w1",), "l", (20, 40)).efficiencies
    # only the real light jets are counted: halving the tau templates changes nothing
    class Halved(Parts):
        def integral(self, stem, path):
            value, variance = super().integral(stem, path)
            directory = path.split("/")[1]
            name = path[:-len(directory) - 1]
            if name.endswith(("_tau1", "_tau")):
                return value / 2, variance / 2
            return value, variance
    one = antisf(fit, model, Parts(), ("blep",), "l", (20, 40))
    two = antisf(fit, model, Halved(), ("blep",), "l", (20, 40))
    assert one == two


def test_region_yields_are_conserved(tmp_path):
    """Parts of every parent add up to the parent; the parts carry the same NFs."""
    without, fit = build_model(settings(tmp_path)), build_model(settings(tmp_path, TAU))
    histograms = Parts()
    totals = []
    for model in (without, fit):
        total = defaultdict(float)
        for sample in model.mc():
            total[sample.region.name] += histograms.fitted_yield(sample)
        totals.append(total)
    assert totals[0].keys() == totals[1].keys()
    for region, value in totals[0].items():
        assert totals[1][region] == pytest.approx(value, rel=1e-12)


def test_empty_tau_parts_are_not_samples(tmp_path):
    fit = settings(tmp_path, TAU)
    model = build_model(fit)

    class Histogram:
        def __init__(self, value):
            self.value = value

        def GetNbinsX(self):
            return 3

        def GetBinContent(self, i):
            return self.value

    class Empty:
        def get(self, stem, path):
            return Histogram(0.0 if "_tau12_" in path else 1.0)

    kept = drop_empty_tau_parts(model, Empty())
    removed = set(model.samples) - set(kept.samples)
    assert removed == {s for s in model.samples if s.tau_child == "_tau12"} and removed


@pytest.mark.parametrize("extra, regions", [(LIGHT, {"wprobe", "blep"}),
                                            (LIGHT.replace("wprobe, blep", "wprobe"), {"wprobe"})])
def test_light_transfer_names_widths_and_antisf(tmp_path, extra, regions):
    fit = settings(tmp_path, TAU + extra)
    model = build_model(fit)
    blocks = {b["NormFactor"]: b for b in loose_transfer_blocks(fit, model)}
    sigma = dict(zip(fit.pt_bins, (0.073, 0.04, 0.03, 0.03)))
    for lo, hi in fit.pt_bins:
        block = blocks[f"T_tt_l_{lo}_{hi}"]
        assert block["Nominal"] == 1.0 and block["Tau"] == pytest.approx(1 / sigma[(lo, hi)])
        squared = blocks[f"SquaredT_tt_l_{lo}_{hi}"]
        assert squared["Expression"] == f"T_tt_l_{lo}_{hi}*T_tt_l_{lo}_{hi}: T_tt_l_{lo}_{hi}[1,0.3,3.0]"
        attached = block["Samples"].split(", ") + squared["Samples"].split(", ")
        assert len(attached) == len(set(attached))
    samples = {s.name: s for s in model.mc()}
    for name, block in blocks.items():
        for sample in block["Samples"].split(", "):
            s = samples[sample]
            assert s.region.family in regions
            assert any(p.flavour == "l" and not p.tau and p.pcbt in ("90", "85", "77") for p in s.probes)
    assert {samples[n].region.family for b in blocks.values() for n in b["Samples"].split(", ")} == regions
    sf = {b["NormFactor"]: b for b in scale_factor_blocks(fit, model, Eff(fit, model))}
    for population, family in (("w1", "wprobe"), ("w2", "wprobe"), ("blep", "blep"), ("zll", "zll")):
        block = sf[f"AntiSFl_{population}_20_40"]
        assert block["Expression"].count("T_tt_l_20_40*SFl_") == (3 if family in regions else 0)
        assert ("T_tt_l_20_40" in block["Expression"].split(":")[1]) == (family in regions)
    assert "T_tt_l" not in sf["AntiSFb_blep_20_40"]["Expression"]


def test_transfer_conserves_untagged_plus_tagged(tmp_path):
    """The AntiSF with T keeps the summed probability of its population at one."""
    fit = settings(tmp_path, TAU + LIGHT)
    factor = antisf(fit, build_model(fit), Parts(), ("w1",), "l", (20, 40))
    transfer = {k: "T" for k in ("90", "85", "77")}
    expression, names = factor.expression(transfer).split(":")
    values = {name: 1.0 + 0.05 * i for i, name in enumerate(names.split(","))}
    anti = eval(expression, {}, values)
    total = factor.untagged_efficiency * anti + sum(
        factor.efficiencies[k] * values[factor.names[k]] * values.get(transfer.get(k, ""), 1.0)
        for k in factor.efficiencies)
    assert total == pytest.approx(1.0, rel=1e-12)


def test_bottom_transfer(tmp_path):
    fit = settings(tmp_path, BOTTOM)
    model = build_model(fit)
    blocks = {b["NormFactor"]: b for b in loose_transfer_blocks(fit, model)}
    assert blocks["T_W_b_140_400"]["Tau"] == pytest.approx(1 / 0.09)
    samples = {s.name: s for s in model.mc()}
    assert {samples[n].region.family for b in blocks.values() for n in b["Samples"].split(", ")} == {"wprobe"}
    sf = {b["NormFactor"]: b for b in scale_factor_blocks(fit, model, Eff(fit, model))}
    assert "T_W_b_20_40" in sf["AntiSFb_w1_20_40"]["Expression"]
    assert "T_W_b" not in sf["AntiSFb_blep_20_40"]["Expression"]


def test_light_truth_is_of_the_z_probes(tmp_path):
    fit = settings(tmp_path, TAU + LIGHT)
    model = build_model(fit)
    pooled = truth_sf(fit, model, Parts(), "l", "90", (20, 40))
    assert pooled == truth_sf(fit, model, Parts(), "l", "90", (20, 40), ("zll",))
    assert truth_sf(fit, model, Parts(), "c", "90", (20, 40)).eff_nom != pooled.eff_nom


def test_parameter_meaning():
    light, bottom = describe_normfactor("T_tt_l_60_140"), describe_normfactor("T_W_b_20_40")
    assert (light.family, light.category, light.pt_low, light.pt_high) == ("T_tt_l", "l", 60, 140)
    assert (bottom.family, bottom.category, bottom.pt_low, bottom.pt_high) == ("T_W_b", "b", 20, 40)


@pytest.mark.parametrize("extra, message", [
    (LIGHT, "needs \\[response.tau\\]"),
    (TAU.replace("fixed", "float"), "scale"),
    (TAU + LIGHT.replace("wprobe, blep", "blep"), "regions"),
    (TAU + LIGHT.replace(", 140-400: 3%", ""), "no width"),
    (TAU + LIGHT.replace("20-40: 7.3%", "20-40: 0.073"), "percent"),
    (TAU + LIGHT.replace("20-40", "20-30"), "pT bin"),
    (BOTTOM.replace("5%", "-5%", 1), "positive"),
])
def test_wrong_settings_fail(tmp_path, extra, message):
    with pytest.raises(SettingsError, match=message):
        settings(tmp_path, extra)


def test_tau_with_wc_is_refused(tmp_path):
    base = (REPO / "Fit/settings/mc-mc/combined/tt-PP8_to_PH7__Z-ShxMG__Wc/combined.ini").read_text()
    with pytest.raises(SettingsError, match="regions.wc"):
        settings(tmp_path, TAU, base)


@pytest.mark.parametrize("suffix", ["_tau", "_tau_ttl"])
@pytest.mark.parametrize("path", ["data/combined/tt-PP8__Z-ShxMG__KW", "mc-mc/combined/tt-PP8_to_PH7__Z-ShxMG__KW",
                                  "mc-mc/combined/tt-PP8_to_Sh__Z-ShxMG__KW"])
def test_maintained_settings(tmp_path, path, suffix):
    new = read_settings(REPO / f"Fit/settings/{path}{suffix}/combined.ini", postprocess_root=tmp_path,
                        output_root=tmp_path / "out")
    old = read_settings(REPO / f"Fit/settings/{path}/combined.ini", postprocess_root=tmp_path,
                        output_root=tmp_path / "out")
    assert new.tau and (new.ttbar_light is not None) == (suffix == "_tau_ttl") and new.wprobe_bottom is None
    assert [r.name for r in build_model(new).regions] == [r.name for r in build_model(old).regions]
