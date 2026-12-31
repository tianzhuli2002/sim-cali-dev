"""Correct and wrong W pairs: settings, dijet-mass regions, sample names, the K_W scales and the yields they conserve."""
import random
from collections import defaultdict
from pathlib import Path

import pytest

from config_tools.model import build_model, mc_parent_histogram, w_cells
from config_tools.normfactor_semantics import describe_normfactor
from config_tools.parameters import wpair_purity_blocks
from config_tools.settings import SettingsError, read_settings
from config_tools.trex_config import render, region_blocks, sample_blocks

REPO = Path(__file__).resolve().parents[2]
BASE = REPO / "Fit/settings/mc-mc/combined/tt-ShMix_to_PP8__Z-Sh_to_MG/combined.ini"
MASS = """
[regions.wprobe.mass_split]
parents = 100-90 x 100-90
edges = 65, 95
"""
PURITY = """
[response.wpair_purity]
scale = float
"""
CHILDREN = ("mjj_0_65", "mjj_65_95", "mjj_95_inf")
LCL = ("ll", "lc", "cl")


def settings(tmp_path, extra="", base=None):
    path = tmp_path / "fit.ini"
    path.write_text((base or BASE.read_text()) + extra)
    return read_settings(path, postprocess_root=tmp_path, output_root=tmp_path / "out")


class CountingHistograms:
    """Positive yields that differ between templates."""

    def fitted_yield(self, sample):
        return sum(1.0 + random.Random(stem + path).random() * 100
                   for stem in sample.files for path in sample.histograms)


def test_without_the_blocks_nothing_is_split(tmp_path):
    fit = settings(tmp_path)
    assert fit.wpair_purity is None and fit.wprobe.mass_edges is None
    model = build_model(fit)
    text = render([*region_blocks(fit, model), *sample_blocks(model)])
    assert not any(word in text for word in ("mjj", "_correct", "_wrong"))
    assert all(s.pairing is None for s in model.samples)


def test_regions_and_samples(tmp_path):
    without = build_model(settings(tmp_path))
    fit = settings(tmp_path, MASS + PURITY)
    assert fit.wprobe.mass_edges == (0, 65, 95, float("inf"))
    model = build_model(fit)
    cells = len(w_cells(fit))
    assert len(model.regions) == len(without.regions) + 2 * cells
    regions = {r.name: r for r in model.regions}
    samples = {s.name: s for s in model.samples}
    for child in CHILDREN:
        name = f"CL_ENHANCED_PCBT100_PCBT100_{child}_2040_2040"
        assert regions[name].child == child and regions[name].pcbt == ("100", "100")
    assert "CL_ENHANCED_PCBT100_PCBT100_2040_2040" not in regions
    for match in ("correct", "wrong"):
        sample = samples[f"clenh_PCBT100_PCBT100_mjj_65_95_lc_{match}_2040_2040"]
        directory = "Muon_basic_final_HyPER_B_PCBTWP100_PCBTWP100_lc"
        assert sample.pairing == match and sample.flavours == "lc"
        assert sample.histograms == (f"pTSplits/{directory}/jet_bLep_SV_mass_ptW1_20to40_ptW2_20to40_mjj_65to95_"
                                     f"{match}_{directory}",)
        directory = "Muon_basic_final_HyPER_B_PCBTWP65_PCBTWP100_ll"
        assert samples[f"clenh_PCBT65_PCBT100_GN2lt6_ll_{match}_2040_2040"].histograms == (
            f"pTSplits/{directory}/average_SV_mass_Wjets_HyPER_ptW1_20to40_ptW2_20to40_GN2_lt6_{match}_{directory}",)
        directory = "Muon_basic_final_HyPER_B_PCBTWP90_PCBTWP85_cl"
        assert samples[f"clenh_PCBT90_PCBT85_cl_{match}_2040_2040"].histograms == (
            f"pTSplits/{directory}/jet_bLep_SV_mass_ptW1_20to40_ptW2_20to40_{match}_{directory}",)
    bb = samples["clenh_PCBT100_PCBT100_mjj_0_65_bb_2040_2040"]
    assert bb.pairing is None and "_mjj_0to65_" in bb.histograms[0]
    data = samples["clenh_PCBT100_PCBT100_mjj_95_inf_data_2040_2040"]
    assert all("_mjj_95toinf_" in h and "_correct" not in h and "_wrong" not in h for h in data.histograms)
    # other regions are those of the unsplit fit
    assert [r for r in model.regions if r.family != "wprobe"] == [r for r in without.regions if r.family != "wprobe"]


def test_efficiency_parents_stay_unsplit(tmp_path):
    fit = settings(tmp_path, MASS + PURITY)
    model = build_model(fit)
    directory = "Muon_basic_final_HyPER_B_PCBTWP100_PCBTWP100_ll"
    parent = f"pTSplits/{directory}/jet_bLep_SV_mass_ptW1_20to40_ptW2_20to40_{directory}"
    parents = {mc_parent_histogram(fit, s) for s in model.mc("wprobe")
               if s.region.pcbt == ("100", "100") and s.region.pt == ((20, 40), (20, 40)) and s.flavours == "ll"}
    assert parents == {parent}


def test_names_and_conservation_per_cell(tmp_path):
    fit = settings(tmp_path, MASS + PURITY)
    model = build_model(fit)
    histograms = CountingHistograms()
    blocks = wpair_purity_blocks(fit, model, histograms)
    scales = [b["NormFactor"] for b in blocks if "Expression" not in b]
    assert scales == [f"K_W_{lo}_{hi}" for lo, hi in fit.pt_bins]
    assert all((b["Min"], b["Max"], b["Nominal"]) == (0.1, 3.0, 1.0) for b in blocks if "Expression" not in b)
    dependent = [b for b in blocks if "Expression" in b]
    assert [b["NormFactor"] for b in dependent] == [f"bsub_wwrong_{a}_{b}_{c}_{d}" for (a, b), (c, d) in w_cells(fit)]
    for value in (0.4, 1.0, 1.7):
        values = {name: value * (1 + 0.1 * i) for i, name in enumerate(scales)}
        for block in dependent:
            expression, parameter = block["Expression"].split(":")
            values[block["NormFactor"]] = eval(expression, {}, {parameter: values[parameter]})
        factor = defaultdict(lambda: 1.0)
        for block in blocks:
            for name in block["Samples"].split(", "):
                factor[name] *= values[block["NormFactor"]]
        nominal, scaled = defaultdict(float), defaultdict(float)
        for sample in model.mc("wprobe"):
            if sample.flavours in LCL:
                nominal[sample.region.pt] += histograms.fitted_yield(sample)
                scaled[sample.region.pt] += factor[sample.name] * histograms.fitted_yield(sample)
            else:
                assert factor[sample.name] == 1.0
        assert len(nominal) == len(w_cells(fit))
        for cell, total in nominal.items():
            assert scaled[cell] == pytest.approx(total, rel=1e-12)
    # every correct template of a W1 bin, and no other, carries its scale
    lead = next(b for b in blocks if b["NormFactor"] == "K_W_40_60")["Samples"].split(", ")
    assert set(lead) == {s.name for s in model.mc("wprobe") if s.pairing == "correct" and s.region.pt[0] == (40, 60)}


def test_parameter_meaning():
    meaning = describe_normfactor("K_W_60_140")
    assert (meaning.parameter_kind, meaning.pt_low, meaning.pt_high) == ("pair_purity", 60, 140)


@pytest.mark.parametrize("extra, message", [
    (PURITY, "come together"),
    (MASS, "come together"),
    (MASS.replace("100-90 x 100-90", "65-0 x 100-90") + PURITY, "parents"),
    (MASS.replace("65, 95", "95, 65") + PURITY, "edges"),
    (MASS.replace("65, 95", "0, 65") + PURITY, "edges"),
    (MASS + PURITY.replace("float", "fixed"), "scale"),
])
def test_wrong_settings_fail(tmp_path, extra, message):
    with pytest.raises(SettingsError, match=message):
        settings(tmp_path, extra)


def test_electron_pairs_are_refused(tmp_path):
    base = BASE.read_text()
    assert base.count("[regions.wprobe]\n") == 1
    base = base.replace("[regions.wprobe]\n", "[regions.wprobe]\nleptons = muon, electron\n")
    with pytest.raises(SettingsError, match="electron"):
        settings(tmp_path, MASS + PURITY, base)


@pytest.mark.parametrize("path", ["data/combined/tt-PP8__Z-ShxMG__KW", "mc-mc/combined/tt-PP8_to_PH7__Z-ShxMG__KW",
                                  "mc-mc/combined/tt-PP8_to_Sh__Z-ShxMG__KW"])
def test_maintained_purity_settings(tmp_path, path):
    """The K_W settings are the nominal fit plus the dijet-mass categories: 20 regions more (10 pT cells x 2)."""
    fit = read_settings(REPO / f"Fit/settings/{path}/combined.ini", postprocess_root=tmp_path, output_root=tmp_path / "out")
    nominal = read_settings(REPO / "Fit/settings/data/combined/tt-PP8__Z-ShxMG/combined.ini", postprocess_root=tmp_path,
                            output_root=tmp_path / "out")
    assert len(build_model(fit).regions) == len(build_model(nominal).regions) + 20
