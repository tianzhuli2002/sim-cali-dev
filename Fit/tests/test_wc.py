"""The optional W+c population: settings, regions, probe identities, NormFactors and the charm AntiSF with T_Wc."""
from pathlib import Path

import pytest

from config_tools.efficiency import AntiSF, antisf, fit_populations, truth_sf
from config_tools.model import build_model
from config_tools.normfactor_semantics import describe_normfactor
from config_tools.parameters import scale_factor_blocks, wc_norm_blocks
from config_tools.settings import TAGGED, SettingsError, read_settings

REPO = Path(__file__).resolve().parents[2]
NOMINAL = REPO / "Fit/settings/data/combined/tt-PP8__Z-ShxMG/combined.ini"
SAMPLES = """
[wc_samples]
nominal = Wc_W_jets_Sherpa
backgrounds = Wc_ttbar_nonallhad, Wc_single_top
data = Wc_data
"""
REGIONS = """
[regions.wc]
sv_mass_edges = -1000, 0, 3000, 6000
"""


def settings(tmp_path, extra="", base=NOMINAL):
    path = tmp_path / "fit.ini"
    path.write_text(base.read_text() + extra)
    return read_settings(path, postprocess_root=tmp_path, output_root=tmp_path / "out")


def test_wc_population(tmp_path):
    without = build_model(settings(tmp_path))
    fit = settings(tmp_path, SAMPLES + REGIONS)
    model = build_model(fit)
    assert fit.wc_regions.pt_bins == ((60, 140), (140, 400))
    assert model.regions[:len(without.regions)] == without.regions
    assert model.samples[:len(without.samples)] == without.samples
    assert len(model.regions) - len(without.regions) == 2 * 2 * 6
    assert {p.population for s in model.mc("wc") for p in s.probes} == {"wc_OS", "wc_SS", "wc_OS_cc", "wc_SS_cc"}
    double = next(s for s in model.samples if s.name == "Wc_OS_cc_jets_pass_pcbt90_60_140")
    directory = "Wc_OS_passPCBTWP90_cc"
    assert double.histograms == (f"pTSplits/{directory}/jet_Wc_SV_mass_pt60to140_{directory}",)
    assert double.probes[0].flavour == "c" and double.signal

    sample = next(s for s in model.samples if s.name == "Wc_SS_c_jets_fail_140_400")
    directory = "Wc_SS_passPCBTWP100_c"
    assert sample.histograms == (f"pTSplits/{directory}/jet_Wc_SV_mass_pt140to400_{directory}",)
    assert not sample.signal
    assert next(s for s in model.samples if s.name == "Wc_OS_c_jets_pass_pcbt90_60_140").signal
    data = next(s for s in model.samples if s.name == "Wc_OS_data_jets_pass_pcbt65_60_140")
    assert data.files == ("Wc_data_run3",)

    blocks = {b["NormFactor"]: b for b in wc_norm_blocks(fit, model)}
    assert sorted(blocks) == sorted(f"{prefix}_{p}" for p in ("60_140", "140_400")
                                    for prefix in ("Norm_Wc_c_OS", "Norm_Wc_c_SS", "Norm_Wc_cc", "Norm_Wc_b", "Norm_Wc_l", "T_Wc"))
    attached = lambda name: blocks[name]["Samples"].split(", ")
    assert all("_OS_c_" in s for s in attached("Norm_Wc_c_OS_60_140")) and len(attached("Norm_Wc_c_OS_60_140")) == 6
    assert {s.split("_")[1] for s in attached("Norm_Wc_b_60_140")} == {"OS", "SS"}
    assert {s.split("_")[1] for s in attached("Norm_Wc_cc_60_140")} == {"OS", "SS"}
    assert all("_cc_" in s for s in attached("Norm_Wc_cc_60_140")) and len(attached("Norm_Wc_cc_60_140")) == 12
    assert len(attached("T_Wc_60_140")) == 20 and not any("fail" in s for s in attached("T_Wc_60_140"))
    assert sum("_cc_" in s for s in attached("T_Wc_60_140")) == 10
    assert blocks["T_Wc_60_140"]["Tau"] == pytest.approx(20.0)
    for name in blocks:
        assert describe_normfactor(name).topology == "wc"


def test_charm_antisf_contains_the_transfer_factor():
    antisf = AntiSF("c", (60, 140), {k: 0.1 for k in TAGGED}, 0.5, {k: f"SFc_{k}" for k in TAGGED})
    expression, parameters = antisf.expression("T_Wc_60_140").split(":")
    assert parameters == ",".join([*(f"SFc_{k}" for k in TAGGED), "T_Wc_60_140"])
    values = {**{f"SFc_{k}": 1.1 for k in TAGGED}, "T_Wc_60_140": 1.2}
    assert eval(expression, {}, values) == pytest.approx((1 - 5 * 0.1 * 1.1 * 1.2) / 0.5)
    assert "T_Wc" not in antisf.expression()


class CountingHistograms:
    """Positive yields that differ between samples, intervals and signs."""

    def integral(self, stem, path):
        value = 1.0 + sum(map(ord, stem + path)) % 97
        return value, value


def test_antisf_of_each_sign_uses_its_own_efficiencies(tmp_path):
    fit = settings(tmp_path, SAMPLES + REGIONS)
    model = build_model(fit)
    histograms = CountingHistograms()
    eff = type("Eff", (), {"antisf": lambda self, f, pt, populations: antisf(fit, model, histograms, populations, f, pt)})()
    blocks = {b["NormFactor"]: b for b in scale_factor_blocks(fit, model, eff)}
    for flavour, component in (("b", ""), ("c", ""), ("c", "_cc"), ("l", "")):
        os_, ss = (blocks[f"AntiSF{flavour}_wc_{sign}{component}_60_140"] for sign in ("OS", "SS"))
        assert os_["Expression"] != ss["Expression"]
        assert all("_OS_" in s and ("_cc_" in s) == bool(component) for s in os_["Samples"].split(", "))
        assert ("T_Wc_60_140" in os_["Expression"]) == (flavour == "c")
    assert blocks["AntiSFc_wc_OS_60_140"]["Expression"] != blocks["AntiSFc_wc_OS_cc_60_140"]["Expression"]
    assert "AntiSFc_wc_60_140" not in blocks


@pytest.mark.parametrize("base", [NOMINAL, REPO / "Fit/settings/mc-mc/combined/tt-ShMix_to_PP8__Z-Sh_to_MG/combined.ini"])
def test_pooled_values_do_not_contain_wc(tmp_path, base):
    extra = SAMPLES + REGIONS
    if "mc-mc" in str(base):
        extra = extra.replace("data = Wc_data", "alternative = Wc_W_jets_MadGraph")
    pooled = []
    for text in ("", extra):
        fit = settings(tmp_path, text, base)
        model, histograms = build_model(fit), CountingHistograms()
        values = []
        for flavour in "bcl":
            for pt in fit.pt_bins:
                a = antisf(fit, model, histograms, fit_populations(fit), flavour, pt)
                values.append((a.efficiencies, a.untagged_efficiency))
                if fit.fit_target == "alt_mc":
                    values.append(truth_sf(fit, model, histograms, flavour, "90", pt))
        pooled.append((fit_populations(fit), values))
    assert pooled[0] == pooled[1]


@pytest.mark.parametrize("extra, message", [
    (SAMPLES, r"needs \[regions.wc\]"),
    (REGIONS, "wc_samples"),
    (SAMPLES + REGIONS + "pt = 60, 400\n", r"consecutive \[binning\] pt bins"),
    (SAMPLES.replace("Wc_single_top", "Wc_ttbar_nonallhad_Herwig") + REGIONS, "Wc_ttbar.* twice"),
    (SAMPLES + REGIONS + "[normalisation.wc]\ntransfer = float\n", "exactly degenerate"),
])
def test_invalid_wc_settings_fail(tmp_path, extra, message):
    with pytest.raises(SettingsError, match=message):
        settings(tmp_path, extra)
