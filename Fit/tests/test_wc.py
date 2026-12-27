"""The optional W+c population: settings, regions, probe identities, NormFactors and the charm AntiSF with T_Wc."""
from pathlib import Path

import pytest

from config_tools.efficiency import AntiSF, fit_populations
from config_tools.model import build_model
from config_tools.normfactor_semantics import describe_normfactor
from config_tools.parameters import wc_norm_blocks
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


def settings(tmp_path, extra=""):
    path = tmp_path / "fit.ini"
    path.write_text(NOMINAL.read_text() + extra)
    return read_settings(path, postprocess_root=tmp_path, output_root=tmp_path / "out")


def test_wc_population(tmp_path):
    without = build_model(settings(tmp_path))
    fit = settings(tmp_path, SAMPLES + REGIONS)
    model = build_model(fit)
    assert fit.wc_regions.pt_bins == ((60, 140), (140, 400))
    assert model.regions[:len(without.regions)] == without.regions
    assert model.samples[:len(without.samples)] == without.samples
    assert len(model.regions) - len(without.regions) == 2 * 2 * 6
    assert fit_populations(fit)[-1] == "wc"

    sample = next(s for s in model.samples if s.name == "Wc_SS_c_jets_fail_140_400")
    directory = "Wc_SS_passPCBTWP100_c"
    assert sample.histograms == (f"pTSplits/{directory}/jet_Wc_SV_mass_pt140to400_{directory}",)
    assert not sample.signal
    assert next(s for s in model.samples if s.name == "Wc_OS_c_jets_pass_pcbt90_60_140").signal
    data = next(s for s in model.samples if s.name == "Wc_OS_data_jets_pass_pcbt65_60_140")
    assert data.files == ("Wc_data_run3",)

    blocks = {b["NormFactor"]: b for b in wc_norm_blocks(fit, model)}
    assert sorted(blocks) == sorted(f"{prefix}_{p}" for p in ("60_140", "140_400")
                                    for prefix in ("Norm_Wc_c_OS", "Norm_Wc_c_SS", "Norm_Wc_b", "Norm_Wc_l", "T_Wc"))
    attached = lambda name: blocks[name]["Samples"].split(", ")
    assert all("_OS_c_" in s for s in attached("Norm_Wc_c_OS_60_140")) and len(attached("Norm_Wc_c_OS_60_140")) == 6
    assert {s.split("_")[1] for s in attached("Norm_Wc_b_60_140")} == {"OS", "SS"}
    assert len(attached("T_Wc_60_140")) == 10 and not any("fail" in s for s in attached("T_Wc_60_140"))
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


@pytest.mark.parametrize("extra, message", [
    (SAMPLES, r"needs \[regions.wc\]"),
    (REGIONS, "wc_samples"),
    (SAMPLES + REGIONS + "pt = 60, 400\n", r"consecutive \[binning\] pt bins"),
    (SAMPLES.replace("Wc_single_top", "Wc_ttbar_nonallhad_Herwig") + REGIONS, "Wc_ttbar.* twice"),
])
def test_invalid_wc_settings_fail(tmp_path, extra, message):
    with pytest.raises(SettingsError, match=message):
        settings(tmp_path, extra)
