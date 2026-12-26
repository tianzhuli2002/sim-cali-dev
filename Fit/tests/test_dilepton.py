"""The optional tt dilepton population: settings, regions, probe identities, NormFactors and the Postprocess entries."""
from pathlib import Path
import sys
from types import SimpleNamespace

import pytest

from config_tools.efficiency import fit_populations
from config_tools.model import build_model
from config_tools.normfactor_semantics import describe_normfactor
from config_tools.parameters import dilepton_norm_blocks, scale_factor_blocks
from config_tools.settings import SettingsError, read_settings

REPO = Path(__file__).resolve().parents[2]
NOMINAL = REPO / "Fit/settings/data/combined/tt-PP8__Z-ShxMG/combined.ini"
SAMPLES = """
[dilepton_samples]
nominal = Dilepton_ttbar_nonallhad
backgrounds = Dilepton_single_top, Dilepton_Z_jets_Sherpa, Dilepton_diboson
data = Dilepton_data
"""
REGIONS = """
[regions.dilepton]
sv_mass_edges = -1000, 0, 2000, 6000
mlb_edges = 0, 150, inf
"""
NORMS = """
[normalisation.dilepton]
bottom = float
bottom_pt_bins = 20, 60, 140, 400
charm = gaussian:20%
light = float
"""


def settings(tmp_path, extra="", text=None):
    path = tmp_path / "fit.ini"
    path.write_text((text or NOMINAL.read_text()) + extra)
    return read_settings(path, postprocess_root=tmp_path, output_root=tmp_path / "out")


def test_dilepton_is_added_after_the_other_populations(tmp_path):
    without = build_model(settings(tmp_path))
    fit = settings(tmp_path, SAMPLES + REGIONS + NORMS)
    model = build_model(fit)
    assert not settings(tmp_path).has_dilepton and fit.has_dilepton
    assert model.regions[:len(without.regions)] == without.regions
    assert model.samples[:len(without.samples)] == without.samples
    added = model.regions[len(without.regions):]
    assert len(added) == 4 * (5 + 2) and {r.family for r in added} == {"dilepton"}
    assert [r.name for r in added[4:7]] == ["DILEPTON_PASSPCBT65_20_40", "DILEPTON_SPLIT_PCBT100_mLB_0_150_20_40",
                                           "DILEPTON_SPLIT_PCBT100_mLB_150_inf_20_40"]
    assert {p.population for s in model.mc("dilepton") for p in s.probes} == {"dilepton"}
    assert fit_populations(fit)[-1] == "dilepton"

    sample = next(s for s in model.samples if s.name == "Dilepton_b_jets_fail_split_mLB_150_inf_20_40")
    assert sample.signal and sample.files[0] == "Dilepton_ttbar_nonallhad_run3"
    directory = "Dilepton_passPCBTWP100_b"
    assert sample.histograms == (f"pTSplits/{directory}/jet_dilepton_SV_mass_pt20to40_mLB_150toinf_{directory}",)
    data = next(s for s in model.samples if s.name == "Dilepton_data_jets_pass_pcbt90_20_40")
    assert data.files == ("Dilepton_data_run3",)
    assert data.histograms == ("pTSplits/Dilepton_passPCBTWP90/jet_dilepton_SV_mass_pt20to40_Dilepton_passPCBTWP90",)


def test_dilepton_normfactors(tmp_path):
    fit = settings(tmp_path, SAMPLES + REGIONS + NORMS)
    model = build_model(fit)
    names = {s.name for s in model.mc("dilepton")}
    norms = {b["NormFactor"]: b for b in dilepton_norm_blocks(fit, model)}
    assert sorted(norms) == sorted([f"Norm_Dilepton_b_{p}" for p in ("20_60", "60_140", "140_400")]
                                   + [f"Norm_Dilepton_{f}_{p}" for f in "cl" for p in ("20_40", "40_60", "60_140", "140_400")])
    assert norms["Norm_Dilepton_c_20_40"]["Tau"] == pytest.approx(5.0)
    assert set(norms["Norm_Dilepton_b_20_60"]["Samples"].split(", ")) <= names
    for name in norms:
        assert describe_normfactor(name).topology == "dilepton"

    stub = SimpleNamespace(antisf=lambda flavour, pt, populations: SimpleNamespace(expression=lambda: "x"))
    blocks = {b["NormFactor"]: b for b in scale_factor_blocks(fit, model, stub)}
    assert set(blocks["AntiSFb_dilepton_20_40"]["Samples"].split(", ")) == {
        "Dilepton_b_jets_fail_split_mLB_0_150_20_40", "Dilepton_b_jets_fail_split_mLB_150_inf_20_40"}
    assert "Dilepton_b_jets_pass_pcbt90_20_40" in blocks["SFb_pcbt90_20_40"]["Samples"].split(", ")


@pytest.mark.parametrize("extra, message", [
    (SAMPLES, r"needs \[regions.dilepton\]"),
    (NORMS, r"needs \[regions.dilepton\]"),
    (REGIONS, "dilepton_samples"),
    (SAMPLES + REGIONS.replace("0, 150, inf", "0, 100, inf"), "only at 150 GeV"),
    (SAMPLES.replace("Dilepton_ttbar_nonallhad\n", "ttbar_nonallhad\n") + REGIONS, "nominal = ttbar_nonallhad"),
])
def test_incomplete_dilepton_settings_fail(tmp_path, extra, message):
    with pytest.raises(SettingsError, match=message):
        settings(tmp_path, extra)


def test_dilepton_needs_a_ttbar_topology(tmp_path):
    text = (REPO / "Fit/settings/data/zll/Z-ShxMG/zll.ini").read_text()
    with pytest.raises(SettingsError, match="needs topology = ttbar or combined"):
        settings(tmp_path, SAMPLES + REGIONS, text)


def test_postprocess_configuration_has_dilepton():
    sys.path.insert(0, str(REPO / "Postprocess"))
    from production.context import load_context

    config = REPO / "Postprocess/configs/postprocess.yml"
    merged = load_context(config, required_job="merge", required_topology="dilepton").merge_output_names("dilepton")
    split = load_context(config, required_job="split", required_topology="dilepton")
    assert "Dilepton_ttbar_nonallhad_run3.root" in merged and len(merged) == 6
    assert split.split_is_data("dilepton", "Dilepton_data_run3.root")
    assert split.binning("calibration_pt") == (20, 40, 60, 140, 400)
