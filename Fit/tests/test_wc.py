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
pt = 60, 140, 400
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

    blocks = {b["NormFactor"]: b for b in wc_norm_blocks(fit, model, CountingHistograms())}
    assert sorted(blocks) == sorted(f"{prefix}_{p}" for p in ("60_140", "140_400")
                                    for prefix in ("Norm_Wc_c_OS", "Norm_Wc_c_SS", "Norm_Wc_cc", "Norm_Wc_b_OS",
                                                   "Norm_Wc_b_SS", "Norm_Wc_l", "A_Wc_l", "bsub_Wc_l_SS", "T_Wc"))
    attached = lambda name: blocks[name]["Samples"].split(", ")
    assert all("_OS_c_" in s for s in attached("Norm_Wc_c_OS_60_140")) and len(attached("Norm_Wc_c_OS_60_140")) == 6
    for sign in ("OS", "SS"):
        names = attached(f"Norm_Wc_b_{sign}_60_140")
        assert len(names) == 6 and all(s.startswith(f"Wc_{sign}_b_") for s in names)
    assert {s.split("_")[1] for s in attached("Norm_Wc_l_60_140")} == {"OS", "SS"}
    assert len(attached("A_Wc_l_60_140")) == 6 and all(s.startswith("Wc_OS_light_") for s in attached("A_Wc_l_60_140"))
    assert len(attached("bsub_Wc_l_SS_60_140")) == 6
    assert all(s.startswith("Wc_SS_light_") for s in attached("bsub_Wc_l_SS_60_140"))
    assert blocks["Norm_Wc_cc_60_140"]["Tau"] == pytest.approx(1 / 0.3)
    assert blocks["A_Wc_l_60_140"]["Tau"] == pytest.approx(1 / 0.032)
    assert {s.split("_")[1] for s in attached("Norm_Wc_cc_60_140")} == {"OS", "SS"}
    assert all("_cc_" in s for s in attached("Norm_Wc_cc_60_140")) and len(attached("Norm_Wc_cc_60_140")) == 12
    assert len(attached("T_Wc_60_140")) == 20 and not any("fail" in s for s in attached("T_Wc_60_140"))
    assert sum("_cc_" in s for s in attached("T_Wc_60_140")) == 10
    assert blocks["T_Wc_60_140"]["Tau"] == pytest.approx(1 / 0.038) and blocks["T_Wc_60_140"]["Nominal"] == 1
    for name, block in blocks.items():
        if "Expression" not in block:
            assert describe_normfactor(name).topology == "wc"


def test_default_wc_binning(tmp_path):
    fit = settings(tmp_path, SAMPLES + "[regions.wc]\n")
    assert fit.wc_regions.pt_bins == ((140, 400),) and fit.wc_regions.sv_mass_edges == (-1000, 10000)
    assert {r.binning for r in build_model(fit).regions if r.family == "wc"} == {(-1000, 10000)}


def test_transfer_centre(tmp_path):
    extra = SAMPLES + REGIONS + "[normalisation.wc]\ntransfer_centre = 1.06, 1.02\n"
    fit = settings(tmp_path, extra)
    blocks = {b["NormFactor"]: b for b in wc_norm_blocks(fit, build_model(fit), CountingHistograms())}
    for name, centre in (("T_Wc_60_140", 1.06), ("T_Wc_140_400", 1.02)):
        assert blocks[name]["Nominal"] == centre
        assert 1 / blocks[name]["Tau"] == pytest.approx(0.038 * centre)     # TREx: Gaussian(Nominal, 1/Tau)
    fit = settings(tmp_path, extra + "transfer = fixed\n")
    block = next(b for b in wc_norm_blocks(fit, build_model(fit), CountingHistograms())
                 if b["NormFactor"] == "T_Wc_60_140")
    assert block["Constant"] and block["Nominal"] == 1.06


def test_light_asymmetry_conserves_the_yields(tmp_path):
    """Every component and sign: the yield at arbitrary NFs and SFs, evaluated from the generated expressions."""
    fit = settings(tmp_path, SAMPLES + REGIONS)
    model = build_model(fit)
    histograms = CountingHistograms()
    eff = type("Eff", (), {"antisf": lambda self, f, pt, populations: antisf(fit, model, histograms, populations, f, pt)})()
    blocks = scale_factor_blocks(fit, model, eff) + wc_norm_blocks(fit, model, histograms)
    values = {}
    for i, block in enumerate(blocks):
        if "Expression" not in block:
            values[block["NormFactor"]] = 1.0 if block["NormFactor"].startswith(("Norm_", "T_Wc")) else 1 + 0.001 * (i % 7)
    values.update({"A_Wc_l_60_140": 1.07, "A_Wc_l_140_400": 0.94, "T_Wc_60_140": 1.06})
    for block in blocks:
        if "Expression" in block and not block["NormFactor"].startswith("SquaredSF"):
            expression, parameters = block["Expression"].split(":")
            values[block["NormFactor"]] = eval(expression, {}, {p: values[p] for p in parameters.split(",")})
    factor = {s.name: 1.0 for s in model.mc("wc")}
    for block in blocks:
        for name in block["Samples"].split(", "):
            if name in factor:
                factor[name] *= values[block["NormFactor"]]
    totals = {}                                       # (pT, sign, component) -> [nominal, moved]
    for sample in model.mc("wc"):
        component = (sample.probes[0].flavour, sample.probes[0].population.endswith("_cc"))
        nominal = histograms.fitted_yield(sample)
        entry = totals.setdefault((sample.region.pt, sample.region.sign, component), [0.0, 0.0])
        entry[0] += nominal
        entry[1] += nominal * factor[sample.name]
    assert len(totals) == 2 * 2 * 4
    light = ("l", False)
    for (pt, sign, component), (nominal, moved) in totals.items():
        if component == light:
            a = values[f"A_Wc_l_{pt[0]}_{pt[1]}"]
            if sign == "OS":
                assert moved == pytest.approx(a * nominal)
            else:
                assert moved == pytest.approx(nominal - (a - 1) * totals[pt, "OS", light][0])
        else:
            assert moved == pytest.approx(nominal)
    for pt in fit.wc_regions.pt_bins:
        assert sum(totals[pt, s, light][1] for s in ("OS", "SS")) == pytest.approx(
            sum(totals[pt, s, light][0] for s in ("OS", "SS")))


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

    def fitted_yield(self, sample):
        return sum(self.integral(stem, path)[0] for stem in sample.files for path in sample.histograms)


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
    (SAMPLES + "[regions.wc]\npt = 60, 400\n", r"consecutive \[binning\] pt bins"),
    (SAMPLES.replace("Wc_single_top", "Wc_ttbar_nonallhad_Herwig") + REGIONS, "Wc_ttbar.* twice"),
    (SAMPLES + REGIONS + "[normalisation.wc]\ntransfer = float\n", "exactly degenerate"),
    (SAMPLES + REGIONS + "[normalisation.wc]\ntransfer = fixed:1.1\n", "transfer_centre"),
    (SAMPLES + REGIONS + "[normalisation.wc]\ntransfer_centre = 1.06\n", "per W\\+c pT bin"),
    (SAMPLES + "[regions.wc]\nsv_mass_edges = 0, 10000\n", "must start at -1000"),
])
def test_invalid_wc_settings_fail(tmp_path, extra, message):
    with pytest.raises(SettingsError, match=message):
        settings(tmp_path, extra)


def test_wc_projection_keeps_the_sv_mass_overflow(monkeypatch):
    """The Postprocess projection on a parent with the SV-mass edges of the frame: a jet above 10 GeV stays."""
    import array

    ROOT = pytest.importorskip("ROOT")

    monkeypatch.syspath_prepend(str(REPO / "Postprocess"))
    from projections.wc import _projection

    edges = array.array("d", [-1000, 0, 3000, 6000, 10000])
    parent = ROOT.THnSparseD("parent", "", 1, array.array("i", [4]))
    parent.SetBinEdges(0, edges)
    parent.Sumw2()
    for mass, weight in ((-1000, 1.0), (7000, 2.0), (25000, 3.0)):
        parent.Fill(array.array("d", [mass]), weight)
    histogram = _projection(parent)
    assert [histogram.GetBinContent(i) for i in range(6)] == [0, 1, 0, 0, 5, 0]
    assert histogram.GetBinError(4) == pytest.approx(13**0.5)
