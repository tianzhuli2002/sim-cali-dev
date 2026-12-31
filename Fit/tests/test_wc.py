"""The optional W+c population: settings, regions, sample names, NormFactors, the AntiSFs with the transfer factors
and the yields they conserve."""
import random
from pathlib import Path

import pytest

from config_tools.efficiency import AntiSF, antisf, fit_populations, truth_sf
from config_tools.model import WC_POPULATIONS, build_model, wc_component
from config_tools.normfactor_semantics import describe_normfactor
from config_tools.parameters import scale_factor_blocks, wc_norm_blocks, wc_transfers
from config_tools.settings import TAGGED, UNTAGGED, SettingsError, read_settings

REPO = Path(__file__).resolve().parents[2]
NOMINAL = REPO / "Fit/settings/data/combined/tt-PP8__Z-ShxMG/combined.ini"
MCMC = REPO / "Fit/settings/mc-mc/combined/tt-ShMix_to_PP8__Z-Sh_to_MG/combined.ini"
SAMPLES = """
[wc_samples]
nominal = Wc_W_jets_Sherpa_toPythia8
backgrounds = Wc_ttbar_nonallhad, Wc_single_top, Wc_Z_jets_Sherpa, Wc_diboson
data = Wc_data
"""
ALT_SAMPLES = SAMPLES.replace("data = Wc_data",
                              "alternative = Wc_W_jets_Sherpa_toHerwig7\nalternative_ttbar = Wc_ttbar_nonallhad_Herwig")
REGIONS = """
[regions.wc]
pt = 60, 140, 400
"""
PTS = ((60, 140), (140, 400))
LEPTONS = ("el", "mu")
SIGNS = ("OS", "SS")
ZONES = ("SR", "CR")
ALL_PCBT = (*TAGGED, UNTAGGED)


def settings(tmp_path, extra="", base=NOMINAL):
    path = tmp_path / "fit.ini"
    path.write_text(base.read_text() + extra)
    return read_settings(path, postprocess_root=tmp_path, output_root=tmp_path / "out")


class CountingHistograms:
    """Positive yields that differ between samples, intervals, signs, channels and regions."""

    def integral(self, stem, path):
        value = 1.0 + random.Random(stem + path).random() * 100
        return value, value

    def fitted_yield(self, sample):
        return sum(self.integral(stem, path)[0] for stem in sample.files for path in sample.histograms)


def blocks_of(fit, model):
    histograms = CountingHistograms()
    eff = type("Eff", (), {"antisf": lambda self, f, pt, populations: antisf(fit, model, histograms, populations, f, pt)})()
    return scale_factor_blocks(fit, model, eff) + wc_norm_blocks(fit, model, histograms), histograms


def attached(block):
    return block["Samples"].split(", ")


def evaluate(blocks, values):
    """Values of all NormFactors, the dependent ones from their generated expressions."""
    values = dict(values)
    for block in blocks:
        if "Expression" in block and not block["NormFactor"].startswith("SquaredSF"):
            expression, parameters = block["Expression"].split(":")
            values[block["NormFactor"]] = eval(expression, {}, {p: values[p] for p in parameters.split(",")})
    return values


def sample_factors(model, blocks, values):
    """The product of the NormFactors (SFs and AntiSFs included) of every W+c sample."""
    factor = {s.name: 1.0 for s in model.mc("wc")}
    for block in blocks:
        for name in attached(block):
            if name in factor:
                factor[name] *= values[block["NormFactor"]]
    return factor


def test_names_regions_and_samples(tmp_path):
    without = build_model(settings(tmp_path))
    fit = settings(tmp_path, SAMPLES + REGIONS)
    model = build_model(fit)
    w = fit.wc_regions
    assert (w.pt_bins, w.control_region, w.leptons, w.signs) == (PTS, True, ("electron", "muon"), SIGNS)
    assert model.regions[:len(without.regions)] == without.regions
    assert model.samples[:len(without.samples)] == without.samples
    regions = [r for r in model.regions if r.family == "wc"]
    assert len(regions) == 2 * 2 * 2 * 2 * 6
    assert {r.name for r in regions} == {f"WC_{s}_{l}_{z}_PASSPCBT{k}_{lo}_{hi}" for s in SIGNS for l in LEPTONS
                                         for z in ZONES for k in ALL_PCBT for lo, hi in PTS}
    assert len(model.mc("wc")) == 5 * len(regions)
    assert {p.population for s in model.mc("wc") for p in s.probes} == set(WC_POPULATIONS)
    assert len(WC_POPULATIONS) == 2 * 2 * 2 * 3

    for component, title, flavour, suffix in (("cc", "cc", "c", "_cc"), ("p", "prompt", "l", "_p"),
                                              ("b", "b", "b", ""), ("l", "light", "l", "")):
        sample = next(s for s in model.samples if s.name == f"Wc_OS_mu_SR_{title}_jets_pass_pcbt90_60_140")
        directory = f"Wc_OS_mu_SR_passPCBTWP90_{component}"
        assert sample.histograms == (f"pTSplits/{directory}/jet_Wc_SV_mass_pt60to140_{directory}",)
        assert sample.probes[0].flavour == flavour and wc_component(sample) == component
        assert sample.probes[0].population == f"wc_OS_mu_SR{suffix}"
    sample = next(s for s in model.samples if s.name == "Wc_SS_el_CR_c_jets_fail_140_400")
    directory = "Wc_SS_el_CR_passPCBTWP100_c"
    assert sample.histograms == (f"pTSplits/{directory}/jet_Wc_SV_mass_pt140to400_{directory}",)
    assert not sample.signal
    assert next(s for s in model.samples if s.name == "Wc_OS_el_CR_cc_jets_pass_pcbt90_60_140").signal
    data = next(s for s in model.samples if s.name == "Wc_SS_el_CR_data_jets_pass_pcbt65_60_140")
    assert data.files == ("Wc_data_run3",)
    directory = "Wc_SS_el_CR_passPCBTWP65"
    assert data.histograms == (f"pTSplits/{directory}/jet_Wc_SV_mass_pt60to140_{directory}",)
    assert model.mc("wc")[0].files == tuple(f"{s}_run3" for s in (
        "Wc_W_jets_Sherpa_toPythia8", "Wc_ttbar_nonallhad", "Wc_single_top", "Wc_Z_jets_Sherpa", "Wc_diboson"))


def expected_norms(leptons=LEPTONS, signs=SIGNS, control=True):
    names = []
    for lo, hi in PTS:
        t = f"{lo}_{hi}"
        for l in leptons:
            names += [f"Norm_Wc_c_{s}_{l}_{t}" for s in signs] + [f"Norm_Wc_b_{s}_{l}_{t}" for s in signs]
            names += [f"Norm_Wc_cc_{l}_{t}", f"Norm_Wc_l_{l}_{t}"]
            if control:
                names += [f"R_Wc_b_{l}_{t}", f"Norm_Wc_c_CR_{l}_{t}", f"Norm_Wc_l_CR_{l}_{t}"]
        if "mu" in leptons:
            names.append(f"Norm_Wc_p_mu_{t}")
        if len(signs) == 2:
            names += [f"A_Wc_l_{t}"] + [f"bsub_Wc_l_SS_{l}_{t}" for l in leptons]
        names += [f"T_Wc_c_{t}", f"T_Wc_l_{t}"] + [f"T_Wc_b_{k}_{t}" for k in ("90", "85", "77", "70")]
    return sorted(names)


def test_norm_factors(tmp_path):
    fit = settings(tmp_path, SAMPLES + REGIONS)
    model = build_model(fit)
    blocks, _ = blocks_of(fit, model)
    by_name = {b["NormFactor"]: b for b in blocks}
    assert sorted(n for n in by_name if not n.startswith(("SF", "AntiSF", "SquaredSF"))) == expected_norms()
    samples = {s.name: s for s in model.mc("wc")}

    def content(name):
        chosen = [samples[n] for n in attached(by_name[f"{name}_60_140"])]
        assert all(s.region.pt == (60, 140) for s in chosen)
        return {(wc_component(s), s.region.sign, {"electron": "el", "muon": "mu"}[s.region.lepton], s.region.zone,
                 s.probes[0].pcbt) for s in chosen}

    def pick(components, signs=SIGNS, leptons=LEPTONS, zones=ZONES, pcbt=ALL_PCBT):
        return {(c, s, l, z, k) for c in components for s in signs for l in leptons for z in zones for k in pcbt}

    assert content("Norm_Wc_c_OS_el") == pick(["c"], ("OS",), ("el",), ("SR",))
    assert content("Norm_Wc_cc_mu") == pick(["cc"], leptons=("mu",), zones=("SR",))
    assert content("Norm_Wc_b_SS_mu") == pick(["b"], ("SS",), ("mu",))
    assert content("R_Wc_b_el") == pick(["b"], leptons=("el",), zones=("CR",))
    assert content("Norm_Wc_l_el") == pick(["l"], leptons=("el",), zones=("SR",))
    assert content("Norm_Wc_p_mu") == pick(["p"], leptons=("mu",), zones=("SR",))
    assert content("Norm_Wc_c_CR_el") == pick(["c", "cc"], leptons=("el",), zones=("CR",))
    assert content("Norm_Wc_l_CR_mu") == pick(["l", "p"], leptons=("mu",), zones=("CR",))
    assert content("A_Wc_l") == pick(["l"], ("OS",), zones=("SR",))
    assert content("bsub_Wc_l_SS_el") == pick(["l"], ("SS",), ("el",), ("SR",))
    assert content("T_Wc_c") == pick(["c", "cc"], pcbt=TAGGED)
    assert content("T_Wc_l") == pick(["l", "p"], pcbt=TAGGED)
    for k in ("90", "85", "77", "70"):
        assert content(f"T_Wc_b_{k}") == pick(["b"], pcbt=(k,))
    widths = {"Norm_Wc_cc_el": 0.3, "Norm_Wc_p_mu": 0.2, "R_Wc_b_el": 0.05, "Norm_Wc_c_CR_el": 0.2,
              "Norm_Wc_l_CR_el": 0.2, "A_Wc_l": 0.032, "T_Wc_c": 0.05, "T_Wc_b_90": 0.04, "T_Wc_l": 0.1}
    for name, width in widths.items():
        assert by_name[f"{name}_60_140"]["Tau"] == pytest.approx(1 / width), name
    for name in ("Norm_Wc_c_OS_el", "Norm_Wc_b_OS_el", "Norm_Wc_l_el"):
        assert "Tau" not in by_name[f"{name}_60_140"]
    for name, block in by_name.items():
        if "Expression" not in block and name.startswith(("Norm_Wc", "R_Wc", "A_Wc", "T_Wc")):
            assert describe_normfactor(name).topology == "wc"


@pytest.mark.parametrize("extra, leptons, signs, control", [
    ("control_region = false\n", LEPTONS, SIGNS, False),
    ("leptons = electron\n", ("el",), SIGNS, True),
    ("leptons = muon\n", ("mu",), SIGNS, True),
    ("signs = OS\n", LEPTONS, ("OS",), True),
    ("signs = SS\n", LEPTONS, ("SS",), True),
])
def test_reduced_models(tmp_path, extra, leptons, signs, control):
    fit = settings(tmp_path, SAMPLES + REGIONS + extra)
    model = build_model(fit)
    blocks, _ = blocks_of(fit, model)
    assert len([r for r in model.regions if r.family == "wc"]) == 2 * len(signs) * len(leptons) * (1 + control) * 6
    assert sorted(b["NormFactor"] for b in blocks if not b["NormFactor"].startswith(("SF", "AntiSF", "SquaredSF"))) \
        == expected_norms(leptons, signs, control)


def test_default_wc_binning(tmp_path):
    fit = settings(tmp_path, SAMPLES + "[regions.wc]\n")
    assert fit.wc_regions.pt_bins == ((140, 400),) and fit.wc_regions.sv_mass_edges == (-1000, 10000)
    assert {r.binning for r in build_model(fit).regions if r.family == "wc"} == {(-1000, 10000)}


def test_every_antisf_uses_its_own_efficiencies_and_transfers(tmp_path):
    fit = settings(tmp_path, SAMPLES + REGIONS)
    model = build_model(fit)
    blocks, histograms = blocks_of(fit, model)
    by_name = {b["NormFactor"]: b for b in blocks}
    rng = random.Random(3)
    values = evaluate(blocks, {n: rng.uniform(0.8, 1.2) for n, b in by_name.items() if "Expression" not in b})
    checked = 0
    for population in WC_POPULATIONS:
        for flavour in ("b", "c", "l"):
            for pt in PTS:
                mine = [s for s in model.mc("wc") if s.probes[0].population == population
                        and s.probes[0].flavour == flavour and s.region.pt == pt]
                name = f"AntiSF{flavour}_{population}_{pt[0]}_{pt[1]}"
                if not mine:
                    assert name not in by_name
                    continue
                yields = {s.probes[0].pcbt: histograms.fitted_yield(s) for s in mine}
                assert sorted(yields) == sorted(ALL_PCBT)
                total = sum(yields.values())
                transfer = wc_transfers(flavour, pt)
                expected = (1 - sum(yields[k] / total * values[f"SF{flavour}_pcbt{k}_{pt[0]}_{pt[1]}"]
                                    * values.get(transfer.get(k), 1.0) for k in TAGGED)) / (yields[UNTAGGED] / total)
                assert values[name] == pytest.approx(expected), name
                assert attached(by_name[name]) == [s.name for s in mine if s.probes[0].pcbt == UNTAGGED]
                checked += 1
    # per sign, lepton, region and pT bin: b, c, cc, l, p
    assert checked == 2 * 2 * 2 * 2 * 5 == sum(n.startswith("AntiSF") and "_wc_" in n for n in by_name)


@pytest.mark.parametrize("seed", range(5))
def test_yields_are_conserved(tmp_path, seed):
    """Every component, sign, lepton and region at random SFs, T and A_Wc_l, all dependent NormFactors evaluated from
    the generated expressions (rates at 1); the asymmetry conserves only the SR light yield of OS + SS."""
    fit = settings(tmp_path, SAMPLES + REGIONS)
    model = build_model(fit)
    blocks, histograms = blocks_of(fit, model)
    rng = random.Random(seed)
    values = evaluate(blocks, {b["NormFactor"]: rng.uniform(0.8, 1.2)
                               if b["NormFactor"].startswith(("SF", "T_Wc", "A_Wc")) else 1.0
                               for b in blocks if "Expression" not in b})
    factor = sample_factors(model, blocks, values)
    totals = {}
    for s in model.mc("wc"):
        key = (s.region.pt, s.region.sign, s.region.lepton, s.region.zone, wc_component(s))
        nominal = histograms.fitted_yield(s)
        entry = totals.setdefault(key, [0.0, 0.0])
        entry[0] += nominal
        entry[1] += nominal * factor[s.name]
    assert len(totals) == 2 * 2 * 2 * 2 * 5
    for (pt, sign, lepton, zone, component), (nominal, moved) in totals.items():
        if component == "l" and zone == "SR":
            a = values[f"A_Wc_l_{pt[0]}_{pt[1]}"]
            os_nominal = totals[pt, "OS", lepton, zone, component][0]
            assert moved == pytest.approx(a * nominal if sign == "OS" else nominal - (a - 1) * os_nominal)
        else:
            assert moved == pytest.approx(nominal), (pt, sign, lepton, zone, component)


def test_antisf_contains_the_transfer_factors():
    a = AntiSF("b", (60, 140), {k: 0.1 for k in TAGGED}, 0.5, {k: f"SFb_{k}" for k in TAGGED})
    transfer = wc_transfers("b", (60, 140))
    assert "65" not in transfer and transfer["90"] == "T_Wc_b_90_60_140"
    expression, parameters = a.expression(transfer).split(":")
    assert parameters == ",".join([*(f"SFb_{k}" for k in TAGGED), *(transfer[k] for k in ("90", "85", "77", "70"))])
    values = {**{f"SFb_{k}": 1.1 for k in TAGGED}, **{n: 1.2 for n in transfer.values()}}
    assert eval(expression, {}, values) == pytest.approx((1 - 0.1 * 1.1 * (4 * 1.2 + 1)) / 0.5)
    assert "T_Wc" not in a.expression()


def test_antisf_is_constant_only_with_fixed_sf_and_transfers(tmp_path):
    base = tmp_path / "base.ini"
    base.write_text(NOMINAL.read_text().replace("\nb = float\nc = float\n", "\nb = fixed\nc = float\n", 1))
    for extra, constant in (("", False), ("[normalisation.wc]\ntransfer_b = fixed\n", True)):
        fit = settings(tmp_path, SAMPLES + REGIONS + extra, base)
        assert fit.scale_factors["b"].mode == "fixed"
        blocks, _ = blocks_of(fit, build_model(fit))
        block = next(b for b in blocks if b["NormFactor"] == "AntiSFb_wc_OS_mu_SR_60_140")
        assert ("Constant" in block) == constant


@pytest.mark.parametrize("base", [NOMINAL, MCMC])
def test_pooled_values_do_not_contain_wc(tmp_path, base):
    extra = (ALT_SAMPLES if base == MCMC else SAMPLES) + REGIONS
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


def test_pseudodata_have_their_own_ttbar(tmp_path):
    fit = settings(tmp_path, ALT_SAMPLES + REGIONS, MCMC)
    assert fit.wc.observed == ("Wc_W_jets_Sherpa_toHerwig7", "Wc_ttbar_nonallhad_Herwig", "Wc_single_top",
                               "Wc_Z_jets_Sherpa", "Wc_diboson")
    assert fit.wc.prediction[:2] == ("Wc_W_jets_Sherpa_toPythia8", "Wc_ttbar_nonallhad")
    data = next(s for s in build_model(fit).samples if s.name == "Wc_OS_mu_SR_data_jets_fail_60_140")
    assert data.files == tuple(f"{s}_run3" for s in fit.wc.observed)
    with pytest.raises(SettingsError, match="alternative_ttbar is required"):
        settings(tmp_path, ALT_SAMPLES.replace("alternative_ttbar = Wc_ttbar_nonallhad_Herwig", "") + REGIONS, MCMC)


FIVE = """[normalisation.wc]
transfer_c_widths =
    60-140: 3.0, 3.2, 14.2, 7.2, 5.1
    140-400: 4.6, 3.0, 3.0, 6.1, 42.6
"""
ONE = "[normalisation.wc]\ntransfer_c_widths =\n    60-140: 3.8\n    140-400: 3.4\n"
WIDTHS = {FIVE: {(60, 140): (3.0, 3.2, 14.2, 7.2, 5.1), (140, 400): (4.6, 3.0, 3.0, 6.1, 42.6)},
          ONE: {(60, 140): (3.8,), (140, 400): (3.4,)}}


@pytest.mark.parametrize("extra", [FIVE, ONE], ids=["per_interval", "common"])
def test_charm_transfer_widths(tmp_path, extra):
    from config_tools.explain import explain_text

    fit = settings(tmp_path, SAMPLES + REGIONS + extra)
    model = build_model(fit)
    blocks, histograms = blocks_of(fit, model)
    by_name = {b["NormFactor"]: b for b in blocks}
    samples = {s.name: s for s in model.mc("wc")}
    names = []
    for (lo, hi), widths in WIDTHS[extra].items():
        intervals = [(k,) for k in TAGGED] if len(widths) > 1 else [TAGGED]
        for chosen, width in zip(intervals, widths):
            name = f"T_Wc_c_{chosen[0]}_{lo}_{hi}" if len(widths) > 1 else f"T_Wc_c_{lo}_{hi}"
            names.append(name)
            block = by_name[name]
            assert (block["Nominal"], block["Min"], block["Max"]) == (1.0, 0.3, 2.0)
            assert block["Tau"] == pytest.approx(100 / width)
            assert attached(block) == [s.name for s in model.mc("wc") if s.region.pt == (lo, hi)
                                       and wc_component(s) in ("c", "cc") and s.probes[0].pcbt in chosen]
            assert describe_normfactor(name).topology == "wc"
    assert sorted(n for n in by_name if n.startswith("T_Wc_c")) == sorted(names)
    assert "independent between pT bins" in explain_text(fit)

    rng = random.Random(5)
    values = evaluate(blocks, {n: rng.uniform(0.8, 1.2) if n.startswith(("SF", "T_Wc")) else 1.0
                               for n, b in by_name.items() if "Expression" not in b})
    factor = sample_factors(model, blocks, values)
    for name, block in by_name.items():
        if not name.startswith("AntiSFc_wc_"):
            continue
        pt = tuple(int(v) for v in name.split("_")[-2:])
        used = block["Expression"].split(":")[1].split(",")
        assert [n for n in used if n.startswith("T_Wc")] == [n for n in names if n.endswith(f"_{pt[0]}_{pt[1]}")]
    totals = {}
    for s in samples.values():
        if wc_component(s) not in ("c", "cc"):
            continue
        key = (s.region.pt, s.region.sign, s.region.lepton, s.region.zone, wc_component(s))
        entry = totals.setdefault(key, [0.0, 0.0])
        entry[0] += histograms.fitted_yield(s)
        entry[1] += histograms.fitted_yield(s) * factor[s.name]
    assert len(totals) == 2 * 2 * 2 * 2 * 2
    for key, (nominal, moved) in totals.items():
        assert moved == pytest.approx(nominal), key


B_WIDTHS = {(60, 140): (3.8, 3.0, 3.1, 3.2, 0.7), (140, 400): (3.3, 3.4, 3.5, 3.6, 0.5)}
PRIORS = FIVE + """transfer_c_common = gaussian:3%
transfer_b_widths =
    60-140: 3.8, 3.0, 3.1, 3.2, 0.7
    140-400: 3.3, 3.4, 3.5, 3.6, 0.5
"""


def test_bottom_transfer_widths_and_common_charm_factor(tmp_path):
    from config_tools.explain import explain_text

    fit = settings(tmp_path, SAMPLES + REGIONS + PRIORS)
    model = build_model(fit)
    blocks, histograms = blocks_of(fit, model)
    by_name = {b["NormFactor"]: b for b in blocks}
    expected = []
    for (lo, hi), widths in B_WIDTHS.items():
        for k, width in zip(TAGGED, widths):
            expected.append((f"T_Wc_b_{k}_{lo}_{hi}", width, ("b",), (k,), (lo, hi)))
        expected.append((f"TC_Wc_c_{lo}_{hi}", 3.0, ("c", "cc"), TAGGED, (lo, hi)))
    for name, width, components, intervals, pt in expected:
        block = by_name[name]
        assert (block["Nominal"], block["Min"], block["Max"]) == (1.0, 0.3, 2.0)
        assert block["Tau"] == pytest.approx(100 / width), name
        assert attached(block) == [s.name for s in model.mc("wc") if s.region.pt == pt
                                   and wc_component(s) in components and s.probes[0].pcbt in intervals]
        assert describe_normfactor(name).topology == "wc"
    assert sorted(n for n in by_name if n.startswith(("T_Wc_b", "TC_Wc"))) == sorted(e[0] for e in expected)
    assert "T_Wc_b per interval 90-85 ... 65-0" in explain_text(fit)
    assert "TC_Wc_c gaussian:3%" in explain_text(fit)

    rng = random.Random(7)
    values = evaluate(blocks, {n: rng.uniform(0.8, 1.2) if n.startswith(("SF", "T_Wc", "TC_Wc")) else 1.0
                               for n, b in by_name.items() if "Expression" not in b})
    factor = sample_factors(model, blocks, values)
    checked = 0
    for name, block in by_name.items():
        flavour = name[len("AntiSF")] if name.startswith("AntiSF") and "_wc_" in name else None
        if flavour not in ("b", "c"):
            continue
        tag = "_".join(name.split("_")[-2:])
        used = [n for n in block["Expression"].split(":")[1].split(",") if not n.startswith("SF")]
        if flavour == "b":
            assert used == [f"T_Wc_b_{k}_{tag}" for k in TAGGED]
        else:
            assert used == [*(f"T_Wc_c_{k}_{tag}" for k in TAGGED), f"TC_Wc_c_{tag}"]
        population = name[len("AntiSFb_"):-len(tag) - 1]
        mine = [s for s in model.mc("wc") if s.probes[0].population == population
                and s.probes[0].flavour == flavour and f"{s.region.pt[0]}_{s.region.pt[1]}" == tag]
        yields = {s.probes[0].pcbt: histograms.fitted_yield(s) for s in mine}
        total = sum(yields.values())
        common = values[f"TC_Wc_c_{tag}"] if flavour == "c" else 1.0
        tagged = sum(yields[k] / total * values[f"SF{flavour}_pcbt{k}_{tag}"] * values[f"T_Wc_{flavour}_{k}_{tag}"]
                     * common for k in TAGGED)
        assert values[name] == pytest.approx((1 - tagged) / (yields[UNTAGGED] / total)), name
        checked += 1
    # per sign, lepton, region and pT bin: b, c, cc
    assert checked == 2 * 2 * 2 * 2 * 3
    totals = {}
    for s in model.mc("wc"):
        if wc_component(s) not in ("b", "c", "cc"):
            continue
        key = (s.region.pt, s.region.sign, s.region.lepton, s.region.zone, wc_component(s))
        entry = totals.setdefault(key, [0.0, 0.0])
        entry[0] += histograms.fitted_yield(s)
        entry[1] += histograms.fitted_yield(s) * factor[s.name]
    assert len(totals) == 2 * 2 * 2 * 2 * 3
    for key, (nominal, moved) in totals.items():
        assert moved == pytest.approx(nominal), key


@pytest.mark.parametrize("extra, base, message", [
    (SAMPLES + REGIONS + FIVE + "transfer_c = gaussian:5%\n", NOMINAL, "not both"),
    (SAMPLES + REGIONS + FIVE.replace("    140-400", "    40-60"), NOMINAL, "each pT bin"),
    (SAMPLES + REGIONS + FIVE.rsplit("    140-400", 1)[0], NOMINAL, "no widths for the pT bin 140-400"),
    (SAMPLES + REGIONS + FIVE + "    60-140: 3\n", NOMINAL, "each pT bin"),
    (SAMPLES + REGIONS + FIVE.replace(", 5.1", ""), NOMINAL, "5 positive widths"),
    (SAMPLES + REGIONS + FIVE.replace("5.1", "0"), NOMINAL, "5 positive widths"),
    (SAMPLES + REGIONS + FIVE.replace("5.1", "x"), NOMINAL, "widths in %"),
    (SAMPLES + REGIONS + PRIORS + "transfer_b = gaussian:4%\n", NOMINAL, "transfer_b or transfer_b_widths, not both"),
    (SAMPLES + REGIONS + PRIORS.replace(", 0.7", ""), NOMINAL, r"transfer_b_widths.*give 5 positive widths"),
    (SAMPLES + REGIONS + PRIORS.replace("3.3, 3.4, 3.5, 3.6, 0.5", "3.3"), NOMINAL, "5 positive widths"),
    (SAMPLES + REGIONS + PRIORS.replace("0.7", "-0.7"), NOMINAL, "5 positive widths"),
    (SAMPLES + REGIONS + PRIORS.rsplit("    140-400", 1)[0], NOMINAL, "no widths for the pT bin 140-400"),
    (SAMPLES + REGIONS + ONE + "transfer_c_common = gaussian:3%\n", NOMINAL, "needs transfer_c_widths"),
    (SAMPLES + REGIONS + "[normalisation.wc]\ntransfer_c_common = gaussian:3%\n", NOMINAL,
     "needs transfer_c_widths"),
    (SAMPLES + REGIONS + FIVE + "transfer_c_common = float\n", NOMINAL, "choose one of gaussian"),
    (SAMPLES, NOMINAL, r"needs \[regions.wc\]"),
    (REGIONS, NOMINAL, "wc_samples"),
    (SAMPLES + "[regions.wc]\npt = 60, 400\n", NOMINAL, r"consecutive \[binning\] pt bins"),
    # each physical process once, on the nominal and on the pseudo-data side
    (SAMPLES.replace("Wc_single_top", "Wc_ttbar_nonallhad_Herwig") + REGIONS, NOMINAL, r"Wc_ttbar\* twice"),
    (SAMPLES.replace("= Wc_W_jets_Sherpa_toPythia8", "= Wc_ttbar_nonallhad_Sherpa") + REGIONS, NOMINAL,
     r"Wc_ttbar\* twice"),
    (ALT_SAMPLES.replace("= Wc_W_jets_Sherpa_toHerwig7", "= Wc_ttbar_nonallhad_Sherpa") + REGIONS, MCMC,
     r"Wc_ttbar\* twice"),
    (SAMPLES.replace("Wc_single_top", "Wc_W_jets_MadGraph") + REGIONS, NOMINAL, "unknown"),
    (SAMPLES + "alternative_ttbar = Wc_ttbar_nonallhad\n" + REGIONS, NOMINAL, "alternative_ttbar"),
    (SAMPLES + REGIONS + "[normalisation.wc]\ntransfer_c = float\n", NOMINAL, "exactly degenerate"),
    (SAMPLES + REGIONS + "[normalisation.wc]\ntransfer_b = float\n", NOMINAL, "exactly degenerate"),
    (SAMPLES + REGIONS + "[normalisation.wc]\ntransfer_l = float\n", NOMINAL, "exactly degenerate"),
    (SAMPLES + REGIONS + "[normalisation.wc]\ntransfer_centre = 1.06\n", NOMINAL, "transfer_centre"),
    (SAMPLES + REGIONS + "control_region = false\n[normalisation.wc]\ncharm_control = float\n", NOMINAL,
     "charm_control"),
    (SAMPLES + REGIONS + "leptons = electron\n[normalisation.wc]\nprompt_muon = float\n", NOMINAL, "prompt_muon"),
    (SAMPLES + REGIONS + "leptons = tau\n", NOMINAL, "leptons"),
    (SAMPLES + "[regions.wc]\nsv_mass_edges = 0, 10000\n", NOMINAL, "must start at -1000"),
])
def test_invalid_wc_settings_fail(tmp_path, extra, base, message):
    with pytest.raises(SettingsError, match=message):
        settings(tmp_path, extra, base)


@pytest.mark.parametrize("path, combined", [
    ("data/wc/W-ShxPP8/wc.ini", False),
    ("data/combined/tt-PP8__Z-ShxMG__Wc/combined.ini", True),
    ("mc-mc/combined/tt-PP8_to_PH7__Z-ShxMG__Wc/combined.ini", True),
    ("mc-mc/combined/tt-PP8_to_Sh__Z-ShxMG__Wc/combined.ini", True),
])
def test_maintained_wc_settings(tmp_path, path, combined):
    from config_tools.explain import explain_text

    fit = read_settings(REPO / "Fit/settings" / path, postprocess_root=tmp_path, output_root=tmp_path / "out")
    text = explain_text(fit)
    assert "W+c (jet with a soft muon), OS, SS x electron, muon x signal and bottom control region" in text
    regions = build_model(fit).regions
    if combined:                                    # 20-140 GeV, one transfer factor per tagged interval, correct-pair scale K_W
        assert [w.sigma for w in fit.norms.wc_transfer_c_widths[20, 40]] == pytest.approx([.03, .032, .142, .072, .14])
        assert fit.norms.wc_transfer_b_widths[60, 140][-1].sigma == pytest.approx(.05)
        assert fit.wprobe.mass_edges
    else:
        assert "T_Wc_c gaussian:5%" in text
    assert len([r for r in regions if r.family == "wc"]) == (144 if combined else 48)
    assert (len(regions) > 48) == combined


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


def test_small_negative_wc_yields_are_zero_and_large_ones_fail(monkeypatch):
    from types import SimpleNamespace

    from config_tools import efficiency

    monkeypatch.setattr(efficiency, "sf_parameter", lambda settings, flavour, k, pt: f"SF{flavour}_{k}")
    def factor(value, populations):
        counts = {k: (10.0, 1.0) for k in efficiency.PCBT} | {"65": (value, 0.01)}
        monkeypatch.setattr(efficiency, "tagging_counts", lambda *args, **kwargs: counts)
        return efficiency.antisf(SimpleNamespace(), None, None, populations, "l", (140, 400))
    population = (efficiency.WC_POPULATIONS[0],)
    assert factor(-0.04, population).efficiencies["65"] == 0.0
    for value, populations in ((-0.5, population), (-0.04, ("zll",))):
        with pytest.raises(RuntimeError, match="invalid l tagging yields"):
            factor(value, populations)
