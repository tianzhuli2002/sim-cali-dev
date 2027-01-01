"""TREx NormFactor blocks of the calibration, attached by probe identity.

Four kinds of parameter enter the likelihood:

* physical SFs `SF<f>_pcbt<k>_<pt>`, one per flavour, pT bin and tagged PCBT interval, shared by every probe with that
  identity (a W pair with two equal probes gets the squared SF);
* AntiSFs `AntiSF<f>_<population>_<pt>` of the 100-90 probes, derived per response population from the nominal
  efficiencies of its own fitted templates (efficiency.AntiSF);
* yield normalisations (NFs) of the bLep flavours, the W flavour pairs, the Z flavours, the dilepton flavours and the
  W+c components (with the transfer factors T_Wc_c[_<interval>], TC_Wc_c, T_Wc_b_<interval>, T_Wc_l of the tagged W+c
  jets);
* conditional responses inside one PCBT parent: the bottom D_b response and the light bLep m_lb tilt;
* the scale K_W of the correct W pairs (ll, lc, cl), compensated by the wrong pairs of the same pT cell;
* the constrained transfer factors T_tt_l (loose light SFs of ttbar) and T_W_b (loose bottom SFs of the W pairs),
  which also enter the AntiSFs of the same populations.

Tau probes ([response.tau]) have no SF and no AntiSF; every other factor of their sample stays.
"""

from __future__ import annotations

from collections import defaultdict

from .efficiency import is_tied, sf_name
from .model import BLEP_DB_CHILDREN, WC_LEPTONS, WC_POPULATIONS, ZLL_DB_CHILDREN, Model, w_cells, wc_component
from .settings import FLAVOURS, LOOSE, TAGGED, UNTAGGED, Policy, Settings

EXPRESSION_RANGE = {"Nominal": 1.0, "Min": 0.0, "Max": 1000.0}
BLEP_FLAVOUR = {"bottom": "b", "charm": "c", "light": "l"}


def _intervals(edges):
    return list(zip(edges, edges[1:]))


def _inside(pt, group):
    return group[0] <= pt[0] and pt[1] <= group[1]


def _join(names):
    return ", ".join(dict.fromkeys(names))


def _norm(name, samples, policy: Policy, bounds, centre=1.0) -> dict:
    """A yield NF: floating (optionally Gaussian-constrained) or fixed. `centre` is its nominal value and the centre
    of the constraint, whose width is relative to it (a fixed NF is at policy.value x centre)."""
    if not samples:
        raise RuntimeError(f"{name} attaches to no sample")
    low, high = bounds
    if policy.mode == "fixed":
        value = policy.value * centre
        block = {"NormFactor": name, "Nominal": value, "Min": min(low, value),
                 "Max": max(high, value), "Samples": _join(samples), "Constant": True}
    else:
        block = {"NormFactor": name, "Nominal": centre, "Min": low, "Max": high, "Samples": _join(samples)}
        if policy.mode == "gaussian":
            block["Tau"] = float(policy.tau) / centre
    return block


def _factor(name, samples, *, expression=None, policy=None, bounds=(0.3, 3.0)) -> dict:
    """A conditional-response factor: a free parameter, or a dependent expression."""
    if not samples:
        raise RuntimeError(f"{name} attaches to no sample")
    block = {"NormFactor": name}
    block.update(EXPRESSION_RANGE if expression else {"Nominal": 1.0, "Min": bounds[0], "Max": bounds[1]})
    if expression:
        block["Expression"] = expression
    block["Samples"] = _join(samples)
    if policy is not None and policy.mode == "gaussian":
        block["Tau"] = f"{policy.tau:.10g}"
    return block


WC_BOTTOM_TRANSFERS = ("90", "85", "77", "70")   # without transfer_b_widths: none for 65-0


def wc_transfers(flavour, pt, c_widths=None, b_widths=None) -> dict:
    """{tagged interval: transfer factor} of the W+c jets of one truth flavour (c: single and double charm; l: light
    and prompt) in one pT bin. `c_widths`: the transfer_c_widths of the settings; five widths in a pT bin give charm one
    factor per interval. `b_widths`: the transfer_b_widths; with them bottom has a factor in 65-0 too."""
    tag = f"{pt[0]}_{pt[1]}"
    if flavour == "b":
        return {k: f"T_Wc_b_{k}_{tag}" for k in (TAGGED if b_widths else WC_BOTTOM_TRANSFERS)}
    if flavour == "c" and c_widths and len(c_widths[pt]) == len(TAGGED):
        return {k: f"T_Wc_c_{k}_{tag}" for k in TAGGED}
    return {k: f"T_Wc_{flavour}_{tag}" for k in TAGGED}


# --- transfer factors of the loose SFs in ttbar ---------------------------------------------------------------------


LOOSE_TRANSFER_BOUNDS = (0.3, 3.0)
TRANSFER_FAMILY = {"w1": "wprobe", "w2": "wprobe"}       # response population -> region family


def transfer_name(settings, flavour, population, pt):
    """The transfer factor on the loose SFs of this flavour in this population, or None."""
    transfer, name = {"l": (settings.ttbar_light, "T_tt_l"), "b": (settings.wprobe_bottom, "T_W_b")}.get(
        flavour, (None, None))
    if transfer is None or TRANSFER_FAMILY.get(population, population) not in transfer.regions:
        return None
    return f"{name}_{pt[0]}_{pt[1]}"


def loose_transfer_blocks(settings, model) -> list[dict]:
    """T_tt_l and T_W_b, one per pT bin with a gaussian constraint, on every loose tagged probe of their populations.
    A sample with two such probes of one pT bin takes the square."""
    single, squared = defaultdict(list), defaultdict(list)
    for sample in model.mc():
        names = [transfer_name(settings, p.flavour, p.population, p.pt) for p in sample.probes
                 if not p.tau and p.pcbt in LOOSE]
        for name in dict.fromkeys(filter(None, names)):
            (squared if names.count(name) == 2 else single)[name].append(sample.name)
    low, high = LOOSE_TRANSFER_BOUNDS
    blocks = []
    for transfer, stem in ((settings.ttbar_light, "T_tt_l"), (settings.wprobe_bottom, "T_W_b")):
        if transfer is None:
            continue
        for pt in settings.pt_bins:
            name = f"{stem}_{pt[0]}_{pt[1]}"
            blocks.append(_norm(name, single[name], transfer.widths[pt], LOOSE_TRANSFER_BOUNDS))
            if squared[name]:
                blocks.append({"NormFactor": f"Squared{name}", "Nominal": 1, "Min": 0.01, "Max": 9.0,
                               "Expression": f"{name}*{name}: {name}[1,{low},{high}]",
                               "Samples": _join(squared[name])})
    return blocks


# --- scale factors and AntiSFs -------------------------------------------------------------------------------------


def _fixed_sf_value(settings, flavour, pcbt, pt, eff):
    policy = settings.scale_factors[flavour]
    if flavour == "l" and pcbt == "65" and settings.light_65 is not None and settings.light_65.mode == "fixed":
        return settings.light_65.value
    if policy.mode == "fixed":
        return policy.value
    if policy.mode == "cdi":
        from config_tools.cdi import cdi_sf
        return cdi_sf(settings, flavour, pcbt, pt)[0]
    if policy.mode == "truth":
        return eff.truth(flavour, pcbt, pt).ratio
    return None


def scale_factor_blocks(settings: Settings, model: Model, eff) -> list[dict]:
    low, high = settings.sf_bounds
    single, squared, untagged = defaultdict(list), defaultdict(list), defaultdict(list)
    # A tied light 65-0 probe takes the 70-65 parameter: key every tagged probe by the parameter it multiplies.
    parameter = lambda p: (p.flavour, p.pt, "70" if is_tied(settings, p.flavour, p.pcbt) else p.pcbt)
    for sample in model.mc():
        probes = [p for p in sample.probes if not p.tau]          # a tau leg has no SF and no AntiSF
        tagged = [parameter(p) for p in probes if p.pcbt != UNTAGGED]
        if len(tagged) == 2 and tagged[0] == tagged[1]:
            squared[tagged[0]].append(sample.name)
        else:
            for key in dict.fromkeys(tagged):
                single[key].append(sample.name)
        for p in probes:
            if p.pcbt == UNTAGGED:
                untagged[(p.flavour, p.pt, p.population)].append(sample.name)

    blocks = []
    for pt in settings.pt_bins:
        for f in FLAVOURS:
            for k in TAGGED:
                if is_tied(settings, f, k):
                    if single[(f, pt, k)] or squared[(f, pt, k)]:
                        raise RuntimeError(f"tied {sf_name(f, k, pt)} still has its own samples")
                    continue
                block = {"NormFactor": sf_name(f, k, pt), "Nominal": 1, "Min": low, "Max": high,
                         "Samples": _join(single[(f, pt, k)])}
                policy = settings.scale_factors[f]
                value = _fixed_sf_value(settings, f, k, pt, eff)
                if value is not None:
                    block.update({"Nominal": float(f"{float(value):.6g}"), "Constant": "TRUE"})
                elif policy.mode == "gaussian":
                    block["Tau"] = policy.tau
                if not single[(f, pt, k)]:
                    raise RuntimeError(f"{block['NormFactor']} attaches to no sample")
                blocks.append(block)
    for pt in settings.pt_bins:
        for f in FLAVOURS:
            # As established, an AntiSF of CDI-fixed or fixed SFs is marked Constant (one of truth-fixed SFs is not).
            constant = settings.scale_factors[f].mode in ("cdi", "fixed")
            for population in ("blep", "zll", "w1", "w2", "dilepton", *WC_POPULATIONS):
                samples = untagged.get((f, pt, population))
                if not samples:
                    continue
                block = {"NormFactor": f"AntiSF{f}_{population}_{pt[0]}_{pt[1]}", "Nominal": 1, "Min": low,
                         "Max": high, "Samples": _join(samples)}
                wc = population.startswith("wc_")                       # T_Wc_* are common to sign, lepton, region
                factor = eff.antisf(f, pt, (population,))
                loose = transfer_name(settings, f, population, pt)
                if wc:
                    transfer = wc_transfers(f, pt, settings.norms.wc_transfer_c_widths,
                                            settings.norms.wc_transfer_b_widths)
                    common = (f"TC_Wc_c_{pt[0]}_{pt[1]}"
                              if f == "c" and "transfer_c_common" in settings.norms.wc else None)
                    block["Expression"] = factor.expression(transfer, common)
                else:
                    block["Expression"] = (factor.expression({k: loose for k in LOOSE}) if loose
                                           else factor.expression())
                if constant and not loose and not (wc and settings.norms.wc[f"transfer_{f}"].mode != "fixed"):
                    block.pop("Nominal")
                    block["Constant"] = "TRUE"
                blocks.append(block)
    for pt in settings.pt_bins:
        for f in FLAVOURS:
            for k in TAGGED:
                if squared.get((f, pt, k)):
                    name = sf_name(f, k, pt)
                    blocks.append({"NormFactor": f"SquaredSF{f}_pcbt{k}_{pt[0]}_{pt[1]}", "Nominal": 1,
                                   "Min": 0.01, "Max": 9.0,
                                   "Expression": f"{name}*{name}: {name}[1,{low},{high}]",
                                   "Samples": _join(squared[(f, pt, k)])})
    return blocks


# --- yield normalisations ------------------------------------------------------------------------------------------


def wprobe_norm_blocks(settings: Settings, model: Model) -> list[dict]:
    norms, bounds = settings.norms.wprobe, settings.norms.bounds["wprobe"]
    by_cell = defaultdict(list)                     # (lepton, pair, W1 pT, W2 pT) -> sample names
    for sample in model.mc("wprobe"):
        by_cell[(sample.region.lepton, sample.flavours, *sample.region.pt)].append(sample.name)
    cells = w_cells(settings)
    tag = lambda w1, w2: f"{w1[0]}_{w1[1]}_{w2[0]}_{w2[1]}"
    pick = lambda lepton, pairs, selected=cells: [n for w1, w2 in selected for pair in pairs
                                                  for n in by_cell[(lepton, pair, w1, w2)]]
    blocks = []
    for lepton in settings.wprobe.leptons:          # every lepton channel has its own rates
        w = {"muon": "Norm_W", "electron": "Norm_We"}[lepton]
        for w1, w2 in cells:
            blocks.append(_norm(f"{w}_lcl_{tag(w1, w2)}", pick(lepton, ("ll", "lc", "cl"), [(w1, w2)]), norms["lcl"], bounds))
            for pair in ("lb", "bl"):
                blocks.append(_norm(f"{w}_{pair}_{tag(w1, w2)}", pick(lepton, (pair,), [(w1, w2)]), norms[pair], bounds))
        if "bb" in norms:
            blocks.append(_norm(f"{w}_bb", pick(lepton, ("bb",)), norms["bb"], bounds))
        if "cb" in norms:
            blocks.append(_norm(f"{w}_cb", pick(lepton, ("cb", "bc")), norms["cb"], bounds))
    if "charm" in norms:                            # a property of the W pairs: common to the lepton channels
        for lead in dict.fromkeys(w1 for w1, _ in cells):
            for pair in ("cl", "lc"):
                names = [n for lepton in settings.wprobe.leptons for n in pick(lepton, (pair,), [c for c in cells if c[0] == lead])]
                blocks.append(_norm(f"Norm_W_charm_{pair}_{lead[0]}_{lead[1]}", names, norms["charm"], bounds))
    return blocks


def _flavour_norms(model, family, groups, bounds):
    """Flavour NFs over pT groups; groups: [(name prefix, flavours, Norm)]."""
    samples = model.mc(family)
    blocks = []
    for prefix, flavours, norm in groups:
        for group in _intervals(norm.pt_edges):
            attached = [s.name for s in samples if s.probes[0].flavour in flavours and _inside(s.region.pt, group)]
            blocks.append(_norm(f"{prefix}_{group[0]}_{group[1]}", attached, norm.policy, bounds))
    return blocks


def blep_norm_blocks(settings, model):
    norms = settings.norms.blep
    groups = [(f"Norm_bLep_{BLEP_FLAVOUR[key]}", BLEP_FLAVOUR[key], norms[key]) for key in ("bottom", "charm", "light")]
    return _flavour_norms(model, "blep", groups, settings.norms.bounds["blep"])


def zll_norm_blocks(settings, model):
    norms = settings.norms.zll
    groups = [("Norm_Zll_l", "l", norms["light"]), ("Norm_Zll_c", "c", norms["charm"]),
              ("Norm_Zll_b", "b", norms["bottom"])]
    return _flavour_norms(model, "zll", groups, settings.norms.bounds["zll"])


def dilepton_norm_blocks(settings, model):
    norms = settings.norms.dilepton
    groups = [(f"Norm_Dilepton_{BLEP_FLAVOUR[key]}", BLEP_FLAVOUR[key], norms[key])
              for key in ("bottom", "charm", "light")]
    return _flavour_norms(model, "dilepton", groups, settings.norms.bounds["dilepton"])


def wc_norm_blocks(settings, model, histograms):
    """W+c rates per probe pT bin; electron (el) and muon (mu) channels have their own.

    Signal region (SR): single charm per sign; double charm, light (with tau) and, muon channel only, prompt muons in
    light jets, each common to OS and SS. The light charge asymmetry A_Wc_l (one for both channels) scales the light
    OS templates, compensated in the light SS templates of each channel so that its light yield of OS + SS does not
    change (only with both signs: with one sign it is the light rate itself).
    Bottom: one rate per sign for SR and control region (CR), times R_Wc_b in the CR.
    CR: one rate for charm (single and double) and one for light (with prompt), both signs.
    Tagged yields: T_Wc_c (single and double charm; with transfer_c_widths of five entries T_Wc_c_<interval>, and
    with transfer_c_common TC_Wc_c on top of them), T_Wc_b_<interval> (65-0 only with transfer_b_widths), T_Wc_l (light
    and prompt); the AntiSF of each population contains them.
    """
    norms, bounds = settings.norms.wc, settings.norms.bounds["wc"]
    cfg = settings.wc_regions
    samples = model.mc("wc")
    blocks = []
    for pt in cfg.pt_bins:
        tag = f"{pt[0]}_{pt[1]}"

        def pick(components, zones=("SR", "CR"), signs=cfg.signs, leptons=cfg.leptons, pcbt=(*TAGGED, UNTAGGED)):
            return [s for s in samples if s.region.pt == pt and wc_component(s) in components
                    and s.region.zone in zones and s.region.sign in signs and s.region.lepton in leptons
                    and s.probes[0].pcbt in pcbt]

        def norm(name, key, *components, **where):
            blocks.append(_norm(f"{name}_{tag}", [s.name for s in pick(components, **where)], norms[key], bounds))

        for lepton in cfg.leptons:
            token, here = WC_LEPTONS[lepton], (lepton,)
            for sign in cfg.signs:
                norm(f"Norm_Wc_c_{sign}_{token}", "charm", "c", zones=("SR",), signs=(sign,), leptons=here)
            norm(f"Norm_Wc_cc_{token}", "double_charm", "cc", zones=("SR",), leptons=here)
            for sign in cfg.signs:
                norm(f"Norm_Wc_b_{sign}_{token}", "bottom", "b", signs=(sign,), leptons=here)
            if cfg.control_region:
                norm(f"R_Wc_b_{token}", "bottom_control_ratio", "b", zones=("CR",), leptons=here)
            norm(f"Norm_Wc_l_{token}", "light", "l", zones=("SR",), leptons=here)
            if lepton == "muon":
                norm("Norm_Wc_p_mu", "prompt_muon", "p", zones=("SR",), leptons=here)
            if cfg.control_region:
                norm(f"Norm_Wc_c_CR_{token}", "charm_control", "c", "cc", zones=("CR",), leptons=here)
                norm(f"Norm_Wc_l_CR_{token}", "light_control", "l", "p", zones=("CR",), leptons=here)

        if len(cfg.signs) == 2:
            asymmetry, policy = f"A_Wc_l_{tag}", norms["light_asymmetry"]
            norm("A_Wc_l", "light_asymmetry", "l", zones=("SR",), signs=("OS",))
            for lepton in cfg.leptons:
                light = {sign: pick(("l",), zones=("SR",), signs=(sign,), leptons=(lepton,)) for sign in cfg.signs}
                # template yields of all PCBT intervals, the untagged one included
                yields = {sign: sum(histograms.fitted_yield(s) for s in light[sign]) for sign in cfg.signs}
                if min(yields.values()) <= 0:
                    raise RuntimeError(f"W+c {lepton} light template yields at {tag} are not positive: {yields}")
                compensation = _factor(f"bsub_Wc_l_SS_{WC_LEPTONS[lepton]}_{tag}", [s.name for s in light["SS"]],
                                       expression=f"1-({asymmetry}-1)*({yields['OS'] / yields['SS']:.15g}):{asymmetry}")
                if policy.mode == "fixed":          # as an AntiSF of fixed SFs
                    compensation.pop("Nominal")
                    compensation["Constant"] = "TRUE"
                blocks.append(compensation)

        if norms["transfer_c"].mode != "widths":
            norm("T_Wc_c", "transfer_c", "c", "cc", pcbt=TAGGED)
        else:
            widths = settings.norms.wc_transfer_c_widths[pt]
            names = wc_transfers("c", pt, settings.norms.wc_transfer_c_widths)
            groups = [(k,) for k in TAGGED] if len(widths) > 1 else [TAGGED]
            for intervals, policy in zip(groups, widths):
                blocks.append(_norm(names[intervals[0]], [s.name for s in pick(("c", "cc"), pcbt=intervals)],
                                    policy, bounds))
        if "transfer_c_common" in norms:
            norm("TC_Wc_c", "transfer_c_common", "c", "cc", pcbt=TAGGED)
        if norms["transfer_b"].mode != "widths":
            for k in WC_BOTTOM_TRANSFERS:
                norm(f"T_Wc_b_{k}", "transfer_b", "b", pcbt=(k,))
        else:
            names = wc_transfers("b", pt, b_widths=settings.norms.wc_transfer_b_widths)
            for k, policy in zip(TAGGED, settings.norms.wc_transfer_b_widths[pt]):
                blocks.append(_norm(names[k], [s.name for s in pick(("b",), pcbt=(k,))], policy, bounds))
        norm("T_Wc_l", "transfer_l", "l", "p", pcbt=TAGGED)
    return blocks


# --- conditional responses -----------------------------------------------------------------------------------------


def bottom_response_blocks(settings: Settings, model: Model, histograms) -> list[dict]:
    """Bottom D_b response inside PCBT 65-0, measured in the bLep D_b children and transferred to W and Z.

    Per pT bin p, RbZ_p and RbW_p correct the bLep bottom fractions P(D_b < 3.5 | b, 65-0) and P(D_b < 6 | b, 65-0).
    With the nominal bottom child yields L, M, H (and the Z and W children), parent yields are conserved:

        bLep   L x RbZ,   M x [RbW (1 + L/M) - RbZ L/M],   H x [1 - (RbW - 1)(L + M)/H]
        Z      RAW_LOW_* x RbZ dZ,   RAW_HIGH x [1 - (RbZ dZ - 1) low/high]
        W      GN2lt6 x RbW dW,      GN2ge6 x [1 - (RbW dW - 1) lt/ge]      (65 x 100-90 pairs with a bottom 65-0 jet)

    dZ_p and dW_p are the population transfers. The tagged SFs are not changed.
    """
    response = settings.bottom_response
    yields = lambda samples: sum(histograms.fitted_yield(s) for s in samples)
    bottom = lambda family, child, pt: [s for s in model.mc(family) if s.region.child == child
                                       and s.region.pt == pt and s.probes[0].flavour == "b"]
    pts = [f"{lo}_{hi}" for lo, hi in settings.pt_bins]
    blep, z_low, z_blocks = [], {}, []
    for pt, tag in zip(settings.pt_bins, pts):
        children = {c: bottom("blep", f"Db{c}", pt) for c in BLEP_DB_CHILDREN}
        total = {c: yields(s) for c, s in children.items()}
        if min(total.values()) <= 0:
            raise RuntimeError(f"empty bLep bottom D_b child at {tag}: {total}")
        l_m, lm_h = total["L"] / total["M"], (total["L"] + total["M"]) / total["H"]
        names = {c: [s.name for s in children[c]] for c in BLEP_DB_CHILDREN}
        blep.append((tag, names["L"], [
            _factor(f"bsub_blepM_{tag}", names["M"],
                    expression=f"RbW_{tag}*(1+{l_m:.15g})-RbZ_{tag}*({l_m:.15g}):RbW_{tag},RbZ_{tag}"),
            _factor(f"bsub_blepH_{tag}", names["H"], expression=f"1-(RbW_{tag}-1)*({lm_h:.15g}):RbW_{tag}")]))
        z_low[tag] = []
        if response.z_transfer is not None:
            high = bottom("zll", ZLL_DB_CHILDREN[0], pt)
            low = bottom("zll", ZLL_DB_CHILDREN[1], pt) + bottom("zll", ZLL_DB_CHILDREN[2], pt)
            high_yield, low_yield = yields(high), yields(low)
            if high_yield <= 0 or low_yield <= 0:
                raise RuntimeError(f"empty Z bottom D_b child at {tag}: low {low_yield}, high {high_yield}")
            z_low[tag] = [s.name for s in low]
            transfer = "" if response.z_transfer.mode == "fixed" else f"*dZ_{tag}"
            if transfer:
                z_blocks.append(_factor(f"dZ_{tag}", z_low[tag], policy=response.z_transfer, bounds=(0.5, 1.5)))
            z_blocks.append(_factor(f"bsub_zhigh_{tag}", [s.name for s in high],
                                    expression=f"1-(RbZ_{tag}{transfer}-1)*({low_yield / high_yield:.15g}):"
                                               f"RbZ_{tag}" + (f",dZ_{tag}" if transfer else "")))

    # W 65 x 100-90 template pairs whose 65-0 jet is bottom; cells are numbered in the established order.
    cells = defaultdict(dict)
    for sample in model.mc("wprobe"):
        if sample.region.child not in ("GN2lt6", "GN2ge6"):
            continue
        tight = next(p for p in sample.probes if p.pcbt == "65")
        if tight.flavour == "b":
            (w1, w2), (k1, k2) = sample.region.pt, sample.region.pcbt
            key = (k1, k2, sample.flavours[0], sample.flavours[1], f"{w1[0]}{w1[1]}", f"{w2[0]}{w2[1]}",
                   f"{tight.pt[0]}_{tight.pt[1]}", sample.region.lepton)
            cells[key].setdefault(sample.region.child[3:5], []).append(sample)       # several parts with tau
    w_lt, w_blocks = {tag: [] for tag in pts}, []
    for index, (key, pair) in enumerate(sorted(cells.items(), key=lambda item: (item[0][7] != "muon", item[0]))):
        lt, ge = yields(pair["lt"]), yields(pair["ge"])
        if lt <= 0 or ge <= 0:
            continue            # nothing to move or to compensate with: the pair keeps its MC split
        tag = key[6]
        w_lt[tag] += [s.name for s in pair["lt"]]
        transfer = "" if response.w_transfer.mode == "fixed" else f"*dW_{tag}"
        w_blocks.append(_factor(f"bsub_wge_{index}", [s.name for s in pair["ge"]],
                                expression=f"1-(RbW_{tag}{transfer}-1)*({lt / ge:.15g}):RbW_{tag}"
                                           + (f",dW_{tag}" if transfer else "")))
    for tag in pts:
        if not w_lt[tag]:
            raise RuntimeError(f"no W template pair with a bottom 65-0 jet at {tag}")
        if response.w_transfer.mode != "fixed":
            w_blocks.append(_factor(f"dW_{tag}", w_lt[tag], policy=response.w_transfer, bounds=(0.5, 1.5)))

    blocks = []
    for tag, low_names, dependent in blep:
        blocks += [_factor(f"RbZ_{tag}", low_names + z_low[tag]), _factor(f"RbW_{tag}", w_lt[tag]), *dependent]
    return blocks + z_blocks + w_blocks


def mlb_tilt_blocks(settings: Settings, model: Model, histograms) -> list[dict]:
    """Linear, yield-conserving tilt of the light bLep 100-90 templates over the m_lb children, per pT bin."""
    blocks = []
    for pt in settings.pt_bins:
        tag = f"{pt[0]}_{pt[1]}"
        children = [[s for s in model.mc("blep") if s.region.pt == pt and s.region.pcbt == (UNTAGGED,)
                     and s.region.child == f"mLB_{a}_{b}" and s.probes[0].flavour == "l"]
                    for a, b in _mlb_children(settings)]
        weight = [sum(histograms.fitted_yield(s) for s in samples) for samples in children]
        if len(children) < 2 or min(weight) <= 0:
            raise RuntimeError(f"light m_lb templates at {tag}: {weight}")
        mean = sum(i * w for i, w in enumerate(weight)) / sum(weight)
        lever = [i - mean for i in range(len(children))]
        name = f"Tmlb_lt_{tag}"
        blocks.append(_factor(name, [s.name for s in children[0]], policy=settings.mlb_tilt, bounds=(0.5, 1.5)))
        for i in range(1, len(children)):
            blocks.append(_factor(f"bsub_tilt_lt_{i}_{tag}", [s.name for s in children[i]],
                                  expression=f"1+({name}-1)*({lever[i] / lever[0]:.15g}):{name}"))
    return blocks


def wpair_purity_blocks(settings: Settings, model: Model, histograms) -> list[dict]:
    """Scale K_W_<W1 pT> of the correct ll, lc and cl pairs of every W1/W2 pT cell of that W1 bin; the wrong ll, lc
    and cl pairs of each cell get ((Nc + Nw) - K Nc) / Nw, with the nominal fitted yields Nc, Nw of the correct and
    wrong templates (backgrounds are in the wrong ones) summed over all regions of the cell: the cell total of
    ll + lc + cl is conserved.
    """
    cells = defaultdict(lambda: {"correct": [], "wrong": []})
    for sample in model.mc("wprobe"):
        if sample.pairing:
            cells[sample.region.pt][sample.pairing].append(sample)
    blocks = []
    for lead in dict.fromkeys(w1 for w1, _ in w_cells(settings)):
        group = [cell for cell in w_cells(settings) if cell[0] == lead]
        name = f"K_W_{lead[0]}_{lead[1]}"
        blocks.append(_factor(name, [s.name for cell in group for s in cells[cell]["correct"]],
                              policy=settings.wpair_purity, bounds=(0.1, 3.0)))
        for w1, w2 in group:
            tag = f"{w1[0]}_{w1[1]}_{w2[0]}_{w2[1]}"
            correct, wrong = (sum(histograms.fitted_yield(s) for s in cells[w1, w2][m]) for m in ("correct", "wrong"))
            if correct <= 0 or wrong <= 0:
                raise RuntimeError(f"W-pair cell {tag}: correct yield {correct}, wrong yield {wrong}")
            blocks.append(_factor(f"bsub_wwrong_{tag}", [s.name for s in cells[w1, w2]["wrong"]],
                                  expression=f"({correct + wrong:.17g}-{name}*{correct:.17g})/{wrong:.17g}:{name}"))
    return blocks


def _mlb_children(settings):
    from .model import _edges
    edges = settings.blep.mlb_edges
    return [(_edges((a,)), _edges((b,))) for a, b in zip(edges, edges[1:])]


def build_parameters(settings: Settings, model: Model, eff) -> list[dict]:
    blocks = scale_factor_blocks(settings, model, eff)
    if settings.has_ttbar:
        blocks += wprobe_norm_blocks(settings, model) + blep_norm_blocks(settings, model)
    if settings.has_zll:
        blocks += zll_norm_blocks(settings, model)
    if settings.has_dilepton:
        blocks += dilepton_norm_blocks(settings, model)
    if settings.has_wc:
        blocks += wc_norm_blocks(settings, model, eff.histograms)
    if settings.bottom_response:
        blocks += bottom_response_blocks(settings, model, eff.histograms)
    if settings.mlb_tilt:
        blocks += mlb_tilt_blocks(settings, model, eff.histograms)
    if settings.wpair_purity:
        blocks += wpair_purity_blocks(settings, model, eff.histograms)
    if settings.ttbar_light or settings.wprobe_bottom:
        blocks += loose_transfer_blocks(settings, model)
    names = [b["NormFactor"] for b in blocks]
    if len(names) != len(set(names)):
        raise RuntimeError("duplicate NormFactor name")
    return blocks
