"""TREx NormFactor blocks of the calibration, attached by probe identity.

Four kinds of parameter enter the likelihood:

* physical SFs `SF<f>_pcbt<k>_<pt>`, one per flavour, pT bin and tagged PCBT interval, shared by every probe with that
  identity (a W pair with two equal probes gets the squared SF);
* AntiSFs `AntiSF<f>_<population>_<pt>` of the 100-90 probes, derived per response population from the nominal
  efficiencies of its own fitted templates (efficiency.AntiSF);
* yield normalisations (NFs) of the bLep flavours, the W flavour pairs, the Z flavours, the dilepton flavours and the
  W+c flavours (with the transfer factor T_Wc of the tagged W+c charm);
* conditional responses inside one PCBT parent: the bottom D_b response and the light bLep m_lb tilt.
"""

from __future__ import annotations

from collections import defaultdict

from .efficiency import is_tied, sf_name
from .model import BLEP_DB_CHILDREN, WC_POPULATIONS, WC_SIGNS, ZLL_DB_CHILDREN, Model, w_cells
from .settings import FLAVOURS, TAGGED, UNTAGGED, Policy, Settings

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
        tagged = [parameter(p) for p in sample.probes if p.pcbt != UNTAGGED]
        if len(tagged) == 2 and tagged[0] == tagged[1]:
            squared[tagged[0]].append(sample.name)
        else:
            for key in dict.fromkeys(tagged):
                single[key].append(sample.name)
        for p in sample.probes:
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
                transfer = population.startswith("wc_") and f == "c"    # T_Wc is common to OS and SS
                factor = eff.antisf(f, pt, (population,))
                block["Expression"] = factor.expression(f"T_Wc_{pt[0]}_{pt[1]}") if transfer else factor.expression()
                if constant and not (transfer and settings.norms.wc["transfer"].mode != "fixed"):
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
    """W+c rates per probe pT bin: single charm and bottom separately for OS and SS; double charm and light (with tau)
    common to both; the light charge asymmetry A_Wc_l on the light OS templates, compensated in the light SS templates
    so that the light yield of OS + SS does not change; and T_Wc (charm jets with a soft muon against all charm jets)
    on the tagged single and double charm, whose AntiSFs contain it."""
    norms, bounds = settings.norms.wc, settings.norms.bounds["wc"]
    samples = model.mc("wc")
    blocks = []
    for pt, centre in zip(settings.wc_regions.pt_bins, settings.norms.wc_transfer_centre):
        tag = f"{pt[0]}_{pt[1]}"
        here = [s for s in samples if s.region.pt == pt]
        charm = [s for s in here if s.probes[0].flavour == "c"]        # single and double charm
        for sign in WC_SIGNS:
            blocks.append(_norm(f"Norm_Wc_c_{sign}_{tag}", [s.name for s in charm
                                if s.probes[0].population == f"wc_{sign}"], norms["charm"], bounds))
        blocks.append(_norm(f"Norm_Wc_cc_{tag}", [s.name for s in charm if s.probes[0].population.endswith("_cc")],
                            norms["double_charm"], bounds))
        for sign in WC_SIGNS:
            blocks.append(_norm(f"Norm_Wc_b_{sign}_{tag}", [s.name for s in here if s.probes[0].flavour == "b"
                                and s.region.sign == sign], norms["bottom"], bounds))
        light = {sign: [s for s in here if s.probes[0].flavour == "l" and s.region.sign == sign] for sign in WC_SIGNS}
        blocks.append(_norm(f"Norm_Wc_l_{tag}", [s.name for sign in WC_SIGNS for s in light[sign]],
                            norms["light"], bounds))
        # A_Wc_l: template yields of all PCBT intervals, the untagged one included.
        yields = {sign: sum(histograms.fitted_yield(s) for s in light[sign]) for sign in WC_SIGNS}
        if min(yields.values()) <= 0:
            raise RuntimeError(f"W+c light template yields at {tag} are not positive: {yields}")
        asymmetry, policy = f"A_Wc_l_{tag}", norms["light_asymmetry"]
        blocks.append(_norm(asymmetry, [s.name for s in light["OS"]], policy, bounds))
        compensation = _factor(f"bsub_Wc_l_SS_{tag}", [s.name for s in light["SS"]],
                               expression=f"1-({asymmetry}-1)*({yields['OS'] / yields['SS']:.15g}):{asymmetry}")
        if policy.mode == "fixed":          # as an AntiSF of fixed SFs
            compensation.pop("Nominal")
            compensation["Constant"] = "TRUE"
        blocks.append(compensation)
        blocks.append(_norm(f"T_Wc_{tag}", [s.name for s in charm if s.probes[0].pcbt != UNTAGGED],
                            norms["transfer"], bounds, centre))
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
            cells[key][sample.region.child[3:5]] = sample
    w_lt, w_blocks = {tag: [] for tag in pts}, []
    for index, (key, pair) in enumerate(sorted(cells.items(), key=lambda item: (item[0][7] != "muon", item[0]))):
        lt, ge = histograms.fitted_yield(pair["lt"]), histograms.fitted_yield(pair["ge"])
        if lt <= 0 or ge <= 0:
            continue            # nothing to move or to compensate with: the pair keeps its MC split
        tag = key[6]
        w_lt[tag].append(pair["lt"].name)
        transfer = "" if response.w_transfer.mode == "fixed" else f"*dW_{tag}"
        w_blocks.append(_factor(f"bsub_wge_{index}", [pair["ge"].name],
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
    names = [b["NormFactor"] for b in blocks]
    if len(names) != len(set(names)):
        raise RuntimeError("duplicate NormFactor name")
    return blocks
