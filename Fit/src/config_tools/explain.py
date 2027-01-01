"""genconfig --explain: the resolved model in words; reads no ROOT input."""

from __future__ import annotations

from collections import Counter

from .model import BLEP_DB_CHILDREN, ZLL_DB_CHILDREN, build_model
from .settings import INTERVAL_LABEL, TAGGED, UNTAGGED, Settings


def _list(values):
    return ", ".join(map(str, values))


def _groups(edges):
    return _list(f"{a}-{b}" for a, b in zip(edges, edges[1:]))


def _sources(name, sources, settings):
    def describe(stem, mapping):
        if mapping:
            return f"{stem} (parent yields of {mapping.yields}, conditional templates of {mapping.templates})"
        return stem

    nominal = describe(sources.nominal, sources.mapped_nominal)
    alternative = describe(sources.alternative, sources.mapped_alternative)
    observed = sources.data or f"{alternative} + nominal backgrounds"
    if sources.mapped_alternative:
        observed += " (sum over the physical flavour templates)"
    return [f"  {name}: nominal {nominal}", f"    backgrounds {_list(sources.backgrounds)}", f"    observed {observed}"]


def _sv(edges, inclusive, parents):
    out = []
    shaped = [INTERVAL_LABEL[k] for k in parents if k not in inclusive]
    if shaped:
        out.append(f"SV mass {_list(edges)} MeV in {_list(shaped)}")
    flat = [INTERVAL_LABEL[k] for k in parents if k in inclusive]
    if flat:
        out.append(f"one SV bin in {_list(flat)}")
    return "; ".join(out)


def explain_text(settings: Settings) -> str:
    model = build_model(settings)
    regions = Counter(r.family for r in model.regions)
    pts = _groups(settings.pt_edges)
    lines = [f"Topology: {settings.topology}, target {settings.fit_target}, tagger {settings.tagger} PCBT, "
             f"HyPER, {settings.run_period}", f"Inputs: {settings.split_dir}", "Sources:"]
    for name, sources in (("ttbar", settings.ttbar), ("Z+jets", settings.zll), ("dilepton", settings.dilepton),
                          ("W+c", settings.wc)):
        if sources:
            lines += _sources(name, sources, settings)
    sf = settings.scale_factors
    lines += ["Physical scale factors:",
              f"  pT bins {pts} GeV x PCBT {_list(INTERVAL_LABEL[k] for k in TAGGED)}: "
              f"{3 * len(TAGGED) * len(settings.pt_bins)} SFs; b {sf['b']}, c {sf['c']}, l {sf['l']}"
              + (f" (65-0: {settings.light_65})" if settings.light_65 else "")
              + f"; bounds {_list(settings.sf_bounds)}",
              "  100-90 AntiSFs by probability conservation, one per response population: "
              + _list(sorted({p.population for s in model.mc() for p in s.probes if p.pcbt == UNTAGGED}))]
    lines.append(f"Fitted regions: {len(model.regions)} ({_list(f'{n} {f}' for f, n in regions.items())})")
    if settings.blep:
        b = settings.blep
        lines.append(f"  bLep (electron, leptonic-b probe, selection {b.selection}), per pT bin:")
        lines.append(f"    tagged: {_sv(b.sv_mass_edges, b.sv_mass_inclusive, [k for k in TAGGED if not (k == '65' and b.db_split)])}")
        if b.db_split:
            lines.append(f"    65-0: {len(BLEP_DB_CHILDREN)} raw-D_b children (< 3.5, 3.5-6, >= 6), one bin each")
        if b.mlb_edges:
            lines.append(f"    100-90: m_lb children {_groups(['inf' if e == float('inf') else e for e in b.mlb_edges])} GeV, "
                         f"SV mass {_list(b.sv_mass_edges)} MeV")
        else:
            lines.append(f"    100-90: SV mass {_list(b.sv_mass_edges)} MeV")
    if settings.wprobe:
        w = settings.wprobe
        lines.append(f"  W probes ({_list(w.leptons)}, ordered W1/W2, {len(settings.pt_bins) * (len(settings.pt_bins) + 1) // 2} pT "
                     f"cells x {len(TAGGED + (UNTAGGED,)) ** 2} PCBT pairs): mean SV mass {_list(w.sv_mass_edges)} MeV "
                     "for pairs with a 100-90 jet, one bin for tagged pairs")
        if "electron" in w.leptons:
            lines.append("    electron: no all-untagged region, own rates, tagging efficiencies of the muon channel")
        if w.db_parents:
            lines.append("    raw-D_b children at 6 of the 65-0 jet in "
                         + _list(f"{INTERVAL_LABEL[a]} x {INTERVAL_LABEL[c]}" for a, c in w.db_parents))
        if w.mass_edges:
            lines.append(f"    100-90 x 100-90: dijet-mass categories {_groups(w.mass_edges)} GeV, SV mass in each")
    if settings.zll_regions:
        z = settings.zll_regions
        lines.append("  Z+jets (leading jet), per pT bin:")
        plain = [k for k in (*TAGGED, UNTAGGED) if k not in z.cvslight_parents and not (k == "65" and z.db_split)]
        if plain:
            lines.append(f"    {_sv(z.sv_mass_edges, z.sv_mass_inclusive, plain)}"
                         + ("; 100-90 sums its two stored CvsLight children" if z.cvslight_parents else ""))
        if z.cvslight_parents:
            lines.append(f"    CvsLight children (< 0.90, >= 0.90) of {_list(INTERVAL_LABEL[k] for k in z.cvslight_parents)}, "
                         f"SV mass {_list(z.sv_mass_edges)} MeV")
        if z.db_split:
            binning = "one SV bin" if "65" in z.sv_mass_inclusive else f"SV mass {_list(z.sv_mass_edges)} MeV"
            lines.append(f"    65-0: {len(ZLL_DB_CHILDREN)} children (D_b >= 3.5; D_b < 3.5 x CvsLight >= / < 0.90), "
                         f"{binning}")
    if settings.dilepton_regions:
        d = settings.dilepton_regions
        lines.append(f"  dilepton (either jet when the other passes WP77), per pT bin: SV mass {_list(d.sv_mass_edges)} MeV "
                     "in every PCBT interval; 100-90 split at min m(l, jet) 150 GeV")
    if settings.wc_regions:
        w = settings.wc_regions
        lines.append(f"  W+c (jet with a soft muon), {_list(w.signs)} x {_list(w.leptons)} x "
                     f"{'signal and bottom control region' if w.control_region else 'signal region only'}, pT bins "
                     f"{_groups(w.pt_edges)} GeV: SV mass {_list(w.sv_mass_edges)} MeV in every PCBT interval")
    n = settings.norms
    lines.append("Normalisations (NFs):")
    if n.blep:
        lines.append("  bLep: " + "; ".join(f"{k} {v.policy} in {_groups(v.pt_edges)}" for k, v in n.blep.items()))
    if n.wprobe:
        lines.append("  W: " + "; ".join(f"{k} {v}" for k, v in n.wprobe.items())
                     + ("; bb and cb are global" if {"bb", "cb"} & set(n.wprobe) else ""))
    if n.zll:
        lines.append("  Z: " + "; ".join(f"{k} {v.policy} in {_groups(v.pt_edges)}"
                                                         for k, v in n.zll.items()))
    if n.dilepton:
        lines.append("  dilepton: " + "; ".join(f"{k} {v.policy} in {_groups(v.pt_edges)}"
                                                 for k, v in n.dilepton.items()))
    if n.wc:
        w, p = settings.wc_regions, n.wc
        lines.append("  W+c, per pT bin and lepton channel, signal region: single charm "
                     f"{p['charm']} per sign; double charm {p['double_charm']}, light {p['light']}"
                     + (f", prompt muons in light jets (muon channel) {p['prompt_muon']}" if "prompt_muon" in p else "")
                     + "; common to the signs")
        if "light_asymmetry" in p:
            lines.append(f"  W+c light charge asymmetry A_Wc_l {p['light_asymmetry']}, one for both lepton channels, "
                         "compensated in the SS light templates of each")
        lines.append(f"  W+c bottom: {p['bottom']} per sign and lepton"
                     + (f", common to signal and control region up to R_Wc_b {p['bottom_control_ratio']}; control "
                        f"region: charm {p['charm_control']}, light and prompt {p['light_control']}"
                        if w.control_region else ""))
        charm = f"T_Wc_c {p['transfer_c']}"
        if n.wc_transfer_c_widths:
            charm = "T_Wc_c, independent between pT bins, gaussian widths " + "; ".join(
                f"{lo}-{hi}: " + ("per interval 90-85 ... 65-0 " if len(v) > 1 else "common to the tagged intervals ")
                + ", ".join(f"{100 * x.sigma:g}%" for x in v) for (lo, hi), v in n.wc_transfer_c_widths.items())
        if "transfer_c_common" in p:
            charm += f"; times TC_Wc_c {p['transfer_c_common']}, common to the tagged intervals, per pT bin"
        bottom = f"T_Wc_b per interval 90-85 ... 70-65 {p['transfer_b']} (none for 65-0)"
        if n.wc_transfer_b_widths:
            bottom = "T_Wc_b per interval 90-85 ... 65-0, gaussian widths " + "; ".join(
                f"{lo}-{hi}: " + ", ".join(f"{100 * x.sigma:g}%" for x in v)
                for (lo, hi), v in n.wc_transfer_b_widths.items())
        lines.append(f"  W+c transfer of the tagged yields: {charm}, {bottom}, T_Wc_l {p['transfer_l']}")
    lines.append("  bounds " + "; ".join(f"{k} {_list(v)}" for k, v in n.bounds.items()))
    if settings.wpair_purity:
        lines.append(f"Correct W pairs (ll, lc, cl): scale K_W {settings.wpair_purity} per W1 pT bin; the wrong pairs of "
                     "each pT cell compensate (cell total unchanged)")
    if settings.tau:
        lines.append("Hadronic taus: own parts of the ttbar templates with a light leg (W pairs, b-enhanced); no SF on a "
                     "tau leg, not in the light efficiencies")
    for transfer, label in ((settings.ttbar_light, "T_tt_l on the loose light SFs of ttbar"),
                            (settings.wprobe_bottom, "T_W_b on the loose bottom SFs of the W pairs")):
        if transfer:
            lines.append(f"Transfer factor {label} ({_list(transfer.regions)}; 90-85, 85-77, 77-70), gaussian widths "
                         + ", ".join(f"{lo}-{hi}: {100 * p.sigma:g}%" for (lo, hi), p in transfer.widths.items()))
    if settings.bottom_response or settings.mlb_tilt:
        lines.append("Conditional responses (redistribute yield inside one parent; no SF changes):")
    if settings.bottom_response:
        r = settings.bottom_response
        lines.append("  bottom D_b: RbZ, RbW per pT bin from the bLep D_b children; W transfer "
                     f"{r.w_transfer}" + (f"; Z transfer {r.z_transfer}" if r.z_transfer else
                                           "; no Z transfer" if settings.has_zll else "; no Z regions"))
    if settings.mlb_tilt:
        lines.append(f"  light bLep 100-90 m_lb tilt: {settings.mlb_tilt} per pT bin")
    lines.append(f"Statistics: MC-stat gammas (Gaussian) for bins above mcstat_threshold = {settings.mcstat_threshold:g}")
    lines.append(f"Output: {settings.output_root}")
    return "\n".join(lines)
