"""Plain-language description of one resolved fit, without reading ROOT inputs."""
from __future__ import annotations


def _policy(setting) -> str:
    if setting is None:
        return "-"
    mode = getattr(setting, "mode", str(setting))
    if mode == "gaussian":
        return f"Gaussian on value, width {100 * setting.sigma_relative:g}%"
    if mode == "fixed":
        return f"fixed at {setting.fixed_value:g}" if setting.fixed_value is not None else "fixed at 1"
    return mode


def explain_text(args) -> str:
    owners = dict(getattr(args, "sample_owners", {}) or {})
    lines = []
    add = lines.append
    profile = {"ttbar_sl": "ttbar", "zll": "zll", "combined": "ttbar + zll"}[args.calibration_profile]
    add(f"Fit            {args.fit_name}")
    add(f"Settings       {args.settings_file}")
    add(f"Topologies     {profile}")
    target = {"alt_mc": "alternative MC pseudo-data (model -> pseudo-data)",
              "data": "collision data", "asimov": "Asimov (model prediction at nominal parameters)"}
    add(f"Target         {target[args.fit_target]}")
    add(f"Inputs         {args.postprocess_root}  (fit reads splitByPt/)")
    add(f"Output         {args.output_root}")
    add("")
    add("Sources")
    for topology, regime in (("ttbar", args.fit_model.ttbar_sl), ("zll", args.fit_model.zll)):
        if not regime.enabled:
            continue
        add(f"  {topology:6s} model        {regime.nominal_source}")
        if topology == "ttbar" and "ttbar_calibrated" in owners:
            add(f"         calibrated   {owners.get('ttbar_calibrated')} (receives SFs)")
            add(f"         fixed        {owners.get('ttbar_fixed')} (no SF, no NF)")
        if topology == "zll":
            add(f"         yields from  {owners.get('zll_yields', regime.nominal_source)}"
                " (flavour x pT x PCBT parents, efficiencies)")
            add(f"         shapes from  {owners.get('zll_templates', regime.nominal_source)}"
                " (conditional CvsLight x SV inside each parent)")
        if args.fit_target == "alt_mc":
            same = regime.alternative_source == regime.nominal_source
            add(f"         pseudo-data  {regime.alternative_source}"
                + ("   [same-source self-closure]" if same else ""))
    add("")
    add("Scale factors  " + ", ".join(
        f"SF{f}: {_policy(args.scale_factor_settings[f])}" for f in "bcl"))
    edges = [args.jet_pt[k][0] for k in args.jet_pt] + [args.jet_pt[list(args.jet_pt)[-1]][1]]
    add(f"pT bins [GeV]  {edges}   intervals [low, high)")
    add("PCBT           100-90 is the dependent AntiSF (probability conservation per response"
        " population: bLep, W1, W2, Z); tagged intervals 90-85 ... 65-0 are fitted SFs")
    if args.calibration_profile == "combined":
        add("Shared SFs     tagged SFs apply to bLep, W probes and Z")
        if args.zll_parent_tagger == "GN2Flip":
            add("Tagger assumption: this legacy mixed GN2v01/Flip model shares SFs across different taggers; it is not a tagger-specific calibration")
    add("Score splits   valid-only: any invalid-score sibling in the inputs must be empty")
    from .trex_model import _job_template
    job = _job_template(args)
    add(f"MC statistics  {job['MCstatConstraint']}, threshold {job['MCstatThreshold']} (maintained renderer setting)")
    blep = args.blep_norms
    if blep:
        add("")
        add("ttbar likelihood")
        add(f"  bLep probe     selection {args.blep_selection_name}"
            + (" with complement (at least one W jet passes WP90)" if args.blep_include_complement else ""))
        add(f"                 tagging reference {args.blep_tagging_reference_category}")
        for flavour, label in (("b", "bottom"), ("c", "charm"), ("l", "light")):
            add(f"  bLep {label:7s} rate  {_policy(blep.setting(flavour))} in pT groups {list(blep.pt_bins(flavour))}")
        from .region_splits import active_electron_fail_split
        split = active_electron_fail_split(args)
        if split:
            add(f"  untagged bLep  m_lb categories {[b.key for b in split.bins]} in every configured pT bin")
        merged = list(getattr(args, "blep_sv_merged_parents", ()))
        add(f"  bLep SV mass   edges -1000, 0, 2000, 6000 MeV; one bin in the tagged PCBT parents {merged}" if merged
            else "  bLep SV mass   edges -1000, 0, 2000, 6000 MeV in every region")
        cvsb = args.blep_score_split
        if cvsb:
            add(f"  bLep CvsB      parents {list(cvsb.parents)} at {list(cvsb.edges)}"
                f" in {list(cvsb.wmax_categories) or 'all'}")
        w = args.wprobe_norms
        if w is not None:
            policies = {k: _policy(v) for k, v in w.policies.items()}
            add(f"  W probes       rate {w.rate_model}, composition {w.composition_model}, {policies}")
            add("                 ordered W1/W2 pT pairs; joint PCBT; mean SV mass templates")
            if args.wprobe_gn2_pairs:
                add(f"  W raw GN2      parents {list(args.wprobe_gn2_pairs)}, threshold 6")
            if w.composition_model == "one_charm_ratio":
                add("                 ll gets the pair rate; lc/cl also get a charm-pT ratio; lb/bl stay independent")
                add(f"                 charm pT groups {list(w.charm_pt_bins)}; composition ratio does not preserve the parent total")
    z = args.zll_norms
    if z is not None:
        add("")
        add("Zll likelihood")
        add(f"  tagger         {args.zll_parent_tagger}; leading-jet probe, SV mass templates")
        if not args.zll_score_split:
            add(f"  SV mass        edges {args.zll_sv_mass_binning} MeV (first bin: no SV)")
        pol = {k: _policy(v) for k, v in z.policies.items()}
        add(f"  rates          {z.rate_model}/{z.composition_model}: {pol};"
            f" pT groups b {list(z.bottom_pt_bins)}, c {list(z.charm_pt_bins)}, l {list(z.light_pt_bins)}")
        if args.zll_score_split:
            s = args.zll_score_split
            parents = [parent for parent in s.parents if not (args.zll_untagged_inclusive and parent == "100-90")]
            add(f"  CvsLight       parents {parents} at {list(s.edges)} -> low/high x SV mass")
            if args.zll_untagged_inclusive:
                add("  100-90         one inclusive bin per pT")
        hier = getattr(args, "zll_hier3_split", None)
        add(f"  65-0 interval  {'HIER3 (raw-GN2 >=3.5 | raw<3.5 x CvsLight high/low at 0.90)' if hier else 'no HIER3'}")
        if hier:
            add("                 " + ("with SV-mass bins" if args.zll_tight_sv_mass else "one bin per category, inclusive in SV mass"))
        add("  charm CvsL     none (model CvsLight charm response fixed)")
    bsub = getattr(args, "bottom_subinterval", None)
    add("")
    if bsub is None:
        add("Bottom response  none: the D_b-split bottom templates keep their nominal MC fractions")
    else:
        add("Bottom response  bLep 65-0 split into D_b children L (<3.5), M (3.5-6), H (>=6); RbZ_p, RbW_p float per pT")
        add(f"                 W 65 x 100-90 bottom: RbW x dW, dW {_policy(bsub.w_transfer)}")
        add("                 Z HIER3 bottom: RbZ x dZ, dZ " + _policy(bsub.z_transfer) if bsub.z_transfer is not None
            else "                 no Z regions: RbZ is only the bLep D_b < 3.5 fraction")
        add("                 light m_lb tilt Tmlb_lt_p " + ("float" if bsub.light_mlb_tilt else "none"))
    return "\n".join(lines)
