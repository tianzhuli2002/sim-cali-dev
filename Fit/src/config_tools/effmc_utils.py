import ctypes
import math
import re
from pathlib import Path
from config_tools import fit_paths
from config_tools import fit_yield_contract
from config_tools.pt_intervals import select_root_axis_interval
import config_tools.samples_utils as samples_utils
debug_effmc = True


def weighted_efficiency(pass_yield, fail_yield, pass_sumw2, fail_sumw2):
    """Return P/(P+F) with independent weighted pass/fail uncertainty."""
    values = (pass_yield, fail_yield, pass_sumw2, fail_sumw2)
    if not all(math.isfinite(value) for value in values):
        raise RuntimeError(f"Non-finite weighted-efficiency inputs: {values}")
    if pass_sumw2 < 0.0 or fail_sumw2 < 0.0:
        raise RuntimeError(f"Negative Sumw2 in weighted-efficiency inputs: {values}")
    total = pass_yield + fail_yield
    if total <= 0.0:
        raise RuntimeError(
            f"Invalid weighted-efficiency denominator: pass={pass_yield}, "
            f"fail={fail_yield}, total={total}"
        )
    efficiency = pass_yield / total
    variance = (
        fail_yield * fail_yield * pass_sumw2
        + pass_yield * pass_yield * fail_sumw2
    ) / total**4
    if not math.isfinite(variance) or variance < 0.0:
        raise RuntimeError(
            f"Invalid weighted-efficiency variance {variance}: "
            f"pass={pass_yield}, fail={fail_yield}, "
            f"pass_sumw2={pass_sumw2}, fail_sumw2={fail_sumw2}"
        )
    return efficiency, math.sqrt(variance)


def _root_module():
    try:
        import ROOT
    except ImportError as exc:
        raise RuntimeError("PyROOT is required for MC efficiency calculations") from exc
    return ROOT

def _pt_bin_indices_half_open(hist, bin_lo: int, bin_hi: int):
    """Return ROOT bin indices implementing [bin_lo, bin_hi) on a pT axis."""
    selected = select_root_axis_interval(
        hist.GetXaxis(), bin_lo, bin_hi
    )
    return selected.first_bin, selected.last_bin


def _resolved_mc_samples(args, *, explicit_samples=None, source_kind="nominal"):
    """Return exact run-tagged MC stems for efficiency calculations."""
    if explicit_samples is not None:
        return list(dict.fromkeys(str(sample).strip() for sample in explicit_samples if str(sample).strip()))
    if source_kind not in {"nominal", "alt"}:
        raise ValueError("source_kind must be 'nominal' or 'alt'")

    samples = []
    model = samples_utils._fit_model(args)
    if model.ttbar_sl.enabled:
        samples.extend(
            samples_utils.resolve_yield_source_samples(
                args, "ttbar_sl", source_kind=source_kind, with_run_tag=True
            )
        )
    if model.zll.enabled:
        samples.extend(
            samples_utils.resolve_yield_source_samples(
                args, "zll", source_kind=source_kind, with_run_tag=True
            )
        )
    return list(dict.fromkeys(samples))


def _sample_regime(args, sample_stem: str) -> str:
    """Resolve one MC stem through the explicit Fit model, never its filename."""
    base = samples_utils.strip_run_tag(sample_stem)
    model = samples_utils._fit_model(args)

    ttbar = set(model.ttbar_sl.nominal_samples)
    zll = set(model.zll.nominal_samples)
    if model.ttbar_sl.nominal_source:
        ttbar.add(model.ttbar_sl.nominal_source)
    if model.ttbar_sl.alternative_source:
        ttbar.add(model.ttbar_sl.alternative_source)
    if model.zll.nominal_source:
        zll.add(model.zll.nominal_source)
    if model.zll.alternative_source:
        zll.add(model.zll.alternative_source)

    # A mapped model's tagging denominators belong to its explicitly declared
    # yield source, which need not be the conditional-template source above.
    for regime, enabled, sources in (
        ("ttbar_sl", model.ttbar_sl.enabled, ttbar),
        ("zll", model.zll.enabled, zll),
    ):
        if enabled:
            for kind in ("nominal", "alt"):
                sources.update(samples_utils.resolve_yield_source_samples(
                    args, regime, source_kind=kind, with_run_tag=False
                ))

    matches = []
    if base in ttbar:
        matches.append("ttbar_sl")
    if base in zll:
        matches.append("zll")
    if len(matches) != 1:
        raise ValueError(
            f"Cannot resolve MC sample {sample_stem!r} to exactly one enabled "
            f"calibration regime; base={base!r}, matches={matches}"
        )
    return matches[0]


def _hist_pt_yield_variance(
    hist,
    bin_lo,
    bin_hi,
):
    error = ctypes.c_double(0.0)

    first, last = _pt_bin_indices_half_open(
        hist,
        int(bin_lo),
        int(bin_hi),
    )

    if last < first:
        return 0.0, 0.0

    value = float(
        hist.IntegralAndError(
            first,
            last,
            error,
        )
    )
    variance = float(error.value) ** 2

    if (
        not math.isfinite(value)
        or not math.isfinite(variance)
        or variance < 0.0
    ):
        raise RuntimeError(
            "Invalid pT histogram yield: "
            f"sumw={value}, sumw2={variance}, "
            f"pT=[{bin_lo},{bin_hi})"
        )

    return value, variance


def _open_root_file(filename, purpose):
    root = _root_module()
    handle = root.TFile.Open(
        str(filename),
        "READ",
    )

    if not handle or handle.IsZombie():
        raise RuntimeError(
            f"Cannot open {purpose}: {filename}"
        )

    return handle


TTBAR_TRUTH_SCOPES = ("global_ttbar", "muon_wprobe", "electron_blep")
_FIT_INTERVAL_CACHE = {}
_WPROBE_CACHE = {}


def _fit_interval_patterns(args, scope, flavour, wp, bin_lo, bin_hi):
    """Return exact generated Sample names for one exclusive PCBT interval."""
    flavour = str(flavour)
    wp = str(wp)
    if scope != "zll":
        raise ValueError(f"Unsupported fit interval scope: {scope}")
    return fit_yield_contract.zll_interval_sample_patterns(
        args, flavour, wp, bin_lo, bin_hi
    )


def _fit_interval_bin_points(
    args,
    sample_stem,
    flavour,
    bin_lo,
    bin_hi,
    scope,
    sample_blocks=None,
):
    """Read the six exclusive PCBT intervals from fit-ready templates."""
    key = (
        id(args),
        fit_paths.split_dir_for_args(args),
        str(sample_stem),
        str(scope),
        str(flavour),
        int(bin_lo),
        int(bin_hi),
        tuple(str(wp) for wp in args.working_points),
        id(sample_blocks) if sample_blocks is not None else None,
    )
    if key in _FIT_INTERVAL_CACHE:
        return dict(_FIT_INTERVAL_CACHE[key])

    points = {}
    for wp in [*(str(value) for value in args.working_points), "100"]:
        patterns = _fit_interval_patterns(
            args, scope, flavour, wp, bin_lo, bin_hi
        )
        records = fit_yield_contract.histogram_records_for_patterns(
            args,
            patterns,
            context=(
                f"{scope} efficiency flavour={flavour}, WP={wp}, "
                f"pT=[{bin_lo},{bin_hi})"
            ),
            sample_blocks=sample_blocks,
        )
        points[wp] = fit_yield_contract.sum_histogram_records(
            args,
            sample_stem,
            records,
        )

    _FIT_INTERVAL_CACHE[key] = dict(points)
    return points



def _zll_truth_interval_bin_points(
    args,
    sample_stem,
    flavour,
    bin_lo,
    bin_hi,
):
    """Read canonical unsplit Zll PCBT intervals for truth references."""
    return {
        str(wp): fit_yield_contract.zll_truth_interval_point(
            args,
            sample_stem,
            flavour,
            str(wp),
            int(bin_lo),
            int(bin_hi),
        )
        for wp in [
            *(str(value) for value in args.working_points),
            "100",
        ]
    }


def _zll_truth_interval_pass_fail_point(
    args,
    sample_stem,
    flavour,
    wp,
    bin_lo,
    bin_hi,
):
    """Return canonical Zll interval and its physical PCBT complement."""
    points = _zll_truth_interval_bin_points(
        args,
        sample_stem,
        flavour,
        bin_lo,
        bin_hi,
    )

    wp = str(wp)
    if wp not in points:
        raise RuntimeError(
            f"Unknown Zll truth PCBT interval {wp}; "
            f"available={sorted(points)}"
        )

    pass_sumw, pass_sumw2 = points[wp]
    fail_sumw = sum(
        value for key, (value, _) in points.items()
        if key != wp
    )
    fail_sumw2 = sum(
        value for key, (_, value) in points.items()
        if key != wp
    )

    return pass_sumw, fail_sumw, pass_sumw2, fail_sumw2


def _fit_interval_pass_fail_point(
    args,
    sample_stem,
    flavour,
    wp,
    bin_lo,
    bin_hi,
    scope,
    sample_blocks=None,
):
    """Return one exclusive interval and its exact fitted complement."""
    points = _fit_interval_bin_points(
        args, sample_stem, flavour, bin_lo, bin_hi, scope,
        sample_blocks=sample_blocks,
    )
    wp = str(wp)
    if wp not in points:
        raise RuntimeError(
            f"Unknown PCBT interval {wp}; available={sorted(points)}"
        )
    pass_sumw, pass_sumw2 = points[wp]
    fail_sumw = sum(value for key, (value, _) in points.items() if key != wp)
    fail_sumw2 = sum(value for key, (_, value) in points.items() if key != wp)
    return pass_sumw, fail_sumw, pass_sumw2, fail_sumw2


def _wprobe_sample_block_bin_points(
    args, sample_stem, flavour, bin_lo, bin_hi, sample_blocks=None, *, role=None
):
    """Pool W-probe marginal yields from the exact generated W Samples.

    Each W Sample is one ordered physical pair and pT cell.  Its fitted
    template contributes once for each matching W1/W2 probe, so a same-flavour
    pair naturally contributes twice.  This is the population used by the
    AntiSF closure and does not depend on auxiliary score-child duplication.
    """
    if role not in (None, 1, 2):
        raise ValueError(f"Unknown W-probe role: {role}")
    if sample_blocks is None:
        sample_blocks = fit_yield_contract.generated_sample_blocks(args)
    # Object IDs are neither a population definition nor a stable cache key:
    # edited lists retain their ID, and newly parsed lists can reuse freed IDs.
    inventory = tuple(
        tuple(str(block.get(field, "")) for field in ("Sample", "Type", "HistoNames", "Regions"))
        for block in sample_blocks
        if str(block.get("Sample", "")).startswith("clenh_")
    )
    key = (
        fit_paths.split_dir_for_args(args), inventory,
        tuple(str(wp) for wp in args.working_points),
        tuple(tuple(map(int, pt)) for pt in args.jet_pt.values()),
        str(sample_stem), str(flavour),
        int(bin_lo), int(bin_hi), role,
    )
    cached = _WPROBE_CACHE.get(key)
    if cached is not None:
        return dict(cached)

    from config_tools import sf_samples

    # The source is explicit at the caller boundary.  Generated W-probe
    # blocks contain the nominal prediction routing, while truth references
    # also read the explicitly configured alternative source using the same
    # physical histogram definitions.  Therefore source membership in a
    # block's HistoFiles is not a valid discriminator here; requiring it
    # would make alt-MC truth silently depend on the nominal fit routing.
    source = str(sample_stem).removesuffix(".root")
    if not source:
        raise RuntimeError("W-probe source stem must not be empty")
    points = {
        str(wp): [0.0, 0.0]
        for wp in [*(str(value) for value in args.working_points), "100"]
    }
    source_records = {}
    for block in sample_blocks:
        if str(block.get("Type", "")).upper() == "DATA":
            continue
        identity = sf_samples.resolve_wprobe_tagging_identity(
            args, block.get("Sample", "")
        )
        if identity is None:
            continue
        matching_roles = [
            identity.w1_wp
            if identity.pair[0] == str(flavour) and identity.w1_pt == (int(bin_lo), int(bin_hi))
            else None,
            identity.w2_wp
            if identity.pair[1] == str(flavour) and identity.w2_pt == (int(bin_lo), int(bin_hi))
            else None,
        ]
        matching_roles = [wp for index, wp in enumerate(matching_roles, start=1)
                          if wp is not None and (role is None or role == index)]
        if not matching_roles:
            continue
        histogram_paths = [
            path.strip()
            for path in str(block.get("HistoNames", "")).split(",")
            if path.strip()
        ]
        if not histogram_paths:
            raise RuntimeError(
                f"W-probe Sample {block.get('Sample')} has no HistoNames"
            )
        source_records.setdefault(source, []).append(
            (str(block.get("Sample", "")), matching_roles, histogram_paths)
        )

    if not source_records.get(source):
        raise RuntimeError(
            f"No generated W-probe population for flavour={flavour}, "
            f"pT=[{bin_lo},{bin_hi}), source={source}"
        )
    for source, records in source_records.items():
        filename = Path(fit_paths.split_dir_for_args(args)) / f"{source}.root"
        root_file = _open_root_file(filename, "W-probe fitted population source")
        seen_paths = set()
        try:
            for sample_name, matching_roles, histogram_paths in records:
                block_sumw = block_sumw2 = 0.0
                for histogram_path in histogram_paths:
                    if histogram_path in seen_paths:
                        raise RuntimeError(
                            f"Duplicate W-probe histogram for source={source}: "
                            f"sample={sample_name}, path={histogram_path}"
                        )
                    seen_paths.add(histogram_path)
                    hist = root_file.Get(histogram_path)
                    if not hist:
                        raise RuntimeError(
                            f"Missing W-probe fitted histogram: file={filename}, "
                            f"sample={sample_name}, path={histogram_path}"
                        )
                    error = ctypes.c_double(0.0)
                    value = float(hist.IntegralAndError(0, hist.GetNbinsX(), error))
                    variance = float(error.value) ** 2
                    if not math.isfinite(value) or not math.isfinite(variance) or variance < 0:
                        raise RuntimeError(
                            f"Invalid W-probe fitted yield: file={filename}, "
                            f"sample={sample_name}, path={histogram_path}, "
                            f"sumw={value}, sumw2={variance}"
                        )
                    block_sumw += value
                    block_sumw2 += variance
                for role_wp in matching_roles:
                    points[role_wp][0] += block_sumw
                    points[role_wp][1] += block_sumw2
        finally:
            root_file.Close()

    result = {name: tuple(values) for name, values in points.items()}
    _WPROBE_CACHE[key] = dict(result)
    return result


def _wprobe_pass_fail_point(
    args, sample_stem, flavour, wp, bin_lo, bin_hi, sample_blocks=None
):
    """Return the exact generated W-probe marginal pass/fail population."""
    points = _wprobe_sample_block_bin_points(
        args, sample_stem, flavour, bin_lo, bin_hi, sample_blocks=sample_blocks
    )
    wp = str(wp)
    if wp not in points:
        raise RuntimeError(f"Unknown W-probe PCBT interval {wp}: {sorted(points)}")
    pass_sumw, pass_sumw2 = points[wp]
    fail_sumw = sum(value for key, (value, _) in points.items() if key != wp)
    fail_sumw2 = sum(value for key, (_, value) in points.items() if key != wp)
    return pass_sumw, fail_sumw, pass_sumw2, fail_sumw2


def _ttbar_scope_pass_fail_point(
    flavour,
    args,
    wp,
    bin_lo,
    bin_hi,
    sample_stem,
    reco_alg,
    scope="global_ttbar",
    sample_blocks=None,
):
    """Return exact scoped ttbar probe Sumw/Sumw2 for one source."""
    if scope not in TTBAR_TRUTH_SCOPES:
        raise ValueError(
            f"Unknown ttbar truth scope {scope!r}; expected one of {TTBAR_TRUTH_SCOPES}"
        )

    electron_point = (0.0, 0.0, 0.0, 0.0)
    if scope in {"global_ttbar", "electron_blep"}:
        reference_category = getattr(args, "blep_tagging_reference_category", None)
        electron_blocks = sample_blocks
        if reference_category is not None:
            blocks = sample_blocks if sample_blocks is not None else fit_yield_contract.generated_sample_blocks(args)
            # The bLep D_b children (__Db<L|M|H>) are folded back into their physical templates.
            from config_tools.bottom_subinterval import parent_blocks
            blocks = parent_blocks(blocks)
            # The L/M/H control partitions PCBT65 inside the same selected
            # W-antitag population. Keep those children together when choosing
            # the response reference; their complete mapping is checked by the
            # electron parent reader before any yields are used.
            electron_blocks = [block for block in blocks
                               if re.sub(r"__(?:L|M|H)$", "", str(block.get("Sample", "")))
                               .endswith("_" + reference_category)]
            if not electron_blocks:
                raise ValueError(f"No electron templates for tagging reference category {reference_category}")
        electron_point = fit_yield_contract.electron_pcbt_pass_fail_point(
            args,
            sample_stem,
            flavour,
            str(wp),
            int(bin_lo),
            int(bin_hi),
            sample_blocks=electron_blocks,
        )

    (
        electron_pass,
        electron_fail,
        electron_pass_sumw2,
        electron_fail_sumw2,
    ) = electron_point

    if scope == "electron_blep":
        return electron_point

    muon_point = _wprobe_pass_fail_point(
        args,
        sample_stem,
        flavour,
        wp,
        bin_lo,
        bin_hi,
        sample_blocks=sample_blocks,
    )

    pass_sumw = (
        electron_pass
        + muon_point[0]
    )
    fail_sumw = (
        electron_fail
        + muon_point[1]
    )
    pass_sumw2 = (
        electron_pass_sumw2
        + muon_point[2]
    )
    fail_sumw2 = (
        electron_fail_sumw2
        + muon_point[3]
    )

    if getattr(args, "debug_effmc", False):
        print(
            "ttbar scoped efficiency contribution "
            f"sample={sample_stem} "
            f"scope={scope} "
            f"flavour={flavour} "
            f"WP={wp} "
            f"pT=[{bin_lo},{bin_hi})"
        )
        print(
            "  electron selection: "
            f"{getattr(args, 'ttbar_b_enh_sel', 'base')}"
        )
        print(
            "  electron fitted pass/fail: "
            f"{electron_pass} / {electron_fail}"
        )
        print(
            "  muon fitted W-probe pass/fail: "
            f"{muon_point[0]} / {muon_point[1]}"
        )

    return (
        pass_sumw,
        fail_sumw,
        pass_sumw2,
        fail_sumw2,
    )


def _ttbar_global_pass_fail_point(
    flavour, args, wp, bin_lo, bin_hi, sample_stem, reco_alg,
    sample_blocks=None,
):
    """Backward-compatible wrapper for the default global ttbar scope."""
    return _ttbar_scope_pass_fail_point(
        flavour, args, wp, bin_lo, bin_hi, sample_stem, reco_alg,
        scope="global_ttbar",
        sample_blocks=sample_blocks,
    )


def ttbar_scope_pass_fail_yields(
    flavour,
    args,
    wp,
    bin_lo,
    bin_hi,
    *,
    scope="global_ttbar",
    sample_names=None,
    source_kind="nominal",
    reco_alg="",
    sample_blocks=None,
):
    """Aggregate exact ttbar scoped Sumw/Sumw2 across physical samples."""
    if not reco_alg:
        reco_alg = args.reco_alg
    samples = _resolved_mc_samples(
        args,
        explicit_samples=sample_names,
        source_kind=source_kind,
    )
    if not samples:
        raise RuntimeError(f"No MC samples resolved for ttbar truth scope {scope}")
    total = [0.0, 0.0, 0.0, 0.0]
    for sample_stem in samples:
        point = _ttbar_scope_pass_fail_point(
            flavour, args, wp, bin_lo, bin_hi, sample_stem, reco_alg,
            scope=scope,
            sample_blocks=sample_blocks,
        )
        total = [value + addition for value, addition in zip(total, point)]
    return tuple(total)



def get_mc_eff_pt_sim(
    flavour,
    args,
    wp,
    bin_lo,
    bin_hi,
    reco_alg="",
    sample_names=None,
    truth_scope="global_ttbar",
    canonical_truth=False,
    sample_blocks=None,
):
    """Compute MC efficiency from the exact active Fit populations."""
    if not reco_alg:
        reco_alg = args.reco_alg

    mc_list = _resolved_mc_samples(
        args,
        explicit_samples=sample_names,
    )

    if not mc_list:
        raise RuntimeError("No MC samples resolved")

    pass_events = 0.0
    fail_events = 0.0
    var_pass = 0.0
    var_fail = 0.0

    for sample_stem in mc_list:
        regime = _sample_regime(args, sample_stem)
        if regime == "ttbar_sl":
            (
                sample_pass,
                sample_fail,
                sample_var_pass,
                sample_var_fail,
            ) = _ttbar_scope_pass_fail_point(
                flavour,
                args,
                wp,
                bin_lo,
                bin_hi,
                sample_stem,
                reco_alg,
                scope=truth_scope,
                sample_blocks=sample_blocks,
            )
        elif regime == "zll":
            if canonical_truth:
                (
                    sample_pass,
                    sample_fail,
                    sample_var_pass,
                    sample_var_fail,
                ) = _zll_truth_interval_pass_fail_point(
                    args,
                    sample_stem,
                    flavour,
                    wp,
                    bin_lo,
                    bin_hi,
                )
            else:
                (
                    sample_pass,
                    sample_fail,
                    sample_var_pass,
                    sample_var_fail,
                ) = _fit_interval_pass_fail_point(
                    args,
                    sample_stem,
                    flavour,
                    wp,
                    bin_lo,
                    bin_hi,
                    "zll",
                    sample_blocks=sample_blocks,
                )
        else:  # pragma: no cover - _sample_regime is exhaustive
            raise AssertionError(regime)

        pass_events += sample_pass
        fail_events += sample_fail
        var_pass += sample_var_pass
        var_fail += sample_var_fail

    efficiency, uncertainty = weighted_efficiency(
        pass_events,
        fail_events,
        var_pass,
        var_fail,
    )

    if getattr(args, "debug_effmc", False):
        print("final global efficiency")
        print(f"  pass Sumw:  {pass_events}")
        print(f"  fail Sumw:  {fail_events}")
        print(f"  pass Sumw2: {var_pass}")
        print(f"  fail Sumw2: {var_fail}")
        print(
            f"  efficiency: {efficiency:.6f} "
            f"+/- {uncertainty:.6f}"
        )

    return efficiency, uncertainty

def get_mc_pass_fail_yields_pt_sim(
    flavour, args, wp, bin_lo, bin_hi, reco_alg="", source_kind="nominal",
    sample_blocks=None,
):
    """Return Zll interval/complement yields from exact fitted templates."""

    mc_zll = samples_utils.resolve_yield_source_samples(
        args,
        "zll",
        source_kind=source_kind,
        with_run_tag=True,
    )
    if not mc_zll:
        raise RuntimeError(
            f"get_mc_pass_fail_yields_pt_sim: no Zll samples found "
            f"(source_kind={source_kind})"
        )
    pass_events = 0.0
    fail_events = 0.0
    for sample_stem in mc_zll:
        sample_pass, sample_fail, _, _ = _fit_interval_pass_fail_point(
            args,
            sample_stem,
            flavour,
            wp,
            bin_lo,
            bin_hi,
            "zll",
            sample_blocks=sample_blocks,
        )
        pass_events += sample_pass
        fail_events += sample_fail

    return float(pass_events), float(fail_events)



def get_mc_pass_fail_yields_pt_sim_allmc(
    flavour,
    args,
    wp,
    bin_lo,
    bin_hi,
    reco_alg="",
    sample_blocks=None,
):
    """Return nominal global Sumw from exact active Fit populations."""
    if not reco_alg:
        reco_alg = args.reco_alg

    mc_list = _resolved_mc_samples(
        args,
        source_kind="nominal",
    )

    if not mc_list:
        raise RuntimeError(
            "No nominal MC samples resolved for AntiSF"
        )

    pass_events = 0.0
    fail_events = 0.0

    for sample_stem in mc_list:
        regime = _sample_regime(args, sample_stem)
        if regime == "ttbar_sl":
            (
                sample_pass,
                sample_fail,
                _,
                _,
            ) = _ttbar_global_pass_fail_point(
                flavour,
                args,
                wp,
                bin_lo,
                bin_hi,
                sample_stem,
                reco_alg,
                sample_blocks=sample_blocks,
            )
        elif regime == "zll":
            sample_pass, sample_fail, _, _ = _fit_interval_pass_fail_point(
                args,
                sample_stem,
                flavour,
                wp,
                bin_lo,
                bin_hi,
                "zll",
                sample_blocks=sample_blocks,
            )
        else:  # pragma: no cover - _sample_regime is exhaustive
            raise AssertionError(regime)

        pass_events += sample_pass
        fail_events += sample_fail

    return float(pass_events), float(fail_events)


def response_population_yields(
    flavour, args, wp, bin_lo, bin_hi, sample_blocks=None, *, population
):
    """Exact nominal interval yields for one AntiSF response population.

    Shared fitted SFs do not imply shared MC efficiency vectors. W1 and W2
    are ordered reconstructed roles. Z yield-source ownership includes the
    explicit backgrounds, and never reads the Sherpa shape-only source.
    """
    if population not in {"blep", "w1", "w2", "zll"}:
        raise ValueError(f"Unknown AntiSF response population: {population}")
    regime = "zll" if population == "zll" else "ttbar_sl"
    sources = samples_utils.resolve_yield_source_samples(
        args, regime, source_kind="nominal", with_run_tag=True
    )
    if not sources:
        raise RuntimeError(f"No nominal sources for AntiSF population={population}")
    if population != "zll" and "ttbar_calibrated" in getattr(args, "sample_owners", {}):
        # apply_source_roles later replaces the primary by calibrated SL and
        # appends a DL component with no SF attachments. Its fixed events must
        # therefore not enter the calibrated response denominator.
        from config_tools.fit_model import resolved_source_stem
        nominal = resolved_source_stem(args.fit_model.ttbar_sl.nominal_source, args.isRun2)
        calibrated = resolved_source_stem(args.sample_owners["ttbar_calibrated"], args.isRun2)
        sources = [calibrated if source == nominal else source for source in sources]
    total = [0.0, 0.0]
    for source in sources:
        if population == "zll":
            point = _fit_interval_pass_fail_point(
                args, source, flavour, wp, bin_lo, bin_hi, "zll",
                sample_blocks=sample_blocks,
            )
        elif population == "blep":
            point = _ttbar_scope_pass_fail_point(
                flavour, args, wp, bin_lo, bin_hi, source, args.reco_alg,
                scope="electron_blep", sample_blocks=sample_blocks,
            )
        else:
            points = _wprobe_sample_block_bin_points(
                args, source, flavour, bin_lo, bin_hi,
                sample_blocks=sample_blocks, role=int(population[1]),
            )
            point = (points[str(wp)][0],
                     sum(value[0] for state, value in points.items() if state != str(wp)))
        total[0] += point[0]
        total[1] += point[1]
    return tuple(total)
