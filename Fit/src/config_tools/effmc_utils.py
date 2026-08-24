import ctypes
import math
from pathlib import Path
from config_tools import fit_paths
from config_tools import fit_yield_contract
from config_tools import region_splits
import config_tools.samples_utils as samples_utils
import config_tools.yield_io as yield_io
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
    return yield_io.pt_bin_indices_half_open(hist, bin_lo, bin_hi)



def ttbar_efficiency_region_prefix(args, reco_alg=""):
    """Return the active electron b-enhanced efficiency population.

    The global ttbar efficiency is formed from this active electron
    contribution plus the unchanged muon W1 and W2 contributions.
    """
    if not reco_alg:
        reco_alg = args.reco_alg

    prefix = (
        f"bLep_{reco_alg}_pt_"
        f"Electron_basic_final_{reco_alg}_B"
    )

    return region_splits.apply_ttbar_b_enh_selection(
        prefix,
        getattr(args, "ttbar_b_enh_sel", "base"),
    )


def ttbar_efficiency_region_prefixes(
    args,
    reco_alg="",
):
    """Return the exact populations entering global ttbar efficiencies."""
    if not reco_alg:
        reco_alg = args.reco_alg

    return {
        "electron_bLep": (
            ttbar_efficiency_region_prefix(
                args,
                reco_alg,
            )
        ),
        "muon_W1": (
            f"W1_{reco_alg}_pt_"
            f"Muon_basic_final_{reco_alg}_B"
        ),
        "muon_W2": (
            f"W2_{reco_alg}_pt_"
            f"Muon_basic_final_{reco_alg}_B"
        ),
    }


def _integral_pt_yield_and_variance(
    hist,
    bin_lo,
    bin_hi,
):
    error = ctypes.c_double(0.0)

    lo_idx, hi_idx = _pt_bin_indices_half_open(
        hist,
        int(bin_lo),
        int(bin_hi),
    )

    if hi_idx < lo_idx:
        return 0.0, 0.0

    value = float(
        hist.IntegralAndError(
            lo_idx,
            hi_idx,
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
            "Invalid pT yield/variance: "
            f"value={value}, variance={variance}, "
            f"pT=[{bin_lo},{bin_hi})"
        )

    return value, variance


def _open_root_file(
    root,
    filename,
    purpose,
):
    handle = root.TFile.Open(
        str(filename),
        "READ",
    )

    if not handle or handle.IsZombie():
        raise RuntimeError(
            f"Cannot open {purpose} ROOT file: {filename}"
        )

    return handle


def _ttbar_sample_pass_fail_yields(
    root,
    args,
    sample_name,
    flavour,
    wp,
    bin_lo,
    bin_hi,
    reco_alg,
):
    """Return global ttbar probe yields for one physical sample.

    Electron bLep yields come from the active selection's exact
    pTSplits templates used by the Fit. Muon W1/W2 yields come
    from the unchanged base-region pT marginals.
    """
    all_path = (
        Path(fit_paths.input_dir_for_args(args))
        / sample_name
    )
    split_path = (
        Path(fit_paths.split_dir_for_args(args))
        / sample_name
    )

    all_file = _open_root_file(
        root,
        all_path,
        "merged ttbar efficiency",
    )
    split_file = _open_root_file(
        root,
        split_path,
        "split ttbar efficiency",
    )

    try:
        prefixes = ttbar_efficiency_region_prefixes(
            args,
            reco_alg,
        )

        (
            e_pass,
            e_fail,
            e_var_pass,
            e_var_fail,
        ) = (
            yield_io
            .get_ttbar_electron_pass_fail_yields_from_file(
                split_file,
                prefixes["electron_bLep"],
                str(wp),
                str(flavour),
                int(bin_lo),
                int(bin_hi),
            )
        )

        pass_hist_w1, fail_hist_w1 = (
            get_pass_fail_histos(
                prefixes["muon_W1"],
                all_file,
                args,
                wp,
                flavour,
            )
        )
        pass_hist_w2, fail_hist_w2 = (
            get_pass_fail_histos(
                prefixes["muon_W2"],
                all_file,
                args,
                wp,
                flavour,
            )
        )

        w1_pass, w1_var_pass = (
            _integral_pt_yield_and_variance(
                pass_hist_w1,
                bin_lo,
                bin_hi,
            )
        )
        w1_fail, w1_var_fail = (
            _integral_pt_yield_and_variance(
                fail_hist_w1,
                bin_lo,
                bin_hi,
            )
        )
        w2_pass, w2_var_pass = (
            _integral_pt_yield_and_variance(
                pass_hist_w2,
                bin_lo,
                bin_hi,
            )
        )
        w2_fail, w2_var_fail = (
            _integral_pt_yield_and_variance(
                fail_hist_w2,
                bin_lo,
                bin_hi,
            )
        )

        if getattr(args, "debug_effmc", False):
            print(
                "ttbar efficiency contribution "
                f"sample={sample_name} "
                f"flavour={flavour} "
                f"WP={wp} "
                f"pT=[{bin_lo},{bin_hi})"
            )
            print(
                f"  electron split file: {split_path}"
            )
            print(
                "  electron prefix:     "
                f"{prefixes['electron_bLep']}"
            )
            print(
                "  electron pass/fail:  "
                f"{e_pass} / {e_fail}"
            )
            print(
                f"  muon merged file:    {all_path}"
            )
            print(
                "  muon W1 pass/fail:   "
                f"{w1_pass} / {w1_fail}"
            )
            print(
                "  muon W2 pass/fail:   "
                f"{w2_pass} / {w2_fail}"
            )

        return (
            e_pass + w1_pass + w2_pass,
            e_fail + w1_fail + w2_fail,
            e_var_pass + w1_var_pass + w2_var_pass,
            e_var_fail + w1_var_fail + w2_var_fail,
        )
    finally:
        split_file.Close()
        all_file.Close()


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


def _ttbar_scope_pass_fail_point(
    flavour,
    args,
    wp,
    bin_lo,
    bin_hi,
    sample_stem,
    reco_alg,
    scope="global_ttbar",
):
    """Return exact scoped ttbar probe Sumw/Sumw2 for one source."""
    if scope not in TTBAR_TRUTH_SCOPES:
        raise ValueError(
            f"Unknown ttbar truth scope {scope!r}; expected one of {TTBAR_TRUTH_SCOPES}"
        )

    electron_point = (0.0, 0.0, 0.0, 0.0)
    if scope in {"global_ttbar", "electron_blep"}:
        electron_point = fit_yield_contract.electron_pcbt_pass_fail_point(
            args,
            sample_stem,
            flavour,
            str(wp),
            int(bin_lo),
            int(bin_hi),
        )

    (
        electron_pass,
        electron_fail,
        electron_pass_sumw2,
        electron_fail_sumw2,
    ) = electron_point

    muon_points = []
    if scope == "electron_blep":
        return electron_point

    merged_file = (
        Path(fit_paths.input_dir_for_args(args))
        / f"{sample_stem}.root"
    )
    root_file = _open_root_file(
        merged_file,
        "merged muon efficiency source",
    )

    try:
        for jet in ("W1", "W2"):
            prefix = (
                f"{jet}_{reco_alg}_pt_"
                f"Muon_basic_final_{reco_alg}_B"
            )

            pass_hist, fail_hist = get_pass_fail_histos(
                prefix,
                root_file,
                args,
                wp,
                flavour,
            )

            pass_value, pass_sumw2 = (
                _hist_pt_yield_variance(
                    pass_hist,
                    bin_lo,
                    bin_hi,
                )
            )
            fail_value, fail_sumw2 = (
                _hist_pt_yield_variance(
                    fail_hist,
                    bin_lo,
                    bin_hi,
                )
            )

            muon_points.append(
                (
                    pass_value,
                    fail_value,
                    pass_sumw2,
                    fail_sumw2,
                )
            )
    finally:
        root_file.Close()

    pass_sumw = (
        electron_pass
        + sum(point[0] for point in muon_points)
    )
    fail_sumw = (
        electron_fail
        + sum(point[1] for point in muon_points)
    )
    pass_sumw2 = (
        electron_pass_sumw2
        + sum(point[2] for point in muon_points)
    )
    fail_sumw2 = (
        electron_fail_sumw2
        + sum(point[3] for point in muon_points)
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
            "  muon W1 fitted-population pass/fail: "
            f"{muon_points[0][0]} / "
            f"{muon_points[0][1]}"
        )
        print(
            "  muon W2 fitted-population pass/fail: "
            f"{muon_points[1][0]} / "
            f"{muon_points[1][1]}"
        )

    return (
        pass_sumw,
        fail_sumw,
        pass_sumw2,
        fail_sumw2,
    )


def _ttbar_global_pass_fail_point(
    flavour, args, wp, bin_lo, bin_hi, sample_stem, reco_alg
):
    """Backward-compatible wrapper for the default global ttbar scope."""
    return _ttbar_scope_pass_fail_point(
        flavour, args, wp, bin_lo, bin_hi, sample_stem, reco_alg,
        scope="global_ttbar",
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
        if "Zll" not in sample_stem:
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
            )
        else:
            filename = (
                Path(fit_paths.input_dir_for_args(args))
                / f"{sample_stem}.root"
            )
            root_file = _open_root_file(
                filename,
                "Zll efficiency source",
            )

            try:
                prefix = (
                    "pt_Zll_basic_final_{tagger}"
                    .format(
                        tagger=getattr(
                            args,
                            "zll_parent_tagger",
                            "GN2v01",
                        )
                    )
                )

                pass_hist, fail_hist = get_pass_fail_histos(
                    prefix,
                    root_file,
                    args,
                    wp,
                    flavour,
                )

                (
                    sample_pass,
                    sample_var_pass,
                ) = _hist_pt_yield_variance(
                    pass_hist,
                    bin_lo,
                    bin_hi,
                )
                (
                    sample_fail,
                    sample_var_fail,
                ) = _hist_pt_yield_variance(
                    fail_hist,
                    bin_lo,
                    bin_hi,
                )
            finally:
                root_file.Close()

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

    return (
        f"{efficiency:.6f}",
        f"{uncertainty:.6f}",
    )

def get_mc_pass_fail_yields_pt_sim(flavour, args, wp, bin_lo, bin_hi, reco_alg="", source_kind="nominal"):
    """Return (N_pass, N_fail) Zll yields for the given WP and pT slice.

    Zll is treated like the ttbar SL pT-efficiency inputs: read the
    tagger-aware jet1_pt histogram and integrate the requested pT bin.
    """
    root = _root_module()
    if reco_alg == "":
        reco_alg = args.reco_alg

    mc_zll = samples_utils.resolve_yield_source_samples(
        args,
        "zll",
        source_kind=source_kind,
        with_run_tag=True,
    )
    mc_samples = [s + ".root" for s in mc_zll]

    if not mc_samples:
        raise RuntimeError(
            f"get_mc_pass_fail_yields_pt_sim: no Zll samples found "
            f"(source_kind={source_kind})"
        )
    input_dir = fit_paths.input_dir_for_args(args)

    pass_events = 0.0
    fail_events = 0.0

    for sample_name in mc_samples:
        mc_file = root.TFile.Open(f"{input_dir}/{sample_name}", "READ")
        if not mc_file or mc_file.IsZombie():
            raise RuntimeError(
                f"Cannot open Zll efficiency input '{input_dir}/{sample_name}' for "
                f"flavour={flavour}, WP={wp}, pT=[{bin_lo},{bin_hi})"
            )

        errP = ctypes.c_double(0.0)
        errF = ctypes.c_double(0.0)

        try:
            region_prefix = "pt_Zll_basic_final_{tagger}".format(
                tagger=args.zll_parent_tagger
            )
            pass_hist, fail_hist = get_pass_fail_histos(
                region_prefix, mc_file, args, wp, flavour
            )

            lo_idx, hi_idx = _pt_bin_indices_half_open(
                pass_hist, int(bin_lo), int(bin_hi)
            )
            if hi_idx >= lo_idx:
                pass_events += pass_hist.IntegralAndError(lo_idx, hi_idx, errP)
                fail_events += fail_hist.IntegralAndError(lo_idx, hi_idx, errF)
        except Exception as exc:
            raise RuntimeError(
                f"Failed Zll pass/fail lookup in '{input_dir}/{sample_name}' for "
                f"flavour={flavour}, WP={wp}, pT=[{bin_lo},{bin_hi}): {exc}"
            ) from exc
        finally:
            mc_file.Close()

    return float(pass_events), float(fail_events)



def get_mc_pass_fail_yields_pt_sim_allmc(
    flavour,
    args,
    wp,
    bin_lo,
    bin_hi,
    reco_alg="",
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
        if "Zll" not in sample_stem:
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
            )
        else:
            filename = (
                Path(fit_paths.input_dir_for_args(args))
                / f"{sample_stem}.root"
            )
            root_file = _open_root_file(
                filename,
                "Zll AntiSF source",
            )

            try:
                prefix = (
                    "pt_Zll_basic_final_{tagger}"
                    .format(
                        tagger=getattr(
                            args,
                            "zll_parent_tagger",
                            "GN2v01",
                        )
                    )
                )

                pass_hist, fail_hist = get_pass_fail_histos(
                    prefix,
                    root_file,
                    args,
                    wp,
                    flavour,
                )

                sample_pass, _ = (
                    _hist_pt_yield_variance(
                        pass_hist,
                        bin_lo,
                        bin_hi,
                    )
                )
                sample_fail, _ = (
                    _hist_pt_yield_variance(
                        fail_hist,
                        bin_lo,
                        bin_hi,
                    )
                )
            finally:
                root_file.Close()

        pass_events += sample_pass
        fail_events += sample_fail

    return float(pass_events), float(fail_events)

def get_pass_fail_histos(region_prefix, in_file, args, wp, flavour):
    """returns pass and fail histograms depending on region, flavour and WP"""
    return yield_io.get_pass_fail_histos(region_prefix, in_file, args, wp, flavour)
