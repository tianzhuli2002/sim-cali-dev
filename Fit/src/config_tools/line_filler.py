from messages import fail
import config_tools.samples_utils as samples_utils
import config_tools.effmc_utils as effmc_utils
from config_tools import region_splits
from config_tools.parameter_policy import (
    build_unitary_norm_factors as _build_unitary_norm_factors,
    build_poi_items as _build_poi_items,
    build_ttbar_sl_norm_factors as _build_ttbar_sl_norm_factors,
    build_zll_global_norm_factors as _build_zll_global_norm_factors,
    build_zll_ptbin_norm_factors as _build_zll_ptbin_norm_factors,
    dedupe_preserve_order as _dedupe_preserve_order,
    has_zll_normfactor_samples as _has_zll_normfactor_samples,
    pcbt_wp_for_sf_param as _pcbt_wp_for_sf_param,
    pt_pairs_from_args as _pt_pairs_from_args,
    samples_for_light_normfactor,
    samples_for_zll_normfactor,
    global_normfactor_block as _global_normfactor_block,
    should_float_flavour as _should_float_flavour,
    should_float_merged_cl as _should_float_merged_cl,
    sf_parameter_update as _sf_parameter_update,
    sf_reference_source as _sf_reference_source,
)
import itertools
import re
import os
import copy
from typing import Optional

# CDI value cache to avoid repeated file reads
_CDI_SF_CACHE = {}
_TTBAR_NORM_TRUTH_CACHE = {}


def get_fail_region_wp() -> str:
    """Return the PCBT bin used for FAIL regions.

    In the PCBT scheme the generated FAIL region is the untagged bin:
    jets passing PCBTWP100, i.e. the complement of the tighter 90/85/77/70/65
    tagged bins. This bin is used for anti-SF construction.
    """
    return "100"


def _fail_histoname_to_untagged_pass(histo_name: str) -> str:
    """Map a FAIL-region histogram template to the explicit PCBTWP100 input."""
    fail_wp = get_fail_region_wp()
    return histo_name.replace(f"failWP{fail_wp}", f"passWP{fail_wp}")


def _get_cdi_sf_value(args, flavour: str, wp: str, bin_lo: int, bin_hi: int) -> float:
    """Get CDI SF value for a specific flavor, WP, and pT bin.
    
    Handles binning mismatch by finding the CDI bin that best overlaps with the requested range.
    Returns 1.0 if the CDI cannot be read or the bin is not found.
    """
    from plot_tools.readCDI import get_cdi_sf_for_light_bin

    cache_key = (flavour, wp, bin_lo, bin_hi)
    if cache_key in _CDI_SF_CACHE:
        return _CDI_SF_CACHE[cache_key]

    try:
        sf = get_cdi_sf_for_light_bin(args, flavour, wp, bin_lo, bin_hi)
        if sf is None:
            print(f"WARNING: Could not find mapped CDI SF for {flavour}, WP={wp}, pT=[{bin_lo},{bin_hi}]")
            sf = 1.0
        else:
            print(f"INFO: Using mapped CDI SF={sf:.6f} for {flavour}, WP={wp}, pT=[{bin_lo},{bin_hi}]")
        _CDI_SF_CACHE[cache_key] = sf
        return sf
    except Exception as e:
        print(f"WARNING: Failed to read CDI for {flavour}, WP={wp}: {e}")
        return 1.0


def _safe_ratio_with_warning(num: float, den: float, context: str) -> float:
    """Compute num/den with low-stat protection and warning logs."""
    if den <= 0.0:
        print(f"WARNING: denominator <= 0 for {context}; using 1.0")
        return 1.0
    return float(num) / float(den)


def _root_file_integral(args, sample_stem: str, hist_path: str) -> float:
    try:
        import ROOT as root
    except Exception:
        return 0.0

    candidate_dirs = [args.input_dir]
    parent_dir = os.path.dirname(args.input_dir.rstrip("/"))
    if hist_path.startswith("pTSplits/"):
        candidate_dirs.append(os.path.join(parent_dir, "splitByPt"))
    candidate_dirs.append(os.path.join(args.input_dir, "all"))
    candidate_dirs.append(os.path.join(parent_dir, "all"))

    for directory in _dedupe_preserve_order(candidate_dirs):
        path = f"{directory}/{sample_stem}.root"
        root_file = root.TFile.Open(path, "READ")
        if not root_file or root_file.IsZombie():
            continue
        hist = root_file.Get(hist_path) or root_file.Get(f"NOSYS/{hist_path}")
        if hist:
            value = float(hist.Integral(0, hist.GetNbinsX()))
            root_file.Close()
            return value
        root_file.Close()

    print(f"WARNING: missing histogram {hist_path} for {sample_stem}.root")
    return 0.0


def _ttbar_source_samples_for_norm(args, source_kind: str) -> list[str]:
    return [
        sample
        for sample in samples_utils.resolve_yield_source_samples(
            args, "ttbar_sl", source_kind=source_kind, with_run_tag=True
        )
        if sample
    ]


def _sum_ttbar_histograms(args, source_kind: str, hist_paths: list[str]) -> float:
    total = 0.0
    for sample in _ttbar_source_samples_for_norm(args, source_kind):
        sample_stem = sample[:-5] if sample.endswith(".root") else sample
        for hist_path in hist_paths:
            total += _root_file_integral(args, sample_stem, hist_path)
    return total


def _w_probe_pt_pairs_from_args(args) -> list[tuple[tuple[int, int], tuple[int, int]]]:
    """Return W1/W2 pT pairs in the same order used by CL sample filling."""
    return region_splits.w_probe_pt_pairs_from_jet_pt(args.jet_pt)


def _muon_65wp_gn2_sample_name(
    w1_wp: str, w2_wp: str, gn2_state: str, pair: str, w1_pt: tuple[int, int], w2_pt: tuple[int, int]
) -> str:
    return region_splits.compact_muon_sample_name(
        w1_wp, w2_wp, gn2_state, pair, w1_pt, w2_pt
    )


def _blep_norm_truth_hist_paths(args, flavour: str, bin_lo: int, bin_hi: int) -> list[str]:
    reco = args.reco_alg
    paths = [
        (
            f"pTSplits/Electron_basic_final_{reco}_B_passPCBTWP{wp}_{flavour}/"
            f"jet_bLep_SV_mass_pt{bin_lo}to{bin_hi}_Electron_basic_final_{reco}_B_passPCBTWP{wp}_{flavour}"
        )
        for wp in args.working_points["wp"]
    ]
    paths.append(
        f"pTSplits/Electron_basic_final_{reco}_B_passPCBTWP100_{flavour}/"
        f"jet_bLep_SV_mass_pt{bin_lo}to{bin_hi}_Electron_basic_final_{reco}_B_passPCBTWP100_{flavour}"
    )
    return paths


def _w_norm_truth_hist_paths(args, combo: str, pt1: tuple[int, int], pt2: tuple[int, int]) -> list[str]:
    reco = args.reco_alg
    paths = []
    for wp1 in args.working_points["wp"]:
        for wp2 in args.working_points["wp"]:
            paths.append(
                f"pTSplits/Muon_basic_final_{reco}_B_PCBTWP{wp1}_PCBTWP{wp2}_{combo}/"
                f"jet_bLep_SV_mass_ptW1_{pt1[0]}to{pt1[1]}_ptW2_{pt2[0]}to{pt2[1]}_"
                f"Muon_basic_final_{reco}_B_PCBTWP{wp1}_PCBTWP{wp2}_{combo}"
            )
    return paths


def _ttbar_norm_truth_value(args, norm_name: str) -> float:
    """Return pseudo-data/nominal yield ratio for native ttbar SL norm blocks."""
    cache_key = (
        getattr(args, "input_dir", ""),
        getattr(args, "fit_mode", ""),
        getattr(args, "alt_mc_source", ""),
        norm_name,
    )
    if cache_key in _TTBAR_NORM_TRUTH_CACHE:
        return _TTBAR_NORM_TRUTH_CACHE[cache_key]

    try:
        if norm_name.startswith("Norm_bLep_"):
            match = re.fullmatch(r"Norm_bLep_([bcl])_(\d+)_(\d+)", norm_name)
            if not match:
                raise ValueError(f"Unsupported Norm_bLep name '{norm_name}'")
            flavour, lo, hi = match.group(1), int(match.group(2)), int(match.group(3))
            hist_paths = _blep_norm_truth_hist_paths(args, flavour, lo, hi)
        elif norm_name.startswith("Norm_W_"):
            match = re.fullmatch(
                r"Norm_W_([bcl]{2})_(\d+)_(\d+)_(\d+)_(\d+)", norm_name
            )
            if not match:
                raise ValueError(f"Unsupported Norm_W name '{norm_name}'")
            combo = match.group(1)
            pt1 = (int(match.group(2)), int(match.group(3)))
            pt2 = (int(match.group(4)), int(match.group(5)))
            hist_paths = _w_norm_truth_hist_paths(args, combo, pt1, pt2)
        else:
            raise ValueError(f"Unsupported ttbar NormFactor name '{norm_name}'")

        numerator = _sum_ttbar_histograms(args, "alt", hist_paths)
        denominator = _sum_ttbar_histograms(args, "nominal", hist_paths)
        ratio = _safe_ratio_with_warning(
            numerator,
            denominator,
            f"{norm_name} truth ratio (ttbar alt/nominal source)",
        )
        print(
            f"INFO: ttbar NormFactor truth ratio {norm_name}: "
            f"alt={numerator:.6g}, nominal={denominator:.6g}, ratio={ratio:.6g}"
        )
    except Exception as exc:
        print(f"WARNING: failed to compute ttbar NormFactor truth ratio for {norm_name}: {exc}; using 1.0")
        ratio = 1.0

    _TTBAR_NORM_TRUTH_CACHE[cache_key] = ratio
    return ratio


def _light_sf_param_name(args, wp: str, bin_lo: int, bin_hi: int) -> str:
    """Return the light-jet SF symbol used in expressions for a given WP."""
    wp_str = str(wp)
    return f"SFl_pcbt{wp_str}_{bin_lo}_{bin_hi}"


def _merge_samples_value(existing_samples, new_samples):
    """Merge two TRExFitter Samples field values into a single de-duplicated string."""

    def _split(samples_value):
        if samples_value is None:
            return []
        if isinstance(samples_value, (list, tuple)):
            parts = []
            for item in samples_value:
                parts.extend(_split(item))
            return parts
        return [s.strip() for s in str(samples_value).split(",") if s.strip()]

    merged = _dedupe_preserve_order(_split(existing_samples) + _split(new_samples))
    return ", ".join(merged)


def _append_logged_zll_norms(normfa_list, norm_blocks, scope: str):
    for norm_block in norm_blocks:
        normfa_list.append(norm_block)
        state = "Constant" if norm_block.get("Constant", False) else "Floating"
        print(
            f"INFO: Applying {scope} norm {norm_block['NormFactor']} = "
            f"{norm_block.get('Nominal', 1.0):.6f} ({state})"
        )


def _as_trex_histofile_stem(file_value: str) -> str:
    """Convert a user-provided ROOT file (path/URL/stem) into a TREx HistoFiles stem.

    With SplitHistoFiles=True, TRExFitter opens: HistoPath + "/" + HistoFiles + ".root".
    So we must return only the file stem (no directories, no trailing .root).
    """
    file_value = (file_value or "").strip()
    if not file_value:
        return ""

    if file_value.startswith("root://"):
        file_value = file_value.rsplit("/", 1)[-1]
    elif "/" in file_value:
        file_value = os.path.basename(file_value)

    if file_value.endswith(".root"):
        file_value = file_value[: -len(".root")]
    return file_value


def _sample_with_run_tag(sample: str, args) -> str:
    run_tag = "run2" if getattr(args, "isRun2", False) else "run3"
    if sample.endswith("_run2") or sample.endswith("_run3"):
        return sample
    return f"{sample}_{run_tag}"


def _pt_bin_indices_half_open(hist, bin_lo: int, bin_hi: int):
    """Return ROOT bin indices implementing a half-open pT interval [bin_lo, bin_hi)."""
    nbins = int(hist.GetNbinsX())
    lo_idx = int(hist.FindBin(bin_lo))
    hi_idx = int(hist.FindBin(bin_hi)) - 1

    lo_idx = max(1, min(lo_idx, nbins))
    hi_idx = max(0, min(hi_idx, nbins))
    return lo_idx, hi_idx


def _integral_half_open(hist, bin_lo: int, bin_hi: int) -> float:
    """Integrate histogram in [bin_lo, bin_hi), excluding under/overflow bins."""
    lo_idx, hi_idx = _pt_bin_indices_half_open(hist, bin_lo, bin_hi)
    if hi_idx < lo_idx:
        return 0.0
    return float(hist.Integral(lo_idx, hi_idx))


def _get_zll_pass_fail_yields_from_file(file_handle, wp: str, flavour: str, bin_lo: int, bin_hi: int):
    """Read Zll pass/fail yields for one sample from either pTSplits or NOSYS layout."""
    # Prefer pTSplits layout used by LCali split templates.
    pass_dir = f"pTSplits/Zll_basic_final_passPCBTWP{wp}_{flavour}"
    fail_dir = f"pTSplits/Zll_basic_final_failPCBTWP{wp}_{flavour}"
    pass_name = (
        f"{pass_dir}/jet1_SV_mass_pt{bin_lo}to{bin_hi}_"
        f"Zll_basic_final_passPCBTWP{wp}_{flavour}"
    )
    fail_name = (
        f"{fail_dir}/jet1_SV_mass_pt{bin_lo}to{bin_hi}_"
        f"Zll_basic_final_failPCBTWP{wp}_{flavour}"
    )

    pass_hist = file_handle.Get(pass_name)
    fail_hist = file_handle.Get(fail_name)
    if pass_hist and fail_hist:
        p = float(pass_hist.Integral(0, pass_hist.GetNbinsX()))
        f = float(fail_hist.Integral(0, fail_hist.GetNbinsX()))
        return p, f

    # Fallback for inclusive/NOSYS layout.
    pass_name_nosys = f"NOSYS/Zll_basic_final_passPCBTWP{wp}_{flavour}/jet1_pt_Zll_basic_final_passPCBTWP{wp}_{flavour}"
    fail_name_nosys = f"NOSYS/Zll_basic_final_failPCBTWP{wp}_{flavour}/jet1_pt_Zll_basic_final_failPCBTWP{wp}_{flavour}"
    pass_hist = file_handle.Get(pass_name_nosys)
    fail_hist = file_handle.Get(fail_name_nosys)
    if pass_hist and fail_hist:
        p = _integral_half_open(pass_hist, int(bin_lo), int(bin_hi))
        f = _integral_half_open(fail_hist, int(bin_lo), int(bin_hi))
        return p, f

    raise RuntimeError(
        f"Missing Zll pass/fail histograms for WP={wp}, flavour={flavour}, pT=[{bin_lo},{bin_hi}]"
    )


def _sum_zll_pass_fail_yields_for_samples(sample_tokens, input_dir: str, args, flavour: str, wp: str, bin_lo: int, bin_hi: int):
    """Sum Zll pass/fail yields over a list of sample tokens.

    This implementation delegates to the central histogram reader
    `effmc_utils.get_mc_pass_fail_yields_pt_sim` by constructing a
    temporary `args` object with `input_dir` and `samples` set from the
    provided tokens. MadGraph-tagged tokens (containing 'MadGraph') are
    queried with `zll_alt=True` while nominal Zll tokens are queried with
    `zll_alt=False`, and results are summed. This keeps behavior aligned
    with the previous per-file summation while reusing shared reading
    logic.
    """
    samples = _dedupe_preserve_order([s.strip() for s in sample_tokens if s and str(s).strip()])
    if not samples:
        raise RuntimeError("No target samples provided for mapping-target yield sum")

    # Split tokens into nominal vs MadGraph-tagged sets so we can call
    # the effmc reader with the appropriate `zll_alt` flag.
    nom_tokens = [s for s in samples if "MadGraph" not in s]
    mg_tokens = [s for s in samples if "MadGraph" in s]

    pass_total = 0.0
    fail_total = 0.0

    # Use a copy of args so we can safely mutate samples/input_dir
    args_local = copy.copy(args)
    args_local.input_dir = input_dir

    if nom_tokens:
        args_local.samples = ",".join(nom_tokens)
        try:
            p, f = effmc_utils.get_mc_pass_fail_yields_pt_sim(
                flavour, args_local, str(wp), bin_lo, bin_hi, zll_alt=False
            )
            pass_total += float(p)
            fail_total += float(f)
        except Exception as exc:
            print(f"WARNING: get_mc_pass_fail_yields_pt_sim (nominal) failed for samples={nom_tokens}: {exc}")

    if mg_tokens:
        args_local.samples = ",".join(mg_tokens)
        try:
            p, f = effmc_utils.get_mc_pass_fail_yields_pt_sim(
                flavour, args_local, str(wp), bin_lo, bin_hi, zll_alt=True
            )
            pass_total += float(p)
            fail_total += float(f)
        except Exception as exc:
            print(f"WARNING: get_mc_pass_fail_yields_pt_sim (MadGraph) failed for samples={mg_tokens}: {exc}")

    return pass_total, fail_total


_TRUTH_SF_CACHE = {}


def _truth_tokens_from_histofiles(args, flavour: Optional[str] = None):
    """Return MC sample tokens derived from generated SampleBlock HistoFiles.

    This keeps truth calculations aligned with the actual sample composition
    declared in generated config `HistoFiles` entries.
    """
    sample_blocks = getattr(args, "_generated_sample_blocks", None)
    if not sample_blocks:
        samples_raw = getattr(args, "samples", "") or ""
        return [s.strip() for s in samples_raw.split(",") if s.strip()]

    flav_tag = None
    if flavour == "b":
        flav_tag = "_b_jets_"
    elif flavour == "c":
        flav_tag = "_c_jets_"
    elif flavour == "l":
        flav_tag = "_light_jets_"

    tokens = []
    for block in sample_blocks:
        # Truth calculations should only use MC composition, not pseudo-data.
        if str(block.get("Type", "")).upper() == "DATA":
            continue
        sample_name = str(block.get("Sample", ""))
        if flav_tag and flav_tag not in sample_name:
            continue
        histofiles = str(block.get("HistoFiles", ""))
        if not histofiles:
            continue
        for tok in histofiles.split(","):
            tok = tok.strip()
            if tok:
                tokens.append(tok)

    tokens = _dedupe_preserve_order(tokens)
    if tokens:
        return tokens

    samples_raw = getattr(args, "samples", "") or ""
    return [s.strip() for s in samples_raw.split(",") if s.strip()]


def _global_yield_data_over_mc(args) -> float:
    """Compute global normalization factor as data_yield / mc_yield across all samples.
    
    This computes the ratio so that when applied as a normalization factor,
    the total MC yield will match the data yield.
    
    Returns 1.0 on error or if data sample is not found.
    """
    cache_key = (
        "global_data_mc",
        getattr(args, "input_dir", ""),
        getattr(args, "samples", ""),
        getattr(args, "isRun2", False),
        getattr(args, "reco_alg", ""),
        getattr(args, "global_norm_zjets_source", "nominal"),
    )
    if cache_key in _TRUTH_SF_CACHE:
        return _TRUTH_SF_CACHE[cache_key]
    
    try:
        import ROOT as root

        samples_raw = getattr(args, "samples", "") or ""
        tokens = [s.strip() for s in samples_raw.split(",") if s.strip()]

        input_dir = getattr(args, "input_dir", "")
        run_tag = "run2" if getattr(args, "isRun2", False) else "run3"

        data_sample = None
        mc_samples = []
        for sample in tokens:
            sample_info = samples_utils.classify_sample(sample)
            if sample_info.role in {"ttbar_data", "zll_data"}:
                data_sample = sample
            else:
                mc_samples.append(sample)

        # Avoid double-counting Z+jets when both nominal and MadGraph are
        # present in settings. Default behavior: keep nominal only.
        zjets_source = str(
            getattr(args, "global_norm_zjets_source", "nominal")
        ).strip().lower()

        selected_zjets = None
        if zjets_source in ("nominal", "madgraph"):
            requested = samples_utils.zll_truth_source_samples(
                args,
                tokens=mc_samples,
                alt=zjets_source == "madgraph",
                zjets_only=True,
                include_fallback=False,
                with_run_tag=False,
            )
            fallback = samples_utils.zll_truth_source_samples(
                args,
                tokens=mc_samples,
                alt=zjets_source != "madgraph",
                zjets_only=True,
                include_fallback=False,
                with_run_tag=False,
            )

            selected_zjets = requested[0] if requested else None
            if selected_zjets is None:
                selected_zjets = fallback[0] if fallback else None
                if selected_zjets is not None:
                    print(
                        "WARNING: Requested global_norm_zjets_source="
                        f"'{zjets_source}' but matching sample was not found; "
                        f"falling back to '{selected_zjets}'"
                    )

            filtered_mc = []
            for s in mc_samples:
                if samples_utils.classify_sample(s).role in {"zll_zjets", "zll_zjets_alt"}:
                    if samples_utils.classify_sample(s).base == selected_zjets:
                        filtered_mc.append(s)
                    continue
                filtered_mc.append(s)
            mc_samples = filtered_mc

        print(
            "INFO: Global norm MC Z+jets source mode = "
            f"{zjets_source}; MC samples used: {','.join(mc_samples)}"
        )

        if not data_sample:
            print("WARNING: No data sample found for global norm computation, falling back to 1.0")
            return 1.0
        if not mc_samples:
            print("WARNING: No MC samples found for global norm computation, falling back to 1.0")
            return 1.0

        def _yield_from_file(file_handle):
            # Prefer unflavoured histogram available in both data and MC.
            candidates = [
                "NOSYS/Zll_basic_final/jet1_pt_Zll_basic_final",
            ]
            for hist_path in candidates:
                hist = file_handle.Get(hist_path)
                if hist:
                    return float(hist.Integral())
            return 0.0

        def _yield_from_path(file_path: str) -> float:
            file_handle = root.TFile.Open(file_path, "READ")
            if not file_handle:
                return 0.0
            try:
                return _yield_from_file(file_handle)
            finally:
                file_handle.Close()

        data_file_path = f"{input_dir}/{data_sample}_{run_tag}.root"
        data_yield = _yield_from_path(data_file_path)

        # If the prepared input_dir contains only pTSplits templates (no inclusive jet1_pt),
        # try the original FastFrames "all/" files if present.
        if data_yield <= 0 and os.path.isdir(f"{input_dir}/all"):
            data_yield = _yield_from_path(f"{input_dir}/all/{data_sample}_{run_tag}.root")

        if data_yield <= 0:
            raise ValueError(f"Data yield is {data_yield}, expected > 0")

        mc_yield = 0.0
        for mc_sample in mc_samples:
            mc_file_path = f"{input_dir}/{mc_sample}_{run_tag}.root"
            yield_i = _yield_from_path(mc_file_path)
            if yield_i <= 0 and os.path.isdir(f"{input_dir}/all"):
                yield_i = _yield_from_path(f"{input_dir}/all/{mc_sample}_{run_tag}.root")
            if yield_i <= 0:
                print(f"WARNING: Could not compute yield from MC file {mc_file_path}, skipping")
                continue
            mc_yield += yield_i

        if mc_yield <= 0:
            raise ValueError(f"MC yield is {mc_yield}, expected > 0")

        ratio = data_yield / mc_yield
        print(
            f"INFO: Global yield ratio (data/MC) = {ratio:.6f} "
            f"(data={data_yield:.0f}, MC={mc_yield:.0f})"
        )

        _TRUTH_SF_CACHE[cache_key] = ratio
        return ratio

    except Exception as exc:
        print(f"WARNING: Failed to compute global data/MC yield ratio: {exc}")
        print("         Falling back to normalization factor = 1.0")
        return 1.0


def _truth_sf_ratio_pcbt(args, flavour: str, wp: str, bin_lo: int, bin_hi: int) -> float:
    """Compute a truth SF ratio for Zll as eff_alt/eff_nom.

    Intended for closure tests where pseudo-data corresponds to an alternative
    Zll generator (currently MadGraph) and the prediction is the nominal Zll.

    If the MadGraph sample is not present in the settings sample list, this will
    temporarily add it for the purpose of computing the ratio.
    """

    cache_key = (
        getattr(args, "input_dir", ""),
        getattr(args, "samples", ""),
        getattr(args, "isRun2", False),
        getattr(args, "doPCBT", False),
        getattr(args, "reco_alg", ""),
        flavour,
        wp,
        int(bin_lo),
        int(bin_hi),
    )
    if cache_key in _TRUTH_SF_CACHE:
        return _TRUTH_SF_CACHE[cache_key]

    args_eff = copy.copy(args)
    tokens = _truth_tokens_from_histofiles(args, flavour)

    try:
        # In unified Z+jets-only mode, truth SFs are always computed from
        # nominal Z+jets vs alt Z+jets efficiencies for all flavours.
        zll_nom = samples_utils.zll_truth_source_samples(
            args_eff,
            tokens=tokens,
            alt=False,
            zjets_only=getattr(args_eff, "truth_zjets_only", False),
        )
        zll_alt = samples_utils.zll_truth_source_samples(
            args_eff,
            tokens=tokens,
            alt=True,
            zjets_only=getattr(args_eff, "truth_zjets_only", False),
        )

        zll_tokens = []
        if zll_nom:
            zll_tokens.extend(zll_nom)
        if zll_alt:
            zll_tokens.extend(zll_alt)

        args_eff_zll = copy.copy(args_eff)
        args_eff_zll.samples = ",".join(_dedupe_preserve_order(zll_tokens))

        eff_nom_str, _ = effmc_utils.get_mc_eff_pt_sim(
            flavour, args_eff_zll, wp, bin_lo, bin_hi, zll_alt=False
        )
        eff_alt_str, _ = effmc_utils.get_mc_eff_pt_sim(
            flavour, args_eff_zll, wp, bin_lo, bin_hi, zll_alt=True
        )
        eff_nom = float(eff_nom_str)
        eff_alt = float(eff_alt_str)
        if eff_nom <= 0:
            raise ZeroDivisionError("Nominal efficiency is <= 0")
        ratio = eff_alt / eff_nom
        print(
            f"INFO: Truth SF for {flavour} WP={wp} pT=[{bin_lo},{bin_hi}] "
            f"(Z+jets only): eff_nom={eff_nom:.6f}, eff_alt={eff_alt:.6f}, ratio={ratio:.6f}"
        )
    except Exception as exc:
        # Keep generator robust; if truth SF can't be computed,
        # fall back to 1.0 and let the user proceed.
        print(
            f"WARNING: failed to compute truth SF ratio for flavour='{flavour}', WP='{wp}', "
            f"pT=[{bin_lo},{bin_hi}] ({exc}); falling back to 1.0"
        )
        ratio = 1.0

    _TRUTH_SF_CACHE[cache_key] = ratio
    return ratio


def _global_norm_yield_ratio(args, flavour: str, wp: str, bin_lo: int, bin_hi: int) -> float:
    """Compute a global normalization factor as the yield ratio of events passing WP.
    
    This is pass_events_alt / pass_events_nom (not efficiency, just raw event counts).
    If flavour=='all', computes the total yield across b, c, and l flavors combined.
    Used to scale the overall prediction to match the MadGraph (alt) yield before
    per-WP SFs are applied.
    """
    
    yield_cache_key = (
        "yield",
        getattr(args, "input_dir", ""),
        getattr(args, "samples", ""),
        getattr(args, "isRun2", False),
        getattr(args, "doPCBT", False),
        getattr(args, "reco_alg", ""),
        flavour,
        wp,
        int(bin_lo),
        int(bin_hi),
    )
    if yield_cache_key in _TRUTH_SF_CACHE:
        return _TRUTH_SF_CACHE[yield_cache_key]
    
    args_eff = copy.copy(args)
    samples_raw = getattr(args_eff, "samples", "") or ""
    tokens = [s.strip() for s in samples_raw.split(",") if s.strip()]
    nom_tokens = samples_utils.zll_truth_source_samples(
        args_eff,
        tokens=tokens,
        alt=False,
        zjets_only=getattr(args_eff, "truth_zjets_only", False),
        with_run_tag=True,
    )
    alt_tokens = samples_utils.zll_truth_source_samples(
        args_eff,
        tokens=tokens,
        alt=True,
        zjets_only=getattr(args_eff, "truth_zjets_only", False),
        with_run_tag=True,
    )
    
    try:
        # Read histograms directly via ROOT
        import ROOT as root

        if not nom_tokens or not alt_tokens:
            raise RuntimeError("Could not resolve nominal/alt Zll sources for yield ratio")

        nom_file = root.TFile.Open(f"{args_eff.input_dir}/{nom_tokens[0]}.root", "READ")
        alt_file = root.TFile.Open(f"{args_eff.input_dir}/{alt_tokens[0]}.root", "READ")
        
        if not nom_file or not alt_file:
            raise RuntimeError("Could not open input files for yield ratio")
        
        # If flavour=='all', sum over b, c, l; otherwise use single flavor
        flavors_to_sum = ['b', 'c', 'l'] if flavour == 'all' else [flavour]
        
        pass_nom_total = 0.0
        pass_alt_total = 0.0
        
        for flav in flavors_to_sum:
            # Build histogram name: NOSYS/Zll_basic_final_passPCBTWP{wp}_{flav}/jet1_pt_...
            pass_dir_name = f"Zll_basic_final_passPCBTWP{wp}_{flav}"
            pass_hist_name = f"jet1_pt_{pass_dir_name}"
            
            nom_pass_hist = nom_file.Get(f"NOSYS/{pass_dir_name}/{pass_hist_name}")
            alt_pass_hist = alt_file.Get(f"NOSYS/{pass_dir_name}/{pass_hist_name}")
            
            if not nom_pass_hist or not alt_pass_hist:
                raise RuntimeError(f"Could not find histograms: NOSYS/{pass_dir_name}/{pass_hist_name}")
            
            pass_nom_total += _integral_half_open(
                nom_pass_hist, int(bin_lo), int(bin_hi)
            )
            pass_alt_total += _integral_half_open(
                alt_pass_hist, int(bin_lo), int(bin_hi)
            )
        
        if pass_nom_total <= 0:
            raise ZeroDivisionError("Nominal total pass events <= 0")
        
        ratio = pass_alt_total / pass_nom_total
        
        nom_file.Close()
        alt_file.Close()
        
    except Exception as exc:
        print(
            f"WARNING: failed to compute global norm yield ratio for flavour='{flavour}', WP='{wp}', "
            f"pT=[{bin_lo},{bin_hi}] ({exc}); falling back to 1.0"
        )
        ratio = 1.0
    
    _TRUTH_SF_CACHE[yield_cache_key] = ratio
    return ratio


def _per_flavor_total_yield_ratio(args, flavour: str, bin_lo: int, bin_hi: int) -> float:
    """Compute total yield ratio for a specific flavor (all events, not just passing a WP).
    
    This is total_events_alt / total_events_nom for the given flavor.
    In unified Z+jets-only mode, this uses only Z+jets nominal vs alt yields.
    """
    
    total_yield_cache_key = (
        "total_yield",
        getattr(args, "input_dir", ""),
        flavour,
        int(bin_lo),
        int(bin_hi),
    )
    if total_yield_cache_key in _TRUTH_SF_CACHE:
        return _TRUTH_SF_CACHE[total_yield_cache_key]
    
    try:
        import ROOT as root
        
        # Helper to read a histogram and integrate
        def read_and_integrate_sample(sample_token, flav, lo, hi):
            try:
                sample_stem = _sample_with_run_tag(sample_token, args)
                primary = f"{args.input_dir}/{sample_stem}.root"
                fallback = f"{args.input_dir}/all/{sample_stem}.root"
                f = root.TFile.Open(primary, "READ")
                if (not f or f.IsZombie()) and os.path.isdir(f"{args.input_dir}/all"):
                    f = root.TFile.Open(fallback, "READ")
                if not f or f.IsZombie():
                    return 0.0
                basic_dir = f"Zll_basic_final_{flav}"
                basic_hist = f"jet1_pt_{basic_dir}"
                h = f.Get(f"NOSYS/{basic_dir}/{basic_hist}")
                if not h:
                    val = 0.0
                else:
                    val = _integral_half_open(h, int(lo), int(hi))
                f.Close()
                return val
            except Exception:
                return 0.0
        
        tokens = _truth_tokens_from_histofiles(args, flavour)
        nom_tokens = samples_utils.zll_truth_source_samples(
            args,
            tokens=tokens,
            alt=False,
            zjets_only=getattr(args, "truth_zjets_only", False),
            with_run_tag=False,
        )
        alt_tokens = samples_utils.zll_truth_source_samples(
            args,
            tokens=tokens,
            alt=True,
            zjets_only=getattr(args, "truth_zjets_only", False),
            with_run_tag=False,
        )

        # In LCali templates, MC HistoFiles are often nominal-only by design.
        # If alt Z+jets is not present in HistoFiles, fall back to configured
        # sample list so truth-norm ratio still evaluates alt/nominal.
        if not alt_tokens:
            alt_tokens = samples_utils.zll_truth_source_samples(
                args,
                alt=True,
                zjets_only=getattr(args, "truth_zjets_only", False),
                with_run_tag=False,
            )

        total_nom = sum(
            read_and_integrate_sample(tok, flavour, bin_lo, bin_hi) for tok in nom_tokens
        )
        total_alt = sum(
            read_and_integrate_sample(tok, flavour, bin_lo, bin_hi) for tok in alt_tokens
        )
        
        if total_nom <= 0:
            raise ZeroDivisionError(f"Nominal total events <= 0 for flavor {flavour}")
        
        ratio = total_alt / total_nom
        
        print(
            f"INFO: Norm factor ratio for {flavour} pT=[{bin_lo},{bin_hi}]: "
            f"nom={total_nom:.1f}, alt={total_alt:.1f}, ratio={ratio:.6f} "
        )
        
    except Exception as exc:
        print(
            f"WARNING: failed to compute total yield ratio for flavour='{flavour}', "
            f"pT=[{bin_lo},{bin_hi}] ({exc}); falling back to 1.0"
        )
        ratio = 1.0
    
    _TRUTH_SF_CACHE[total_yield_cache_key] = ratio
    return ratio


def _per_flavor_nominal_yield(args, flavour: str, bin_lo: int, bin_hi: int, wp: Optional[str] = None) -> float:
    """Return the nominal (baseline) total yield for a flavour in a pT range.

    If `wp` is provided, sum pass+fail histograms for that WP; otherwise use the
    total basic histogram for the flavour. Returns 0 on error.
    """
    try:
        import ROOT as root

        nominal_sources = samples_utils.resolve_yield_source_samples(
            args, "zll", source_kind="nominal", zjets_only=True
        )
        if not nominal_sources:
            raise RuntimeError("Could not resolve nominal Zll source for yield lookup")
        nom_file = root.TFile.Open(f"{args.input_dir}/{nominal_sources[0]}.root", "READ")
        if not nom_file:
            raise RuntimeError("Could not open nominal Zll file for yield lookup")

        bin_lo_idx = None
        bin_hi_idx = None
        total = 0.0

        if wp is None:
            basic_dir = f"Zll_basic_final_{flavour}"
            hist_name = f"jet1_pt_{basic_dir}"
            nom_h = nom_file.Get(f"NOSYS/{basic_dir}/{hist_name}")
            if not nom_h:
                raise RuntimeError(f"Could not find histogram NOSYS/{basic_dir}/{hist_name}")
            total = _integral_half_open(nom_h, int(bin_lo), int(bin_hi))
        else:
            pass_dir = f"Zll_basic_final_passPCBTWP{wp}_{flavour}"
            fail_dir = f"Zll_basic_final_failPCBTWP{wp}_{flavour}"
            pass_hist = f"jet1_pt_{pass_dir}"
            fail_hist = f"jet1_pt_{fail_dir}"
            nom_pass = nom_file.Get(f"NOSYS/{pass_dir}/{pass_hist}")
            nom_fail = nom_file.Get(f"NOSYS/{fail_dir}/{fail_hist}")
            if not nom_pass or not nom_fail:
                raise RuntimeError("Could not find pass/fail histograms for nominal yield lookup")
            total = _integral_half_open(nom_pass, int(bin_lo), int(bin_hi)) + _integral_half_open(
                nom_fail, int(bin_lo), int(bin_hi)
            )

        nom_file.Close()
        return float(total)
    except Exception:
        return 0.0


def _global_unitary_flavour_fractions(args):
    """Compute global flavour fractions from unscaled unified Zll source.

    Uses Sherpa Z+jets + unscaled Zll backgrounds from args.samples and args.input_dir.
    Fractions are integrated over all configured pT bins and WP pass/fail regions.
    """

    cache_key = (
        "unitary_global_fractions",
        getattr(args, "input_dir", ""),
        getattr(args, "samples", ""),
        tuple((str(x) for x in getattr(args, "working_points", {}).get("wp", []))),
        tuple(_pt_pairs_from_args(args)),
        bool(getattr(args, "isRun2", False)),
    )
    if cache_key in _TRUTH_SF_CACHE:
        return _TRUTH_SF_CACHE[cache_key]

    tokens = [t.strip() for t in (getattr(args, "samples", "") or "").split(",") if t.strip()]
    source_tokens = samples_utils.zll_truth_source_samples(
        args,
        tokens=tokens,
        alt=False,
        zjets_only=False,
        include_fallback=False,
        with_run_tag=False,
    )

    if not source_tokens:
        print("WARNING: unitary norm model could not resolve source samples; using fallback fractions")
        out = (0.3, 0.2, 0.3)
        _TRUTH_SF_CACHE[cache_key] = out
        return out

    wps = list(getattr(args, "working_points", {}).get("wp", []))
    if not wps:
        print("WARNING: unitary norm model has no working points; using fallback fractions")
        out = (0.3, 0.2, 0.3)
        _TRUTH_SF_CACHE[cache_key] = out
        return out

    fail_wp = max(wps, key=lambda x: int(x))
    pt_pairs = _pt_pairs_from_args(args)

    totals = {"b": 0.0, "c": 0.0, "l": 0.0}
    for flav in ("b", "c", "l"):
        flav_sum = 0.0
        for bin_lo, bin_hi in pt_pairs:
            pass_sum = 0.0
            for wp in wps:
                p_i, _ = _sum_zll_pass_fail_yields_for_samples(
                    source_tokens,
                    args.input_dir,
                    args,
                    flav,
                    str(wp),
                    int(bin_lo),
                    int(bin_hi),
                )
                pass_sum += float(p_i)

            _, fail_val = _sum_zll_pass_fail_yields_for_samples(
                source_tokens,
                args.input_dir,
                args,
                flav,
                str(fail_wp),
                int(bin_lo),
                int(bin_hi),
            )
            flav_sum += pass_sum + float(fail_val)
        totals[flav] = max(0.0, float(flav_sum))

    denom = totals["b"] + totals["c"] + totals["l"]
    if denom <= 0:
        print("WARNING: unitary norm model found zero total yield; using fallback fractions")
        out = (0.3, 0.2, 0.3)
        _TRUTH_SF_CACHE[cache_key] = out
        return out

    fb = totals["b"] / denom
    fc = totals["c"] / denom
    fl = totals["l"] / denom

    min_fl = float(getattr(args, "unitary_min_fl", 1e-6))
    if fl < min_fl:
        if getattr(args, "unitary_warn_on_unphysical", True):
            print(
                f"WARNING: unitary norm model got tiny f_l={fl:.6g}; "
                f"renormalizing with minimum {min_fl:.6g}"
            )
        heavy_sum = fb + fc
        if heavy_sum > 0 and min_fl < 1.0:
            scale = (1.0 - min_fl) / heavy_sum
            fb *= scale
            fc *= scale
            fl = min_fl
        else:
            fb, fc, fl = 0.3, 0.2, 0.3

    print(
        "INFO unitary fractions (Sherpa+bkg, unscaled): "
        f"N_b={totals['b']:.3f}, N_c={totals['c']:.3f}, N_l={totals['l']:.3f}; "
        f"f_b={fb:.6f}, f_c={fc:.6f}, f_l={fl:.6f}"
    )

    out = (fb, fc, fl)
    _TRUTH_SF_CACHE[cache_key] = out
    return out


def _per_flavor_wp_yield_ratio(
    args, flavour: str, wp: str, bin_lo: int, bin_hi: int
) -> float:
    """Compute total yield ratio for a specific flavor and WP.

    This is (pass+fail)_alt / (pass+fail)_nom for the given flavor and WP.
    Used for per-flavor, per-WP normalization factors.
    """

    total_yield_cache_key = (
        "total_yield_wp",
        getattr(args, "input_dir", ""),
        flavour,
        str(wp),
        int(bin_lo),
        int(bin_hi),
    )
    if total_yield_cache_key in _TRUTH_SF_CACHE:
        return _TRUTH_SF_CACHE[total_yield_cache_key]

    try:
        import ROOT as root

        nominal_sources = samples_utils.resolve_yield_source_samples(
            args, "zll", source_kind="nominal", zjets_only=True
        )
        alt_sources = samples_utils.resolve_yield_source_samples(
            args, "zll", source_kind="alt", zjets_only=True
        )
        if not nominal_sources or not alt_sources:
            raise RuntimeError("Could not resolve nominal/alt Zll sources for per-WP yield lookup")
        nom_file = root.TFile.Open(f"{args.input_dir}/{nominal_sources[0]}.root", "READ")
        alt_file = root.TFile.Open(f"{args.input_dir}/{alt_sources[0]}.root", "READ")

        if not nom_file or not alt_file:
            raise RuntimeError("Could not open input files for per-WP total yield ratio")

        pass_dir = f"Zll_basic_final_passPCBTWP{wp}_{flavour}"
        fail_dir = f"Zll_basic_final_failPCBTWP{wp}_{flavour}"
        pass_hist = f"jet1_pt_{pass_dir}"
        fail_hist = f"jet1_pt_{fail_dir}"

        nom_pass = nom_file.Get(f"NOSYS/{pass_dir}/{pass_hist}")
        nom_fail = nom_file.Get(f"NOSYS/{fail_dir}/{fail_hist}")
        alt_pass = alt_file.Get(f"NOSYS/{pass_dir}/{pass_hist}")
        alt_fail = alt_file.Get(f"NOSYS/{fail_dir}/{fail_hist}")

        if not nom_pass or not nom_fail or not alt_pass or not alt_fail:
            raise RuntimeError(
                "Could not find pass/fail histograms for per-WP total yield ratio"
            )

        total_nom = (
            _integral_half_open(nom_pass, int(bin_lo), int(bin_hi))
            + _integral_half_open(nom_fail, int(bin_lo), int(bin_hi))
        )
        total_alt = (
            _integral_half_open(alt_pass, int(bin_lo), int(bin_hi))
            + _integral_half_open(alt_fail, int(bin_lo), int(bin_hi))
        )

        if total_nom <= 0:
            raise ZeroDivisionError(
                f"Nominal total events <= 0 for flavor {flavour}, WP {wp}"
            )

        ratio = total_alt / total_nom

        nom_file.Close()
        alt_file.Close()

    except Exception as exc:
        print(
            f"WARNING: failed to compute per-WP total yield ratio for flavour='{flavour}', "
            f"WP='{wp}', pT=[{bin_lo},{bin_hi}] ({exc}); falling back to 1.0"
        )
        ratio = 1.0

    _TRUTH_SF_CACHE[total_yield_cache_key] = ratio
    return ratio


def fill_job_block(jobdict, args, wp="90"):
    """read the job block settings and add the custom values
    and write into the final config"""
    job_block = jobdict.copy()

    # PCBT-only workflow: always generate PCBt-style job name and POI list
    job_block["Job"] = job_block["Job"] + "_PCBT" + f"_{args.reco_alg}_{args.fit_name}"
    job_block["Job"] = job_block["Job"].replace("{WP}", "")
    if args.fitasimov is True:
        job_block["Job"] = job_block["Job"] + "_Asimov"

    poi_string = ",".join(_build_poi_items(args))
    job_block["POI"] = poi_string
    job_block["RankingPOIName"] = poi_string

    # (legacy cumulative-WP path removed)

    if args.split is False:
        job_block["Job"] = job_block["Job"] + "_inclusive"

    job_block["HistoPath"] = fill_line(jobdict["HistoPath"], args, wp)
    job_block["Label"] = fill_line(jobdict["Label"], args, wp)
    job_block["OutputDir"] = fill_line(jobdict["OutputDir"], args, wp)
    return job_block


def fill_fit_block(fitdict, args):
    """read the fit block settings and write to final config"""
    fit_block = fitdict.copy()

    pois = ",".join(_build_poi_items(args))
    if getattr(args, 'do_lhscan', True):
        fit_block["doLHscan"] = pois
    else:
        # Comment out the LH scan line in the generated config by prefixing
        # the key with '#'. The writer will emit this as a commented line.
        fit_block["#doLHscan"] = pois
    return fit_block

def fill_region_block(dict_list, args):
    """read the region block settings
    and fill fit parameter values"""

    if args.split is False:
        jet_pt = {"pt0": [0, 0]}
    else:
        jet_pt = args.jet_pt

    b_enhanced_list = []
    lc_enhanced_list = []
    Zll_enhanced_list = []
    for reg_dic in dict_list:
        if "B_ENHANCED" in reg_dic["Region"]:
            b_enhanced_list.append(reg_dic)
        elif "Zll_ENHANCED" in reg_dic["Region"]:
            Zll_enhanced_list.append(reg_dic)
        else:
            # PCBT-only: only include the PCBt-style c/l-enhanced regions
            if "CL_ENHANCED_2B" in reg_dic["Region"]:
                lc_enhanced_list.append(reg_dic)

    wps = args.working_points["wp"]

    regions_list = []
    # b-enhanced loop
    for key, value in jet_pt.items():
        for reg_dic in b_enhanced_list:
            b_reg_dic = b_enhanced_region_filler(args, value, reg_dic, wps)
            if isinstance(b_reg_dic, list):
                for reg in b_reg_dic:
                    regions_list.append(reg)
            else:
                regions_list.append(b_reg_dic)
    # Zll-enhanced loop            
    for key, value in jet_pt.items():
        for reg_dic in Zll_enhanced_list:
            Zll_reg_dic = Zll_enhanced_region_filler(args, value, reg_dic, wps)
            if isinstance(Zll_reg_dic, list):
                for reg in Zll_reg_dic:
                    regions_list.append(reg)
            else:
                regions_list.append(Zll_reg_dic)

    # cl-enhanced permutations
    for pT_perm in itertools.combinations_with_replacement(jet_pt.keys(), 2):
        for reg_dic in lc_enhanced_list:
            cl_reg_dic = cl_enhanced_region_filler(args, jet_pt, pT_perm, reg_dic, wps)
            if isinstance(cl_reg_dic, list):
                for reg in cl_reg_dic:
                    regions_list.append(reg)
            else:
                regions_list.append(cl_reg_dic)

    regions_list.extend(split_region_blocks(args))
    return regions_list


def b_enhanced_region_filler(args, pTbin, reg_dic, wps):
    """return a b-enhanced region dictionary
    which is properly filled with settings
    according to PCBT or cumulative fit"""

    bin_lo = pTbin[0]
    bin_hi = pTbin[1]
    filled_reg = reg_dic.copy()
    filled_reg["Label"]     = fill_pt_range(reg_dic["Label"], bin_lo, bin_hi)
    filled_reg["Region"]    = fill_pt_range(reg_dic["Region"], bin_lo, bin_hi)
    filled_reg["DataType"]  = fill_line(filled_reg["DataType"], args)
    
    # PCBt: pass regions expand per WP; FAIL is the explicit untagged PCBT100 bin.
    if "FAIL" in filled_reg["Region"]:
        filled_reg["Region"] = fill_line_PCBT(filled_reg["Region"], args)
        filled_reg["Label"] = fill_line_PCBT(filled_reg["Label"], args)
        return filled_reg
    reg_list = []
    for wp in wps:
        filled_reg_pcbt = filled_reg.copy()
        filled_reg_pcbt["Region"] = fill_line_PCBT(
            filled_reg_pcbt["Region"], args, wp
        )
        filled_reg_pcbt["Label"] = fill_line_PCBT(
            filled_reg_pcbt["Label"], args, wp
        )
        reg_list.append(filled_reg_pcbt)
    return reg_list


def Zll_enhanced_region_filler(args, pTbin, reg_dic, wps):
    """return a Zll-enhanced region dictionary
    which is properly filled with settings
    according to PCBT or cumulative fit"""

    bin_lo = pTbin[0]
    bin_hi = pTbin[1]
    filled_reg = reg_dic.copy()
    filled_reg["Label"]     = fill_pt_range(reg_dic["Label"], bin_lo, bin_hi)
    filled_reg["Region"]    = fill_pt_range(reg_dic["Region"], bin_lo, bin_hi)
    filled_reg["DataType"]  = fill_line(filled_reg["DataType"], args)
    
    # PCBt: pass regions expand per WP; FAIL is the explicit untagged PCBT100 bin.
    if "FAIL" in filled_reg["Region"]:
        filled_reg["Region"] = fill_line_PCBT(filled_reg["Region"], args)
        filled_reg["Label"] = fill_line_PCBT(filled_reg["Label"], args)
        return filled_reg
    reg_list = []
    for wp in wps:
        filled_reg_pcbt = filled_reg.copy()
        filled_reg_pcbt["Region"] = fill_line_PCBT(
            filled_reg_pcbt["Region"], args, wp
        )
        filled_reg_pcbt["Label"] = fill_line_PCBT(
            filled_reg_pcbt["Label"], args, wp
        )
        reg_list.append(filled_reg_pcbt)
    return reg_list


def cl_enhanced_region_filler(args, pTbin, pT_perm, reg_dic, wps):
    """return a c/l-enhanced region dictionary
    which is properly filled with settings
    according to PCBT or cumulative fit"""

    ptW1_lo = str(pTbin[pT_perm[1]][0])
    ptW1_hi = str(pTbin[pT_perm[1]][1])
    ptW2_lo = str(pTbin[pT_perm[0]][0])
    ptW2_hi = str(pTbin[pT_perm[0]][1])
    filled_reg = reg_dic.copy()
    filled_reg["Region"] = (
        f"{filled_reg['Region']}_{ptW1_lo}{ptW1_hi}_{ptW2_lo}{ptW2_hi}"
    )
    filled_reg["Label"] = f"{filled_reg['Label']}_{ptW1_lo}{ptW1_hi}_{ptW2_lo}{ptW2_hi}"
    filled_reg["DataType"]  = fill_line(filled_reg["DataType"], args)

    reg_list = []
    all_bins = wps.copy()
    all_bins.append("100")
    for wp_perm in itertools.product(all_bins, repeat=2):
        filled_reg_pcbt = filled_reg.copy()
        filled_reg_pcbt["Region"] = fill_line_PCBT(
            filled_reg_pcbt["Region"], args, wp1=wp_perm[0], wp2=wp_perm[1]
        )
        filled_reg_pcbt["Label"] = filled_reg_pcbt["Label"].replace(
            "2 b-tagged", f"{wp_perm[0]}_{wp_perm[1]}"
        )
        reg_list.append(filled_reg_pcbt)
    return reg_list


def electron_split_suffixes(args):
    """Return enabled electron passPCBTWP100 split suffixes."""
    suffixes = []
    if getattr(args, "enable_electron_mlb_splits", False):
        mode = getattr(args, "electron_mlb_split_mode", "none")
        if mode == "low_high":
            suffixes.extend(["mLB_low", "mLB_high"])
        elif mode == "four_bin":
            suffixes.extend(["mLB_0_60", "mLB_60_100", "mLB_100_150", "mLB_150_inf"])
    if getattr(args, "enable_electron_mult3_splits", False):
        mode = getattr(args, "electron_mult3_split_mode", "none")
        if mode == "low_high":
            suffixes.extend(["HyPERScore_low", "HyPERScore_high"])
        elif mode == "four_bin":
            suffixes.extend(
                [
                    "mult3Score_0_025",
                    "mult3Score_025_05",
                    "mult3Score_05_075",
                    "mult3Score_075_1",
                ]
            )
    return suffixes


def muon_gn2_split_specs(args):
    """Deprecated single-side GN2 diagnostic splits.

    Fit-ready muon split regions use `muon_65wp_gn2_split_specs`, preserving
    pair flavour and the original PCBTWP naming convention.
    """
    return []


def muon_65wp_gn2_split_specs(args):
    """Return enabled pair-preserving 65WP raw-GN2 split specs.

    Each spec is `(w1_wp, w2_wp, gn2_state, pair_flavour)`.  The 65WP side
    is split using the corresponding raw GN2 probe alias in FastFrames.
    """
    return region_splits.muon_65wp_gn2_specs(
        getattr(args, "enable_muon_65wp_gn2_splits", False),
        getattr(args, "muon_65wp_split_wps", []) or [],
    )


def split_region_blocks(args):
    regions = []
    data_type = "ASIMOV" if getattr(args, "fitasimov", False) else "DATA"
    if getattr(args, "has_ttbar_sl_samples", False):
        for bin_lo, bin_hi in (tuple(v) for v in args.jet_pt.values()):
            for suffix in electron_split_suffixes(args):
                regions.append(
                    {
                        "Region": f"B_ENHANCED_SPLIT_PCBT100_{suffix}_{bin_lo}_{bin_hi}",
                        "Type": "SIGNAL",
                        "Label": f"b-enh. PCBT100 {suffix}, [{bin_lo}-{bin_hi}] GeV",
                        "VariableTitle": "SV Mass [a.u.]",
                        "Binning": "-10,0,2000,6000",
                        "DataType": data_type,
                    }
                )
        for bin_lo, bin_hi in (tuple(v) for v in args.jet_pt.values()):
            seen_muon_split_regions = set()
            for w1_wp, w2_wp, gn2_state, _pair in muon_65wp_gn2_split_specs(args):
                # Keep the TREx region pT suffix convention aligned with the
                # existing CL-enhanced W1/W2 region expansion.
                for w1_pt, w2_pt in _w_probe_pt_pairs_from_args(args):
                    if w1_pt[0] != bin_lo or w1_pt[1] != bin_hi:
                        continue
                    region_name = region_splits.trex_muon_region_name(
                        w1_wp, w2_wp, gn2_state, w1_pt, w2_pt
                    )
                    if region_name in seen_muon_split_regions:
                        continue
                    seen_muon_split_regions.add(region_name)
                    regions.append(
                        {
                            "Region": region_name,
                            "Type": "SIGNAL",
                            "Label": (
                                f"c/l-enh. PCBT{w1_wp}/PCBT{w2_wp} {gn2_state}, "
                                f"W1 [{w1_pt[0]}-{w1_pt[1]}] GeV, "
                                f"W2 [{w2_pt[0]}-{w2_pt[1]}] GeV"
                            ),
                            "VariableTitle": "SV Mass [a.u.]",
                            "LogScale": True,
                            "Binning": "-10,0,2000,6000",
                            "DataType": data_type,
                        }
                    )
    return regions


def _electron_split_histoname(args, suffix, flavour, bin_lo, bin_hi):
    base = f"Electron_basic_final_{args.reco_alg}_B_passPCBTWP100_{suffix}"
    region = f"{base}_{flavour}" if flavour else base
    return (
        f"pTSplits/{region}/"
        f"jet_bLep_HyPER_SV_mass_pt{bin_lo}to{bin_hi}_{region}"
    )


def _muon_split_histoname(args, base, state, side, flavour):
    region = f"Muon_basic_final_{args.reco_alg}_B_passPCBTWP100_{base}_{state}_{side}{flavour}"
    variable = f"jet_{side}_{args.reco_alg}_SV_mass"
    return f"NOSYS/{region}/{variable}_{region}"


def _muon_65wp_gn2_histoname(args, w1_wp, w2_wp, gn2_state, pair, w1_pt, w2_pt):
    return region_splits.muon_histoname(
        args.reco_alg, w1_wp, w2_wp, gn2_state, pair, w1_pt, w2_pt
    )


def split_sample_blocks(args):
    samples = []
    if not getattr(args, "has_ttbar_sl_samples", False):
        return samples

    flavour_meta = {
        "b": ("b", "b-jets", 41),
        "c": ("c", "c-jets", 38),
        "l": ("light", "light-jets", 50),
    }
    for bin_lo, bin_hi in (tuple(v) for v in args.jet_pt.values()):
        for suffix in electron_split_suffixes(args):
            region_name = f"B_ENHANCED_SPLIT_PCBT100_{suffix}_{bin_lo}_{bin_hi}"
            for flavour, (sample_flavour, title, color) in flavour_meta.items():
                samples.append(
                    {
                        "Sample": f"{sample_flavour}_jets_fail_split_{suffix}_{bin_lo}_{bin_hi}",
                        "Type": "BACKGROUND" if flavour != "b" else "SIGNAL",
                        "HistoFiles": fill_line("{MCsamples}", args),
                        "Title": f"{title} {suffix} [{bin_lo}-{bin_hi}] GeV",
                        "HistoNames": _electron_split_histoname(args, suffix, flavour, bin_lo, bin_hi),
                        "FillColor": color,
                        "LineColor": color,
                        "Regions": region_name,
                    }
                )
            samples.append(
                {
                    "Sample": f"data_jets_fail_split_{suffix}_{bin_lo}_{bin_hi}",
                    "Type": "DATA",
                    "HistoFiles": fill_line("{data}", args),
                    "Title": "data",
                    "HistoNames": _electron_split_histoname(args, suffix, "", bin_lo, bin_hi),
                    "Regions": region_name,
                }
            )

    colour = {"b": 41, "c": 38, "l": 50}
    for w1_wp, w2_wp, gn2_state, pair in muon_65wp_gn2_split_specs(args):
        for w1_pt, w2_pt in _w_probe_pt_pairs_from_args(args):
            region_name = region_splits.trex_muon_region_name(
                w1_wp, w2_wp, gn2_state, w1_pt, w2_pt
            )
            sample_name = _muon_65wp_gn2_sample_name(w1_wp, w2_wp, gn2_state, pair, w1_pt, w2_pt)
            dominant = "b" if "b" in pair else "c" if "c" in pair else "l"
            samples.append(
                {
                    "Sample": sample_name,
                    "Type": "BACKGROUND",
                    "HistoFiles": fill_line("{MCsamples}", args),
                    "Title": f"{pair} PCBT{w1_wp}/PCBT{w2_wp} {gn2_state}",
                    "HistoNames": _muon_65wp_gn2_histoname(args, w1_wp, w2_wp, gn2_state, pair, w1_pt, w2_pt),
                    "FillColor": colour[dominant],
                    "LineColor": colour[dominant],
                    "Regions": region_name,
                }
            )
    return samples



def fill_sample_block(dict_list, args, wp="90"):
    """read the sample block settings and write to final config"""

    if args.split is False:
        jet_pt = {"pt0": [0, 0]}
    else:
        jet_pt = args.jet_pt

    b_enhanced_list = []
    lc_enhanced_list = []
    Zll_enhanced_list =[]
    for samp_dic in dict_list:
        if "clenh_" in samp_dic["Sample"]:
            # PCBT-only: only include 2B PCBt c/l-enhanced samples
            if "clenh_2B_" in samp_dic["Sample"]:
                lc_enhanced_list.append(samp_dic)
        elif "Zllenh_" in samp_dic["Sample"]:
            Zll_enhanced_list.append(samp_dic)
        else:
            b_enhanced_list.append(samp_dic)

    samples_list = []
    # b-enhanced loop
    for key, value in jet_pt.items():
        for samp_dic in b_enhanced_list:
            b_samp_dic = b_enhanced_sample_filler(args, value, samp_dic, wp)
            if isinstance(b_samp_dic, list):
                samples_list.extend(b_samp_dic)
            else:
                samples_list.append(b_samp_dic)
    # Zll-enhanced loop
    for key, value in jet_pt.items():
        for samp_dic in Zll_enhanced_list:
            Zll_samp_dic = b_enhanced_sample_filler(args, value, samp_dic, wp) #b_enhanced sample filler should work here
            if isinstance(Zll_samp_dic, list):
                samples_list.extend(Zll_samp_dic)
            else:
                samples_list.append(Zll_samp_dic)

    # cl-enhanced permutations
    for pT_perm in itertools.combinations_with_replacement(jet_pt.keys(), 2):
        for samp_dic in lc_enhanced_list:
            cl_samp_dic = cl_enhanced_sample_filler(args, jet_pt, pT_perm, samp_dic, wp)
            if isinstance(cl_samp_dic, list):
                for samp in cl_samp_dic:
                    samples_list.append(samp)
            else:
                samples_list.append(cl_samp_dic)
    samples_list.extend(split_sample_blocks(args))
    return samples_list


def b_enhanced_sample_filler(args, pTbin, samp_dic, wp):
    """return a sample for b-enhanced reg dictionary
    which is properly filled with settings
    according to PCBT or cumulative fit"""

    bin_lo = pTbin[0]
    bin_hi = pTbin[1]

    wps = args.working_points["wp"]

    filled_samp = samp_dic.copy()
    filled_samp["Sample"] = fill_pt_range(samp_dic["Sample"], bin_lo, bin_hi)
    filled_samp["Title"] = fill_pt_range(samp_dic["Title"], bin_lo, bin_hi)
    filled_samp["Regions"] = fill_pt_range(samp_dic["Regions"], bin_lo, bin_hi)
    filled_samp["HistoNames"] = fill_pt_range(samp_dic["HistoNames"], bin_lo, bin_hi)

    # PCBT-only sample filling. Pass samples are expanded per tight WP.
    # FAIL samples are the untagged bin and read the PCBTWP100 pass histograms
    # directly; there is no intermediate failPCBTWP90 -> passPCBTWP100 remap.
    if "fail" in filled_samp["Sample"]:
        fail_wp = get_fail_region_wp()
        filled_samp["Regions"] = fill_line_PCBT(filled_samp["Regions"], args)
        histo_name = fill_line(filled_samp["HistoNames"], args, fail_wp)
        histo_name = _fail_histoname_to_untagged_pass(histo_name)
        filled_samp["HistoNames"] = fill_line_PCBT(histo_name, args, fail_wp)
        filled_samp["HistoFiles"] = fill_line(samp_dic["HistoFiles"], args, fail_wp)
        return filled_samp
    samp_list = []
    for wpi in wps:
        filled_samp_pcbt = filled_samp.copy()
        filled_samp_pcbt["Sample"] = filled_samp_pcbt["Sample"].replace("pass", f"pass_pcbt{wpi}")
        filled_samp_pcbt["Regions"] = fill_line_PCBT(filled_samp_pcbt["Regions"], args, wpi)
        filled_samp_pcbt["HistoNames"] = fill_line(filled_samp_pcbt["HistoNames"], args, wpi)
        filled_samp_pcbt["HistoNames"] = fill_line_PCBT(filled_samp_pcbt["HistoNames"], args)
        filled_samp_pcbt["HistoFiles"] = fill_line(samp_dic["HistoFiles"], args, wpi)
        samp_list.append(filled_samp_pcbt)
    return samp_list
#can just use the same fn as b_enhanced sample filler for Zll here

def cl_enhanced_sample_filler(args, pTbin, pT_perm, samp_dic, wp):
    """return a sample for c/l-enhanced reg dictionary
    which is properly filled with settings
    according to PCBT or cumulative fit"""

    ptW1_lo = str(pTbin[pT_perm[1]][0])
    ptW1_hi = str(pTbin[pT_perm[1]][1])
    ptW2_lo = str(pTbin[pT_perm[0]][0])
    ptW2_hi = str(pTbin[pT_perm[0]][1])

    wps = args.working_points["wp"]

    filled_samp = samp_dic.copy()
    filled_samp["Sample"] = (
        f"{filled_samp['Sample']}_{ptW1_lo}{ptW1_hi}_{ptW2_lo}{ptW2_hi}"
    )
    filled_samp["HistoFiles"] = fill_line(samp_dic["HistoFiles"], args, wp)
    pt_suff = ""
    if args.split is True:
        pt_suff = f"_ptW1_{ptW1_lo}to{ptW1_hi}_ptW2_{ptW2_lo}to{ptW2_hi}"
    filled_samp["HistoNames"] = filled_samp["HistoNames"].replace("SV_mass", f"SV_mass{pt_suff}")
    filled_samp["HistoNames"] = fill_line(filled_samp["HistoNames"], args, wp)
    filled_samp["Regions"] = (
        f"{filled_samp['Regions']}_{ptW1_lo}{ptW1_hi}_{ptW2_lo}{ptW2_hi}"
    )

    samp_list = []
    all_bins = wps.copy()
    all_bins.append("100")
    for wp_perm in itertools.product(all_bins, repeat=2):
        filled_samp_pcbt = filled_samp.copy()
        filled_samp_pcbt["Sample"] = fill_line_PCBT(
            filled_samp_pcbt["Sample"], args, wp1=wp_perm[0], wp2=wp_perm[1]
        )
        filled_samp_pcbt["Regions"] = fill_line_PCBT(
            filled_samp_pcbt["Regions"], args, wp1=wp_perm[0], wp2=wp_perm[1]
        )
        filled_samp_pcbt["HistoNames"] = fill_line_PCBT(
            filled_samp_pcbt["HistoNames"], args, wp1=wp_perm[0], wp2=wp_perm[1]
        )
        samp_list.append(filled_samp_pcbt)
    return samp_list




def fill_normfa_block_pcbt(dict_list, args):
    """read the norm factor block settings
    for the PCTB fit and write to final config"""

    if args.split is False:
        jet_pt = {"pt0": [0, 0]}
    else:
        jet_pt = args.jet_pt

    SF_list = []
    SquareSF_list = []
    AntiSF_list = []
    SquareAntiSF_list = []
    for norm_dic in dict_list:
        if norm_dic["NormFactor"].startswith("SF"):
            SF_list.append(norm_dic)
        elif norm_dic["NormFactor"].startswith("SquaredSF"):
            SquareSF_list.append(norm_dic)
        elif norm_dic["NormFactor"].startswith("SquaredAntiSF"):
            SquareAntiSF_list.append(norm_dic)
        elif norm_dic["NormFactor"].startswith("Anti"):
            AntiSF_list.append(norm_dic)
        else:
            fail(f"NormFactor named {norm_dic['NormFactor']} format not allowed")

    wps = args.working_points["wp"]

    normfa_list = []
    # here we deal with the SF terms
    for key, value in jet_pt.items():
        bin_lo = value[0]
        bin_hi = value[1]
        for normfactor_dic in SF_list:
            filled_normfactor = normfactor_dic.copy()
            jet_flavour = filled_normfactor["NormFactor"].partition("SF")[2]
            created_blocks_by_name = {}
            for wp in wps:
                filled_normfactor_pcbt = filled_normfactor.copy()
                wp_param = _pcbt_wp_for_sf_param(args, jet_flavour, wp)
                normfactor_name = (
                    f"{filled_normfactor_pcbt['NormFactor']}_pcbt{wp_param}_{bin_lo}_{bin_hi}"
                )
                samples_list = filled_normfactor_pcbt["Samples"]
                filled_sample_list = pt_binned_samples_list(
                    args,
                    "SF",
                    jet_pt,
                    samples_list,
                    jet_flavour,
                    bin_lo,
                    bin_hi,
                    wp,
                )
                # If multiple WP bins map onto the same parameter name (e.g. merged light 65/70),
                # attach all relevant samples to the first created NormFactor block instead of
                # defining the same NormFactor twice.
                if normfactor_name in created_blocks_by_name:
                    existing_block = created_blocks_by_name[normfactor_name]
                    existing_block["Samples"] = _merge_samples_value(
                        existing_block.get("Samples"), filled_sample_list
                    )
                    continue

                # Default behaviour for other flavours / WPs
                filled_normfactor_pcbt["NormFactor"] = normfactor_name
                filled_normfactor_pcbt["Samples"] = filled_sample_list
                # Optional explicit constraint for the 65-0 light SF. This is
                # independent of the tail-bin merge; when the bins are merged,
                # no distinct SFl_65_0 parameter is emitted to constrain.
                if not (getattr(args, "merge_SFl_65_70_PCBT", False) and jet_flavour == "l" and wp == "65"):
                    if (
                        jet_flavour == "l"
                        and wp == "65"
                        and getattr(args, "fix_SFl_65_0_to_one", False)
                    ):
                        filled_normfactor_pcbt["Max"] = 1
                        filled_normfactor_pcbt["Min"] = 1

                filled_normfactor_pcbt.update(
                    _sf_parameter_update(
                        args,
                        jet_flavour,
                        lambda: _get_cdi_sf_value(args, jet_flavour, wp, bin_lo, bin_hi),
                        lambda: _truth_sf_ratio_pcbt(args, jet_flavour, wp, bin_lo, bin_hi),
                    )
                )
                
                normfa_list.append(filled_normfactor_pcbt)
                created_blocks_by_name[normfactor_name] = filled_normfactor_pcbt
                # NOTE: merged per-flavour Norm_cl blocks are handled later
                # in the per-flavor normalization sections. Do not create
                # Norm_cl_pcbt* blocks here to avoid duplicate / partial
                # sample lists.

    # here we deal with the Anti SF terms
    for key, value in jet_pt.items():
        bin_lo = value[0]
        bin_hi = value[1]
        for normfactor_dic in AntiSF_list:
            filled_normfactor = normfactor_dic.copy()
            jet_flavour = filled_normfactor["NormFactor"].partition("AntiSF")[2]
            filled_normfactor["NormFactor"] = (
                f"{filled_normfactor['NormFactor']}_{bin_lo}_{bin_hi}"
            )
            samples_list = filled_normfactor["Samples"]
            filled_sample_list = pt_binned_samples_list(
                args,
                "AntiSF",
                jet_pt,
                samples_list,
                jet_flavour,
                bin_lo,
                bin_hi,
            )
            filled_normfactor["Samples"] = filled_sample_list
            AntiSF_PCBT = get_antiSF_pcbt(args, wps, jet_flavour, bin_lo, bin_hi)
            # If user requested fixing heavy-flavour SFs to CDI, evaluate
            # the AntiSF expression numerically using CDI SF values and
            # emit a constant Nominal for the AntiSF block. This makes the
            # AntiSF a fixed number consistent with the CDI heavy-flavour SFs
            # (per-WP CDI if available; falls back to 1.0 where missing).
            # Keep AntiSF as an expression even when CDI-fix is requested.
            # The per-WP SF parameters (SFb/SFc) are fixed to CDI elsewhere,
            # so the expression will evaluate to the CDI-consistent AntiSF.
            # If user requested fixing heavy-flavour SFs to CDI, evaluate
            # the AntiSF expression numerically using per-WP CDI SF values
            # and emit a constant Nominal for the AntiSF block. Otherwise
            # keep the Expression template so the fit will evaluate it.
            if _sf_reference_source(args, jet_flavour) == "cdi":
                try:
                    numerator = 1.0
                    pass_yields = {}
                    fail_wp = max([str(x) for x in wps], key=lambda x: int(x))
                    for wp in wps:
                        wp_str = str(wp)
                        n_pass_i, _ = effmc_utils.get_mc_pass_fail_yields_pt_sim_allmc(
                            jet_flavour, args, wp_str, bin_lo, bin_hi
                        )
                        pass_yields[wp_str] = float(n_pass_i)
                    _, n_fail = effmc_utils.get_mc_pass_fail_yields_pt_sim_allmc(
                        jet_flavour, args, fail_wp, bin_lo, bin_hi
                    )
                    denom = sum(float(v) for v in pass_yields.values()) + float(n_fail)
                    anti_eff = (float(n_fail) / denom) if denom > 0 else 1e-6
                    for wp in wps:
                        wp_str = str(wp)
                        coeff = (float(pass_yields.get(wp_str, 0.0)) / denom) if denom > 0 else 0.0
                        cdi_sf = _get_cdi_sf_value(args, jet_flavour, wp_str, bin_lo, bin_hi)
                        numerator -= float(cdi_sf) * coeff

                    if anti_eff <= 0:
                        print(
                            f"WARNING: anti_eff <= 0 while computing numeric AntiSF for flav={jet_flavour} pT=[{bin_lo},{bin_hi}] (anti_eff={anti_eff}); using 1e-6"
                        )
                        anti_eff = 1e-6

                    antisf_val = numerator / float(anti_eff)
                    # Debug: log numeric AntiSF for verification
                    try:
                        print(
                            f"INFO: computed numeric AntiSF={antisf_val:.6f} for flav={jet_flavour} pT=[{bin_lo},{bin_hi}] "
                            f"(numerator={numerator:.6f}, anti_eff={anti_eff:.6f})"
                        )
                    except Exception:
                        pass
                    # Keep the Expression for clarity while emitting a constant
                    filled_normfactor["Expression"] = AntiSF_PCBT
                    # Do not emit a numeric Nominal when fixed to CDI; keep only
                    # the Expression and mark the block as Constant for TREx.
                    filled_normfactor.pop("Nominal", None)
                    filled_normfactor["Constant"] = "TRUE"
                except Exception as exc:
                    print(f"WARNING: failed to compute numeric AntiSF for flav={jet_flavour} pT=[{bin_lo},{bin_hi}] ({exc}); falling back to expression")
                    filled_normfactor["Expression"] = AntiSF_PCBT
                    # Still mark as Constant when user requested fix_SFbc_to_cdi
                    filled_normfactor.pop("Nominal", None)
                    filled_normfactor["Constant"] = "TRUE"
                normfa_list.append(filled_normfactor)
            else:
                filled_normfactor["Expression"] = AntiSF_PCBT
                # Ensure Expression-based AntiSF is not marked as constant
                filled_normfactor.pop("Constant", None)
                normfa_list.append(filled_normfactor)

    # here we deal with the Square SF terms
    for key, value in jet_pt.items():
        bin_lo = value[0]
        bin_hi = value[1]
        for normfactor_dic in SquareSF_list:
            filled_normfactor = normfactor_dic.copy()
            jet_flavour = filled_normfactor["NormFactor"].partition("SquaredSF")[2]
            created_blocks_by_name = {}
            for wp in wps:
                filled_normfactor_pcbt = filled_normfactor.copy()
                wp_param = _pcbt_wp_for_sf_param(args, jet_flavour, wp)
                normfactor_name = (
                    f"{filled_normfactor_pcbt['NormFactor']}_pcbt{wp_param}_{bin_lo}_{bin_hi}"
                )
                samples_list = filled_normfactor_pcbt["Samples"]
                filled_normfactor_pcbt["Samples"] = (
                    f"{filled_normfactor_pcbt['Samples'][0]}_{bin_lo}{bin_hi}_{bin_lo}{bin_hi}"
                )
                filled_normfactor_pcbt["Samples"] = fill_line_PCBT(
                    filled_normfactor_pcbt["Samples"], args, wp1=wp, wp2=wp
                )
                if normfactor_name in created_blocks_by_name:
                    existing_block = created_blocks_by_name[normfactor_name]
                    existing_block["Samples"] = _merge_samples_value(
                        existing_block.get("Samples"), filled_normfactor_pcbt["Samples"]
                    )
                    continue

                filled_normfactor_pcbt["NormFactor"] = normfactor_name
                filled_normfactor_pcbt["Expression"] = fill_line(
                    filled_normfactor_pcbt["Expression"], args, wp, bin_lo, bin_hi
                )
                filled_normfactor_pcbt["Expression"] = filled_normfactor_pcbt[
                    "Expression"
                ].replace("SFb", f"SFb_pcbt{wp}_{bin_lo}_{bin_hi}")
                filled_normfactor_pcbt["Expression"] = filled_normfactor_pcbt[
                    "Expression"
                ].replace("SFc", f"SFc_pcbt{wp}_{bin_lo}_{bin_hi}")
                filled_normfactor_pcbt["Expression"] = filled_normfactor_pcbt[
                    "Expression"
                ].replace(
                    "SFl",
                    f"SFl_pcbt{_pcbt_wp_for_sf_param(args, 'l', wp)}_{bin_lo}_{bin_hi}",
                )
                normfa_list.append(filled_normfactor_pcbt)
                created_blocks_by_name[normfactor_name] = filled_normfactor_pcbt

    # here we deal with the Square AntiSF terms
    for key, value in jet_pt.items():
        bin_lo = value[0]
        bin_hi = value[1]
        for normfactor_dic in SquareAntiSF_list:
            filled_normfactor = normfactor_dic.copy()
            jet_flavour = filled_normfactor["NormFactor"].partition("SquaredAntiSF")[2]
            filled_normfactor["NormFactor"] = (
                f"{filled_normfactor['NormFactor']}_{bin_lo}_{bin_hi}"
            )
            filled_normfactor["Samples"] = (
                f"{filled_normfactor['Samples'][0]}_{bin_lo}{bin_hi}_{bin_lo}{bin_hi}"
            )
            filled_normfactor["Samples"] = fill_line_PCBT(
                filled_normfactor["Samples"], args, wp1="100", wp2="100"
            )
            AntiSFSquared_PCBT = get_antiSF_pcbt(
                args, wps, jet_flavour, bin_lo, bin_hi, option=2
            )
            # If user requested fixing heavy-flavour SFs to CDI, compute the
            # numeric squared AntiSF and emit it as a constant. Otherwise
            # keep the expression template.
            if _sf_reference_source(args, jet_flavour) == "cdi":
                try:
                    numerator = 1.0
                    pass_yields = {}
                    fail_wp = max([str(x) for x in wps], key=lambda x: int(x))
                    for wp in wps:
                        wp_str = str(wp)
                        n_pass_i, _ = effmc_utils.get_mc_pass_fail_yields_pt_sim_allmc(
                            jet_flavour, args, wp_str, bin_lo, bin_hi
                        )
                        pass_yields[wp_str] = float(n_pass_i)
                    _, n_fail = effmc_utils.get_mc_pass_fail_yields_pt_sim_allmc(
                        jet_flavour, args, fail_wp, bin_lo, bin_hi
                    )
                    denom = sum(float(v) for v in pass_yields.values()) + float(n_fail)
                    anti_eff = (float(n_fail) / denom) if denom > 0 else 1e-6
                    for wp in wps:
                        wp_str = str(wp)
                        coeff = (float(pass_yields.get(wp_str, 0.0)) / denom) if denom > 0 else 0.0
                        cdi_sf = _get_cdi_sf_value(args, jet_flavour, wp_str, bin_lo, bin_hi)
                        numerator -= float(cdi_sf) * coeff

                    if anti_eff <= 0:
                        print(
                            f"WARNING: anti_eff <= 0 while computing numeric SquaredAntiSF for flav={jet_flavour} pT=[{bin_lo},{bin_hi}] (anti_eff={anti_eff}); using 1e-6"
                        )
                        anti_eff = 1e-6

                    antisf_val = numerator / float(anti_eff)
                    antisf_sq = float(antisf_val) * float(antisf_val)
                    # Debug: log numeric Squared AntiSF for verification
                    try:
                        print(
                            f"INFO: computed numeric SquaredAntiSF={antisf_sq:.6f} for flav={jet_flavour} pT=[{bin_lo},{bin_hi}] "
                            f"(numerator={numerator:.6f}, anti_eff={anti_eff:.6f})"
                        )
                    except Exception:
                        pass
                    # Keep the Squared Expression for clarity while emitting a constant
                    filled_normfactor["Expression"] = AntiSFSquared_PCBT
                    # Do not emit a numeric Nominal for squared AntiSF when fixed
                    filled_normfactor.pop("Nominal", None)
                    filled_normfactor["Constant"] = "TRUE"
                except Exception as exc:
                    print(f"WARNING: failed to compute numeric SquaredAntiSF for flav={jet_flavour} pT=[{bin_lo},{bin_hi}] ({exc}); falling back to expression")
                    filled_normfactor["Expression"] = AntiSFSquared_PCBT
                    # Still mark as Constant when user requested fix_SFbc_to_cdi
                    filled_normfactor.pop("Nominal", None)
                    filled_normfactor["Constant"] = "TRUE"
                normfa_list.append(filled_normfactor)
            else:
                filled_normfactor["Expression"] = AntiSFSquared_PCBT
                # Ensure SquaredAntiSF expression blocks are not marked constant
                filled_normfactor.pop("Constant", None)
                normfa_list.append(filled_normfactor)

    # ttbar SL simultaneous-calibration normalization factors.
    # These target only the electron b-lep-probe samples and muon W-probe
    # flavour-combination samples; they intentionally do not match Zll or data.
    args.ttbar_norm_truth_value = lambda norm_name: _ttbar_norm_truth_value(args, norm_name)
    normfa_list.extend(_build_ttbar_sl_norm_factors(args))

    if getattr(args, 'use_unitary_norm_model', False):
        fb, fc, fl = _global_unitary_flavour_fractions(args)

        include_global = not args.noGlobalNorm and not any(
            nf.get("NormFactor") == "Norm." for nf in normfa_list
        )
        if args.noGlobalNorm:
            print("WARNING: use_unitary_norm_model=True with noGlobalNorm=True; global Norm. will not be emitted")

        norm_l_nominal = (1.0 - fb - fc) / fl if fl > 0 else 1.0
        if getattr(args, "unitary_warn_on_unphysical", True) and not (0.0 <= norm_l_nominal <= 7.0):
            print(
                f"WARNING: nominal implied Norm_l={norm_l_nominal:.6g} is outside [0,5]"
            )

        normfa_list.extend(
            _build_unitary_norm_factors(fb, fc, fl, include_global=include_global)
        )
        print("INFO: Using unitary norm model with floating Norm_b/Norm_c and derived Norm_l")
        return normfa_list

    has_zll_norms = _has_zll_normfactor_samples(args)
    if not has_zll_norms and (
        getattr(args, "per_flavor_norm_ptbins", False)
        or getattr(args, "per_flavor_norm", False)
    ):
        print(
            "INFO: Skipping Zll per-flavour NormFactors because no Zll samples "
            "are configured."
        )

    if getattr(args, 'per_flavor_norm_ptbins', False):
        if not has_zll_norms:
            return normfa_list
        norm_blocks = _build_zll_ptbin_norm_factors(
            args,
            lambda flav, lo, hi: _per_flavor_total_yield_ratio(args, flav, lo, hi),
            lambda flav, lo, hi, wp=None: _per_flavor_nominal_yield(
                args, flav, lo, hi, wp=wp
            ),
        )
        _append_logged_zll_norms(normfa_list, norm_blocks, "per-flavor pT-bin")
        return normfa_list

    elif getattr(args, 'per_flavor_norm', False):
        if not has_zll_norms:
            return normfa_list

        norm_blocks = _build_zll_global_norm_factors(
            args,
            lambda flav, lo, hi: _per_flavor_total_yield_ratio(args, flav, lo, hi),
        )
        _append_logged_zll_norms(normfa_list, norm_blocks, "global per-flavor")
        return normfa_list
    elif not args.noGlobalNorm:
        overall_norm = _global_normfactor_block(
            "Norm.", "*", nominal=3.0, floating=True
        )
        
        # If fix_global_norm_to_truth is enabled, compute data/MC ratio and fix it
        if getattr(args, 'fix_global_norm_to_truth', False):
            norm_val = _global_yield_data_over_mc(args)
            overall_norm["Nominal"] = norm_val
            overall_norm["Constant"] = True
            print(f"INFO: Fixing global normalization to truth (data/MC): {norm_val:.6f}")
        # Otherwise, if apply_global_norm_constant is enabled, set Nominal to precomputed value and fix it
        elif getattr(args, 'apply_global_norm_constant', False):
            norm_val = getattr(args, 'global_norm_factor_value', 1.0)
            overall_norm["Nominal"] = norm_val
            overall_norm["Constant"] = True
            print(f"INFO: Applying global normalization factor as Constant: {norm_val}")

        normfa_list.append(overall_norm)
    return normfa_list


def get_antiSF_pcbt(args, wps, jet_flavour, bin_lo, bin_hi, option=1):
    """return string for antiSF expression
    in the case of a PCBT fit"""

    pass_yields = {}
    fail_wp = max([str(x) for x in wps], key=lambda x: int(x))

    for wp in wps:
        wp_str = str(wp)
        n_pass_i, _ = effmc_utils.get_mc_pass_fail_yields_pt_sim_allmc(
            jet_flavour, args, wp_str, bin_lo, bin_hi
        )
        pass_yields[wp_str] = float(n_pass_i)

    _, n_fail = effmc_utils.get_mc_pass_fail_yields_pt_sim_allmc(
        jet_flavour, args, fail_wp, bin_lo, bin_hi
    )
    n_fail = float(n_fail)

    denom = sum(float(v) for v in pass_yields.values()) + n_fail
    if denom > 0.0:
        anti_eff = n_fail / denom
        pass_coeffs = {k: float(v) / denom for k, v in pass_yields.items()}
    else:
        print(
            f"WARNING: zero denominator while building AntiSF coeffs for "
            f"flav={jet_flavour} pT=[{bin_lo},{bin_hi}]; using tiny fail fraction"
        )
        anti_eff = 1e-6
        pass_coeffs = {str(wp): 0.0 for wp in wps}

    AntiSF_PCBT = "(1"
    for wp in wps:
        wp_str = str(wp)
        wp_param = _pcbt_wp_for_sf_param(args, jet_flavour, wp_str)
        coeff = float(pass_coeffs.get(wp_str, 0.0))
        AntiSF_PCBT += f"-(SF{jet_flavour}_pcbt{wp_param}_{bin_lo}_{bin_hi}*{coeff:.6f})"

    if anti_eff <= 0:
        print(
            f"WARNING: anti_eff <= 0 for flav={jet_flavour} pT=[{bin_lo},{bin_hi}] "
            f"(anti_eff={anti_eff}); using 1e-6"
        )
        anti_eff = 1e-6

    normalise_antisf = f")/({anti_eff:.6f})"
    AntiSF_PCBT += normalise_antisf
    if option == 2:
        AntiSF_PCBT = "(" + AntiSF_PCBT + ")*(" + AntiSF_PCBT + ")"
    AntiSF_PCBT += ":"
    range_items = []
    for wp in wps:
        wp_param = _pcbt_wp_for_sf_param(args, jet_flavour, wp)
        range_items.append(
            f"SF{jet_flavour}_pcbt{wp_param}_{bin_lo}_{bin_hi}" #[1,0.1,5.0]"
        )
    AntiSF_PCBT += ",".join(_dedupe_preserve_order(range_items))
    return AntiSF_PCBT



def fill_normfa_block(dict_list, args, wp):
    """Legacy entrypoint kept for compatibility.

    Delegate to the PCBT-specific implementation. The original cumulative-WP
    implementation was removed as this codebase is PCBt-only.
    """
    return fill_normfa_block_pcbt(dict_list, args)



def pt_binned_samples_list(
    args, which_sf, jet_pt, samples_list, jet_flavour, bin_lo, bin_hi, wp=""
):
    """check sample list associated to a norm factor
    return a list that accounts for flavour and pt of jet"""

    filled_sample_list = ""
    for samp in samples_list:
        if samp.startswith("clenh_"):
            if which_sf == "SF":
                # PCBt-only: handle 2B c/l-enhanced SF samples
                if samp.startswith("clenh_2B"):
                    mod_samp = two_dimension_flavour_SF(
                        args, samp, jet_pt, jet_flavour, bin_lo, bin_hi, wp
                    )
                    filled_sample_list = filled_sample_list + f",{mod_samp}"
                else:
                    continue
            if which_sf == "AntiSF":
                # PCBt-only: handle 1B antiSF samples mapped to 100 WP partner
                if samp.startswith("clenh_1B"):
                    mod_samp = two_dimension_flavour_AntiSF(
                        args, samp, jet_pt, jet_flavour, bin_lo, bin_hi, "100"
                    )
                    filled_sample_list = filled_sample_list + f",{mod_samp}"
                else:
                    continue
        else:
            if "pass" in samp:
                samp = samp.replace("pass", f"pass_pcbt{wp}")
            entry = f"{samp}_{bin_lo}_{bin_hi}"
            filled_sample_list = f"{filled_sample_list},{entry}" if filled_sample_list else entry
            if which_sf == "AntiSF" and samp.endswith("_jets_fail") and electron_split_suffixes(args):
                split_entry = f"{samp}_split_*_{bin_lo}_{bin_hi}"
                filled_sample_list = f"{filled_sample_list},{split_entry}"
    split_samples = muon_65wp_gn2_parameter_samples(
        args, which_sf, jet_flavour, bin_lo, bin_hi, wp
    )
    if split_samples:
        filled_sample_list = _merge_samples_value(filled_sample_list, split_samples)
    return filled_sample_list


def muon_65wp_gn2_parameter_samples(args, which_sf, jet_flavour, bin_lo, bin_hi, wp=""):
    """Samples for 65WP raw-GN2 split regions that inherit existing SF/AntiSF blocks."""
    if not getattr(args, "enable_muon_65wp_gn2_splits", False):
        return ""

    target_pt = (int(bin_lo), int(bin_hi))
    samples = []
    for w1_wp, w2_wp, gn2_state, pair in muon_65wp_gn2_split_specs(args):
        w1_flavour, w2_flavour = pair[0], pair[1]
        for w1_pt, w2_pt in _w_probe_pt_pairs_from_args(args):
            sample = _muon_65wp_gn2_sample_name(w1_wp, w2_wp, gn2_state, pair, w1_pt, w2_pt)
            if (
                which_sf == "SF"
                and str(wp) == w1_wp
                and jet_flavour == w1_flavour
                and target_pt == w1_pt
            ):
                samples.append(sample)
            if (
                which_sf == "SF"
                and str(wp) == w2_wp
                and jet_flavour == w2_flavour
                and target_pt == w2_pt
            ):
                samples.append(sample)
            if (
                which_sf == "AntiSF"
                and w1_wp == get_fail_region_wp()
                and jet_flavour == w1_flavour
                and target_pt == w1_pt
            ):
                samples.append(sample)
            if (
                which_sf == "AntiSF"
                and w2_wp == get_fail_region_wp()
                and jet_flavour == w2_flavour
                and target_pt == w2_pt
            ):
                samples.append(sample)
    return ", ".join(_dedupe_preserve_order(samples))


def attach_wps_pcbt_perms(
    args, perm_samples, samp, pt_perms, wp, which_jet, same_flav_pcbt=False
):
    """If Cumulative fit it will add to the sample list samp attaching the pt bins
    permutations string. If PCBT it will add all the WP permutations allowed"""

    samples_string = perm_samples
    # PCBT-only: attach all WP permutations (including the virtual '100' bin)
    wps = args.working_points["wp"]
    all_bins = wps.copy()
    all_bins.append("100")
    for wpi in all_bins:
        if same_flav_pcbt is True and wp == wpi:
            continue
        samp_copy = f"{samp}"
        if which_jet == "first":
            samp_copy = fill_line_PCBT(samp_copy, args, wp1=wp, wp2=wpi)
        if which_jet == "second":
            samp_copy = fill_line_PCBT(samp_copy, args, wp1=wpi, wp2=wp)
        samples_string = samples_string + f"{samp_copy}_{pt_perms},"

    return samples_string


def two_dimension_flavour_SF(args, samp, jet_pt, jet_flavour, bin_lo, bin_hi, wp=""):
    """check is flavour couple is ff, fxf or ffx"""
    samp_split = samp.split("_")
    flav_couple = samp_split[2]
    flav_match = [
        index for index, character in enumerate(flav_couple) if character == jet_flavour
    ]
    perm_samples = ""

    # this can be bl, bc, cb, cl, lb, lc
    if len(flav_couple) == 2 and len(flav_match) == 1:
        if flav_match[0] == 0:
            for key, value in jet_pt.items():
                if bin_lo < value[0]:
                    continue
                pt_perms = f"{bin_lo}{bin_hi}_{value[0]}{value[1]}"
                perm_samples = attach_wps_pcbt_perms(
                    args, perm_samples, samp, pt_perms, wp, "first"
                )
        if flav_match[0] == 1:
            for key, value in jet_pt.items():
                if value[0] < bin_lo:
                    continue
                pt_perms = f"{value[0]}{value[1]}_{bin_lo}{bin_hi}"
                perm_samples = attach_wps_pcbt_perms(
                    args, perm_samples, samp, pt_perms, wp, "second"
                )

    # these are non diagonal terms of bb, cc, ll
    if len(flav_couple) == 2 and len(flav_match) == 2:
        for key, value in jet_pt.items():
            if bin_lo < value[0]:
                continue
            pt_perms = f"{bin_lo}{bin_hi}_{value[0]}{value[1]}"
            perm_samples = attach_wps_pcbt_perms(
                args,
                perm_samples,
                samp,
                pt_perms,
                wp,
                "first",
                same_flav_pcbt=True,
            )

    # these are non diagonal terms of bb, cc, ll
    if len(flav_couple) == 2 and len(flav_match) == 2:
        for key, value in jet_pt.items():
            if value[0] < bin_lo:
                continue
            pt_perms = f"{value[0]}{value[1]}_{bin_lo}{bin_hi}"
            perm_samples = attach_wps_pcbt_perms(
                args,
                perm_samples,
                samp,
                pt_perms,
                wp,
                "second",
                same_flav_pcbt=True,
            )

    # this can be bxl, blx, bxc, bcx, cxb, cbx, cxl, clx, lxb, lbx, lxc, lcx
    # position of x does not matter, only one solution
    if len(flav_couple) == 3 and len(flav_match) == 1:
        if flav_match[0] == 0:
            for key, value in jet_pt.items():
                if bin_lo < value[0]:
                    continue
                pt_perms = f"{bin_lo}{bin_hi}_{value[0]}{value[1]}"
                perm_samples = attach_wps_pcbt_perms(
                    args, perm_samples, samp, pt_perms, wp, "first"
                )
        if flav_match[0] == 1:
            for key, value in jet_pt.items():
                if value[0] < bin_lo:
                    continue
                pt_perms = f"{value[0]}{value[1]}_{bin_lo}{bin_hi}"
                perm_samples = attach_wps_pcbt_perms(
                    args, perm_samples, samp, pt_perms, wp, "second"
                )

    ##bxb, bbx, cxc, ccx, lxl, llx
    # x position can either be 1 or 2
    # moreover its position is targe flavour+1
    if len(flav_couple) == 3 and len(flav_match) == 2:
        x_position = flav_couple.index("x")
        for match in flav_match:
            if x_position == match + 1 and match == 0:
                for key, value in jet_pt.items():
                    if bin_lo < value[0]:
                        continue
                    pt_perms = f"{bin_lo}{bin_hi}_{value[0]}{value[1]}"
                    perm_samples = attach_wps_pcbt_perms(
                        args, perm_samples, samp, pt_perms, wp, "first"
                    )
            if x_position == match + 1 and match == 1:
                for key, value in jet_pt.items():
                    if value[0] < bin_lo:
                        continue
                    pt_perms = f"{value[0]}{value[1]}_{bin_lo}{bin_hi}"
                    perm_samples = attach_wps_pcbt_perms(
                        args, perm_samples, samp, pt_perms, wp, "second"
                    )

    return perm_samples


def two_dimension_flavour_AntiSF(
    args, samp, jet_pt, jet_flavour, bin_lo, bin_hi, wp=""
):
    """check is flavour couple is ff, fxf or ffx"""
    samp_split = samp.split("_")
    flav_couple = samp_split[2]
    flav_match = [
        index for index, character in enumerate(flav_couple) if character == jet_flavour
    ]
    perm_samples = ""

    # these are non diagonal terms of bb, cc, ll
    if len(flav_couple) == 2 and len(flav_match) == 2:
        for key, value in jet_pt.items():
            if bin_lo == value[0]:
                continue
            if bin_lo < value[0]:
                continue
            pt_perms = f"{bin_lo}{bin_hi}_{value[0]}{value[1]}"
            perm_samples = attach_wps_pcbt_perms(
                args, perm_samples, samp, pt_perms, wp, "first"
            )

    # these are non diagonal terms of bb, cc, ll
    if len(flav_couple) == 2 and len(flav_match) == 2:
        for key, value in jet_pt.items():
            if bin_lo == value[0]:
                continue
            if value[0] < bin_lo:
                continue
            pt_perms = f"{value[0]}{value[1]}_{bin_lo}{bin_hi}"
            perm_samples = attach_wps_pcbt_perms(
                args, perm_samples, samp, pt_perms, wp, "second"
            )

    # this can be bxl, blx, bxc, bcx, cxb, cbx, cxl, clx, lxb, lbx, lxc, lcx
    # position of jet that failed tagging is either 0 or 2
    if len(flav_couple) == 3 and len(flav_match) == 1:
        if flav_match[0] == 0:
            for key, value in jet_pt.items():
                if bin_lo < value[0]:
                    continue
                pt_perms = f"{bin_lo}{bin_hi}_{value[0]}{value[1]}"
                perm_samples = attach_wps_pcbt_perms(
                    args, perm_samples, samp, pt_perms, wp, "first"
                )
        if flav_match[0] == 2:
            for key, value in jet_pt.items():
                if value[0] < bin_lo:
                    continue
                pt_perms = f"{value[0]}{value[1]}_{bin_lo}{bin_hi}"
                perm_samples = attach_wps_pcbt_perms(
                    args, perm_samples, samp, pt_perms, wp, "second"
                )

    ##bxb, bbx, cxc, ccx, lxl, llx
    # x position can either be 1 or 2
    # moreover its position is targe flavour+1
    if len(flav_couple) == 3 and len(flav_match) == 2:
        x_position = flav_couple.index("x")
        for match in flav_match:
            if x_position != match + 1 and match == 0:
                for key, value in jet_pt.items():
                    if bin_lo < value[0]:
                        continue
                    pt_perms = f"{bin_lo}{bin_hi}_{value[0]}{value[1]}"
                    perm_samples = attach_wps_pcbt_perms(
                        args, perm_samples, samp, pt_perms, wp, "first"
                    )
            if x_position != match + 1 and match == 2:
                for key, value in jet_pt.items():
                    if value[0] < bin_lo:
                        continue
                    pt_perms = f"{value[0]}{value[1]}_{bin_lo}{bin_hi}"
                    perm_samples = attach_wps_pcbt_perms(
                        args, perm_samples, samp, pt_perms, wp, "second"
                    )

    return perm_samples


def fill_pt_range(line, bin_lo, bin_hi):
    """replace low and hig pt values"""
    if "{Bin_lo}" in line:
        line = line.replace("{Bin_lo}", str(bin_lo))
    if "{Bin_hi}" in line:
        line = line.replace("{Bin_hi}", str(bin_hi))
    return line


def fill_line(line, args, wp=90, bin_lo=-99, bin_hi=-99):
    """replace WP, input and output dir with arguments values"""
    #print("ARGS.SAMPLES AT FILL TIME:", args.samples)

    if "{RECOALG}" in line:
        line = line.replace("{RECOALG}", args.reco_alg)
    if "{WP}" in line:
        line = line.replace("{WP}", wp)
    if "{input_dir}" in line:
        line = line.replace("{input_dir}", args.input_dir)
        if args.split is True:
            line = line.replace("all", "splitByPt")
    if "{fit_dir}" in line:
        line = line.replace("{fit_dir}", args.fit_dir)
    if "{EFFMCB}" in line:
        if args.split is True:
            effmc, _ = effmc_utils.get_mc_eff_pt_sim("b", args, wp, bin_lo, bin_hi)
            line = line.replace(
                "{EFFMCB}", effmc
            )
        else:
            line = line.replace("{EFFMCB}", effmc_utils.get_mc_eff_sim("b", args, wp))
    if "{EFFMCC}" in line:
        if args.split is True:
            effmc, _ = effmc_utils.get_mc_eff_pt_sim("c", args, wp, bin_lo, bin_hi)
            line = line.replace(
                "{EFFMCC}", effmc
            )
        else:
            line = line.replace("{EFFMCC}", effmc_utils.get_mc_eff_sim("c", args, wp))
    if "{EFFMCL}" in line:
        if args.split is True:
            effmc, _ = effmc_utils.get_mc_eff_pt_sim("l", args, wp, bin_lo, bin_hi)
            line = line.replace(
                "{EFFMCL}", effmc
            )
        else:
            line = line.replace("{EFFMCL}", effmc_utils.get_mc_eff_sim("l", args, wp))
            
    if "{MCsamples}" in line:
        line = line.replace(
            "{MCsamples}",
            samples_utils.ttbar_prediction_samples(args),
        )
        
    if "{Zll_MCsamples}" in line:
        line = line.replace(
            "{Zll_MCsamples}",
            samples_utils.zll_prediction_samples(args),
        )

    if "{Zll_Z_jets_only}" in line:
        line = line.replace(
            "{Zll_Z_jets_only}",
            samples_utils.zll_prediction_zjets_samples(args),
        )

    if "{Zll_other_bkg}" in line:
        line = line.replace(
            "{Zll_other_bkg}",
            samples_utils.zll_prediction_background_samples(args),
        )

    if "{data}" in line:
        line = line.replace("{data}", samples_utils.ttbar_data_samples(args))
    if "{alt_MC}" in line:
        line = line.replace("{alt_MC}", samples_utils.ttbar_data_samples(args))
            
    if "{Zll_data}" in line:
        line = line.replace("{Zll_data}", samples_utils.zll_data_samples(args))
    if "{Zll_fake_data}" in line:
        line = line.replace("{Zll_fake_data}", samples_utils.zll_data_samples(args))
        
    if "{data_type}" in line:
        if args.fitasimov:
            line = line.replace("{data_type}", "ASIMOV")
        else:
            line = line.replace("{data_type}", "DATA")
    return line


def fill_line_PCBT(line, args, wp="90", wp1="-99", wp2="-99"):
    """special replacement conditions that only apply to PCBT"""

    if "PASS" in line:
        line = line.replace("PASS", f"PASSPCBT{wp}")
    if "FAIL" in line:
        line = line.replace("FAIL", f"FAILPCBT{get_fail_region_wp()}")
    if "anti-tagged" in line:
        line = line.replace("anti-tagged", "anti-tagged PCBT100")
    elif "tagged" in line:
        line = line.replace("tagged", f"tagged PCBT{wp}")
    if "passWP" in line:
        line = line.replace("passWP", "passPCBTWP")
    if "failWP" in line:
        line = line.replace("failWP", "failPCBTWP")
    if "CL_ENHANCED_2B" in line:
        line = line.replace("CL_ENHANCED_2B", f"CL_ENHANCED_PCBT{wp1}_PCBT{wp2}")
    if "clenh_0B" in line:
        line = line.replace("clenh_0B", f"clenh_PCBT{wp1}_PCBT{wp2}")
    if "clenh_1B" in line:
        line = line.replace("clenh_1B", f"clenh_PCBT{wp1}_PCBT{wp2}")
        line = line.replace("x", "")
    if "clenh_2B" in line:
        line = line.replace("clenh_2B", f"clenh_PCBT{wp1}_PCBT{wp2}")
    if "2bTWP90" in line:
        line = line.replace("2bTWP90", f"PCBTWP{wp1}_PCBTWP{wp2}")
    return line
