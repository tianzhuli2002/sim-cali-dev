import config_tools.arguments_utils as arguments_utils
import config_tools.effmc_utils as effmc_utils
from messages import fail, info, warn
import math
import os
import re


CDI_FIXING_STRATEGIES = {
    "ordered",
    "explicit_range",
    "max_overlap",
    "first_overlap",
    "mc_weighted_overlap",
}

COMMON_LIGHT_BIN_INDEX = {
    (20.0, 50.0): 0,
    (50.0, 100.0): 1,
    (100.0, 150.0): 2,
    (150.0, 300.0): 3,
    (20.0, 40.0): 0,
    (40.0, 60.0): 1,
    (60.0, 140.0): 2,
    (140.0, 400.0): 3,
}

_CDI_FILE_CACHE = {}
_CDI_FALLBACK_WARNINGS = set()


def _bin_matches_wp(bin_descriptor: str, wp: str) -> bool:
    expr = (bin_descriptor or "").replace(" ", "")
    wp = str(wp)

    if wp == "65":
        return "FixedCutBEff_65<tagweight" in expr

    if wp == "70":
        return "FixedCutBEff_70<tagweight<FixedCutBEff_65" in expr

    if wp == "77":
        return "FixedCutBEff_77<tagweight<FixedCutBEff_70" in expr

    if wp == "85":
        return "FixedCutBEff_85<tagweight<FixedCutBEff_77" in expr

    if wp == "90":
        return "FixedCutBEff_90<tagweight<FixedCutBEff_85" in expr

    if wp == "100":
        return "tagweight<FixedCutBEff_90" in expr

    return False


def sum_in_quadrature(values):
    return math.sqrt(sum(val**2 for val in values))


def _normalise_cdi_number(raw_value, default):
    if raw_value.lower() in ["nan", "-nan"]:
        return default
    return float(raw_value)


def _cdi_fix_debug_enabled():
    return os.environ.get("CDI_FIX_DEBUG", "").strip().lower() not in {
        "",
        "0",
        "false",
        "no",
    }


def _cdi_record_descriptor(record):
    return f"{record['pt_lo']}-{record['pt_hi']}"


def _warn_cdi_fallback(flavour, wp, bin_lo, bin_hi, strategy, record):
    key = (
        flavour,
        str(wp),
        float(bin_lo),
        float(bin_hi),
        strategy,
        record["pt_lo"],
        record["pt_hi"],
    )
    if key in _CDI_FALLBACK_WARNINGS:
        return

    _CDI_FALLBACK_WARNINGS.add(key)
    warn(
        "CDI fallback used for "
        f"flavour={flavour}, WP={wp}, analysis_bin={bin_lo}-{bin_hi}, "
        f"strategy={strategy}; selected CDI bin={_cdi_record_descriptor(record)}."
    )


def _debug_cdi_choice(flavour, wp, bin_lo, bin_hi, strategy, record, analysis_bin_index):
    if not _cdi_fix_debug_enabled() or record is None:
        return

    info(
        "CDI fix: "
        f"flavour={flavour}, WP={wp}, analysis_bin={bin_lo}-{bin_hi}, "
        f"analysis_index={analysis_bin_index}, strategy={strategy}, "
        f"selected={_cdi_record_descriptor(record)}, sf={record['sf']:.6g}"
    )


def comb_CDI_txt_filename(args, flav, WP):
    WP = str(WP)

    if flav == "b":
        b_jets_cdi = args.b_jets_cdi
        return b_jets_cdi.replace("{WP}", WP)

    if flav == "c":
        c_jets_cdi = args.c_jets_cdi
        return c_jets_cdi.replace("{WP}", WP)

    if flav == "l":
        l_jets_cdi = args.l_jets_cdi
        return l_jets_cdi.replace("{WP}", WP)

    return None


def _resolve_cdi_base_dir(args):
    cdi_base = (getattr(args, "cdi_txt", "") or "").strip()

    if not cdi_base:
        return os.getcwd()

    if os.path.isabs(cdi_base):
        return cdi_base

    return os.path.join(os.getcwd(), cdi_base)


def _has_explicit_cdi_paths(args):
    if (getattr(args, "cdi_txt", "") or "").strip():
        return True

    for attr in ("b_jets_cdi", "c_jets_cdi", "l_jets_cdi"):
        if (getattr(args, attr, "") or "").strip():
            return True

    return False


def _resolve_cdi_file_path(args, flav, WP):
    if _has_explicit_cdi_paths(args):
        base_dir = _resolve_cdi_base_dir(args)
        configured_name = (comb_CDI_txt_filename(args, flav, WP) or "").strip()

        if configured_name:
            if os.path.isabs(configured_name):
                info(f"Using absolute configured CDI path for {flav} WP{WP}: {configured_name}")
                return configured_name

            configured_name = configured_name.lstrip("/")

            if configured_name.startswith(
                ("bjets/", "cjets/", "ljets/", "negative_tags/", "taujets/")
            ):
                resolved = os.path.join(base_dir, configured_name)
                info(f"Using configured CDI path for {flav} WP{WP}: {resolved}")
                return resolved

            if configured_name.startswith((f"{flav}jets/",)):
                resolved = os.path.join(base_dir, configured_name)
                info(f"Using configured CDI path for {flav} WP{WP}: {resolved}")
                return resolved

            resolved = os.path.join(base_dir, f"{flav}jets", configured_name)
            info(f"Using configured CDI path for {flav} WP{WP}: {resolved}")
            return resolved

    if getattr(args, "local_cdi_txt", False):
        resolved = os.path.join(os.getcwd(), "CDI", f"{flav}_Fixed{WP}.txt")
        info(f"Using legacy local CDI fallback for {flav} WP{WP}: {resolved}")
        return resolved

    resolved = os.path.join(_resolve_cdi_base_dir(args), f"{flav}_Fixed{WP}.txt")
    info(f"Using base-dir CDI fallback for {flav} WP{WP}: {resolved}")
    return resolved


def cdi_txt_filename(args, base_dir, flav, WP):
    _ = base_dir
    return _resolve_cdi_file_path(args, flav, WP)


def _build_cdi_record(
    wp,
    pt_min_raw,
    pt_max_raw,
    bin_descriptor,
    bin_content,
    show_cdi_uncertainty,
    order,
):
    central_value_pattern = re.compile(
        r"central_value\(\s*([\d.]+|-?nan)\s*,\s*([\d.]+|-?nan)%?\s*\)"
    )
    sys_pattern = re.compile(r"sys\([a-zA-Z0-9_]+,([\d.-]+)%\)")
    usys_pattern = re.compile(r"usys\([a-zA-Z0-9_]+,([\d.-]+)%\)")

    central_value_match = central_value_pattern.search(bin_content)
    if not central_value_match:
        return None

    pt_min = int(pt_min_raw)
    pt_max = int(pt_max_raw)

    central_value = _normalise_cdi_number(central_value_match.group(1), 1.0)
    central_percent = _normalise_cdi_number(central_value_match.group(2), 0.0)

    sys_percentages = [float(s) for s in sys_pattern.findall(bin_content)]
    usys_percentages = [float(u) for u in usys_pattern.findall(bin_content)]

    if show_cdi_uncertainty:
        stat_abs = central_value * central_percent / 100.0
        syst_abs = [
            central_value * p / 100.0
            for p in sys_percentages + usys_percentages
        ]
        err = sum_in_quadrature([stat_abs] + syst_abs)
    else:
        err = central_value * central_percent / 100.0

    return {
        "wp": str(wp),
        "pt_lo": pt_min,
        "pt_hi": pt_max,
        "sf": float(central_value),
        "err": float(err),
        "order": int(order),
        "descriptor": bin_descriptor.strip(),
    }


def _extract_cdi_records(content, wp, show_cdi_uncertainty):
    records = []
    bin_pattern = re.compile(r"bin\((\d+)<pt<(\d+),([^)]+)\)\s*{([^}]*)}")

    for order, (pt_min_raw, pt_max_raw, bin_descriptor, bin_content) in enumerate(
        bin_pattern.findall(content)
    ):
        if not _bin_matches_wp(bin_descriptor, str(wp)):
            continue

        record = _build_cdi_record(
            wp,
            pt_min_raw,
            pt_max_raw,
            bin_descriptor,
            bin_content,
            show_cdi_uncertainty,
            order,
        )

        if record is not None:
            records.append(record)

    records.sort(key=lambda item: (item["pt_lo"], item["pt_hi"], item["order"]))
    return records


def _extract_cdi_points(content, wp, show_cdi_uncertainty):
    records = _extract_cdi_records(content, wp, show_cdi_uncertainty)

    edges = []
    for record in records:
        if record["pt_lo"] not in edges:
            edges.append(record["pt_lo"])
        if record["pt_hi"] not in edges:
            edges.append(record["pt_hi"])

    return (
        sorted(set(edges)),
        [record["sf"] for record in records],
        [record["err"] for record in records],
    )


def CDI_SFs_reader(flav, WP):
    parser = arguments_utils.parser_arguments()
    args = parser.parse_args()

    if args.settings_file:
        args = arguments_utils.args_from_config(args, parser)
    else:
        fail("Please, provide settings.ini file")
        raise SystemExit(1)

    base_dir = _resolve_cdi_base_dir(args)
    cdi_txt_flav_txt = cdi_txt_filename(args, base_dir, flav, WP)

    info(f"Reading CDI txt for {flav} WP{WP}: {cdi_txt_flav_txt}")

    if not os.path.exists(cdi_txt_flav_txt):
        fail(f"CDI file not found: {cdi_txt_flav_txt}")
        return [], [], []

    with open(cdi_txt_flav_txt, "r") as file:
        content = file.read()

    return _extract_cdi_points(
        content,
        WP,
        getattr(args, "show_cdi_uncertainty", True),
    )


def _build_cdi_maps_from_path(cdi_path):
    if cdi_path in _CDI_FILE_CACHE:
        return _CDI_FILE_CACHE[cdi_path]

    maps = {"pass": {}, "fail": []}

    with open(cdi_path, "r") as fh:
        content = fh.read()

    bin_pattern = re.compile(r"bin\((\d+)<pt<(\d+),([^)]+)\)\s*{([^}]*)}")

    for order, (pt_min_raw, pt_max_raw, bin_descriptor, bin_content) in enumerate(
        bin_pattern.findall(content)
    ):
        for wp in ["90", "85", "77", "70", "65", "100"]:
            if not _bin_matches_wp(bin_descriptor, wp):
                continue

            record = _build_cdi_record(
                wp,
                pt_min_raw,
                pt_max_raw,
                bin_descriptor,
                bin_content,
                True,
                order,
            )

            if record is None:
                continue

            if wp == "100":
                maps["fail"].append(record)
            else:
                maps["pass"].setdefault(wp, []).append(record)

    for wp in maps["pass"]:
        maps["pass"][wp].sort(
            key=lambda item: (item["pt_lo"], item["pt_hi"], item["order"])
        )

    maps["fail"].sort(key=lambda item: (item["pt_lo"], item["pt_hi"], item["order"]))

    _CDI_FILE_CACHE[cdi_path] = maps
    return maps


def map_light_pt_to_cdi_range(light_lo: float, light_hi: float, flavour: str):
    lo = float(light_lo)
    hi = float(light_hi)
    _ = str(flavour)

    if lo >= 20 and hi <= 50:
        return 20, 40
    if lo >= 50 and hi <= 100:
        return 40, 60
    if lo >= 100 and hi <= 150:
        return 60, 140
    if lo >= 150 and hi <= 300:
        return 140, 400
    if lo >= 300:
        return 140, 400

    center = 0.5 * (lo + hi)

    if center < 50:
        return 20, 40
    if center < 100:
        return 40, 60
    if center < 150:
        return 60, 140

    return 140, 400


def _infer_analysis_bin_index(bin_lo, bin_hi):
    return COMMON_LIGHT_BIN_INDEX.get((float(bin_lo), float(bin_hi)))


def _overlap_width(record, target_lo, target_hi):
    overlap_lo = max(float(record["pt_lo"]), float(target_lo))
    overlap_hi = min(float(record["pt_hi"]), float(target_hi))
    return max(0.0, overlap_hi - overlap_lo)


def _select_exact_range(records, target_lo, target_hi):
    for record in records:
        if record["pt_lo"] == target_lo and record["pt_hi"] == target_hi:
            return record
    return None


def _select_first_overlap(records, target_lo, target_hi):
    for record in records:
        if _overlap_width(record, target_lo, target_hi) > 0.0:
            return record
    return None


def _select_max_overlap(records, target_lo, target_hi):
    best = None
    best_overlap = -1.0

    for record in records:
        overlap = _overlap_width(record, target_lo, target_hi)
        if overlap > best_overlap:
            best = record
            best_overlap = overlap

    return best if best_overlap > 0.0 else None


def _select_mc_weighted_overlap(records, args, flavour, wp, bin_lo, bin_hi):
    """Return an MC-pass-yield-weighted CDI SF over overlapping CDI pT bins."""

    weighted_sum = 0.0
    total_weight = 0.0

    for record in records:
        record_lo = float(record["pt_lo"])
        record_hi = float(record["pt_hi"])

        overlap_lo = max(float(bin_lo), record_lo)
        overlap_hi = min(float(bin_hi), record_hi)

        if overlap_hi <= overlap_lo:
            continue

        weight = None

        if hasattr(effmc_utils, "get_mc_pass_fail_yields_pt_sim_allmc"):
            try:
                pass_yield, _fail_yield = effmc_utils.get_mc_pass_fail_yields_pt_sim_allmc(
                    flavour,
                    args,
                    wp,
                    overlap_lo,
                    overlap_hi,
                )
                weight = float(pass_yield)
            except Exception as exc:
                warn(
                    "MC-weighted CDI lookup failed to get pass yield for "
                    f"flavour={flavour}, WP={wp}, pT={overlap_lo}-{overlap_hi}: {exc}"
                )

        if weight is None or weight <= 0:
            weight = overlap_hi - overlap_lo

        weighted_sum += weight * float(record["sf"])
        total_weight += weight

    if total_weight <= 0:
        return None

    return {
        "wp": str(wp),
        "pt_lo": float(bin_lo),
        "pt_hi": float(bin_hi),
        "sf": weighted_sum / total_weight,
        "err": 0.0,
        "order": -1,
        "descriptor": "mc_weighted_overlap",
    }


def _ordered_or_fallback(records, analysis_bin_index):
    if analysis_bin_index is None:
        return None

    if 0 <= int(analysis_bin_index) < len(records):
        return records[int(analysis_bin_index)]

    return None


def _strategy_ordered(records, flavour, wp, bin_lo, bin_hi, analysis_bin_index):
    selected = _ordered_or_fallback(records, analysis_bin_index)

    if selected is not None:
        return selected, analysis_bin_index, "ordered"

    inferred = _infer_analysis_bin_index(bin_lo, bin_hi)
    if inferred is not None:
        selected = _ordered_or_fallback(records, inferred)
        if selected is not None:
            return selected, inferred, "ordered"

    warn(
        "Could not infer ordered CDI mapping index for "
        f"flavour={flavour}, WP={wp}, analysis_bin={bin_lo}-{bin_hi}; "
        "falling back to explicit_range."
    )

    return None, inferred, "explicit_range"


def _select_record_for_strategy(
    records,
    strategy,
    flavour,
    wp,
    bin_lo,
    bin_hi,
    analysis_bin_index,
    args=None,
):
    if strategy not in CDI_FIXING_STRATEGIES:
        raise ValueError(
            f"Unsupported CDI fixing strategy {strategy!r}; "
            f"expected one of {sorted(CDI_FIXING_STRATEGIES)}"
        )

    target_lo, target_hi = map_light_pt_to_cdi_range(bin_lo, bin_hi, flavour)
    chosen_strategy = strategy
    selected = None
    resolved_analysis_bin_index = analysis_bin_index

    if chosen_strategy == "ordered":
        selected, resolved_analysis_bin_index, chosen_strategy = _strategy_ordered(
            records,
            flavour,
            wp,
            bin_lo,
            bin_hi,
            analysis_bin_index,
        )

    if selected is None and chosen_strategy == "explicit_range":
        selected = _select_exact_range(records, target_lo, target_hi)

    if selected is None and chosen_strategy == "max_overlap":
        selected = _select_max_overlap(records, target_lo, target_hi)

    if selected is None and chosen_strategy == "first_overlap":
        selected = _select_first_overlap(records, target_lo, target_hi)

    if selected is None and chosen_strategy == "mc_weighted_overlap":
        if args is None:
            warn(
                "CDI strategy mc_weighted_overlap requested without args; "
                "falling back to max_overlap."
            )
            selected = _select_max_overlap(records, target_lo, target_hi)
        else:
            selected = _select_mc_weighted_overlap(
                records,
                args,
                flavour,
                wp,
                bin_lo,
                bin_hi,
            )

    if selected is None and chosen_strategy == "explicit_range":
        selected = _select_first_overlap(records, target_lo, target_hi)

    if selected is None:
        selected = _select_exact_range(records, target_lo, target_hi)

    if selected is None:
        selected = _select_first_overlap(records, target_lo, target_hi)

    if selected is None:
        selected = _select_max_overlap(records, target_lo, target_hi)

    used_fallback = selected is not None and chosen_strategy != strategy

    if selected is not None and not used_fallback and strategy == "explicit_range":
        used_fallback = (
            selected["pt_lo"] != target_lo
            or selected["pt_hi"] != target_hi
        )

    return selected, resolved_analysis_bin_index, used_fallback


def get_cdi_sf_for_light_bin_from_path(
    base_dir: str,
    cdi_rel: str,
    flavour: str,
    wp: str,
    bin_lo: float,
    bin_hi: float,
    *,
    strategy: str = "ordered",
    analysis_bin_index: int | None = None,
    args=None,
):
    if os.path.isabs(cdi_rel):
        cdi_path = cdi_rel
    else:
        cdi_path = os.path.join(base_dir, cdi_rel)

    if not os.path.exists(cdi_path):
        raise FileNotFoundError(f"CDI file not found: {cdi_path}")

    maps = _build_cdi_maps_from_path(cdi_path)
    records = (
        maps.get("fail", [])
        if str(wp) == "100"
        else maps.get("pass", {}).get(str(wp), [])
    )

    if not records:
        return None

    selected, resolved_analysis_bin_index, used_fallback = _select_record_for_strategy(
        records,
        strategy,
        flavour,
        str(wp),
        float(bin_lo),
        float(bin_hi),
        analysis_bin_index,
        args=args,
    )

    if selected is None:
        return None

    if used_fallback:
        _warn_cdi_fallback(flavour, wp, bin_lo, bin_hi, strategy, selected)

    _debug_cdi_choice(
        flavour,
        wp,
        bin_lo,
        bin_hi,
        strategy,
        selected,
        resolved_analysis_bin_index,
    )

    return float(selected["sf"])


def get_cdi_sf_for_light_bin(
    args,
    flavour: str,
    wp: str,
    bin_lo: float,
    bin_hi: float,
    analysis_bin_index=None,
):
    cdi_path = _resolve_cdi_file_path(args, flavour, wp)
    strategy = getattr(args, "cdi_fixing_strategy", "ordered")

    return get_cdi_sf_for_light_bin_from_path(
        "",
        cdi_path,
        flavour,
        wp,
        bin_lo,
        bin_hi,
        strategy=strategy,
        analysis_bin_index=analysis_bin_index,
        args=args,
    )


def get_cdi_sf_err_for_light_bin_from_path(
    base_dir: str,
    cdi_rel: str,
    flavour: str,
    wp: str,
    bin_lo: float,
    bin_hi: float,
    *,
    strategy: str = "ordered",
    analysis_bin_index: int | None = None,
    args=None,
):
    """Return the CDI SF central value and uncertainty for one analysis bin."""

    if os.path.isabs(cdi_rel):
        cdi_path = cdi_rel
    else:
        cdi_path = os.path.join(base_dir, cdi_rel)

    if not os.path.exists(cdi_path):
        raise FileNotFoundError(f"CDI file not found: {cdi_path}")

    maps = _build_cdi_maps_from_path(cdi_path)
    records = (
        maps.get("fail", [])
        if str(wp) == "100"
        else maps.get("pass", {}).get(str(wp), [])
    )

    if not records:
        return None

    selected, resolved_analysis_bin_index, used_fallback = _select_record_for_strategy(
        records,
        strategy,
        flavour,
        str(wp),
        float(bin_lo),
        float(bin_hi),
        analysis_bin_index,
        args=args,
    )

    if selected is None:
        return None

    if used_fallback:
        _warn_cdi_fallback(flavour, wp, bin_lo, bin_hi, strategy, selected)

    _debug_cdi_choice(
        flavour,
        wp,
        bin_lo,
        bin_hi,
        strategy,
        selected,
        resolved_analysis_bin_index,
    )

    return float(selected["sf"]), float(selected.get("err", 0.0))


def get_cdi_sf_err_for_light_bin(
    args,
    flavour: str,
    wp: str,
    bin_lo: float,
    bin_hi: float,
    analysis_bin_index=None,
):
    """Return the CDI SF central value and uncertainty for one analysis bin."""

    cdi_path = _resolve_cdi_file_path(args, flavour, wp)
    strategy = getattr(args, "cdi_fixing_strategy", "ordered")

    return get_cdi_sf_err_for_light_bin_from_path(
        "",
        cdi_path,
        flavour,
        wp,
        bin_lo,
        bin_hi,
        strategy=strategy,
        analysis_bin_index=analysis_bin_index,
        args=args,
    )


def get_cdi_sf_for_bin(args, flavour, wp, bin_lo, bin_hi):
    return get_cdi_sf_for_light_bin(args, flavour, wp, bin_lo, bin_hi)