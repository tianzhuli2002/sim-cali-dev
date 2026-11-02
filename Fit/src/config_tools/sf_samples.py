"""SF and AntiSF sample-pattern expansion for canonical PCBT configs."""

from __future__ import annotations

import itertools
import re
from dataclasses import dataclass

from config_tools import region_splits
from config_tools import line_filler as rendering
from config_tools import histonames


@dataclass(frozen=True)
class WProbeTaggingIdentity:
    """Physical tagging state resolved from one generated W Sample name."""

    sample: str
    pair: str
    w1_wp: str
    w2_wp: str
    w1_pt: tuple[int, int]
    w2_pt: tuple[int, int]


_WPROBE_PAIRS = frozenset(region_splits.W_PROBE_PAIR_FLAVOURS)


def resolve_wprobe_tagging_identity(args, sample_name: str) -> WProbeTaggingIdentity | None:
    """Resolve an actual generated W sample into its two probe identities.

    The parser intentionally accepts only the sample ABI emitted by
    ``sample_renderer``: an ordinary parent has no category token, while a
    score/raw-GN2 child has exactly one token between the two WPs and the
    physical flavour pair.  pT labels are resolved against the configured
    W1/W2 grid rather than guessed from arbitrary digits.
    """
    tokens = str(sample_name).split("_")
    if len(tokens) < 6 or tokens[0] != "clenh":
        return None
    if not tokens[1].startswith("PCBT") or not tokens[2].startswith("PCBT"):
        return None
    w1_wp = tokens[1][4:]
    w2_wp = tokens[2][4:]
    if not w1_wp.isdigit() or not w2_wp.isdigit():
        return None
    allowed_wps = {"100", *(str(value) for value in args.working_points)}
    if w1_wp not in allowed_wps or w2_wp not in allowed_wps:
        raise ValueError(
            f"Generated W-probe sample {sample_name} uses an unsupported "
            f"PCBT WP pair {w1_wp}x{w2_wp}; allowed={sorted(allowed_wps)}"
        )
    pair_indices = [index for index, token in enumerate(tokens) if token in _WPROBE_PAIRS]
    if len(pair_indices) != 1:
        return None
    pair_index = pair_indices[0]
    if pair_index < 3 or len(tokens) != pair_index + 3:
        raise ValueError(f"Malformed generated W-probe sample name: {sample_name}")
    w1_label, w2_label = tokens[pair_index + 1:pair_index + 3]
    for w1_pt, w2_pt in region_splits.w_probe_pt_pairs_from_jet_pt(args.jet_pt):
        if (
            region_splits.compact_pt_label(w1_pt) == w1_label
            and region_splits.compact_pt_label(w2_pt) == w2_label
        ):
            return WProbeTaggingIdentity(
                str(sample_name), tokens[pair_index],
                w1_wp, w2_wp, tuple(map(int, w1_pt)), tuple(map(int, w2_pt)),
            )
    raise ValueError(
        f"Generated W-probe sample {sample_name} uses pT labels not present in "
        f"the configured grid: {w1_label}_{w2_label}"
    )


def wprobe_tagging_factor_keys(args, identity: WProbeTaggingIdentity) -> tuple[str, ...]:
    """Return canonical SF/AntiSF identities for the two physical probes."""
    factors = []
    for role, (flavour, wp, pt) in enumerate((
        (identity.pair[0], identity.w1_wp, identity.w1_pt),
        (identity.pair[1], identity.w2_wp, identity.w2_pt),
    ), start=1):
        if wp == "100":
            factors.append((f"AntiSF_w{role}", flavour, None, pt))
        else:
            factors.append(("SF", flavour, wp, pt))
    return tuple(f"{kind}:{flavour}:{wp or '100'}:{pt[0]}:{pt[1]}" for kind, flavour, wp, pt in factors)


def wprobe_factor_parts(key: str) -> tuple[str, str, str, tuple[int, int]]:
    kind, flavour, wp, low, high = key.split(":")
    return kind, flavour, wp, (int(low), int(high))


def pt_binned_samples_list(
    args, which_sf, jet_pt, samples_list, jet_flavour, bin_lo, bin_hi, wp=""
):
    """Return the sample list associated to a pT-binned SF/AntiSF parameter."""

    filled_sample_list = ""
    for samp in samples_list:
        if samp.startswith("clenh_"):
            if which_sf == "SF":
                if samp.startswith("clenh_2B"):
                    mod_samp = two_dimension_flavour_sf(
                        args, samp, jet_pt, jet_flavour, bin_lo, bin_hi, wp
                    )
                    filled_sample_list = filled_sample_list + f",{mod_samp}"
                else:
                    continue
            if which_sf == "AntiSF":
                if samp.startswith("clenh_1B"):
                    mod_samp = two_dimension_flavour_antisf(
                        args, samp, jet_pt, jet_flavour, bin_lo, bin_hi, "100"
                    )
                    filled_sample_list = filled_sample_list + f",{mod_samp}"
                else:
                    continue
        else:
            if "pass" in samp:
                samp = samp.replace("pass", f"pass_pcbt{wp}")
                if (not samp.startswith("Zll_") and region_splits.tagged_mlb_active(args, wp, (bin_lo, bin_hi))):
                    filled_sample_list = rendering._merge_samples_value(filled_sample_list, ", ".join(
                        region_splits.tagged_mlb_sample(jet_flavour, wp, child, (bin_lo, bin_hi))
                        for child in region_splits.ELECTRON_MLB_FOUR_BIN_SCHEME.bins))
                    continue
                score_samples = _electron_score_sf_samples(
                    args, samp, jet_flavour, bin_lo, bin_hi, wp
                )
                if score_samples:
                    filled_sample_list = rendering._merge_samples_value(
                        filled_sample_list,
                        ", ".join(score_samples),
                    )
                    continue
            if which_sf == "AntiSF":
                split_samples = _electron_split_antisf_samples(args, samp, bin_lo, bin_hi)
                if split_samples:
                    filled_sample_list = rendering._merge_samples_value(
                        filled_sample_list,
                        ", ".join(split_samples),
                    )
                    continue
            entry = f"{samp}_{bin_lo}_{bin_hi}"
            filled_sample_list = f"{filled_sample_list},{entry}" if filled_sample_list else entry

    split_samples = muon_65wp_gn2_parameter_samples(
        args, which_sf, jet_flavour, bin_lo, bin_hi, wp
    )
    if split_samples:
        filled_sample_list = rendering._merge_samples_value(filled_sample_list, split_samples)
    d1c_samples = wprobe_score_parameter_samples(
        args, which_sf, jet_flavour, bin_lo, bin_hi, wp
    )
    if d1c_samples:
        filled_sample_list = rendering._merge_samples_value(filled_sample_list, d1c_samples)
    zll_split_samples = zll_split_parameter_samples(
        args, which_sf, jet_flavour, bin_lo, bin_hi, wp
    )
    if zll_split_samples:
        filled_sample_list = rendering._merge_samples_value(filled_sample_list, zll_split_samples)
    filled_sample_list = _drop_embedded_gn2_parent_tokens(args, filled_sample_list)
    filled_sample_list = _drop_embedded_wprobe_score_parent_tokens(args, filled_sample_list)
    filled_sample_list = _drop_embedded_zll_split_parent_tokens(args, filled_sample_list)
    filled_sample_list = _expand_electron_wmax_categories(
        args, filled_sample_list
    )
    return ", ".join(rendering._dedupe_preserve_order(
        token.strip() for token in filled_sample_list.split(",") if token.strip()
    ))


def _expand_electron_wmax_categories(args, samples_value) -> str:
    """Attach each shared electron SF/AntiSF block to every WMax category."""
    categories = region_splits.active_ttbar_b_enh_partition(args)
    if not categories:
        return samples_value
    expanded = []
    for token in (part.strip() for part in str(samples_value).split(",")):
        if not token:
            continue
        if re.match(r"^(b|c|light)_jets_(pass_pcbt\d+|fail)(?:_|$)", token):
            score = region_splits.blep_score_split(args)
            scope = score.wmax_categories if score else ()
            if scope and "_CvsB_" in token:
                expanded.extend(f"{token}_{category.token}" for category in categories if category.token in scope)
                parent = re.sub(r"_CvsB_.+?_(\d+_\d+)$", r"_\1", token)
                expanded.extend(f"{parent}_{category.token}" for category in categories if category.token not in scope)
            else:
                expanded.extend(f"{token}_{category.token}" for category in categories)
        else:
            expanded.append(token)
    return ", ".join(rendering._dedupe_preserve_order(expanded))


def _electron_split_antisf_samples(args, sample_name: str, bin_lo, bin_hi) -> list[str]:
    """Return explicit AntiSF fail samples for the active electron fail split."""
    if sample_name.startswith("Zll_") or not sample_name.endswith("_jets_fail"):
        return []
    if sample_name not in {"b_jets_fail", "c_jets_fail", "light_jets_fail"}:
        return []
    score = region_splits.blep_score_split(args)
    if score and region_splits.blep_score_parent_replaced(args, "100"):
        return [
            histonames.blep_score_sample_name(
                sample_name.partition("_jets_")[0],
                "100",
                category,
                (int(bin_lo), int(bin_hi)),
                None if mlb_bin is None else mlb_bin.key,
            )
            for category in region_splits.blep_score_categories(args)
            for mlb_bin in region_splits.blep_score_mlb_bins(args, "100")
        ]
    scheme = region_splits.active_electron_fail_split(args)
    if not scheme:
        return []
    return [
        f"{sample_name}_split_{region_splits.electron_fail_split_sample_suffix(split_bin)}_{bin_lo}_{bin_hi}"
        for split_bin in scheme.bins
    ]


def _drop_embedded_gn2_parent_tokens(args, samples_value: str) -> str:
    """Remove explicit unsplit 65WP-side W-probe tokens replaced by GN2 templates."""
    if not args.wprobe_gn2_pairs:
        return samples_value
    split_wps = {
        next(wp for wp in pair.split("x") if wp != "65")
        for pair in args.wprobe_gn2_pairs
    }
    if not split_wps:
        return samples_value

    kept = []
    for token in (part.strip() for part in str(samples_value).split(",")):
        if not token:
            continue
        match = re.match(r"^clenh_PCBT(?P<w1>\d+)_PCBT(?P<w2>\d+)_[bcl]{2}_\d+_\d+$", token)
        if match:
            w1_wp = match.group("w1")
            w2_wp = match.group("w2")
            replaced = (
                (w1_wp == "65" and w2_wp in split_wps)
                or (w2_wp == "65" and w1_wp in split_wps)
            )
            if replaced:
                continue
        kept.append(token)
    return ", ".join(rendering._dedupe_preserve_order(kept))


def _drop_embedded_wprobe_score_parent_tokens(args, samples_value: str) -> str:
    """Replace each attached unsplit W-probe token by selected score children."""
    pairs = set(region_splits.wprobe_score_pairs(args))
    if not pairs:
        return samples_value
    kept = []
    for token in (part.strip() for part in str(samples_value).split(",")):
        if not token:
            continue
        match = re.match(
            r"^clenh_PCBT(?P<w1>\d+)_PCBT(?P<w2>\d+)_(?P<pair>[bcl]{2})_"
            r"(?P<w1lo>\d+)(?P<w1hi>\d+)_(?P<w2lo>\d+)(?P<w2hi>\d+)$", token
        )
        if match and (match.group("w1"), match.group("w2")) in pairs:
            # pT boundaries in this analysis are unambiguous only via the
            # configured grid, so match the compact suffix exactly there.
            suffix = token.rsplit("_", 2)[-2:]
            matched_pts = None
            for w1_pt, w2_pt in rendering._w_probe_pt_pairs_from_args(args):
                if suffix == [region_splits.compact_pt_label(w1_pt),
                              region_splits.compact_pt_label(w2_pt)]:
                    matched_pts = (w1_pt, w2_pt)
                    break
            if matched_pts is None:
                raise ValueError(f"Cannot resolve D1c child pT suffix for attached sample {token}")
            kept.extend(
                region_splits.compact_wprobe_score_sample_name(
                    match.group("w1"), match.group("w2"), category,
                    match.group("pair"), matched_pts[0], matched_pts[1]
                )
                for category in region_splits.wprobe_score_categories(args)
            )
            continue
        kept.append(token)
    return ", ".join(rendering._dedupe_preserve_order(kept))


def _drop_embedded_d1c_parent_tokens(args, samples_value: str) -> str:
    """Backward-compatible alias for the generic W-probe score cleanup."""
    return _drop_embedded_wprobe_score_parent_tokens(args, samples_value)


def _drop_embedded_zll_split_parent_tokens(args, samples_value: str) -> str:
    """Remove unsplit Zll parent tokens replaced by auxiliary child templates.

    Both c-vs-light and the optional PCBT65 raw-GN2 split are replacement
    partitions.  Leaving the ordinary parent in the same sample list would
    double count that physical interval.
    """
    split_wps = set()
    split_pt_bins = {}

    score = getattr(args, "zll_score_split", None)
    if score:
        split_wps.update(
            region_splits.zll_score_parent_wp(parent)[0]
            for parent in score.parents
        )
        split_pt_bins.update({wp: score.pt_bins for wp in split_wps})

    raw = region_splits.zll_raw_gn2_split(args)
    if raw:
        split_wps.add("65")
        split_pt_bins["65"] = raw.pt_bins

    hier3 = region_splits.zll_hier3_split(args)
    if hier3:
        split_wps.add("65")
        split_pt_bins["65"] = hier3.pt_bins

    if not split_wps:
        return samples_value

    kept = []
    for token in (part.strip() for part in str(samples_value).split(",")):
        if not token:
            continue

        match = re.match(
            r"^Zll_(?:(?:source|background)_)?(?P<flavour>b|c|light|data)_jets_"
            r"(?:(?P<fail>fail)|pass_pcbt(?P<wp>\d+))_"
            r"(?P<lo>\d+)_(?P<hi>\d+)$",
            token,
        )
        target_pt = (int(match.group("lo")), int(match.group("hi"))) if match else None
        matched_wp = (
            "100" if match and match.group("fail")
            else match.group("wp") if match else None
        )
        if (
            match
            and matched_wp in split_wps
            and (
                not split_pt_bins.get(matched_wp, ())
                or target_pt in split_pt_bins[matched_wp]
            )
        ):
            continue

        kept.append(token)

    return ", ".join(rendering._dedupe_preserve_order(kept))


def muon_65wp_gn2_parameter_samples(args, which_sf, jet_flavour, bin_lo, bin_hi, wp=""):
    """Samples for 65WP raw-GN2 split regions that inherit existing SF/AntiSF blocks."""
    if not args.wprobe_gn2_pairs:
        return ""

    target_pt = (int(bin_lo), int(bin_hi))
    samples = []
    for w1_wp, w2_wp, gn2_state, pair in rendering.muon_65wp_gn2_split_specs(args):
        w1_flavour, w2_flavour = pair[0], pair[1]
        for w1_pt, w2_pt in rendering._w_probe_pt_pairs_from_args(args):
            sample = rendering._muon_65wp_gn2_sample_name(w1_wp, w2_wp, gn2_state, pair, w1_pt, w2_pt)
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
                and w1_wp == rendering.get_fail_region_wp()
                and jet_flavour == w1_flavour
                and target_pt == w1_pt
            ):
                samples.append(sample)
            if (
                which_sf == "AntiSF"
                and w2_wp == rendering.get_fail_region_wp()
                and jet_flavour == w2_flavour
                and target_pt == w2_pt
            ):
                samples.append(sample)
    return ", ".join(rendering._dedupe_preserve_order(samples))


def wprobe_score_parameter_samples(args, which_sf, jet_flavour, bin_lo, bin_hi,
                                   wp=""):
    """Selected W-score children inherit exact W1/W2 SF/AntiSF attachments."""
    score_split = getattr(
        args, "wprobe_score_split", getattr(args, "wprobe_d1c_split", None)
    )
    if not score_split:
        return ""
    target_pt = (int(bin_lo), int(bin_hi))
    samples = []
    for w1_wp, w2_wp in region_splits.wprobe_score_pairs(args):
        for pair in region_splits.W_PROBE_PAIR_FLAVOURS:
            w1_flavour, w2_flavour = pair
            for w1_pt, w2_pt in rendering._w_probe_pt_pairs_from_args(args):
                # If both probes use the same fail category, flavour and pT
                # parameter, the physical weight contains the same AntiSF
                # twice.  That population is represented by SquaredAntiSF and
                # must not also receive the ordinary AntiSF block.
                same_antisf_parameter_twice = (
                    which_sf == "AntiSF"
                    and w1_wp == rendering.get_fail_region_wp()
                    and w2_wp == rendering.get_fail_region_wp()
                    and w1_flavour == jet_flavour
                    and w2_flavour == jet_flavour
                    and target_pt == w1_pt
                    and target_pt == w2_pt
                )
                if same_antisf_parameter_twice:
                    continue

                attaches = (
                    which_sf == "SF" and (
                        (str(wp) == w1_wp and jet_flavour == w1_flavour and target_pt == w1_pt)
                        or (str(wp) == w2_wp and jet_flavour == w2_flavour and target_pt == w2_pt)
                    )
                ) or (
                    which_sf == "AntiSF" and (
                        (w1_wp == rendering.get_fail_region_wp() and jet_flavour == w1_flavour and target_pt == w1_pt)
                        or (w2_wp == rendering.get_fail_region_wp() and jet_flavour == w2_flavour and target_pt == w2_pt)
                    )
                )
                if not attaches:
                    continue
                samples.extend(
                    region_splits.compact_wprobe_score_sample_name(
                        w1_wp, w2_wp, category, pair, w1_pt, w2_pt
                    )
                    for category in region_splits.wprobe_score_categories(args)
                )
    return ", ".join(rendering._dedupe_preserve_order(samples))


def wprobe_d1c_parameter_samples(args, which_sf, jet_flavour, bin_lo, bin_hi,
                                  wp=""):
    """Backward-compatible alias for W-probe score attachments."""
    return wprobe_score_parameter_samples(
        args, which_sf, jet_flavour, bin_lo, bin_hi, wp
    )


def _electron_score_sf_samples(args, sample_name, jet_flavour, bin_lo, bin_hi, wp):
    """Return score children replacing one tagged bLep SF sample."""
    if not re.fullmatch(
        rf"{re.escape({'b': 'b', 'c': 'c', 'l': 'light'}.get(str(jet_flavour), ''))}"
        rf"_jets_pass_pcbt{re.escape(str(wp))}",
        sample_name,
    ):
        return []
    if not region_splits.blep_score_parent_replaced(args, str(wp)):
        return []
    return [
        histonames.blep_score_sample_name(
            jet_flavour, wp, category, (int(bin_lo), int(bin_hi))
        )
        for category in region_splits.blep_score_categories(args)
    ]


def zll_split_parameter_samples(args, which_sf, jet_flavour, bin_lo, bin_hi, wp=""):
    """Zll split samples inherit the existing pT/WP-binned SF blocks."""
    target_pt = (int(bin_lo), int(bin_hi))
    samples = []
    raw = region_splits.zll_raw_gn2_split(args)
    if which_sf == "SF" and raw and str(wp) == "65" and (
        not raw.pt_bins or target_pt in raw.pt_bins
    ):
        children = [
            region_splits.zll_raw_gn2_sample_name(args, jet_flavour, category, target_pt)
            for category in region_splits.zll_raw_gn2_categories(args)
        ]
        if args.zll_norms.composition_model == "total_preserving_heavy_ratios":
            samples.extend(
                region_splits.zll_component_sample_name(name, component)
                for name in children for component in ("source", "background")
            )
        else:
            samples.extend(children)
    hier3 = region_splits.zll_hier3_split(args)
    if which_sf == "SF" and hier3 and str(wp) == "65" and (
        not hier3.pt_bins or target_pt in hier3.pt_bins
    ):
        children = [
            region_splits.zll_hier3_sample_name(
                jet_flavour, category, target_pt
            )
            for category in region_splits.zll_hier3_categories(args)
        ]
        if args.zll_norms.composition_model == "total_preserving_heavy_ratios":
            samples.extend(
                region_splits.zll_component_sample_name(name, component)
                for name in children for component in ("source", "background")
            )
        else:
            samples.extend(children)
    score = args.zll_score_split
    if score and (not score.pt_bins or target_pt in score.pt_bins):
        for parent in score.parents:
            split_wp, fail = region_splits.zll_score_parent_wp(parent)
            attaches = (
                (not fail and which_sf == "SF" and str(wp) == split_wp)
                # AntiSF blocks are rendered without a tagged-WP argument;
                # the ordinary FAILWP90 sample is the unique 100-90 parent.
                # Accept the explicit 100 token as well for direct callers.
                or (
                    fail
                    and which_sf == "AntiSF"
                    and str(wp) in {"", "100", "FAILWP90"}
                )
            )
            if attaches:
                children = [
                    region_splits.zll_score_sample_name(
                        jet_flavour, parent, category, target_pt
                    )
                    for category in region_splits.zll_score_categories(args)
                ]
                if args.zll_norms.composition_model == "total_preserving_heavy_ratios":
                    samples.extend(
                        region_splits.zll_component_sample_name(name, component)
                        for name in children for component in ("source", "background")
                    )
                else:
                    samples.extend(children)
    return ", ".join(rendering._dedupe_preserve_order(samples))


def attach_wps_pcbt_perms(
    args, perm_samples, samp, pt_perms, wp, which_jet, same_flav_pcbt=False
):
    samples_string = perm_samples
    all_bins = list(args.working_points)
    all_bins.append("100")
    for wpi in all_bins:
        if same_flav_pcbt is True and wp == wpi:
            continue
        samp_copy = f"{samp}"
        if which_jet == "first":
            samp_copy = rendering.fill_line_PCBT(samp_copy, args, wp1=wp, wp2=wpi)
        if which_jet == "second":
            samp_copy = rendering.fill_line_PCBT(samp_copy, args, wp1=wpi, wp2=wp)
        samples_string = samples_string + f"{samp_copy}_{pt_perms},"
    return samples_string


def two_dimension_flavour_sf(args, samp, jet_pt, jet_flavour, bin_lo, bin_hi, wp=""):
    samp_split = samp.split("_")
    flav_couple = samp_split[2]
    flav_match = [idx for idx, char in enumerate(flav_couple) if char == jet_flavour]
    perm_samples = ""

    if len(flav_couple) == 2 and len(flav_match) == 1:
        if flav_match[0] == 0:
            for value in jet_pt.values():
                if bin_lo < value[0]:
                    continue
                pt_perms = f"{bin_lo}{bin_hi}_{value[0]}{value[1]}"
                perm_samples = attach_wps_pcbt_perms(args, perm_samples, samp, pt_perms, wp, "first")
        if flav_match[0] == 1:
            for value in jet_pt.values():
                if value[0] < bin_lo:
                    continue
                pt_perms = f"{value[0]}{value[1]}_{bin_lo}{bin_hi}"
                perm_samples = attach_wps_pcbt_perms(args, perm_samples, samp, pt_perms, wp, "second")

    if len(flav_couple) == 2 and len(flav_match) == 2:
        for value in jet_pt.values():
            if bin_lo < value[0]:
                continue
            pt_perms = f"{bin_lo}{bin_hi}_{value[0]}{value[1]}"
            perm_samples = attach_wps_pcbt_perms(
                args, perm_samples, samp, pt_perms, wp, "first", same_flav_pcbt=True
            )
        for value in jet_pt.values():
            if value[0] < bin_lo:
                continue
            pt_perms = f"{value[0]}{value[1]}_{bin_lo}{bin_hi}"
            perm_samples = attach_wps_pcbt_perms(
                args, perm_samples, samp, pt_perms, wp, "second", same_flav_pcbt=True
            )

    if len(flav_couple) == 3 and len(flav_match) == 1:
        if flav_match[0] == 0:
            for value in jet_pt.values():
                if bin_lo < value[0]:
                    continue
                pt_perms = f"{bin_lo}{bin_hi}_{value[0]}{value[1]}"
                perm_samples = attach_wps_pcbt_perms(args, perm_samples, samp, pt_perms, wp, "first")
        if flav_match[0] == 1:
            for value in jet_pt.values():
                if value[0] < bin_lo:
                    continue
                pt_perms = f"{value[0]}{value[1]}_{bin_lo}{bin_hi}"
                perm_samples = attach_wps_pcbt_perms(args, perm_samples, samp, pt_perms, wp, "second")

    if len(flav_couple) == 3 and len(flav_match) == 2:
        x_position = flav_couple.index("x")
        for match in flav_match:
            if x_position == match + 1 and match == 0:
                for value in jet_pt.values():
                    if bin_lo < value[0]:
                        continue
                    pt_perms = f"{bin_lo}{bin_hi}_{value[0]}{value[1]}"
                    perm_samples = attach_wps_pcbt_perms(args, perm_samples, samp, pt_perms, wp, "first")
            if x_position == match + 1 and match == 1:
                for value in jet_pt.values():
                    if value[0] < bin_lo:
                        continue
                    pt_perms = f"{value[0]}{value[1]}_{bin_lo}{bin_hi}"
                    perm_samples = attach_wps_pcbt_perms(args, perm_samples, samp, pt_perms, wp, "second")

    return perm_samples


def two_dimension_flavour_antisf(args, samp, jet_pt, jet_flavour, bin_lo, bin_hi, wp=""):
    samp_split = samp.split("_")
    flav_couple = samp_split[2]
    flav_match = [idx for idx, char in enumerate(flav_couple) if char == jet_flavour]
    perm_samples = ""

    if len(flav_couple) == 2 and len(flav_match) == 2:
        for value in jet_pt.values():
            if bin_lo == value[0]:
                continue
            if bin_lo < value[0]:
                continue
            pt_perms = f"{bin_lo}{bin_hi}_{value[0]}{value[1]}"
            perm_samples = attach_wps_pcbt_perms(args, perm_samples, samp, pt_perms, wp, "first")
        for value in jet_pt.values():
            if bin_lo == value[0]:
                continue
            if value[0] < bin_lo:
                continue
            pt_perms = f"{value[0]}{value[1]}_{bin_lo}{bin_hi}"
            perm_samples = attach_wps_pcbt_perms(args, perm_samples, samp, pt_perms, wp, "second")

    if len(flav_couple) == 3 and len(flav_match) == 1:
        if flav_match[0] == 0:
            for value in jet_pt.values():
                if bin_lo < value[0]:
                    continue
                pt_perms = f"{bin_lo}{bin_hi}_{value[0]}{value[1]}"
                perm_samples = attach_wps_pcbt_perms(args, perm_samples, samp, pt_perms, wp, "first")
        if flav_match[0] == 2:
            for value in jet_pt.values():
                if value[0] < bin_lo:
                    continue
                pt_perms = f"{value[0]}{value[1]}_{bin_lo}{bin_hi}"
                perm_samples = attach_wps_pcbt_perms(args, perm_samples, samp, pt_perms, wp, "second")

    if len(flav_couple) == 3 and len(flav_match) == 2:
        x_position = flav_couple.index("x")
        for match in flav_match:
            if x_position != match + 1 and match == 0:
                for value in jet_pt.values():
                    if bin_lo < value[0]:
                        continue
                    pt_perms = f"{bin_lo}{bin_hi}_{value[0]}{value[1]}"
                    perm_samples = attach_wps_pcbt_perms(args, perm_samples, samp, pt_perms, wp, "first")
            if x_position != match + 1 and match == 2:
                for value in jet_pt.values():
                    if value[0] < bin_lo:
                        continue
                    pt_perms = f"{value[0]}{value[1]}_{bin_lo}{bin_hi}"
                    perm_samples = attach_wps_pcbt_perms(args, perm_samples, samp, pt_perms, wp, "second")

    return perm_samples
