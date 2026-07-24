"""SF and AntiSF sample-pattern expansion for canonical PCBT configs."""

from __future__ import annotations

from dataclasses import dataclass
import re

from config_tools import region_splits


@dataclass(frozen=True)
class SFSampleHelpers:
    fill_line_pcbt: callable
    electron_split_suffixes: callable
    muon_65wp_gn2_split_specs: callable
    w_probe_pt_pairs_from_args: callable
    muon_65wp_gn2_sample_name: callable
    zll_65wp_gn2_split_specs: callable
    zll_100_mzj_split_specs: callable
    zll_100_gn2_split_specs: callable
    fail_region_wp: callable
    merge_samples_value: callable
    dedupe_preserve_order: callable


def pt_binned_samples_list(
    args, which_sf, jet_pt, samples_list, jet_flavour, bin_lo, bin_hi, helpers: SFSampleHelpers, wp=""
):
    """Return the sample list associated to a pT-binned SF/AntiSF parameter."""

    filled_sample_list = ""
    for samp in samples_list:
        if samp.startswith("clenh_"):
            if which_sf == "SF":
                if samp.startswith("clenh_2B"):
                    mod_samp = two_dimension_flavour_sf(
                        args, samp, jet_pt, jet_flavour, bin_lo, bin_hi, helpers, wp
                    )
                    filled_sample_list = filled_sample_list + f",{mod_samp}"
                else:
                    continue
            if which_sf == "AntiSF":
                if samp.startswith("clenh_1B"):
                    mod_samp = two_dimension_flavour_antisf(
                        args, samp, jet_pt, jet_flavour, bin_lo, bin_hi, helpers, "100"
                    )
                    filled_sample_list = filled_sample_list + f",{mod_samp}"
                else:
                    continue
        else:
            if "pass" in samp:
                samp = samp.replace("pass", f"pass_pcbt{wp}")
            if which_sf == "AntiSF":
                split_samples = _electron_split_antisf_samples(args, samp, bin_lo, bin_hi)
                if split_samples:
                    filled_sample_list = helpers.merge_samples_value(
                        filled_sample_list,
                        ", ".join(split_samples),
                    )
                    continue
            entry = f"{samp}_{bin_lo}_{bin_hi}"
            filled_sample_list = f"{filled_sample_list},{entry}" if filled_sample_list else entry

    split_samples = muon_65wp_gn2_parameter_samples(
        args, which_sf, jet_flavour, bin_lo, bin_hi, helpers, wp
    )
    if split_samples:
        filled_sample_list = helpers.merge_samples_value(filled_sample_list, split_samples)
    zll_split_samples = zll_split_parameter_samples(
        args, which_sf, jet_flavour, bin_lo, bin_hi, helpers, wp
    )
    if zll_split_samples:
        filled_sample_list = helpers.merge_samples_value(filled_sample_list, zll_split_samples)
    filled_sample_list = _drop_embedded_gn2_parent_tokens(args, filled_sample_list, helpers)
    filled_sample_list = _drop_embedded_zll_split_parent_tokens(args, filled_sample_list, helpers)
    return filled_sample_list


def _electron_split_antisf_samples(args, sample_name: str, bin_lo, bin_hi) -> list[str]:
    """Return explicit AntiSF fail samples for the active electron fail split."""
    if sample_name.startswith("Zll_") or not sample_name.endswith("_jets_fail"):
        return []
    if sample_name not in {"b_jets_fail", "c_jets_fail", "light_jets_fail"}:
        return []
    scheme = region_splits.active_electron_fail_split(args)
    if not scheme:
        return []
    return [
        f"{sample_name}_split_{region_splits.electron_fail_split_sample_suffix(split_bin)}_{bin_lo}_{bin_hi}"
        for split_bin in scheme.bins
    ]


def _uses_electron_mlb_split_for_antisf(args, sample_name: str, helpers: SFSampleHelpers) -> bool:
    """Compatibility wrapper for older callers; new code uses explicit split samples."""
    return bool(_electron_split_antisf_samples(args, sample_name, 0, 0))


def _drop_embedded_gn2_parent_tokens(args, samples_value: str, helpers: SFSampleHelpers) -> str:
    """Remove explicit unsplit 65WP-side W-probe tokens replaced by GN2 templates."""
    if not getattr(args, "enable_muon_65wp_gn2_splits", False):
        return samples_value
    split_wps = {str(wp) for wp in getattr(args, "muon_65wp_split_wps", []) or []}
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
    return ", ".join(helpers.dedupe_preserve_order(kept))


def _drop_embedded_zll_split_parent_tokens(args, samples_value: str, helpers: SFSampleHelpers) -> str:
    """Remove unsplit Zll parent tokens replaced by Zll split templates."""
    split_wps = set()

    if getattr(args, "enable_zll_65wp_gn2_splits", False):
        split_wps.add("65")

    if helpers.zll_100_mzj_split_specs(args):
        split_wps.add("100")

    if helpers.zll_100_gn2_split_specs(args):
        split_wps.add("100")

    if not split_wps:
        return samples_value

    kept = []
    for token in (part.strip() for part in str(samples_value).split(",")):
        if not token:
            continue

        match = re.match(
            r"^Zll_(?P<flavour>b|c|light|data)_jets_pass_pcbt(?P<wp>\d+)_(?P<lo>\d+)_(?P<hi>\d+)$",
            token,
        )
        if match and match.group("wp") in split_wps:
            continue

        kept.append(token)

    return ", ".join(helpers.dedupe_preserve_order(kept))


def muon_65wp_gn2_parameter_samples(args, which_sf, jet_flavour, bin_lo, bin_hi, helpers: SFSampleHelpers, wp=""):
    """Samples for 65WP raw-GN2 split regions that inherit existing SF/AntiSF blocks."""
    if not getattr(args, "enable_muon_65wp_gn2_splits", False):
        return ""

    target_pt = (int(bin_lo), int(bin_hi))
    samples = []
    for w1_wp, w2_wp, gn2_state, pair in helpers.muon_65wp_gn2_split_specs(args):
        w1_flavour, w2_flavour = pair[0], pair[1]
        for w1_pt, w2_pt in helpers.w_probe_pt_pairs_from_args(args):
            sample = helpers.muon_65wp_gn2_sample_name(w1_wp, w2_wp, gn2_state, pair, w1_pt, w2_pt)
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
                and w1_wp == helpers.fail_region_wp()
                and jet_flavour == w1_flavour
                and target_pt == w1_pt
            ):
                samples.append(sample)
            if (
                which_sf == "AntiSF"
                and w2_wp == helpers.fail_region_wp()
                and jet_flavour == w2_flavour
                and target_pt == w2_pt
            ):
                samples.append(sample)
    return ", ".join(helpers.dedupe_preserve_order(samples))


def zll_split_parameter_samples(args, which_sf, jet_flavour, bin_lo, bin_hi, helpers: SFSampleHelpers, wp=""):
    """Zll split samples inherit the existing pT/WP-binned SF blocks."""
    if which_sf != "SF":
        return ""

    target_pt = (int(bin_lo), int(bin_hi))
    specs = [
        ("65", state) for state in helpers.zll_65wp_gn2_split_specs(args)
    ] + [
        ("100", state) for state in helpers.zll_100_mzj_split_specs(args)
    ] + [
        ("100", state) for state in helpers.zll_100_gn2_split_specs(args)
    ]

    samples = []
    for split_wp, state in specs:
        attach_to_this_wp = str(wp) == split_wp

        # If SFl tail bins are merged, the PCBT65 light split samples should
        # inherit the SFl_pcbt70 block rather than a separate SFl_pcbt65 block.
        # Do not apply this to b/c: SFb_pcbt65 and SFc_pcbt65 should still
        # receive the PCBT65 split b/c samples.
        if (
            jet_flavour == "l"
            and split_wp == "65"
            and str(wp) == "70"
            and getattr(args, "merge_SFl_65_70_PCBT", False)
        ):
            attach_to_this_wp = True

        if not attach_to_this_wp:
            continue

        samples.append(
            region_splits.compact_zll_sample_name(
                jet_flavour, split_wp, state, target_pt
            )
        )
    return ", ".join(helpers.dedupe_preserve_order(samples))


def attach_wps_pcbt_perms(
    args, perm_samples, samp, pt_perms, wp, which_jet, helpers: SFSampleHelpers, same_flav_pcbt=False
):
    samples_string = perm_samples
    all_bins = args.working_points["wp"].copy()
    all_bins.append("100")
    for wpi in all_bins:
        if same_flav_pcbt is True and wp == wpi:
            continue
        samp_copy = f"{samp}"
        if which_jet == "first":
            samp_copy = helpers.fill_line_pcbt(samp_copy, args, wp1=wp, wp2=wpi)
        if which_jet == "second":
            samp_copy = helpers.fill_line_pcbt(samp_copy, args, wp1=wpi, wp2=wp)
        samples_string = samples_string + f"{samp_copy}_{pt_perms},"
    return samples_string


def two_dimension_flavour_sf(args, samp, jet_pt, jet_flavour, bin_lo, bin_hi, helpers: SFSampleHelpers, wp=""):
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
                perm_samples = attach_wps_pcbt_perms(args, perm_samples, samp, pt_perms, wp, "first", helpers)
        if flav_match[0] == 1:
            for value in jet_pt.values():
                if value[0] < bin_lo:
                    continue
                pt_perms = f"{value[0]}{value[1]}_{bin_lo}{bin_hi}"
                perm_samples = attach_wps_pcbt_perms(args, perm_samples, samp, pt_perms, wp, "second", helpers)

    if len(flav_couple) == 2 and len(flav_match) == 2:
        for value in jet_pt.values():
            if bin_lo < value[0]:
                continue
            pt_perms = f"{bin_lo}{bin_hi}_{value[0]}{value[1]}"
            perm_samples = attach_wps_pcbt_perms(
                args, perm_samples, samp, pt_perms, wp, "first", helpers, same_flav_pcbt=True
            )
        for value in jet_pt.values():
            if value[0] < bin_lo:
                continue
            pt_perms = f"{value[0]}{value[1]}_{bin_lo}{bin_hi}"
            perm_samples = attach_wps_pcbt_perms(
                args, perm_samples, samp, pt_perms, wp, "second", helpers, same_flav_pcbt=True
            )

    if len(flav_couple) == 3 and len(flav_match) == 1:
        if flav_match[0] == 0:
            for value in jet_pt.values():
                if bin_lo < value[0]:
                    continue
                pt_perms = f"{bin_lo}{bin_hi}_{value[0]}{value[1]}"
                perm_samples = attach_wps_pcbt_perms(args, perm_samples, samp, pt_perms, wp, "first", helpers)
        if flav_match[0] == 1:
            for value in jet_pt.values():
                if value[0] < bin_lo:
                    continue
                pt_perms = f"{value[0]}{value[1]}_{bin_lo}{bin_hi}"
                perm_samples = attach_wps_pcbt_perms(args, perm_samples, samp, pt_perms, wp, "second", helpers)

    if len(flav_couple) == 3 and len(flav_match) == 2:
        x_position = flav_couple.index("x")
        for match in flav_match:
            if x_position == match + 1 and match == 0:
                for value in jet_pt.values():
                    if bin_lo < value[0]:
                        continue
                    pt_perms = f"{bin_lo}{bin_hi}_{value[0]}{value[1]}"
                    perm_samples = attach_wps_pcbt_perms(args, perm_samples, samp, pt_perms, wp, "first", helpers)
            if x_position == match + 1 and match == 1:
                for value in jet_pt.values():
                    if value[0] < bin_lo:
                        continue
                    pt_perms = f"{value[0]}{value[1]}_{bin_lo}{bin_hi}"
                    perm_samples = attach_wps_pcbt_perms(args, perm_samples, samp, pt_perms, wp, "second", helpers)

    return perm_samples


def two_dimension_flavour_antisf(args, samp, jet_pt, jet_flavour, bin_lo, bin_hi, helpers: SFSampleHelpers, wp=""):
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
            perm_samples = attach_wps_pcbt_perms(args, perm_samples, samp, pt_perms, wp, "first", helpers)
        for value in jet_pt.values():
            if bin_lo == value[0]:
                continue
            if value[0] < bin_lo:
                continue
            pt_perms = f"{value[0]}{value[1]}_{bin_lo}{bin_hi}"
            perm_samples = attach_wps_pcbt_perms(args, perm_samples, samp, pt_perms, wp, "second", helpers)

    if len(flav_couple) == 3 and len(flav_match) == 1:
        if flav_match[0] == 0:
            for value in jet_pt.values():
                if bin_lo < value[0]:
                    continue
                pt_perms = f"{bin_lo}{bin_hi}_{value[0]}{value[1]}"
                perm_samples = attach_wps_pcbt_perms(args, perm_samples, samp, pt_perms, wp, "first", helpers)
        if flav_match[0] == 2:
            for value in jet_pt.values():
                if value[0] < bin_lo:
                    continue
                pt_perms = f"{value[0]}{value[1]}_{bin_lo}{bin_hi}"
                perm_samples = attach_wps_pcbt_perms(args, perm_samples, samp, pt_perms, wp, "second", helpers)

    if len(flav_couple) == 3 and len(flav_match) == 2:
        x_position = flav_couple.index("x")
        for match in flav_match:
            if x_position != match + 1 and match == 0:
                for value in jet_pt.values():
                    if bin_lo < value[0]:
                        continue
                    pt_perms = f"{bin_lo}{bin_hi}_{value[0]}{value[1]}"
                    perm_samples = attach_wps_pcbt_perms(args, perm_samples, samp, pt_perms, wp, "first", helpers)
            if x_position != match + 1 and match == 2:
                for value in jet_pt.values():
                    if value[0] < bin_lo:
                        continue
                    pt_perms = f"{value[0]}{value[1]}_{bin_lo}{bin_hi}"
                    perm_samples = attach_wps_pcbt_perms(args, perm_samples, samp, pt_perms, wp, "second", helpers)

    return perm_samples
