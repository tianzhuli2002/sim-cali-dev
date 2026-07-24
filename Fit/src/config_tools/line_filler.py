import config_tools.samples_utils as samples_utils
import config_tools.effmc_utils as effmc_utils
import config_tools.yield_io as yield_io
from config_tools import region_splits
from config_tools import fit_paths
from config_tools import truth_reference
from config_tools import normfactor_policy
from config_tools import antisf_policy
from config_tools import sample_renderer
from config_tools import region_renderer
from config_tools import normfactor_renderer
from config_tools import sf_samples
from config_tools.parameter_policy import (
    build_poi_items as _build_poi_items,
    build_ttbar_sl_norm_factors as _build_ttbar_sl_norm_factors,
    build_zll_ptbin_norm_factors as _build_zll_ptbin_norm_factors,
    dedupe_preserve_order as _dedupe_preserve_order,
    has_zll_normfactor_samples as _has_zll_normfactor_samples,
    pcbt_wp_for_sf_param as _pcbt_wp_for_sf_param,
    sf_parameter_update as _sf_parameter_update,
    sf_reference_source as _sf_reference_source,
)
from pathlib import Path

# CDI value cache to avoid repeated file reads
_CDI_SF_CACHE = {}
_TTBAR_NORM_TRUTH_CACHE = {}


def get_fail_region_wp() -> str:
    """Return the FastFrames PCBT bin used for untagged FAIL-region inputs.

    In the PCBT scheme the generated FAIL region reads the untagged bin:
    jets passing PCBTWP100, i.e. the complement of the tighter 90/85/77/70/65
    tagged bins. This bin is used for anti-SF construction, but generated
    TREx region names describe it as an inclusive WP90 fail region to avoid
    confusion with FastFrames' exclusive failPCBTWP90 histogram.
    """
    return "100"


def get_fail_region_name() -> str:
    """Return the TREx region suffix for the untagged inclusive-WP90 bin."""
    return "FAILWP90"


def _fail_histoname_to_untagged_pass(histo_name: str) -> str:
    """Map a FAIL-region histogram template to the explicit PCBTWP100 input."""
    fail_wp = get_fail_region_wp()
    return histo_name.replace(f"failWP{fail_wp}", f"passWP{fail_wp}")


def _get_cdi_sf_value(args, flavour: str, wp: str, bin_lo: int, bin_hi: int) -> float:
    """Get one configured CDI SF; missing mappings are fatal."""
    from plot_tools.readCDI import get_cdi_sf_for_light_bin

    cache_key = (flavour, wp, bin_lo, bin_hi)
    if cache_key in _CDI_SF_CACHE:
        return _CDI_SF_CACHE[cache_key]

    try:
        sf = get_cdi_sf_for_light_bin(args, flavour, wp, bin_lo, bin_hi)
        if sf is None:
            raise RuntimeError(
                f"Could not find mapped CDI SF for {flavour}, WP={wp}, "
                f"pT=[{bin_lo},{bin_hi})"
            )
        print(f"INFO: Using mapped CDI SF={sf:.6f} for {flavour}, WP={wp}, pT=[{bin_lo},{bin_hi})")
        _CDI_SF_CACHE[cache_key] = sf
        return sf
    except Exception as exc:
        raise RuntimeError(
            f"Failed to resolve CDI SF for {flavour}, WP={wp}, "
            f"pT=[{bin_lo},{bin_hi}): {exc}"
        ) from exc


def _w_probe_pt_pairs_from_args(args) -> list[tuple[tuple[int, int], tuple[int, int]]]:
    """Return W1/W2 pT pairs in the same order used by CL sample filling."""
    return region_splits.w_probe_pt_pairs_from_jet_pt(args.jet_pt)


def _muon_65wp_gn2_sample_name(
    w1_wp: str, w2_wp: str, gn2_state: str, pair: str, w1_pt: tuple[int, int], w2_pt: tuple[int, int]
) -> str:
    return region_splits.compact_muon_sample_name(
        w1_wp, w2_wp, gn2_state, pair, w1_pt, w2_pt
    )


def _ttbar_norm_truth_value(args, norm_name: str) -> float:
    """Return pseudo-data/nominal yield ratio for native ttbar SL norm blocks."""
    cache_key = (
        getattr(args, "input_dir", ""),
        getattr(args, "fit_target", ""),
        getattr(args, "alt_mc_source", ""),
        norm_name,
    )
    if cache_key in _TTBAR_NORM_TRUTH_CACHE:
        return _TTBAR_NORM_TRUTH_CACHE[cache_key]

    ratio = normfactor_policy.ttbar_norm_truth_value(args, norm_name)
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
        if "Nominal" not in norm_block:
            raise RuntimeError(
                f"Generated {scope} NormFactor {norm_block.get('NormFactor', '<unnamed>')} "
                "has no Nominal value"
            )
        state = "Constant" if norm_block.get("Constant", False) else "Floating"
        print(
            f"INFO: Applying {scope} norm {norm_block['NormFactor']} = "
            f"{norm_block['Nominal']:.6f} ({state})"
        )


def _truth_sf_source_regime(args) -> str:
    return truth_reference.source_regime(args)


def _truth_sf_source_samples(args, regime: str, source_kind: str) -> list[str]:
    return truth_reference.source_samples(args, regime, source_kind)


def _is_asimov(args) -> bool:
    return getattr(args, "fit_target", "data") == "asimov"


def _zjets_only_for_truth(args) -> bool:
    return truth_reference.source_regime(args) == "zll"


def _truth_sf_ratio_pcbt(args, flavour: str, wp: str, bin_lo: int, bin_hi: int) -> float:
    return truth_reference.truth_sf_ratio_pcbt(args, flavour, wp, bin_lo, bin_hi)


def _per_flavor_total_yield_ratio(args, flavour: str, bin_lo: int, bin_hi: int) -> float:
    """Compute alt/nominal total yield ratio for a Zll flavor pT bin."""
    return yield_io.total_zll_yield_ratio(
        args,
        flavour,
        bin_lo,
        bin_hi,
        zjets_only=_zjets_only_for_truth(args),
        sample_blocks=getattr(args, "_generated_sample_blocks", None),
    )


def fill_job_block(jobdict, args, wp="90"):
    """read the job block settings and add the custom values
    and write into the final config"""
    job_block = jobdict.copy()

    # TREx uses this name as its output-directory key. It must be identical to
    # the identity used by genconfig and every maintained plotting command.
    job_block["Job"] = fit_paths.fit_tag(args)

    poi_string = ",".join(_build_poi_items(args))
    job_block["POI"] = poi_string
    job_block["RankingPOIName"] = poi_string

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

def _region_helpers():
    return region_renderer.RegionRenderHelpers(
        fill_line=fill_line,
        fill_line_pcbt=fill_line_PCBT,
        fill_pt_range=fill_pt_range,
        is_asimov=_is_asimov,
        electron_split_suffixes=electron_split_suffixes,
        w_probe_pt_pairs_from_args=_w_probe_pt_pairs_from_args,
        muon_65wp_gn2_split_specs=muon_65wp_gn2_split_specs,
        zll_65wp_gn2_split_specs=zll_65wp_gn2_split_specs,
        zll_100_mzj_split_specs=zll_100_mzj_split_specs,
        zll_100_gn2_split_specs=zll_100_gn2_split_specs,
    )


def fill_region_block(dict_list, args):
    return region_renderer.fill_region_block(dict_list, args, _region_helpers())


def b_enhanced_region_filler(args, pTbin, reg_dic, wps):
    return region_renderer.b_enhanced_region_filler(args, pTbin, reg_dic, wps, _region_helpers())


def Zll_enhanced_region_filler(args, pTbin, reg_dic, wps):
    return region_renderer.zll_enhanced_region_filler(args, pTbin, reg_dic, wps, _region_helpers())

def cl_enhanced_region_filler(args, pTbin, pT_perm, reg_dic, wps):
    return region_renderer.cl_enhanced_region_filler(args, pTbin, pT_perm, reg_dic, wps, _region_helpers())


def electron_split_suffixes(args):
    return sample_renderer.electron_split_suffixes(args)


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


def zll_65wp_gn2_split_specs(args):
    return region_splits.zll_gn2_specs(
        getattr(args, "enable_zll_65wp_gn2_splits", False),
        getattr(args, "zll_tagger", "GN2v01"),
    )


def zll_100_mzj_split_specs(args):
    return region_splits.zll_mzj_specs(
        getattr(args, "zll_100_mzj_split_mode", "none")
    )


def zll_100_gn2_split_specs(args):
    return region_splits.zll_100_gn2_specs(
        getattr(args, "zll_100_gn2_split_mode", "none"),
        getattr(args, "zll_tagger", "GN2v01"),
    )


def split_region_blocks(args):
    return region_renderer.split_region_blocks(args, _region_helpers())


def fill_sample_block(dict_list, args, wp="90"):
    helpers = sample_renderer.SampleRenderHelpers(
        fill_line=fill_line,
        fill_line_pcbt=fill_line_PCBT,
        fill_pt_range=fill_pt_range,
        fail_region_wp=get_fail_region_wp,
        fail_histoname_to_untagged_pass=_fail_histoname_to_untagged_pass,
        w_probe_pt_pairs_from_args=_w_probe_pt_pairs_from_args,
        muon_65wp_gn2_split_specs=muon_65wp_gn2_split_specs,
        zll_65wp_gn2_split_specs=zll_65wp_gn2_split_specs,
        zll_100_mzj_split_specs=zll_100_mzj_split_specs,
        zll_100_gn2_split_specs=zll_100_gn2_split_specs,
    )
    return sample_renderer.fill_sample_block(dict_list, args, helpers, wp)


def split_sample_blocks(args):
    helpers = sample_renderer.SampleRenderHelpers(
        fill_line=fill_line,
        fill_line_pcbt=fill_line_PCBT,
        fill_pt_range=fill_pt_range,
        fail_region_wp=get_fail_region_wp,
        fail_histoname_to_untagged_pass=_fail_histoname_to_untagged_pass,
        w_probe_pt_pairs_from_args=_w_probe_pt_pairs_from_args,
        muon_65wp_gn2_split_specs=muon_65wp_gn2_split_specs,
        zll_65wp_gn2_split_specs=zll_65wp_gn2_split_specs,
        zll_100_mzj_split_specs=zll_100_mzj_split_specs,
        zll_100_gn2_split_specs=zll_100_gn2_split_specs,
    )
    return sample_renderer.split_sample_blocks(args, helpers)


def cl_enhanced_sv_mass_binning(wp1: str, wp2: str) -> str:
    return region_renderer.cl_enhanced_sv_mass_binning(wp1, wp2)

def fill_normfa_block_pcbt(dict_list, args):
    """Render NormFactor blocks for the PCBT fit."""

    args._ttbar_norm_truth_value = lambda norm_name: _ttbar_norm_truth_value(args, norm_name)
    helpers = normfactor_renderer.NormFactorRenderHelpers(
        fill_line=fill_line,
        fill_line_pcbt=fill_line_PCBT,
        pt_binned_samples_list=pt_binned_samples_list,
        get_antisf_expression=get_antiSF_pcbt,
        pcbt_wp_for_sf_param=_pcbt_wp_for_sf_param,
        sf_parameter_update=lambda call_args, flavour, wp, lo, hi: _sf_parameter_update(
            call_args,
            flavour,
            lambda: _get_cdi_sf_value(call_args, flavour, wp, lo, hi),
            lambda: _truth_sf_ratio_pcbt(call_args, flavour, wp, lo, hi),
            wp,
            lo,
            hi,
        ),
        sf_reference_source=_sf_reference_source,
        merge_samples_value=_merge_samples_value,
        build_ttbar_sl_norm_factors=_build_ttbar_sl_norm_factors,
        build_zll_ptbin_norm_factors=_build_zll_ptbin_norm_factors,
        has_zll_normfactor_samples=_has_zll_normfactor_samples,
        per_flavour_total_yield_ratio=_per_flavor_total_yield_ratio,
        append_logged_zll_norms=_append_logged_zll_norms,
    )
    return normfactor_renderer.fill_normfactor_block(dict_list, args, helpers)


def _sf_sample_helpers():
    return sf_samples.SFSampleHelpers(
        fill_line_pcbt=fill_line_PCBT,
        electron_split_suffixes=electron_split_suffixes,
        muon_65wp_gn2_split_specs=muon_65wp_gn2_split_specs,
        w_probe_pt_pairs_from_args=_w_probe_pt_pairs_from_args,
        muon_65wp_gn2_sample_name=_muon_65wp_gn2_sample_name,
        zll_65wp_gn2_split_specs=zll_65wp_gn2_split_specs,
        zll_100_mzj_split_specs=zll_100_mzj_split_specs,
        zll_100_gn2_split_specs=zll_100_gn2_split_specs,
        fail_region_wp=get_fail_region_wp,
        merge_samples_value=_merge_samples_value,
        dedupe_preserve_order=_dedupe_preserve_order,
    )


def get_antiSF_pcbt(args, wps, jet_flavour, bin_lo, bin_hi, option=1, yield_reader=None):
    """return string for antiSF expression
    in the case of a PCBT fit"""
    reader = yield_reader or antisf_policy.default_yield_reader
    return antisf_policy.build_antisf_expression(
        args, wps, jet_flavour, bin_lo, bin_hi, option=option, yield_reader=reader
    )



def pt_binned_samples_list(
    args, which_sf, jet_pt, samples_list, jet_flavour, bin_lo, bin_hi, wp=""
):
    return sf_samples.pt_binned_samples_list(
        args, which_sf, jet_pt, samples_list, jet_flavour, bin_lo, bin_hi, _sf_sample_helpers(), wp
    )


def muon_65wp_gn2_parameter_samples(args, which_sf, jet_flavour, bin_lo, bin_hi, wp=""):
    return sf_samples.muon_65wp_gn2_parameter_samples(
        args, which_sf, jet_flavour, bin_lo, bin_hi, _sf_sample_helpers(), wp
    )


def attach_wps_pcbt_perms(
    args, perm_samples, samp, pt_perms, wp, which_jet, same_flav_pcbt=False
):
    return sf_samples.attach_wps_pcbt_perms(
        args, perm_samples, samp, pt_perms, wp, which_jet, _sf_sample_helpers(), same_flav_pcbt
    )


def two_dimension_flavour_SF(args, samp, jet_pt, jet_flavour, bin_lo, bin_hi, wp=""):
    return sf_samples.two_dimension_flavour_sf(
        args, samp, jet_pt, jet_flavour, bin_lo, bin_hi, _sf_sample_helpers(), wp
    )


def two_dimension_flavour_AntiSF(
    args, samp, jet_pt, jet_flavour, bin_lo, bin_hi, wp=""
):
    return sf_samples.two_dimension_flavour_antisf(
        args, samp, jet_pt, jet_flavour, bin_lo, bin_hi, _sf_sample_helpers(), wp
    )


def fill_pt_range(line, bin_lo, bin_hi):
    """replace low and hig pt values"""
    if "{Bin_lo}" in line:
        line = line.replace("{Bin_lo}", str(bin_lo))
    if "{Bin_hi}" in line:
        line = line.replace("{Bin_hi}", str(bin_hi))
    return line


def split_template_dir(input_dir: str, split_subdir: str = "splitByPt") -> str:
    if split_subdir != "splitByPt":
        base = Path(input_dir)
        if base.name == "all":
            return str(base.parent / split_subdir)
        return str(base / split_subdir)
    return str(fit_paths.infer_split_dir(Path(input_dir)))


def fill_line(line, args, wp=90, bin_lo=-99, bin_hi=-99):
    """replace WP, input and output dir with arguments values"""
    if "{RECOALG}" in line:
        line = line.replace("{RECOALG}", args.reco_alg)
    if "{WP}" in line:
        line = line.replace("{WP}", wp)
    if "{input_dir}" in line:
        line = line.replace("{input_dir}", fit_paths.split_dir_for_args(args))
    if "{fit_dir}" in line:
        line = line.replace("{fit_dir}", args.fit_dir)
    if "{EFFMCB}" in line:
        effmc, _ = effmc_utils.get_mc_eff_pt_sim("b", args, wp, bin_lo, bin_hi)
        line = line.replace("{EFFMCB}", effmc)
    if "{EFFMCC}" in line:
        effmc, _ = effmc_utils.get_mc_eff_pt_sim("c", args, wp, bin_lo, bin_hi)
        line = line.replace("{EFFMCC}", effmc)
    if "{EFFMCL}" in line:
        effmc, _ = effmc_utils.get_mc_eff_pt_sim("l", args, wp, bin_lo, bin_hi)
        line = line.replace("{EFFMCL}", effmc)
            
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
        if _is_asimov(args):
            line = line.replace("{data_type}", "ASIMOV")
        else:
            line = line.replace("{data_type}", "DATA")
    return line


def fill_line_PCBT(line, args, wp="90", wp1="-99", wp2="-99"):
    """special replacement conditions that only apply to PCBT"""

    if "PASS" in line:
        line = line.replace("PASS", f"PASSPCBT{wp}")
    if "FAIL" in line:
        line = line.replace("FAIL", get_fail_region_name())
    if "anti-tagged" in line:
        line = line.replace("anti-tagged", "inclusive WP90 fail")
    elif "tagged" in line:
        line = line.replace("tagged", f"tagged PCBT{wp}")
    if "passWP" in line:
        line = line.replace("passWP", "passPCBTWP")
    if "failWP" in line:
        line = line.replace("failWP", "failPCBTWP")
    if "Zll_basic_final_passPCBTWP" in line or "Zll_basic_final_failPCBTWP" in line:
        tagger = region_splits.normalize_zll_gn2_tagger(
            getattr(args, "zll_tagger", "GN2v01")
        )
        line = line.replace("Zll_basic_final_passPCBTWP", f"Zll_basic_final_{tagger}_passPCBTWP")
        line = line.replace("Zll_basic_final_failPCBTWP", f"Zll_basic_final_{tagger}_failPCBTWP")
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
