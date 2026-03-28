from messages import fail, info
import config_tools.line_filler as line_filler
import config_tools.samples_utils as samples_utils
import config_tools.arguments_utils as arguments_utils
import os
import yaml
import copy


def _canonicalize_unified_zll_samples(samples_value):
    """Collapse split Zll sample naming to unified flavour sample names.

    Converts `Zll_Zjets_*` and `Zll_bkg_*` tokens to `Zll_*` and removes
    duplicates while preserving order.
    """
    if not isinstance(samples_value, str):
        return samples_value

    tokens = [tok.strip() for tok in samples_value.split(",") if tok.strip()]
    unified = []
    seen = set()
    for tok in tokens:
        mapped = tok.replace("Zll_Zjets_", "Zll_").replace("Zll_bkg_", "Zll_")
        if mapped in seen:
            continue
        seen.add(mapped)
        unified.append(mapped)
    return ", ".join(unified)


def main():
    parser = arguments_utils.parser_arguments()
    args = parser.parse_args()

    # Set input paramters to values given by settings.ini
    if args.settings_file:
        args = arguments_utils.args_from_config(args, parser)
    else:
        fail("Please, provide settings.ini file")
        exit(1)

    # Make some sanity checks about the samples passed
    samples_utils.check_samples(args.samples)

    # Read config file template
    dict_template = load_template(args.config_file, args)

    # Generate new config for given WP and pt binning
    wps = args.working_points["wp"]

    if args.doPCBT:
        info("Running PCBT WP configuration")
        build_config_PCBT(dict_template, args)
    else:
        info("Running Cumulative WP configuration")
        for wp in wps:
            info(f"Generating config for wp={wp}%...")
            build_config(dict_template, args, wp)


def load_template(config_file, args):
    """load the template configuration file
    and return a dictionary"""
    if args.split is False:
        config_file = config_file.replace("_pt_binned", "")

    with open(config_file, "r") as yaml_file:
        dict_template = yaml.load(yaml_file, Loader=yaml.FullLoader)
    return dict_template


def build_config_PCBT(dict_template, args):
    """read the input configuration file template
    modifies the parameters and creates a trexfitter config
    for the pseudocontinuous WPs"""

    job_block = line_filler.fill_job_block(dict_template["JobBlock"][0], args)
    fit_block = line_filler.fill_fit_block(dict_template["FitBlock"][0], args)
    region_block_list = line_filler.fill_region_block(
        dict_template["RegionsBlock"], args
    )
    sample_block_list = line_filler.fill_sample_block(
        dict_template["SamplesBlock"], args
    )
    # Keep truth computations aligned with emitted HistoFiles by exposing the
    # generated sample block list to line_filler helpers.
    args._generated_sample_blocks = sample_block_list
    if getattr(args, "use_sherpa_shapes_mg_yields", False):
        info(
            "Mode enabled: use_sherpa_shapes_mg_yields=True "
            "(source shapes: Sherpa, mapping targets: scaled MG+Zll backgrounds)"
        )
    if getattr(args, "map_exact_region_use_total_source", False):
        info(
            "Mode enabled: map_exact_region_use_total_source=True "
            "(exact-region denominator uses unscaled Sherpa+Zll background totals)"
        )
    if getattr(args, "use_unitary_norm_model", False):
        info(
            "Mode enabled: use_unitary_norm_model=True "
            "(global floating Norm_b/Norm_c, derived Norm_l via unitarity, global Norm.)"
        )
    normfa_block_list = line_filler.fill_normfa_block_pcbt(
        dict_template["NormFactorBlock"], args
    )
    # Ensure global per-flavour Norm_* blocks exist only when global
    # flavour normalization is requested by the selected mode/flags.
    need_global_flavour_norms = (
        getattr(args, 'per_flavor_norm', False)
        or getattr(args, 'apply_global_flavor_norm', False)
        or getattr(args, 'use_unitary_norm_model', False)
    )
    if not getattr(args, 'noGlobalNorm', False) and need_global_flavour_norms:
        # determine flavour list
        if getattr(args, 'merge_cl_norms', False):
            globals_expected = ["Norm_b", "Norm_cl"]
        else:
            globals_expected = ["Norm_b", "Norm_c", "Norm_l"]
        # compute pT envelope for nominal derivation
        from config_tools.line_filler import _pt_pairs_from_args
        pt_pairs = _pt_pairs_from_args(args)
        bin_lo, bin_hi = pt_pairs[0][0], pt_pairs[-1][1]
        for name in globals_expected:
            if not any(nf.get('NormFactor') == name for nf in normfa_block_list):
                # derive nominal depending on flavour
                if name == 'Norm_cl':
                    nom_c = line_filler._per_flavor_total_yield_ratio(args, 'c', bin_lo, bin_hi)
                    nom_l = line_filler._per_flavor_total_yield_ratio(args, 'l', bin_lo, bin_hi)
                    nominal = (nom_c + nom_l) / 2.0
                else:
                    flav = name.replace('Norm_', '')
                    nominal = line_filler._per_flavor_total_yield_ratio(args, flav, bin_lo, bin_hi)
                flav_pattern = 'light' if name.endswith('l') else ('cl' if name == 'Norm_cl' else name.replace('Norm_', '').replace('Norm', ''))
                samples = line_filler._zll_sample_pattern(args, flav_pattern)
                constant = True
                if getattr(args, 'float_flavour_norms', False):
                    constant = False
                if getattr(args, 'float_light_norm_factors', False) and name.endswith('l'):
                    constant = False
                # If the norm is floating, use 1.0 as the nominal (avoid using "truth" nominal)
                if not constant:
                    nominal = 1.0
                block = {
                    'NormFactor': name,
                    'Min': 0.8,
                    'Max': 1.5,
                    'Nominal': nominal,
                    'Samples': samples,
                }
                if constant:
                    block['Constant'] = True
                normfa_block_list.append(block)
    # Ensure per-pT-bin per-flavour Norm_* blocks are present if requested.
    if getattr(args, 'per_flavor_norm_ptbins', False):
        from config_tools.line_filler import _pt_pairs_from_args, _per_flavor_total_yield_ratio
        pt_pairs = _pt_pairs_from_args(args)
        for bin_lo, bin_hi in pt_pairs:
            if getattr(args, 'merge_cl_norms', False):
                expected = [f"Norm_b_{bin_lo}_{bin_hi}", f"Norm_cl_{bin_lo}_{bin_hi}"]
            else:
                expected = [f"Norm_b_{bin_lo}_{bin_hi}", f"Norm_c_{bin_lo}_{bin_hi}", f"Norm_l_{bin_lo}_{bin_hi}"]
            for name in expected:
                if not any(nf.get('NormFactor') == name for nf in normfa_block_list):
                    # derive flavour and nominal
                    parts = name.split('_')
                    flav = parts[1]
                    is_constant = True
                    if flav == 'l' and getattr(args, 'float_light_norm_factors', False):
                        is_constant = False
                    if getattr(args, 'float_flavour_norms', False):
                        is_constant = False
                    nominal = _per_flavor_total_yield_ratio(args, flav, bin_lo, bin_hi) if is_constant else 1.0
                    flav_pattern = 'light' if flav == 'l' else flav
                    samples = line_filler._zll_sample_pattern(args, flav_pattern, bin_lo, bin_hi)
                    block = {
                        'NormFactor': name,
                        'Min': 0.8,
                        'Max': 1.5,
                        'Nominal': nominal,
                        'Samples': samples
                    }
                    if is_constant:
                        block['Constant'] = True
                    normfa_block_list.append(block)
    if getattr(args, "map_sherpa_to_mgpy8", False):
        normfa_block_list += line_filler._build_mapping_normfa_blocks(args)

    # Optionally also emit an extra variant that uses per-flavour pT-binned
    # normalization factors in the POI header. Controlled via settings flag
    # `emit_per_flav_ptbins_variant` (defaults to False).
    if getattr(args, 'emit_per_flav_ptbins_variant', False):
        args_variant = copy.copy(args)
        args_variant.per_flavor_norm_ptbins = True
        # ensure the variant has its own output directory
        args_variant.config_dir = args.config_dir + "_perflavptbins"
        job_block_v = line_filler.fill_job_block(dict_template["JobBlock"][0], args_variant)
        fit_block_v = line_filler.fill_fit_block(dict_template["FitBlock"][0], args_variant)
        region_block_list_v = line_filler.fill_region_block(dict_template["RegionsBlock"], args_variant)
        sample_block_list_v = line_filler.fill_sample_block(dict_template["SamplesBlock"], args_variant)
        normfa_block_list_v = line_filler.fill_normfa_block_pcbt(dict_template["NormFactorBlock"], args_variant)
        out_file_name_v = output_config(args_variant, "")
        write_out_config(
            out_file_name_v,
            job_block_v,
            fit_block_v,
            region_block_list_v,
            sample_block_list_v,
            normfa_block_list_v,
        )

    out_file_name = output_config(args, "")
    write_out_config(
        out_file_name,
        job_block,
        fit_block,
        region_block_list,
        sample_block_list,
        normfa_block_list,
    )


def build_config(dict_template, args, wp):
    """read the input configuration file template
    modifies the parameters and creates a trexfitter config
    for the cumulative WPs"""

    job_block = line_filler.fill_job_block(dict_template["JobBlock"][0], args, wp)
    fit_block = line_filler.fill_fit_block(dict_template["FitBlock"][0], args)
    region_block_list = line_filler.fill_region_block(
        dict_template["RegionsBlock"], args
    )
    sample_block_list = line_filler.fill_sample_block(
        dict_template["SamplesBlock"], args, wp
    )
    args._generated_sample_blocks = sample_block_list
    # PCBT-only: use the PCBt-specific norm factor builder for all modes
    normfa_block_list = line_filler.fill_normfa_block_pcbt(
        dict_template["NormFactorBlock"], args
    )
    # Ensure per-pT-bin per-flavour Norm_* blocks are present if requested (cumulative path)
    if getattr(args, 'per_flavor_norm_ptbins', False):
        from config_tools.line_filler import _pt_pairs_from_args, _per_flavor_total_yield_ratio
        pt_pairs = _pt_pairs_from_args(args)
        for bin_lo, bin_hi in pt_pairs:
            if getattr(args, 'merge_cl_norms', False):
                expected = [f"Norm_b_{bin_lo}_{bin_hi}", f"Norm_cl_{bin_lo}_{bin_hi}"]
            else:
                expected = [f"Norm_b_{bin_lo}_{bin_hi}", f"Norm_c_{bin_lo}_{bin_hi}", f"Norm_l_{bin_lo}_{bin_hi}"]
            for name in expected:
                if not any(nf.get('NormFactor') == name for nf in normfa_block_list):
                    parts = name.split('_')
                    flav = parts[1]
                    is_constant = True
                    if flav == 'l' and getattr(args, 'float_light_norm_factors', False):
                        is_constant = False
                    if getattr(args, 'float_flavour_norms', False):
                        is_constant = False
                    nominal = _per_flavor_total_yield_ratio(args, flav, bin_lo, bin_hi) if is_constant else 1.0
                    flav_pattern = 'light' if flav == 'l' else flav
                    samples = line_filler._zll_sample_pattern(args, flav_pattern, bin_lo, bin_hi)
                    block = {
                        'NormFactor': name,
                        'Min': 0.8,
                        'Max': 1.5,
                        'Nominal': nominal,
                        'Samples': samples
                    }
                    if is_constant:
                        block['Constant'] = True
                    normfa_block_list.append(block)

    out_file_name = output_config(args, wp)
    write_out_config(
        out_file_name,
        job_block,
        fit_block,
        region_block_list,
        sample_block_list,
        normfa_block_list,
    )


def write_out_config(
    out_file_name,
    job_block,
    fit_block,
    region_block_list,
    sample_block_list,
    normfa_block_list,
):
    """take all the filled blocks and write them into output config"""
    write_block(out_file_name, job_block, "Job")
    write_block(out_file_name, fit_block, "Fit")
    for reg in region_block_list:
        write_block(out_file_name, reg, "Region")
    for samp in sample_block_list:
        if "Sample" in samp:
            samp["Sample"] = samp["Sample"].replace("Zll_Zjets_", "Zll_").replace("Zll_bkg_", "Zll_")
        if "Samples" in samp:
            samp["Samples"] = _canonicalize_unified_zll_samples(samp["Samples"])
        write_block(out_file_name, samp, "Sample")
    for nf in normfa_block_list:
        if "Samples" in nf:
            nf["Samples"] = _canonicalize_unified_zll_samples(nf["Samples"])
        write_block(out_file_name, nf, "NormFactor")


def write_block(out_file_name, block_dict, first_block_line):
    """write blocks into a trex-fitter config file"""

    # Job block is the first to be written
    # other block are appended to the file created
    open_mode = "a"
    if first_block_line == "Job":
        open_mode = "w"

    with open(out_file_name, open_mode) as out_file:
        if first_block_line != "Job":
            out_file.write("\n")
        for keys, values in block_dict.items():
            if isinstance(values, bool):
                values = "TRUE" if values else "FALSE"
            elif isinstance(values, str) and values in ("True", "False"):
                values = "TRUE" if values == "True" else "FALSE"
            if keys == first_block_line:
                line = f"{keys}: {values}\n"
            else:
                line = f"  {keys}: {values}\n"
            out_file.write(line)


def output_config(args, wp):
    """create trexfitter config output dir and generates its name"""
    if args.doPCBT:
        args.config_dir = args.config_dir + "_pcbt"
        wp = "PCBT"
    if not os.path.exists(args.config_dir):
        os.makedirs(args.config_dir)
    fit_mode = f"_{args.reco_alg}_{args.fit_name}"
    if args.split is False:
        fit_mode += "_inclusive"
    if args.fitasimov is True:
        fit_mode += "_Asimov"
    elif args.fitherwig is True or args.fitMadGraph is True:
        fit_mode += "_altMC"
    out_file_name = f"{args.config_dir}/config_{wp}{fit_mode}.config"
    return out_file_name


if __name__ == "__main__":
    main()
