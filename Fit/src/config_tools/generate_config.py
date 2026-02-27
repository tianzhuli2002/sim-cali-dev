from messages import fail, info
import config_tools.line_filler as line_filler
import config_tools.samples_utils as samples_utils
import config_tools.arguments_utils as arguments_utils
import os
import yaml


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
    normfa_block_list = line_filler.fill_normfa_block_pcbt(
        dict_template["NormFactorBlock"], args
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
    # PCBT-only: use the PCBt-specific norm factor builder for all modes
    normfa_block_list = line_filler.fill_normfa_block_pcbt(
        dict_template["NormFactorBlock"], args
    )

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
        write_block(out_file_name, samp, "Sample")
    for nf in normfa_block_list:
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
