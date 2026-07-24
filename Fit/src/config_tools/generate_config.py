from messages import fail, info
import config_tools.line_filler as line_filler
import config_tools.samples_utils as samples_utils
import config_tools.arguments_utils as arguments_utils
from config_tools import config_audit
from config_tools import fit_paths
from config_tools.fit_model import config_output_dir, config_path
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

    if getattr(args, "enable_muon_gn2_splits", False):
        info(
            "Muon GN2 split regions are diagnostic-only in the current fit model; "
            "no Norm_W_ij mapping is applied to clenh_split_* samples."
        )

    # Make some sanity checks about the samples passed
    samples_utils.check_samples(args.samples)

    tag = fit_paths.fit_tag(args)
    info(
        f"Fit name: {tag}\n"
        f"  profile={args.fit_model.calibration_profile} "
        f"target={args.fit_model.fit_target}"
    )
    if getattr(args, "dry_run", False):
        info(f"Generated config: {fit_paths.resolve_generated_config(args)}")
        info(f"TREx output: {fit_paths.resolve_trex_output_dir(args)}")
        info(f"Histogram input: {args.input_dir}")
        info(f"Split histogram input: {args.split_dir}")
        info(
            "pT intervals: "
            + ", ".join(
                f"[{values[0]},{values[1]})"
                for values in args.jet_pt.values()
            )
            + " (underflow/overflow excluded)"
        )
        info(f"Working points: {','.join(map(str, args.working_points['wp']))}")
        info(
            "Observed samples: ttbar="
            f"{list(args.fit_model.ttbar_sl.observed_samples)} "
            f"zll={list(args.fit_model.zll.observed_samples)}"
        )
        info(
            "Nominal samples: ttbar="
            f"{list(args.fit_model.ttbar_sl.nominal_samples)} "
            f"zll={list(args.fit_model.zll.nominal_samples)}"
        )
        info(
            "Parameter policy: "
            + ", ".join(
                f"{name}={policy}"
                for name, policy in sorted(args.parameter_policies.items())
            )
        )
        info(f"Region splits: {args.region_splits}")
        return

    # Read config file template
    dict_template = load_template(args.config_file, args)

    info("Running PCBT WP configuration")
    build_config(dict_template, args)


def load_template(config_file, args):
    """load the template configuration file
    and return a dictionary"""
    with open(config_file, "r") as yaml_file:
        dict_template = yaml.load(yaml_file, Loader=yaml.FullLoader)
    return dict_template


def build_config(dict_template, args):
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
    config_audit.audit_config_file(out_file_name)
    write_zll_flavfrac_summary(args)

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
    out_dir = config_output_dir(args)
    if not os.path.exists(out_dir):
        os.makedirs(out_dir)
    return config_path(args, wp)


def write_zll_flavfrac_summary(args):
    summary = getattr(args, "_zll_flavfrac_summary", None)
    if not summary:
        return
    out_dir = config_output_dir(args)
    if not os.path.exists(out_dir):
        os.makedirs(out_dir)
    out_path = os.path.join(out_dir, "zll_flavour_fraction_parameterisation_summary.yaml")
    with open(out_path, "w") as out_file:
        yaml.safe_dump(summary, out_file, sort_keys=False)
    info(f"Wrote zll_flav_frac summary: {out_path}")


if __name__ == "__main__":
    main()
