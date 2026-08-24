from messages import fail, info
import config_tools.line_filler as line_filler
import config_tools.samples_utils as samples_utils
import config_tools.arguments_utils as arguments_utils
from config_tools import config_audit
from config_tools import fit_paths
from config_tools.fit_model import config_output_dir, config_path
from config_tools.fit_model import resolve_source_path
import os
import shlex
import subprocess
import sys
from pathlib import Path
import yaml
from selection_catalogue import require_selection


def main():
    parser = arguments_utils.parser_arguments()
    parser.add_argument(
        "--fit-plot",
        action="store_true",
        help=(
            "After config generation, run TREx histograms, workspace and fit "
            "('hwf'), then run the scale-factor plotter."
        ),
    )
    cli_args = parser.parse_args()
    fit_plot_requested = bool(cli_args.fit_plot)

    # Set input paramters to values given by settings.ini
    if cli_args.settings_file:
        args = arguments_utils.args_from_config(cli_args, parser)
        # Keep this command-only action out of the physical INI settings.
        args.fit_plot = fit_plot_requested
    else:
        fail("Please, provide settings.ini file")
        exit(1)

    tag = fit_paths.fit_tag(args)
    info(
        f"Fit name: {tag}\n"
        f"  profile={args.fit_model.calibration_profile} "
        f"target={args.fit_model.fit_target}"
    )
    if args.fit_plot:
        info("Fit-and-plot workflow: enabled")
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
        info(f"Working points: {','.join(args.working_points)}")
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
        for topology, regime in (("ttbar", args.fit_model.ttbar_sl), ("zll", args.fit_model.zll)):
            if regime.enabled:
                routes = [
                    f"nominal merged={resolve_source_path(args.input_dir, regime.nominal_source, args.isRun2)}",
                    f"nominal split={resolve_source_path(args.split_dir, regime.nominal_source, args.isRun2)}",
                ]
                if regime.alternative_source:
                    routes.extend((
                        f"alternative merged={resolve_source_path(args.input_dir, regime.alternative_source, args.isRun2)}",
                        f"alternative split={resolve_source_path(args.split_dir, regime.alternative_source, args.isRun2)}",
                    ))
                info(f"Source routing {topology}: " + " ".join(routes))
        info(
            "Scale factors: "
            + ", ".join(f"{flavour}={setting.mode}" for flavour, setting in args.scale_factor_settings.items())
        )
        if args.blep_norms:
            info("bLep normalisations: " + ", ".join(
                f"{flavour}={args.blep_norms.setting(flavour).mode}" for flavour in ("b", "c", "l")
            ))
        if args.wprobe_norms:
            info(f"W-probe model: {args.wprobe_norms.model}")
        if args.zll_norms:
            info(f"Zll model: {args.zll_norms.model}")
        if args.fit_plot:
            _print_fit_plot_commands(args)
        return

    # Read config file template
    dict_template = load_template(args.config_file, args)

    info("Running PCBT WP configuration")
    generated_config = build_config(dict_template, args)

    if args.fit_plot:
        _run_fit_plot(args, generated_config)


FIT_DIR = Path(__file__).resolve().parents[2]


def _fit_plot_commands(args, generated_config=None):
    """Return the exact local workspace/fit and SF-plot commands."""

    config = Path(
        generated_config
        if generated_config is not None
        else fit_paths.resolve_generated_config(args)
    ).expanduser().resolve()
    settings = Path(args.settings_file).expanduser().resolve()

    return (
        (
            "TREx histogram, workspace and fit",
            [
                str(FIT_DIR / "trex-fit.sh"),
                str(config),
                "hwf",
            ],
        ),
        (
            "Scale-factor plots",
            [
                sys.executable,
                "-m",
                "plot_tools.all_in_one_scale_factor",
                "--settings",
                str(settings),
            ],
        ),
    )


def _print_command(label, command):
    print(f"[{label}] {shlex.join([str(item) for item in command])}", flush=True)


def _print_fit_plot_commands(args):
    """Print the fit-and-plot workflow without executing it."""

    for label, command in _fit_plot_commands(args):
        _print_command(label, command)


def _run_fit_plot(args, generated_config):
    """Run the configured TREx histogram/workspace/fit chain and SF plots."""

    generated_config = Path(generated_config).expanduser().resolve()
    if not generated_config.is_file():
        raise FileNotFoundError(
            "Generated TREx config is missing after config generation: "
            f"{generated_config}"
        )

    wrapper = FIT_DIR / "trex-fit.sh"
    if not wrapper.is_file():
        raise FileNotFoundError(f"Missing local TREx wrapper: {wrapper}")

    output_dir = Path(
        fit_paths.resolve_trex_output_dir(args)
    ).expanduser().resolve()
    commands = _fit_plot_commands(args, generated_config)
    for label, command in commands:
        _print_command(label, command)
        subprocess.run(
            [str(item) for item in command],
            check=True,
            cwd=FIT_DIR,
        )

        if label == "TREx histogram, workspace and fit":
            expected = {
                "histogram directory": output_dir / "Histograms",
                "workspace": fit_paths.resolve_workspace_file(args),
                "fit result": fit_paths.resolve_fit_result_file(args),
            }
            missing = [f"{name}: {path}" for name, path in expected.items() if not path.exists()]
            if missing:
                raise RuntimeError(
                    "TREx hwf completed but expected settings-derived products are missing:\n  "
                    + "\n  ".join(missing)
                )
            info("Validated TREx hwf products: " + ", ".join(map(str, expected.values())))

    info("Fit and scale-factor plotting completed")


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
    args.generated_sample_blocks = sample_block_list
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
    # These checks protect the fit itself.  Development inventories and
    # migration reports are deliberately kept out of normal generation.
    config_audit.audit_config_file(out_file_name)
    selection = require_selection(args.ttbar_b_enh_sel, fit_approved=True)
    report = config_audit.audit_all_histogram_references(out_file_name)
    systematic_count = sum(
        line.startswith("Systematic:")
        for line in Path(out_file_name).read_text().splitlines()
    )
    if systematic_count:
        info(f"Systematics: {systematic_count} explicit blocks")
    else:
        info("Systematics: none; this is a statistical/development configuration")
    info(
        "Postprocess root:\n"
        f"  {getattr(args, 'postprocess_root', '') or Path(args.input_dir).parent}\n\n"
        "ttbar b-enh selection:\n"
        f"  {selection.token} - {selection.label}\n\n"
        "ROOT region:\n"
        f"  {selection.root_region}\n\n"
        "Input directory:\n"
        f"  {args.split_dir}\n\n"
        "Samples audited:\n"
        f"  {', '.join(report['samples'])}\n\n"
        "Histogram references checked:\n"
        f"  {report['histograms']}\n\n"
        "Audit:\n  PASS"
    )
    return Path(out_file_name)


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


if __name__ == "__main__":
    main()
