import configparser
import argparse
import ast


def args_from_config(args, parser):
    """read arguments from setting config file
    and overwrite and return args"""

    config = configparser.ConfigParser()
    config.read(args.settings_file)
    

    # 1. Set default arguments such as dirs and template
    defaults = {}
    defaults.update(dict(config.items("defaults")))
    parser.set_defaults(**defaults)
    args = parser.parse_args()  # Overwrite arguments

    # Optional plotting-only knobs (keep backwards compatible if missing)
    # These may be used by plot tools without being part of argparse actions.
    if config.has_option("defaults", "nominal_fit_name"):
        args.nominal_fit_name = config.get("defaults", "nominal_fit_name")
    if config.has_option("defaults", "nominal_fit_dir"):
        args.nominal_fit_dir = config.get("defaults", "nominal_fit_dir")
    # If false, plotters should not attempt to overlay nominal-fit results
    # even if they can be resolved.
    if config.has_option("defaults", "plot_nominal_fit"):
        args.plot_nominal_fit = config.getboolean("defaults", "plot_nominal_fit")
    else:
        args.plot_nominal_fit = True

    # 2. Set jet pt binning for calibration
    jet_pt = {}
    jet_pt.update(dict(config.items("jet_pt")))
    args.jet_pt = {key: ast.literal_eval(value) for key, value in jet_pt.items()}

    # 3. Set working points for calibration
    working_points = {}
    working_points.update(dict(config.items("working_points")))
    args.working_points = {
        key: ast.literal_eval(value) for key, value in working_points.items()
    }

    # 4. special treatment of booleans
    args.split = config["special"].getboolean("split")
    args.doEffPlot = config["special"].getboolean("doEffPlot")
    args.doPCBT = config["special"].getboolean("doPCBT")
    args.float_PCBT_antiSF = config["special"].getboolean("float_PCBT_antiSF")
    args.float_SFlight_65WP = config["special"].getboolean("float_SFlight_65WP")
    args.isRun2 = config["special"].getboolean("isRun2")
    args.fitherwig = config["special"].getboolean("fitHerwig")
    args.fitMadGraph = config["special"].getboolean("fitMadGraph")
    args.fitasimov = config["special"].getboolean("fitAsimov")
    # Optional (older settings files may not define these)
    args.noSFc = config["special"].getboolean("noSFc", fallback=False)
    args.fitLCali = config["special"].getboolean("fitLCali", fallback=False)
    args.noGlobalNorm = config["special"].getboolean("noGlobalNorm", fallback=False)

    # PCBT-only option: merge the two loosest PCBT light-jet SF bins
    # (70-65% and 65-0%) onto a single floating parameter.
    args.merge_SFl_65_70_PCBT = config["special"].getboolean(
        "merge_SFl_65_70_PCBT", fallback=False
    )

    # Optional: in closure tests, fix heavy-flavour SFs (b/c) to the truth SF
    # values derived from MC efficiency ratios (e.g. MadGraph/nominal for Zll).
    # This keeps SFb/SFc constant but sets their nominal to the truth value.
    args.fix_SFbc_to_truth = config["special"].getboolean(
        "fix_SFbc_to_truth", fallback=False
    )
    
    # L2T (Loose-to-Tight) extrapolation constraint for 65-0% light-jet SF (pT-binned only)
    args.apply_l2t_constraint = config["special"].getboolean("apply_l2t_constraint", fallback=False)
    args.l2t_unc_l = float(config["special"].get("l2t_unc_l", fallback="0.07"))

    # Optional: allow pointing Zll pseudo-data directly at a ROOT file.
    # If set, this bypasses sample-list based resolution for {Zll_fake_data}.
    zll_fake_data_file = config.get("special", "zll_fake_data_file", fallback="").strip()
    args.zll_fake_data_file = zll_fake_data_file if zll_fake_data_file else None

    # Plotting / validation options (optional)
    # If true, compute truth-efficiency ratios using only Zll_Z_jets samples
    # (and their MadGraph variants), rather than the full MC mixture in the region.
    args.truth_zjets_only = config["special"].getboolean(
        "truth_zjets_only", fallback=False
    )

    # Optional: use SFl(70-65) central values for SFl(65-0) in post-fit plotting
    args.use_sfl65_from_7065 = config["special"].getboolean(
        "use_sfl65_from_7065", fallback=False
    )

    # Optional: merge c and light flavour normalization factors into a single norm
    # (keeps b separate). When true, generator will produce Norm_cl_* instead
    # of separate Norm_c_* and Norm_l_* entries.
    args.merge_cl_norms = config["special"].getboolean("merge_cl_norms", fallback=False)
    
    # Optional: restrict config to a single working point (e.g., "90")
    args.only_wp = config["special"].get("only_wp", fallback=None)
    if args.only_wp:
        args.only_wp = str(args.only_wp).strip()
    
    # Optional: auto-compute global normalization factor as event yield ratio
    # (pass events MadGraph / pass events nominal)
    args.auto_global_norm_yield = config["special"].getboolean(
        "auto_global_norm_yield", fallback=False
    )
    args.global_norm_yield_flavor = config["special"].get(
        "global_norm_yield_flavor", fallback="b"
    ).strip()
    
    # Per-flavor normalization factors (instead of single global norm)
    args.per_flavor_norm = config["special"].getboolean(
        "per_flavor_norm", fallback=False
    )
    # Optional: per-flavor normalization factors per pT bin
    args.per_flavor_norm_ptbins = config["special"].getboolean(
        "per_flavor_norm_ptbins", fallback=False
    )
    # Optional: per-flavor normalization factors per WP (and pT bin)
    args.per_flavor_norm_wp = config["special"].getboolean(
        "per_flavor_norm_wp", fallback=False
    )
    
    # Optional: float light-flavor norm factors instead of fixing them
    args.float_light_norm_factors = config["special"].getboolean(
        "float_light_norm_factors", fallback=False
    )

    # Optional: float per-flavor/merged flavor normalization factors
    # When true, generated Norm_* blocks will be produced with Nominal=1.0
    # and not fixed (fit will float them). Useful to avoid pre-setting
    # nominal values to MC-truth for closure tests.
    args.float_flavour_norms = config["special"].getboolean(
        "float_flavour_norms", fallback=False
    )

    # Optional: explicit list of flavours to float (comma-separated, e.g. "b,c")
    # If provided and non-empty, this takes precedence over the boolean
    # `float_flavour_norms` flag.
    if config.has_option("special", "float_flavour_norms_list"):
        raw = config.get("special", "float_flavour_norms_list", fallback="").strip()
        if raw:
            args.float_flavour_norms_list = [s.strip() for s in raw.split(",") if s.strip()]
        else:
            args.float_flavour_norms_list = []
    else:
        args.float_flavour_norms_list = []
    
    # Optional: add global per-flavor norms on top of per-WP norms
    args.apply_global_flavor_norm = config["special"].getboolean(
        "apply_global_flavor_norm", fallback=False
    )
    
    # Legacy: precomputed global normalization factor value (use if auto-compute is disabled)
    args.global_norm_factor_value = config["special"].getfloat(
        "global_norm_factor_value", fallback=1.0
    )
    args.apply_global_norm_constant = config["special"].getboolean(
        "apply_global_norm_constant", fallback=False
    )
    
    # 5. inputs for cdi comparison plot
    args.cdi_txt = config["cdi_tools"]["cdi_txt"]
    args.local_cdi_txt = config["cdi_tools"].getboolean("local_cdi_txt")
    args.compare_cdi   = config["cdi_tools"].getboolean("compare_cdi")
    args.b_jets_cdi = config["cdi_tools"]["b_jets_cdi"] 
    args.c_jets_cdi = config["cdi_tools"]["c_jets_cdi"] 
    args.l_jets_cdi = config["cdi_tools"]["l_jets_cdi"] 

    # 6. Optional plot flavor filtering (for single-flavor plots)
    args.plot_flavor = config["special"].get("plot_flavor", fallback="all").strip()
    args.show_cdi_uncertainty = config["special"].getboolean("show_cdi_uncertainty", fallback=True)

    return args


def parser_arguments():
    parser = argparse.ArgumentParser(
        description="Input arguments defined in settings.ini file"
    )
    parser.add_argument(
        "--settings_file",
        "--settings",
        type=str,
        required=True,
        dest="settings_file",
        help="Configuration files with script settings in ini standard",
    )

    return parser
