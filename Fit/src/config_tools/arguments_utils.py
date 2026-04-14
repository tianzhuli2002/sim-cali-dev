import configparser
import argparse
import ast


def _select_single_pt_bin(jet_pt_dict, selector):
    """Return a single-entry jet_pt dict selected by key/index/range selector.

    Supported selector formats:
      - key: "pt2"
      - index (1-based): "2"
      - explicit range: "50,100"
    """
    if not selector:
        return jet_pt_dict

    raw = str(selector).strip()
    if not raw:
        return jet_pt_dict

    # 1) Direct key lookup (e.g. pt2)
    if raw in jet_pt_dict:
        return {raw: jet_pt_dict[raw]}

    # 2) 1-based index lookup (e.g. 2)
    if raw.isdigit():
        idx = int(raw) - 1
        keys = list(jet_pt_dict.keys())
        if 0 <= idx < len(keys):
            key = keys[idx]
            return {key: jet_pt_dict[key]}

    # 3) Explicit range lookup (e.g. 50,100)
    if "," in raw:
        try:
            lo_str, hi_str = [x.strip() for x in raw.split(",", 1)]
            lo = int(lo_str)
            hi = int(hi_str)
            for key, value in jet_pt_dict.items():
                if isinstance(value, list) and len(value) >= 2:
                    if int(value[0]) == lo and int(value[1]) == hi:
                        return {key: value}
        except Exception:
            pass

    print(
        "WARNING: special.only_ptbin='{}' did not match any configured jet_pt bin; "
        "using all bins.".format(raw)
    )
    return jet_pt_dict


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
    
    # Optional: fix b/c SFs to CDI values instead of truth (takes precedence over fix_SFbc_to_truth)
    args.fix_SFbc_to_cdi = config["special"].getboolean(
        "fix_SFbc_to_cdi", fallback=False
    )
    # Optional: force b/c SFs to 1.0 (Constant). Useful for mapping-only tests.
    args.fix_SFbc_to_one = config["special"].getboolean(
        "fix_SFbc_to_one", fallback=False
    )
    
    # Optional: fix global normalization so total MC yield matches data
    args.fix_global_norm_to_truth = config["special"].getboolean(
        "fix_global_norm_to_truth", fallback=False
    )

    # Optional: choose which Z+jets generator contributes to MC yield in
    # fix_global_norm_to_truth. Allowed: nominal, madgraph, both.
    raw_global_norm_zsrc = config["special"].get(
        "global_norm_zjets_source", fallback="nominal"
    ).strip().lower()
    if raw_global_norm_zsrc not in {"nominal", "madgraph", "both"}:
        print(
            "WARNING: invalid special.global_norm_zjets_source="
            f"'{raw_global_norm_zsrc}', using 'nominal'"
        )
        raw_global_norm_zsrc = "nominal"
    args.global_norm_zjets_source = raw_global_norm_zsrc
    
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

    # Optional: unify split Zll sample naming in generated configs.
    # False (default): keep legacy split sample names (Zll_Zjets_* + Zll_bkg_*).
    # True: emit unified names (Zll_*).
    args.zjets_only_unified_mode = config["special"].getboolean(
        "zjets_only_unified_mode", fallback=False
    )

    # Optional: use SFl(70-65) central values for SFl(65-0) in post-fit plotting
    args.use_sfl65_from_7065 = config["special"].getboolean(
        "use_sfl65_from_7065", fallback=False
    )

    # Optional: for exclusive-PCBT inputs, use passPCBTWP100 (TagBin1 only)
    # histograms as the fail-region templates instead of failPCBTWP90.
    args.use_pass100_for_fail_region = config["special"].getboolean(
        "use_pass100_for_fail_region", fallback=False
    )

    # Optional: include the global normalization parameter in the POI list
    args.include_global_norm_poi = config["special"].getboolean(
        "include_global_norm_poi", fallback=False
    )

    # Optional: control whether to generate the LH scan line in the Fit block
    # If false, the generator will comment out the doLHscan line in the config.
    args.do_lhscan = config["special"].getboolean("do_lhscan", fallback=True)

    # Optional: run/generate config for only one pT bin.
    # Supported formats:
    #   - key: "pt2"
    #   - 1-based index: "2"
    #   - explicit range: "50,100"
    # If empty or missing, all configured bins are used.
    args.only_ptbin = config["special"].get("only_ptbin", fallback="").strip()
    if args.only_ptbin:
        args.jet_pt = _select_single_pt_bin(args.jet_pt, args.only_ptbin)
        print(
            "INFO: only_ptbin={} -> using jet_pt bins: {}".format(
                args.only_ptbin, list(args.jet_pt.keys())
            )
        )

    # Optional: merge c and light flavour normalization factors into a single norm
    # (keeps b separate). When true, generator will produce Norm_cl_* instead
    # of separate Norm_c_* and Norm_l_* entries.
    args.merge_cl_norms = config["special"].getboolean("merge_cl_norms", fallback=False)
    
    # Optional: restrict config to a single working point (e.g., "90")
    args.only_wp = config["special"].get("only_wp", fallback=None)
    if args.only_wp:
        args.only_wp = str(args.only_wp).strip()
    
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

    # Backwards-compatible alias used in existing settings files.
    if config.has_option("special", "float_per_flavour_norm"):
        args.float_flavour_norms = config["special"].getboolean(
            "float_per_flavour_norm", fallback=args.float_flavour_norms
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

    # Unified model switch:
    # - False: normalization model
    # - True: flavour-fraction model
    args.use_flavfrac = config["special"].getboolean(
        "use_flavfrac", fallback=False
    )
    # Internal compatibility alias for code paths being simplified.
    args.use_flavour_fraction_model = args.use_flavfrac
    args.use_unitary_norm_model = False
    args.flavfrac_only_global = False

    # Optional safety controls for the unitary Norm_* model.
    args.unitary_min_fl = config["special"].getfloat(
        "unitary_min_fl", fallback=1e-6
    )
    args.unitary_warn_on_unphysical = config["special"].getboolean(
        "unitary_warn_on_unphysical", fallback=True
    )

    # Optional: emit flavour fractions per pT bin (instead of a single global
    # FlavFrac_b/FlavFrac_c pair). When true, the generator will create
    # FlavFrac_b_<lo>_<hi>, FlavFrac_c_<lo>_<hi> and derived FlavFrac_l_<lo>_<hi>
    # for each configured pT range.
    args.per_flavor_flavfrac_ptbins = config["special"].getboolean(
        "per_flavor_flavfrac_ptbins", fallback=False
    )

    # Optional: generate an extra config variant where per-flavour pT-binned
    # normalization factors are used in the POI header. When true, an
    # additional config will be written to <config_dir>_perflavptbins.
    args.emit_per_flav_ptbins_variant = config["special"].getboolean(
        "emit_per_flav_ptbins_variant", fallback=False
    )

    # Optional: when true and per_flavor_flavfrac_ptbins=True, the generator
    # will set per-bin FlavFrac_b_<lo>_<hi> and FlavFrac_c_<lo>_<hi> to their
    # truth nominal fractions and mark them as Constant: TRUE.
    args.fix_flavfrac_to_truth_ptbins = config["special"].getboolean(
        "fix_flavfrac_to_truth_ptbins", fallback=False
    )

    # Optional: if true, use simpler sample name patterns for FlavFrac entries
    # (e.g. `Zll_b_jets*` instead of `Zll_Zjets_b_jets*, Zll_bkg_b_jets*`). This
    # is useful for configs where samples are not split into Zjets/bkg trees.
    args.flavfrac_samples_simple = config["special"].getboolean(
        "flavfrac_samples_simple", fallback=False
    )

    # Optional: sigma for soft Gaussian prior on FlavFrac_b+FlavFrac_c (used when
    # use_flavour_fraction_model=True). Set to 0 to disable.
    args.flavfrac_sum_sigma = config["special"].getfloat(
        "flavfrac_sum_sigma", fallback=0.05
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

    # Optional: compare fitted SFs to an external reference CDI/text file
    args.compare_external_sf = config["special"].getboolean(
        "compare_external_sf", fallback=False
    )
    args.external_sf_file = config["special"].get("external_sf_file", fallback="").strip()
    args.external_sf_label = config["special"].get(
        "external_sf_label", fallback="External reference"
    ).strip()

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
