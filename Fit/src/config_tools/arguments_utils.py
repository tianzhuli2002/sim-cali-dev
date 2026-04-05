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

    # Optional: enable/disable the light-jet delta-method parameterisation
    # (70-65 base + 65-0 delta). Defaults to False to avoid changing legacy
    # behaviour unless explicitly opted-in via settings.
    args.use_SFl_delta_PCBT = config["special"].getboolean(
        "use_SFl_delta_PCBT", fallback=False
    )

    # Optional: enforce official-like delta behavior in nominal mode.
    # When true (and use_SFl_delta_PCBT=true), light SF in the loosest PCBT
    # bin is fixed directly to 1.0 instead of using a relative base*delta form.
    args.use_official_delta_mode = config["special"].getboolean(
        "use_official_delta_mode", fallback=False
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

    # Optional: convert fitted SFs (Sherpa-referenced) to MG+Py8-referenced SFs
    # using: SF_MGPy8 = SF_fit × (ε_Sherpa / ε_MGPy8)
    # Requires Zll_Z_jets_MadGraph to be resolvable from input_dir.
    args.convert_sf_to_mgpy8 = config["special"].getboolean(
        "convert_sf_to_mgpy8", fallback=False
    )

    # Optional: build fixed NormFactor blocks that rescale Sherpa Z+jets
    # templates to MG+Py8 yields before the fit, so extracted SFs are defined
    # as SF = ε_data / ε_MG.  Requires Zll_Z_jets_MadGraph in input_dir.
    args.map_sherpa_to_mgpy8 = config["special"].getboolean(
        "map_sherpa_to_mgpy8", fallback=False
    )

    # Optional: collapse Sherpa->MG mapping to a single factor per flavour/pT
    # bin and apply it to all WP pass/fail samples in that bin. This disables
    # the separate Map_pass/Map_fail blocks and keeps only one mapping factor
    # per flavour and pT bin.
    args.map_sherpa_to_mgpy8_single_factor = config["special"].getboolean(
        "map_sherpa_to_mgpy8_single_factor", fallback=False
    )

    # Optional: build an exact region-by-region Sherpa->MG mapping, i.e. one
    # fixed factor for every pass-WP region and one for the fail region in each
    # pT bin. This guarantees region-by-region closure when the emitted factors
    # are applied to the corresponding samples.
    args.map_sherpa_to_mgpy8_exact_region_factors = config["special"].getboolean(
        "map_sherpa_to_mgpy8_exact_region_factors", fallback=False
    )

    # Optional: in exact-region mapping mode, compute each region denominator
    # from the full unscaled source total (Sherpa Z+jets + Zll backgrounds)
    # instead of Sherpa-only source yields.
    args.map_exact_region_use_total_source = config["special"].getboolean(
        "map_exact_region_use_total_source", fallback=False
    )

    # Optional: build AntiSF coefficients from mapped-target yields/efficiencies
    # instead of pre-mapping source efficiencies. This is useful when Sherpa
    # templates are remapped to MG(+bkg) targets and AntiSF should remain
    # consistent with the effective model used in the fit.
    args.use_mapped_efficiency_for_antisf = config["special"].getboolean(
        "use_mapped_efficiency_for_antisf", fallback=False
    )

    # Optional: force using mapped (MadGraph + Zll backgrounds) efficiencies
    # for AntiSF computation for all flavours (b,c,l). When True, mapping
    # targets will include MadGraph + Zll backgrounds yields and AntiSF
    # coefficients will be derived from those mapped efficiencies.
    args.use_mapped_efficiency_for_antisf_all = config["special"].getboolean(
        "use_mapped_efficiency_for_antisf_all", fallback=False
    )

    # Optional (plotting): when true, anti-SF plotting (100-90) builds
    # efficiencies with the MG Zll alternative (zll_alt=True), mirroring
    # mapped-efficiency interpretation used in config generation.
    args.plot_mapped_efficiency_for_antisf = config["special"].getboolean(
        "plot_mapped_efficiency_for_antisf", fallback=False
    )

    # Optional: limit Sherpa->MG mapping to light jets only
    args.map_sherpa_to_mgpy8_light_only = config["special"].getboolean(
        "map_sherpa_to_mgpy8_light_only", fallback=False
    )

    # Optional: when true, compute mapping factors from efficiencies
    # k_pass = eps_MG / eps_Sherpa and k_fail = (1-eps_MG)/(1-eps_Sherpa)
    # instead of using raw yield ratios. Requires MadGraph samples available.
    args.map_sherpa_to_mgpy8_efficiency = config["special"].getboolean(
        "map_sherpa_to_mgpy8_efficiency", fallback=False
    )

    # Optional: when true, do not apply any MG-derived yield scaling for
    # b and c flavours when building the Sherpa->MG mapping targets.
    # Useful for tests where MG yields for heavy flavours should be left
    # unmodified while light jets may still be mapped/scaled.
    args.map_sherpa_to_mgpy8_no_scale_bc = config["special"].getboolean(
        "map_sherpa_to_mgpy8_no_scale_bc", fallback=False
    )

    # Optional: when true, build mapping targets as MG yields with CDI pass-SF
    # applied for heavy flavours (b/c), while keeping light flavour target as MG.
    args.map_target_apply_cdi_bc = config["special"].getboolean(
        "map_target_apply_cdi_bc", fallback=False
    )

    # Optional: alternate input directory used only for computing mapping targets
    # (e.g. scaled MG/CDI source), while templates remain from args.input_dir.
    args.map_input_dir = config["special"].get(
        "map_input_dir", fallback=""
    ).strip()

    # Optional: verbose mapping diagnostics. When true, emit detailed
    # Map_yield / Map_region diagnostic prints. Default: False
    args.map_sherpa_to_mgpy8_verbose = config["special"].getboolean(
        "map_sherpa_to_mgpy8_verbose", fallback=False
    )

    # Optional: use Sherpa Z+jets templates for source shapes while computing
    # mapping targets from scaled (MadGraph + Zll backgrounds) yields.
    # This changes only mapping-target construction and keeps default behavior
    # unchanged when disabled.
    args.use_sherpa_shapes_mg_yields = config["special"].getboolean(
        "use_sherpa_shapes_mg_yields", fallback=False
    )

    # Optional: compute Sherpa->target mapping factors per physical sample
    # (instead of one aggregated factor per flavour/WP/pT bin).
    args.map_sherpa_to_mgpy8_per_sample_factors = config["special"].getboolean(
        "map_sherpa_to_mgpy8_per_sample_factors", fallback=False
    )

    # Optional: split merged Zll MC sample blocks into one TREX Sample per
    # physical process (e.g. Z_jets, diboson, ttbar_dilep, ...).
    args.split_zll_samples_per_process = config["special"].getboolean(
        "split_zll_samples_per_process", fallback=False
    )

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

    # Optional: generate only global FlavFrac_* factors (plus Norm.) and skip
    # legacy global Norm_b/c/l (or Norm_b/Norm_cl) blocks.
    args.flavfrac_only_global = config["special"].getboolean(
        "flavfrac_only_global", fallback=False
    )

    # Optional: replace per-flavor NormFactor model with a global Normalisation
    # plus unitary flavour fractions (FlavFrac_b, FlavFrac_c, FlavFrac_l=1-b-c).
    args.use_flavour_fraction_model = config["special"].getboolean(
        "use_flavour_fraction_model", fallback=False
    )

    # Optional: use global unitary Norm_* model with existing global Norm.
    # This emits floating Norm_b/Norm_c and derived Norm_l via expression,
    # while keeping the legacy global Norm. as total-yield parameter.
    args.use_unitary_norm_model = config["special"].getboolean(
        "use_unitary_norm_model", fallback=False
    )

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
