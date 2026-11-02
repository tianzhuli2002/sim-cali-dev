# Canonical Fit settings

Read an INI directly: `genconfig --settings FILE`. Historical syntax is accepted
only by `python -m config_tools.legacy_config`; see `settings/legacy/`.
The parser builds immutable typed `FitSettings`, not a translated legacy INI.

Use comma-separated lists without brackets, increasing bin edges, lowercase
`true`/`false`, exact registered source stems, and explicit SF policies.
Unknown sections, keys, enum values, duplicate keys and irrelevant policy
fields are errors. Relative paths are relative to the settings file.

## Public settings

A dash in the default column means required when the section applies.
`POLICY` means `float`, `fixed` (unity), `fixed:VALUE`, `truth` (alt_mc only),
or `gaussian:PERCENT%` (e.g. `gaussian:20%`). `[scale_factors]` also accepts
`cdi`. Gaussian policies retain the existing Gaussian **on the SF/NF**.

| Section / setting | Allowed values | Default | Meaning / required when |
|---|---|---|---|
| fit.name | basename | — | Authoritative fit name; no path separators |
| fit.profile | ttbar, zll, combined | — | Topology scope only |
| fit.target | data, alt_mc, asimov | — | Observation routing; independent of SF policies |
| fit.reconstruction | HyPER | HyPER | Reconstruction |
| fit.run_period | run2, run3 | run3 | Source period |
| fit.do_lhscan | Boolean | false | Existing likelihood scan option |
| paths.postprocess_root | directory | — | Owns all/ and splitByPt/ |
| paths.output_root | directory | — | Owns generated config and TREx directories |
| samples.ttbar_nominal / zll_nominal | registered source | — | Each included topology |
| samples.ttbar_alternative / zll_alternative | registered source | — | Required only for alt_mc |
| samples.ttbar_backgrounds / zll_backgrounds | exact source list | — | Explicit background inventory |
| samples.ttbar_data / zll_data | data source | — | Required only for data |
| samples.ttbar_calibrated / ttbar_fixed | registered components | absent | Both required for the corrected Sherpa SL + fixed Pythia DL composite |
| samples.zll_yields / zll_templates | registered Zll source | zll_nominal | Supply both or neither; nominal equals templates |
| samples.zll_pseudodata_file | exact ROOT path | absent | Optional explicit alt_mc pseudodata product |
| scale_factors.b / c / l | POLICY, cdi | — | Explicit, never inferred from profile |
| ttbar.pt_bins / zll.pt_bins | increasing edges | — | Common grid must agree in combined fits |
| ttbar.blep_selection | base, WAnti90 | — | Explicit b-region selection |
| ttbar.blep_complement | Boolean | false | A90/X90 partition with validated mathematics |
| ttbar.blep_tagging_reference | parent, selected | parent | Selected requires complement |
| ttbar.blep_FLAVOUR_rate | POLICY | — | FLAVOUR = bottom, charm, light |
| ttbar.blep_FLAVOUR_bins | native edges covering full range | — | Explicit NF grouping; BNF3 is 20,60,140,400 for bottom |
| ttbar.blep_mlb_bins | 0,60,100,150,inf | absent | Validated four-bin untagged m_lb |
| ttbar.blep_cvsb_parents | PCBT parents | absent | Enables explicit b-lepton score split |
| ttbar.blep_cvsb_threshold | exact projected score edge | — | Required with cvsb parents |
| ttbar.blep_cvsb_selection | parent, A90 | parent | A90 requires complement |
| ttbar.blep_cvsb_invalid | separate, omit_if_zero | separate | Invalid-score treatment |
| ttbar.blep_complement_transfer | none, odds_ratio | none | Conservative selected/complement transfer |
| ttbar.blep_FLAVOUR_transfer | POLICY | — | Required for odds_ratio |
| ttbar.blep_FLAVOUR_transfer_grouping | global, per_pt | — | Required for odds_ratio |
| ttbar.blep_FLAVOUR_transfer_bins | exact native edges | — | Required only for per_pt; permits selected pT range |
| ttbar.wprobe_rate | per_pt_pair | — | Existing parent normalisation |
| ttbar.wprobe_composition | fixed, one_charm_ratio | — | Parent composition choice, not source inference |
| ttbar.wprobe_lcl_rate | POLICY | float | Fixed composition: ll+lc+cl together |
| ttbar.wprobe_pair_rate / wprobe_one_charm_rate | POLICY | float | Only for one_charm_ratio |
| ttbar.wprobe_lb_rate / wprobe_bl_rate | POLICY | float | Existing b-containing pair controls |
| ttbar.wprobe_charm_bins | native edges | — | Required only for one_charm_ratio |
| ttbar.wprobe_raw_gn2_parents | exact approved PCBT pair names | empty | Explicit selected auxiliary parents |
| ttbar.omit_regions / zll.omit_regions | exact region names | empty | Deliberate analysis exclusions |
| zll.tagger | GN2v01, GN2Flip | — | Explicit calibration coordinate |
| zll.rate | per_flavour_pt, shared_rate_pt | — | Rate structure |
| zll.composition | fixed, heavy_to_light_ratios | — | Corresponding composition structure |
| zll.FLAVOUR_bins | native edges | pt_bins | Flavour rate grouping |
| zll.FLAVOUR_rate | POLICY | float | per_flavour_pt + fixed only |
| zll.common_rate / c_over_l / b_over_l | POLICY | float | shared_rate_pt + heavy_to_light_ratios only |
| zll.cvs_light_parents | exact PCBT intervals | absent | Conditional auxiliary split |
| zll.cvs_light_threshold | exact source edge | — | Required with parents |
| zll.cvs_light_invalid | separate, omit_if_zero | separate | Invalid category treatment |
| zll.cvs_light_bins | native bin edges | all | Explicit selected score range |
| zll.hier3 | Boolean | false | Validated five-parent threshold-0.90 HIER3; invalid must be omit_if_zero |
| zll.light_65 | inherit, free, fixed, constrain, tie_to_70 | inherit | Light SF in the 65–0 interval |
| zll.light_65_value | positive number | 1 | Only fixed |
| zll.light_65_sigma | positive fractional width | — | Required only for constrain |
| cdi.base_dir | directory | — | Explicit CDI root |
| cdi.b_file / c_file / l_file | paths relative to base_dir | — | Explicit CDI identities |
| cdi.bin_mapping | ordered | — | Existing native-bin mapping |
| plotting.reference | auto, cdi, truth, none | auto | auto: data→cdi, alt_mc→truth, asimov→none |
| plotting.formats | pdf, png | pdf,png | Output formats |
| plotting.flavours | all or b,c,l subset | all | Plot flavours |
| plotting.show_reference_uncertainty | Boolean | true | Display only |
| plotting.correlation_profile | compact, standard, full | standard | Correlation plotting scope |
| plotting.correlation_annotation_threshold | [0,1] | 0.30 | Display only |

`light_65=free` overrides only this interval, even when the general light
policy is truth. `fixed` defaults to unity, `constrain` requires sigma and
preserves the existing INI Gaussian-on-SF implementation, `tie_to_70` uses the
validated relation. Other flavours and intervals keep `[scale_factors]`.
The October campaign's Gaussian on **log SF** and exact C×V/BottomCV65 response
workspaces remain explicit campaign products; these are not renamed into a
different prior or newly claimed to be generic INI features.

## Maintained files

| Purpose | Settings |
|---|---|
| ttbar / Zll / combined nominal | settings_ttbar_sl.ini / settings_zll.ini / settings_combined.ini |
| ttbar / Zll / combined historical closure references | settings_ttbar_sl_alt_base.ini / settings_zll_alt.ini / settings_combined_alt.ini |
| Frozen BNF3 Herwig / corrected Sherpa validation | settings/ttbar_herwig_validation.ini / settings/ttbar_sherpa_validation.ini |
| Explicit factorised validation variants | settings_ttbar_sl_alt_charm_factorised.ini; settings_zll_factorised.ini; settings_zll_alt_factorised.ini; settings_zll_alt_factorised_cvslight_90.ini |
| Older threshold-0.90 input contract | settings_zll_alt_cvslight.ini (required invalid-score inputs unavailable locally) |

Every listed maintained setting now points to
`/data/leet/FF/sim_cali_inputs/master`. That bundle has not been published
because its HIER3 sources and Zll background templates still fail input
validation; ROOT-reading Fit model generation is therefore pending. There is
no fallback to historical roots. Existing reference closures retain
alternative-model → Pythia-observation orientation. Names do not select sources.
