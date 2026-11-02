"""Human-readable snapshot of the resolved physics model for one Fit config."""

from __future__ import annotations

from pathlib import Path
import re


from selection_catalogue import PCBT_INTERVAL_DISPLAY_LABELS, public_parameter_display_name


def _policy(setting):
    if setting.mode == "fixed":
        return f"fixed:{setting.fixed_value:g}"
    if setting.mode == "gaussian":
        return f"gaussian:{100 * setting.sigma_relative:g}%"
    return setting.mode


def _edges(edges):
    values = tuple(edges or ())
    return [int(value) if float(value).is_integer() else float(value) for value in values]


def _parameter_records(args):
    from . import blep_model, wprobe_model, zll_model

    records = []
    if args.blep_norms is not None:
        native = tuple(args.jet_pt.values())
        edges = (native[0][0], *(pt[1] for pt in native))
        for spec in blep_model.factor_specs(args.blep_norms, edges):
            records.append({
                "name": spec.name,
                "display_name": public_parameter_display_name(spec.name),
                "owner": "nominal_ttbar",
                "kind": "bLep parent rate",
                "flavour": spec.flavour,
                "pT": list(spec.children),
                "policy": _policy(spec.setting),
            })
        if args.blep_wmax_transfer is not None:
            for spec in blep_model.transfer_specs(args.blep_wmax_transfer, edges):
                records.append({
                    "name": spec.name,
                    "display_name": public_parameter_display_name(spec.name),
                    "owner": args.blep_wmax_transfer.transfer_process,
                    "kind": "bLep selected/complement odds transfer",
                    "flavour": spec.flavour,
                    "pT": list(spec.children),
                    "policy": _policy(spec.setting),
                })
    if args.wprobe_norms is not None:
        for spec in wprobe_model.factor_specs(args.wprobe_norms):
            records.append({
                "name": spec.name,
                "display_name": public_parameter_display_name(spec.name),
                "owner": "nominal_ttbar",
                "kind": spec.family,
                "pT_pairs": [[list(leading), list(subleading)]
                             for _, leading, subleading in spec.attachments],
                "policy": _policy(spec.setting),
            })
    if args.zll_norms is not None:
        for spec in zll_model.factor_specs(args.zll_norms):
            records.append({
                "name": spec.name,
                "display_name": public_parameter_display_name(spec.name),
                "owner": "nominal_Zll",
                "kind": spec.family,
                "pT": list(spec.interval),
                "flavour_children": [[flavour, list(pt)] for flavour, pt in spec.attachments],
                "policy": _policy(spec.setting),
            })
    return records


def _rendered_norm_factors(config_path):
    """Read generated TREx NormFactor declarations for exact IDs/attachments."""
    if not config_path or not Path(config_path).is_file():
        return []
    records = []
    current = None
    for line in Path(config_path).read_text(encoding="utf-8").splitlines():
        match = re.fullmatch(r"NormFactor:\s*(\S+)\s*", line)
        if match:
            if current is not None:
                records.append(current)
            current = {"name": match.group(1)}
            continue
        if current is None:
            continue
        if not line.strip() or not line[:1].isspace():
            records.append(current)
            current = None
            continue
        prop = re.fullmatch(r"\s+([A-Za-z][A-Za-z0-9_]*):\s*(.*?)\s*", line)
        if prop:
            key, value = prop.groups()
            if key == "Samples":
                current["samples"] = [item.strip() for item in value.split(",") if item.strip()]
            elif key in {"Nominal", "Min", "Max", "Tau", "Constant", "Formula", "Expression"}:
                current[key.lower()] = value
    if current is not None:
        records.append(current)
    return records


def _sample_files(args, topology, regime):
    from .fit_model import resolve_source_path

    files = {}
    sample_roles = {
        "observed": regime.observed_samples,
        "nominal_prediction": regime.nominal_samples,
        "nominal_source": (regime.nominal_source,) if regime.nominal_source else (),
        "alternative_source": (regime.alternative_source,) if regime.alternative_source else (),
    }
    for role, stems in sample_roles.items():
        files[role] = {}
        for stem in stems:
            merged = resolve_source_path(args.input_dir, stem, args.isRun2).resolve()
            split = resolve_source_path(args.split_dir, stem, args.isRun2).resolve()
            files[role][stem] = {
                "merged": str(merged),
                "merged_exists": merged.is_file(),
                "splitByPt": str(split),
                "splitByPt_exists": split.is_file(),
            }
    return files


def resolved_settings_payload(args, config_path=None) -> dict:
    """Return the canonical semantic model, retaining exact renderer IDs."""
    settings = {
        "fit": {
            "name": args.fit_name,
            "topology": args.calibration_profile,
            "target": args.fit_target,
            "nominal_sources": dict(args.sample_sources),
            "observed_sample_groups": dict(args.sample_groups),
        },
        "paths": {
            "settings_file": str(Path(args.settings_file).expanduser().resolve()),
            "postprocess_root": str(Path(args.postprocess_root).expanduser().resolve()),
            "merged_histograms": str(Path(args.input_dir).expanduser().resolve()),
            "split_histograms": str(Path(args.split_dir).expanduser().resolve()),
            "output_root": str(Path(args.output_root).expanduser().resolve()),
            "generated_config": str(Path(config_path).expanduser().resolve()) if config_path else None,
        },
        "samples": {
            "source_stems": dict(args.sample_sources),
            "observed_groups": dict(args.sample_groups),
            "resolved_files": {},
        },
        "physical_taggers": {
            "ttbar": "GN2v01" if args.fit_model.ttbar_sl.enabled else None,
            "zll": args.zll_parent_tagger if args.fit_model.zll.enabled else None,
        },
        "physical_scale_factors": {
            flavour: {
                "policy": _policy(policy),
                "working_points": list(args.working_points),
                "pT_grid": [list(pair) for pair in args.jet_pt.values()],
            }
            for flavour, policy in args.scale_factor_settings.items()
        },
        "pcbt_intervals": [
            {"interval": interval, "display": label}
            for interval, label in PCBT_INTERVAL_DISPLAY_LABELS.items()
        ],
        "active_partitions": [],
    }

    for topology, regime in (("ttbar", args.fit_model.ttbar_sl), ("zll", args.fit_model.zll)):
        if regime.enabled:
            settings["samples"]["resolved_files"][topology] = _sample_files(args, topology, regime)

    if args.blep_norms is not None:
        transfer = args.blep_wmax_transfer
        settings["ttbar"] = {
            "reconstruction": args.reco_alg,
            "pT_edges_GeV": _edges((tuple(args.jet_pt.values())[0][0], *(pt[1] for pt in args.jet_pt.values()))),
            "blep": {
                "selection": args.blep_selection_name,
                "include_complement": args.blep_include_complement,
                "tagging_reference_category": args.blep_tagging_reference_category,
                "parent": "Base" if args.blep_include_complement else args.blep_selection_name,
                "children": ["A90", "X90"] if args.blep_include_complement else ["A90"],
                "rate_model": args.blep_rate_model,
                "untagged_mlb_model": args.electron_fail90_mlb,
                "cvsb_split": ({
                    "enabled": True,
                    "score": args.blep_score_split.score,
                    "parents": list(args.blep_score_split.parents),
                    "thresholds": list(args.blep_score_split.edges),
                    "invalid": args.blep_score_split.invalid,
                    "selected_category_only": list(args.blep_score_split.wmax_categories),
                } if args.blep_score_split else {"enabled": False}),
                "rates": {
                    flavour: {
                        "policy": _policy(args.blep_norms.setting(flavour)),
                        "pT_edges_GeV": _edges(args.blep_norms.pt_bins(flavour)),
                    }
                    for flavour in ("b", "c", "l")
                },
                "transfer": {
                    "model": transfer.parameterisation if transfer else "none",
                    "reference": "selected" if transfer else None,
                    "process_owner": transfer.transfer_process if transfer else None,
                    "conserves_parent_yield": bool(transfer),
                    "source_truth": "(A90/X90)_alternative / (A90/X90)_nominal" if transfer else None,
                    "parameters": [
                        record for record in _parameter_records(args)
                        if record["kind"] == "bLep selected/complement odds transfer"
                    ],
                    "unrelated_backgrounds": "unchanged",
                },
            },
            "wprobe": {
                "rate_model": args.wprobe_norms.rate_model,
                "composition_model": args.wprobe_norms.composition_model,
                "tag_side_selection": args.wprobe_norms.tag_side_selection,
                "pT_edges_GeV": _edges(args.wprobe_norms.pair_pt_bins),
                "one_charm_pT_edges_GeV": _edges(args.wprobe_norms.charm_pt_bins),
                **({"composition_scope": "inclusive shared odds across native W-pT cells; total preserved in the configured tag-pair scope",
                    "tag_pair_scope": list(args.wprobe_norms.one_charm_tag_pairs)
                    if args.wprobe_norms.one_charm_tag_pairs is not None
                    else "all ordered PCBT pairs",
                    "denominator_source": "nominal complete W template mixture (primary ttbar plus configured backgrounds), scoped tag-selected cell, before probe SF",
                    "preserves_nominal_lc_cl_ratio": True}
                   if args.wprobe_norms.composition_model == "total_preserving_r1c" else {}),
                "source_truth": "alternative/nominal selected W-pair yields; composition ratio is one-charm/light-light",
            },
        }
        if args.blep_include_complement:
            settings["active_partitions"].append({
                "parent": "Base", "children": ["A90", "X90"], "selection": "WAnti90"
            })
    if args.zll_norms is not None:
        settings["zll"] = {
            "tagger": args.zll_parent_tagger,
            "rate_model": args.zll_norms.rate_model,
            "composition_model": args.zll_norms.composition_model,
            "light_pcbt65_policy": args.zll_light_65_policy,
            "rates": ({
                "policy": _policy(args.zll_norms.setting("rate")),
                "pT_edges_GeV": _edges(args.zll_norms.light_pt_bins),
            } if args.zll_norms.composition_model == "total_preserving_heavy_ratios" else {
                flavour: {
                    "policy": _policy(args.zll_norms.setting({"l": "light", "c": "charm", "b": "bottom"}[flavour])),
                    "pT_edges_GeV": _edges(args.zll_norms.pt_bins(flavour)),
                }
                for flavour in ("l", "c", "b")
            }),
            "composition": ({
                "total_preserving": True,
                "rate_preservation_scope": "each exclusive Zll fit region and native pT bin",
                "denominator_source": "primary nominal Zll source; exact fitted region/flavour templates",
                "charm_to_light_policy": _policy(args.zll_norms.setting("c_over_l")),
                "charm_pT_edges_GeV": _edges(args.zll_norms.charm_pt_bins),
                "bottom_to_light_policy": _policy(args.zll_norms.setting("b_over_l")),
                "bottom_pT_edges_GeV": _edges(args.zll_norms.bottom_pt_bins),
            } if args.zll_norms.composition_model == "total_preserving_heavy_ratios" else {}),
            "cvs_light_partition": ({
                "enabled": True,
                "parent_intervals": list(args.zll_score_split.parents),
                "threshold": args.zll_score_split.threshold,
                "invalid": args.zll_score_split.invalid,
            } if args.zll_score_split else {"enabled": False}),
            "region_model": args.zll_region_model,
            "hier3": ({
                "enabled": True,
                "replaces_parent": "65-0",
                "categories": [
                    "RAW_HIGH",
                    "RAW_LOW_C_HIGH",
                    "RAW_LOW_C_LOW",
                ],
                "raw_gn2_threshold": args.zll_hier3_split.raw_gn2_threshold,
                "raw_gn2_comparison": ">= high; < low",
                "c_vs_light_threshold": 0.90,
                "pT_bins_GeV": [
                    list(interval) for interval in args.zll_hier3_split.pt_bins
                ],
                "partition": "disjoint three-way HIER3; one RAW_HIGH and two RAW_LOW CvsLight children",
            } if args.zll_hier3_split else {"enabled": False}),
            "source_truth": (
                "SF_truth = epsilon_alternative / epsilon_nominal; efficiencies are "
                "selected truth-flavour yields divided by their truth-flavour parent "
                "yields in the same PCBT and pT coordinate"
            ),
        }
        if args.zll_score_split:
            settings["active_partitions"].append({
                "topology": "Zll",
                "variable": "CvsLight",
                "threshold": args.zll_score_split.threshold,
                "parents": list(args.zll_score_split.parents),
            })

    observation = getattr(args, "wprobe_observation", None)
    if observation:
        settings["active_partitions"].append({
            "topology": "W", "variable": observation.family,
            "parents": list(observation.parents), "edges": list(observation.edges),
            "children": list(observation.categories),
            "rate_ownership": "inherited parent; no child NFs",
            "SF_ownership": "shared physical coordinates",
        })
    settings["active_parameters"] = _parameter_records(args)
    rendered = _rendered_norm_factors(config_path)
    settings["generated_norm_factors"] = [record["name"] for record in rendered]
    settings["generated_norm_factor_records"] = rendered
    settings["scale_factor_attachment_map"] = {
        record["name"]: record.get("samples", [])
        for record in rendered
        if re.fullmatch(r"SF[bcl]_pcbt[0-9]+_[0-9]+_[0-9]+", record["name"])
    }
    settings["antisf_definitions"] = [
        record for record in rendered
        if record["name"].startswith(("AntiSF", "SquaredAntiSF"))
    ]
    return settings
