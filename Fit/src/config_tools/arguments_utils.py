"""Canonical INI parser. No legacy translation or model choices in CLI parsing."""

from __future__ import annotations
import argparse
import configparser
import math
import os
import re
from pathlib import Path
from types import MappingProxyType
from .fit_settings import (
    FitSettings,
    ParameterSetting,
    BlepNormSettings,
    WProbeNormSettings,
    ZllNormSettings,
    ScoreSplitSettings,
    ZllHier3Settings,
)
from .fit_model import resolve_fit_model
from .fit_paths import TREX_OUTPUT, FitPaths, require_canonical_output_root
from selection_catalogue import (
    require_selection,
    require_raw_gn2_parent_pair,
    require_blep_parent,
    require_blep_score_edge,
    require_zll_pcbt_interval,
    require_zll_score_edge,
)
from template_mapping import MappedTemplate

ALLOWED_KEYS = {
    "fit": {"name", "profile", "target", "reconstruction", "run_period", "do_lhscan", "mcstat_threshold", "fixed_gammas"},
    "paths": {"postprocess_root", "output_root"},
    "samples": {
        f"{t}_{k}"
        for t in ("ttbar", "zll")
        for k in ("nominal", "alternative", "backgrounds", "data")
    }
    | {
        "zll_yields",
        "zll_templates",
        "ttbar_calibrated",
        "ttbar_fixed",
    },
    "scale_factors": {"b", "c", "l"},
    "scale_factor_policy": set(),
    "ttbar": {
        "pt_bins",
        "blep_selection",
        "blep_complement",
        "blep_tagging_reference",
        "blep_mlb_bins",
        "blep_cvsb_parents",
        "blep_cvsb_threshold",
        "blep_cvsb_selection",
        "blep_sv_merged",
        "blep_sv_complement",
        "wprobe_rate",
        "wprobe_composition",
        "wprobe_charm_bins",
        "wprobe_raw_gn2_parents",
    }
    | {
        f"blep_{f}_{k}"
        for f in ("bottom", "charm", "light")
        for k in ("rate", "bins")
    }
    | {f"wprobe_{f}_rate" for f in ("lcl", "pair", "one_charm", "lb", "bl", "bb", "cb")},
    "zll": {
        "tagger",
        "pt_bins",
        "rate",
        "composition",
        "cvs_light_parents",
        "cvs_light_threshold",
        "cvs_light_bins",
        "hier3",
        "auxiliary_design",
        "light_65",
        "light_65_sigma",
        "light_65_value",
        "sv_mass_edges",
    }
    | {f"{f}_{k}" for f in ("bottom", "charm", "light") for k in ("rate", "bins")}
    | {"common_rate", "c_over_l", "b_over_l"},
    "cdi": {"base_dir", "b_file", "c_file", "l_file", "bin_mapping"},
    # Bottom D_b response inside PCBT 65-0 (config_tools/bottom_subinterval.py).
    "bottom_subinterval": {"response", "z_transfer", "w_transfer", "blep_light_mlb_tilt"},
    "plotting": {
        "reference",
        "formats",
        "flavours",
        "show_reference_uncertainty",
        "correlation_profile",
        "correlation_annotation_threshold",
        "lumi_label",
    },
}


def parser_arguments():
    p = argparse.ArgumentParser(
        description="Generate a calibration model from canonical INI settings"
    )
    p.add_argument("--settings", dest="settings_file", required=False)
    p.add_argument(
        "--mode", choices=("production", "development"), default="production"
    )
    p.add_argument("--dry-run", action="store_true")
    p.add_argument(
        "--postprocess-root",
        dest="postprocess_root_override",
        help="Explicit temporary input-root override",
    )
    p.add_argument("--verbose", action="store_true")
    return p


class SettingsError(ValueError):
    """An ordinary user settings error, suitable for concise CLI reporting."""


def _mcstat_threshold(r) -> float:
    """Explicit gamma threshold. TREx's `NONE` would remove MC statistics, so only numbers are accepted."""
    value = r.number("fit", "mcstat_threshold", 0.02)
    if not 0.0 <= value < 1.0:
        raise SettingsError("[fit].mcstat_threshold must satisfy 0 <= value < 1")
    return value


def _fixed_gammas(r) -> tuple[tuple[str, float], ...]:
    """MC-stat gammas held constant at a bound of the declared likelihood, as `gamma_stat_<REGION>_bin_<k>:<value>`.

    Only for gammas whose profiled maximum lies on a bound: 0 for a bin with zero observed events, or the
    HistFactory upper limit 1+5*sigma read from the workspace. The constraint is then active, so fixing the gamma
    there leaves the maximum unchanged, while Minuit's bounded-parameter transform otherwise makes HESSE singular.
    Regions and bins are checked against the rendered model in trex_model.build_model.
    """
    if not r.has("fit", "fixed_gammas"):
        return ()
    out = []
    for item in r.words("fit", "fixed_gammas"):
        name, sep, raw = item.partition(":")
        if not sep or not re.fullmatch(r"gamma_stat_\w+_bin_\d+", name.strip()):
            raise SettingsError(f"[fit].fixed_gammas: {item!r} is not gamma_stat_<REGION>_bin_<k>:<value>")
        try:
            value = float(raw)
        except ValueError as e:
            raise SettingsError(f"[fit].fixed_gammas: {item!r} has no numeric value") from e
        if not (math.isfinite(value) and 0.0 <= value <= 10.0):
            raise SettingsError(f"[fit].fixed_gammas: {item!r} value outside [0, 10]")
        out.append((name.strip(), value))
    if len({n for n, _ in out}) != len(out):
        raise SettingsError("[fit].fixed_gammas: each gamma may appear once")
    return tuple(out)


def _zll_auxiliary_design(r, hier) -> str:
    """Which Zll auxiliary subdivisions enter the likelihood. Parents, efficiencies and SFs do not change."""
    from . import region_splits

    design = r.choice("zll", "auxiliary_design", set(region_splits.ZLL_AUXILIARY_DESIGNS), "standard")
    if design != "standard" and hier is None:
        raise SettingsError("[zll].auxiliary_design requires the HIER3 tight partition")
    return design


class Reader:
    def __init__(self, path):
        self.path = Path(path).expanduser().resolve()
        self.config = configparser.ConfigParser(interpolation=None)
        try:
            with self.path.open() as f:
                self.config.read_file(f)
        except configparser.Error as e:
            raise SettingsError(f"{self.path}: {e}") from e
        if self.config.defaults():
            raise SettingsError(
                "[DEFAULT] is unsupported; keep analysis choices in explicit sections"
            )
        from .readable_ini import resolve_readable_sections
        try:
            resolve_readable_sections(self.config)
        except ValueError as error:
            raise SettingsError(f"{self.path}: {error}") from error
        self.effective_values = {}
        for section in self.config.sections():
            if section not in ALLOWED_KEYS:
                raise SettingsError(
                    f"Unknown section [{section}]; historical syntax requires the explicit legacy loader"
                )
            unknown = set(self.config[section]) - ALLOWED_KEYS[section] if section != "scale_factor_policy" else set()
            if unknown:
                raise SettingsError(
                    f"[{section}].{sorted(unknown)[0]}: unknown key"
                )

    def get(self, s, k, default=None):
        if self.config.has_option(s, k):
            value = self.config.get(s, k).strip()
            self.effective_values[(s, k)] = value
            return value
        if default is not None:
            self.effective_values[(s, k)] = default
            return default
        raise SettingsError(f"[{s}].{k}: required; provide an explicit value")

    def has(self, s, k):
        return self.config.has_option(s, k)

    def choice(self, s, k, values, default=None):
        value = self.get(s, k, default)
        if value not in values:
            raise SettingsError(
                f"[{s}].{k}={value!r}: expected one of {sorted(values)}"
            )
        return value

    def boolean(self, s, k, default="false"):
        return self.choice(s, k, {"true", "false"}, default) == "true"

    def number(self, s, k, default=None):
        raw = self.get(s, k, default)
        try:
            value = float(raw)
        except ValueError as e:
            raise SettingsError(f"[{s}].{k}={raw!r}: expected a finite number") from e
        if not math.isfinite(value):
            raise SettingsError(f"[{s}].{k}: expected a finite number")
        return value

    def words(self, s, k, default=None):
        raw = self.get(s, k, default)
        values = tuple(x.strip() for x in raw.split(",")) if raw else ()
        if any(not x for x in values) or len(values) != len(set(values)):
            raise SettingsError(f"[{s}].{k}: distinct comma-separated values required")
        return values

    def edges(self, s, k, default=None, allow_inf=False):
        raw = self.words(s, k, default)
        try:
            values = tuple(float(x) for x in raw)
        except ValueError as e:
            raise SettingsError(
                f"[{s}].{k}: use comma-separated numeric edges, without brackets"
            ) from e
        valid = lambda v: math.isfinite(v) or (allow_inf and v == math.inf)
        if (
            len(values) < 2
            or not all(valid(v) for v in values)
            or any(b <= a for a, b in zip(values, values[1:]))
        ):
            raise SettingsError(
                f"[{s}].{k}: at least two strictly increasing edges required"
            )
        return tuple(
            int(x) if math.isfinite(x) and x.is_integer() else x for x in values
        )

    def policy(self, s, k, target, default=None, cdi=False):
        raw = self.get(s, k, default)
        if raw in ("float", "truth") or (cdi and raw == "cdi"):
            p = ParameterSetting(raw)
        elif raw == "fixed":
            p = ParameterSetting("fixed", fixed_value=1.0)
        elif raw.startswith("fixed:"):
            try:
                v = float(raw[6:])
            except ValueError as e:
                raise SettingsError(f"[{s}].{k}: invalid fixed value") from e
            if not math.isfinite(v) or v <= 0:
                raise SettingsError(
                    f"[{s}].{k}: fixed value must be positive and finite"
                )
            p = ParameterSetting("fixed", fixed_value=v)
        elif raw.startswith("gaussian:") and raw.endswith("%"):
            try:
                v = float(raw[9:-1]) / 100
            except ValueError as e:
                raise SettingsError(f"[{s}].{k}: invalid Gaussian width") from e
            if not math.isfinite(v) or v <= 0:
                raise SettingsError(
                    f"[{s}].{k}: Gaussian percentage must be positive and finite"
                )
            p = ParameterSetting("gaussian", sigma_relative=v)
        else:
            raise SettingsError(
                f"[{s}].{k}={raw!r}: expected float, truth, fixed:<value>, gaussian:<percent>%"
                + (", or cdi" if cdi else "")
            )
        if p.mode == "truth" and target != "alt_mc":
            raise SettingsError(f"[{s}].{k}=truth requires target=alt_mc")
        return p

    def path_value(self, s, k, value=None):
        value = self.get(s, k) if value is None else value
        if not value:
            raise SettingsError(f"[{s}].{k}: path must not be empty")
        p = Path(value).expanduser()
        return str(
            (self.path.parent / p).resolve() if not p.is_absolute() else p.resolve()
        )

    def output_path_value(self, s, k):
        """Absolute output path that keeps symlinks.

        A canonical fit directory may link its heavy ``trex/`` directory to
        /data; the generated config must still name the canonical location.
        """
        value = self.get(s, k)
        if not value:
            raise SettingsError(f"[{s}].{k}: path must not be empty")
        p = Path(value).expanduser()
        if not p.is_absolute():
            p = self.path.parent / p
        return os.path.normpath(os.path.abspath(p))

    def grid(self, s, k, edges, native):
        if (
            edges[0] != native[0]
            or edges[-1] != native[-1]
            or not set(edges) <= set(native)
        ):
            raise SettingsError(
                f"[{s}].{k}: edges must span and exactly partition {native}"
            )
        return edges


from . import bottom_subinterval  # noqa: E402  (needs ParameterSetting from fit_settings)


def args_from_config(cli_args, parser=None):
    if not getattr(cli_args, "settings_file", None):
        raise SettingsError("--settings FILE is required")
    r = Reader(cli_args.settings_file)
    try:
        return _parse(r, cli_args)
    except SettingsError:
        raise
    except (ValueError, KeyError) as e:
        raise SettingsError(f"{r.path}: {e}") from e


def _parse(r, cli):
    for s in ("fit", "paths", "samples", "scale_factors", "cdi"):
        if not r.config.has_section(s):
            raise SettingsError(f"Missing required [{s}] section")
    profile = r.choice("fit", "profile", {"ttbar", "zll", "combined"})
    internal = {"ttbar": "ttbar_sl", "zll": "zll", "combined": "combined"}[profile]
    target = r.choice("fit", "target", {"data", "alt_mc", "asimov"})
    has_tt = profile in ("ttbar", "combined")
    has_z = profile in ("zll", "combined")
    for s, enabled in [("ttbar", has_tt), ("zll", has_z)]:
        if r.config.has_section(s) != enabled:
            raise SettingsError(
                f"[{s}] must be present exactly when profile includes {s}"
            )
    name = r.get("fit", "name")
    if not name or any(x in name for x in "/\\") or name in (".", ".."):
        raise SettingsError("[fit].name must be one nonempty human-readable basename")
    reco = r.choice("fit", "reconstruction", {"HyPER"}, "HyPER")
    run = r.choice("fit", "run_period", {"run2", "run3"}, "run3")
    root = r.path_value(
        "paths", "postprocess_root", getattr(cli, "postprocess_root_override", None)
    )
    out = r.output_path_value("paths", "output_root")
    require_canonical_output_root(r.path, out)
    sf = {f: r.policy("scale_factors", f, target, cdi=True) for f in "bcl"}
    groups = {"ttbar_sl": "", "zll": ""}
    sources = {}
    owners = {}
    for top, enabled in [("ttbar", has_tt), ("zll", has_z)]:
        supplied = [k for k in r.config["samples"] if k.startswith(top + "_")]
        if not enabled:
            if supplied:
                raise SettingsError(
                    f"[samples]: {supplied} require profile including {top}"
                )
            continue
        nominal = r.get("samples", top + "_nominal")
        sources[top + "_nominal"] = nominal
        if top == "zll":
            if r.has("samples", "zll_yields") != r.has("samples", "zll_templates"):
                raise SettingsError(
                    "[samples]: supply zll_yields and zll_templates together"
                )
            y = r.get("samples", "zll_yields", nominal)
            t = r.get("samples", "zll_templates", nominal)
            mapping = MappedTemplate(y, t)
            if nominal != t:
                raise SettingsError(
                    "[samples].zll_nominal must equal zll_templates; zll_yields independently selects parent yields"
                )
            sources["zll_nominal"] = mapping.stem
            owners = {"zll_yields": y, "zll_templates": t}
        bg = r.words("samples", top + "_backgrounds")
        data = ()
        if target == "data":
            data = (r.get("samples", top + "_data"),)
        elif r.has("samples", top + "_data"):
            raise SettingsError(
                f"[samples].{top}_data is irrelevant for target={target}"
            )
        if target == "alt_mc":
            sources[top + "_alternative"] = r.get("samples", top + "_alternative")
        elif r.has("samples", top + "_alternative"):
            raise SettingsError(
                f"[samples].{top}_alternative is irrelevant for target={target}"
            )
        groups["ttbar_sl" if top == "ttbar" else top] = ",".join(data + bg)
    if r.has("samples", "ttbar_calibrated") != r.has("samples", "ttbar_fixed"):
        raise SettingsError(
            "[samples]: supply ttbar_calibrated and ttbar_fixed together"
        )
    from sample_naming import SOURCE_REGISTRY

    if has_tt:
        components = SOURCE_REGISTRY.get(sources["ttbar_nominal"])
        expected = components.components if components is not None else ()
        supplied = (
            tuple(r.get("samples", k) for k in ("ttbar_calibrated", "ttbar_fixed"))
            if r.has("samples", "ttbar_calibrated")
            else ()
        )
        if expected != supplied:
            raise SettingsError(
                f"[samples]: {sources['ttbar_nominal']} requires exact calibrated/fixed roles {expected}; supplied {supplied}"
            )
        if supplied:
            owners.update(zip(("ttbar_calibrated", "ttbar_fixed"), supplied))
    native = r.edges("ttbar" if has_tt else "zll", "pt_bins")
    if has_z and r.edges("zll", "pt_bins") != native:
        raise SettingsError("[zll].pt_bins must equal [ttbar].pt_bins in combined fits")
    jet_pt = {f"pt{i + 1}": (a, b) for i, (a, b) in enumerate(zip(native, native[1:]))}
    blep = wprobe = zll = None
    score = None
    zscore = None
    sv_merged_parents = ()
    sv_complement_merged = False
    hier = None
    selection = "base"
    partition = ()
    reference = None
    mlb = "none"
    rawpairs = ()
    light_policy = "float"
    light_setting = None
    zll_sv_mass_binning = "-1000,0,3000,6000"
    if has_tt:
        selection = r.choice("ttbar", "blep_selection", {"base", "WAnti90"})
        require_selection(selection, fit_approved=True)
        comp = r.boolean("ttbar", "blep_complement")
        if comp:
            if selection != "WAnti90":
                raise SettingsError(
                    "[ttbar].blep_complement requires blep_selection=WAnti90"
                )
            selection = "base"
            partition = ("90",)
        sv_merged_parents = r.words("ttbar", "blep_sv_merged", "")
        if set(sv_merged_parents) - {"90", "85", "77", "70", "65"}:
            raise SettingsError("[ttbar].blep_sv_merged: tagged PCBT parents 90, 85, 77, 70, 65 (lower edges) expected")
        sv_complement_merged = r.choice("ttbar", "blep_sv_complement", {"split", "merged"}, "split") == "merged"
        if sv_complement_merged and not comp:
            raise SettingsError("[ttbar].blep_sv_complement=merged requires blep_complement=true")
        ref = r.choice(
            "ttbar", "blep_tagging_reference", {"parent", "selected"}, "parent"
        )
        if ref == "selected":
            if not comp:
                raise SettingsError(
                    "[ttbar].blep_tagging_reference=selected requires complement"
                )
            reference = "WMax2_lt_WP90"
        pp = {
            f: r.policy("ttbar", f"blep_{f}_rate", target)
            for f in ("bottom", "charm", "light")
        }
        bb = {
            f: r.grid(
                "ttbar", f"blep_{f}_bins", r.edges("ttbar", f"blep_{f}_bins"), native
            )
            for f in pp
        }
        blep = BlepNormSettings(
            pp["bottom"],
            bb["bottom"],
            pp["charm"],
            bb["charm"],
            pp["light"],
            bb["light"],
        )
        if r.has("ttbar", "blep_mlb_bins"):
            if r.edges("ttbar", "blep_mlb_bins", allow_inf=True) != (
                0,
                60,
                100,
                150,
                math.inf,
            ):
                raise SettingsError(
                    "[ttbar].blep_mlb_bins must be 0,60,100,150,inf for the validated projection"
                )
            mlb = "four_bin"
        if r.has("ttbar", "blep_cvsb_parents"):
            parents = r.words("ttbar", "blep_cvsb_parents")
            [require_blep_parent(p) for p in parents]
            threshold = r.number("ttbar", "blep_cvsb_threshold")
            require_blep_score_edge(threshold)
            scope = r.choice(
                "ttbar", "blep_cvsb_selection", {"parent", "A90"}, "parent"
            )
            if scope == "A90" and not comp:
                raise SettingsError(
                    "[ttbar].blep_cvsb_selection=A90 requires complement"
                )
            # Fit products are valid-only; the audit requires any invalid
            # sibling still present in an input to be exactly empty.
            score = ScoreSplitSettings(
                parents=parents,
                invalid="omit_if_zero",
                score="cvsb",
                mode="binary",
                edges=(threshold,),
                wmax_categories=("WMax2_lt_WP90",) if scope == "A90" else (),
            )
        elif any(
            r.has("ttbar", k)
            for k in ("blep_cvsb_threshold", "blep_cvsb_selection")
        ):
            raise SettingsError("[ttbar]: cvsb settings require blep_cvsb_parents")
        rate = r.choice("ttbar", "wprobe_rate", {"per_pt_pair"})
        composition = r.choice(
            "ttbar", "wprobe_composition", {"fixed", "one_charm_ratio"}
        )
        keys = (
            ("lcl", "lb", "bl")
            if composition == "fixed"
            else ("pair", "one_charm", "lb", "bl")
        )
        wp = {k: r.policy("ttbar", f"wprobe_{k}_rate", target, "float") for k in keys}
        # One global W bb-pair rate.  Absent means no factor; the key is never
        # defaulted, so existing settings keep their likelihood.
        if r.has("ttbar", "wprobe_bb_rate"):
            wp["bb"] = r.policy("ttbar", "wprobe_bb_rate", target)
        # One global rate of the W pairs with one bottom and one charm candidate (cb, bc); never defaulted.
        if r.has("ttbar", "wprobe_cb_rate"):
            wp["cb"] = r.policy("ttbar", "wprobe_cb_rate", target)
        for k in {"lcl", "pair", "one_charm"} - set(keys):
            if r.has("ttbar", f"wprobe_{k}_rate"):
                raise SettingsError(
                    f"[ttbar].wprobe_{k}_rate is irrelevant for {composition}"
                )
        ce = None
        if composition == "one_charm_ratio":
            ce = r.grid(
                "ttbar",
                "wprobe_charm_bins",
                r.edges("ttbar", "wprobe_charm_bins"),
                native,
            )
        elif r.has("ttbar", "wprobe_charm_bins"):
            raise SettingsError("[ttbar].wprobe_charm_bins requires one_charm_ratio")
        wprobe = WProbeNormSettings(
            pair_pt_bins=native,
            charm_pt_bins=ce,
            policies=MappingProxyType(wp),
            rate_model=rate,
            composition_model=composition,
        )
        rawpairs = r.words("ttbar", "wprobe_raw_gn2_parents", "")
        [require_raw_gn2_parent_pair(p) for p in rawpairs]
    if has_z:
        zr = r.choice("zll", "rate", {"per_flavour_pt", "shared_rate_pt"})
        zc = r.choice("zll", "composition", {"fixed", "heavy_to_light_ratios"})
        if (zr, zc) not in {
            ("per_flavour_pt", "fixed"),
            ("shared_rate_pt", "heavy_to_light_ratios"),
        }:
            raise SettingsError("[zll]: incompatible rate/composition")
        bins = {
            f: r.grid(
                "zll",
                f"{f}_bins",
                r.edges("zll", f"{f}_bins", ",".join(map(str, native))),
                native,
            )
            for f in ("bottom", "charm", "light")
        }
        keys = (
            ("light", "charm", "bottom")
            if zc == "fixed"
            else ("common", "c_over_l", "b_over_l")
        )
        policies = {}
        for k in keys:
            policies["rate" if k == "common" else k] = r.policy(
                "zll",
                k + "_rate" if k in ("light", "charm", "bottom", "common") else k,
                target,
                "float",
            )
        irrelevant = (
            {"common_rate", "c_over_l", "b_over_l"}
            if zc == "fixed"
            else {"light_rate", "charm_rate", "bottom_rate"}
        )
        if irrelevant & set(r.config["zll"]):
            raise SettingsError(
                f"[zll]: irrelevant policies for {zc}: {sorted(irrelevant & set(r.config['zll']))}"
            )
        zll = ZllNormSettings(
            light_pt_bins=bins["light"],
            charm_pt_bins=bins["charm"],
            bottom_pt_bins=bins["bottom"],
            policies=MappingProxyType(policies),
            rate_model=zr,
            composition_model=zc,
        )
        if r.has("zll", "cvs_light_parents"):
            zp = r.words("zll", "cvs_light_parents")
            [require_zll_pcbt_interval(p) for p in zp]
            threshold = r.number("zll", "cvs_light_threshold")
            require_zll_score_edge(threshold)
            pt = ()
            if r.has("zll", "cvs_light_bins"):
                ze = r.edges("zll", "cvs_light_bins")
                if ze != native:
                    raise SettingsError(
                        "[zll].cvs_light_bins must equal the native SF grid; "
                        "coarse intervals do not select existing fine-pT score regions"
                    )
                pt = tuple(zip(ze, ze[1:]))
            zscore = ScoreSplitSettings(
                parents=zp,
                pt_bins=pt,
                invalid="omit_if_zero",
                score="c_vs_light",
                mode="binary",
                edges=(threshold,),
            )
        elif any(
            r.has("zll", k)
            for k in ("cvs_light_threshold", "cvs_light_bins")
        ):
            raise SettingsError("[zll]: cvs_light settings require cvs_light_parents")
        if r.boolean("zll", "hier3"):
            if (
                zscore is None
                or zscore.parents != ("100-90", "90-85", "85-77", "77-70", "70-65")
                or zscore.edges != (0.90,)
            ):
                raise SettingsError(
                    "[zll].hier3 requires the five explicit CvsLight parents and threshold=0.90"
                )
            pt = tuple(jet_pt.values())
            zscore = ScoreSplitSettings(
                parents=zscore.parents,
                pt_bins=pt,
                invalid="omit_if_zero",
                score="c_vs_light",
                mode="binary",
                edges=(0.90,),
            )
            hier = ZllHier3Settings(pt_bins=pt)
        if r.has("zll", "sv_mass_edges"):
            if zscore is not None:
                raise SettingsError(
                    "[zll].sv_mass_edges sets the unsplit Zll regions; the CvsLight/HIER3 children have their own binning"
                )
            sv_edges = r.edges("zll", "sv_mass_edges")
            if sv_edges[:2] != (-1000, 0):
                raise SettingsError("[zll].sv_mass_edges must start with the no-SV bin -1000, 0")
            zll_sv_mass_binning = ",".join(map(str, sv_edges))
        light = r.choice(
            "zll",
            "light_65",
            {"inherit", "free", "fixed", "constrain", "tie_to_70"},
            "inherit",
        )
        if r.has("zll", "light_65_sigma") and light != "constrain":
            raise SettingsError("[zll].light_65_sigma is only relevant for constrain")
        if r.has("zll", "light_65_value") and light != "fixed":
            raise SettingsError("[zll].light_65_value is only relevant for fixed")
        if light == "free":
            light_setting = ParameterSetting("float")
        elif light == "fixed":
            value = r.number("zll", "light_65_value", "1")
            if value <= 0:
                raise SettingsError("[zll].light_65_value must be positive")
            light_setting = ParameterSetting("fixed", fixed_value=value)
            light_policy = f"fixed:{value:g}"
        elif light == "constrain":
            sigma = r.number("zll", "light_65_sigma")
            if sigma <= 0:
                raise SettingsError("[zll].light_65_sigma must be positive")
            light_setting = ParameterSetting("gaussian", sigma_relative=sigma)
            light_policy = f"gaussian:{sigma * 100:g}%"
        elif light == "tie_to_70":
            light_policy = light
    ztag = r.choice("zll", "tagger", {"GN2v01", "GN2Flip"}) if has_z else "GN2v01"
    if hier is not None and ztag != "GN2v01":
        raise SettingsError(
            "[zll].hier3 currently requires tagger=GN2v01: the maintained "
            "ZllCalibrationJoint65 projection is selected with nominal-GN2 "
            "PCBT rank and is not a disjoint partition of GN2Flip PCBT65"
        )
    # Routing is resolved from explicit roles only, using the same validation API
    # as the statistical builder. No temporary namespace or legacy INI exists.
    model = resolve_fit_model(
        fit_target=target,
        calibration_profile=internal,
        sample_groups=groups,
        sample_sources=sources,
    )
    tagging_reference = reference
    reference = r.choice(
        "plotting", "reference", {"auto", "cdi", "truth", "none"}, "auto"
    )
    resolved = (
        {"data": "cdi", "alt_mc": "truth", "asimov": "none"}[target]
        if reference == "auto"
        else reference
    )
    if resolved == "truth" and target != "alt_mc":
        raise SettingsError("[plotting].reference=truth requires target=alt_mc")
    formats = r.words("plotting", "formats", "pdf,png")
    if not formats or not set(formats) <= {"pdf", "png"}:
        raise SettingsError("[plotting].formats: expected pdf,png")
    threshold = r.number("plotting", "correlation_annotation_threshold", "0.30")
    if not 0 <= threshold <= 1:
        raise SettingsError(
            "[plotting].correlation_annotation_threshold must be in [0,1]"
        )
    cdi = r.path_value("cdi", "base_dir")
    files = {f: r.get("cdi", f"{f}_file") for f in "bcl"}
    if any(not value for value in files.values()):
        raise SettingsError(
            "[cdi]: b_file, c_file and l_file must be nonempty explicit paths"
        )
    if r.get("cdi", "bin_mapping") != "ordered":
        raise SettingsError(
            "[cdi].bin_mapping: production supports ordered; overlap diagnostics use the legacy tool"
        )
    flavours = r.words("plotting", "flavours", "all")
    if not flavours or (flavours != ("all",) and not set(flavours) <= set("bcl")):
        raise SettingsError("[plotting].flavours: choose all or distinct b,c,l")
    from .sf_policy import resolve_sf_policies
    sf_overrides = resolve_sf_policies(r, target, native, light_policy=light_policy, light_setting=light_setting)
    return FitSettings(
        settings_file=str(r.path),
        verbose=bool(getattr(cli, "verbose", False)),
        mode=getattr(cli, "mode", "production"),
        dry_run=bool(getattr(cli, "dry_run", False)),
        fit_name=name,
        fit_target=target,
        calibration_profile=internal,
        reco_alg=reco,
        isRun2=run == "run2",
        do_lhscan=r.boolean("fit", "do_lhscan"),
        mcstat_threshold=_mcstat_threshold(r),
        fixed_gammas=_fixed_gammas(r),
        zll_auxiliary_design=_zll_auxiliary_design(r, hier) if has_z else "standard",
        postprocess_root=root,
        output_root=out,
        input_dir=str(Path(root) / "all"),
        split_dir=str(Path(root) / "splitByPt"),
        config_dir=str(Path(out) / "configs"),
        fit_dir=str(Path(out) / TREX_OUTPUT),
        fit_paths=FitPaths(
            Path(root) / "all",
            Path(root) / "splitByPt",
            Path(out) / "configs",
            Path(out) / TREX_OUTPUT,
        ),
        jet_pt=MappingProxyType(jet_pt),
        scale_factor_settings=MappingProxyType(sf),
        scale_factor_overrides=sf_overrides,
        blep_norms=blep,
        wprobe_norms=wprobe,
        zll_norms=zll,
        sample_groups=MappingProxyType(groups),
        sample_sources=MappingProxyType(sources),
        sample_owners=MappingProxyType(owners),
        fit_model=model,
        ttbar_b_enh_sel=selection,
        ttbar_b_enh_partition_wps=partition,
        electron_fail90_mlb=mlb,
        blep_score_split=score,
        wprobe_gn2_pairs=rawpairs,
        zll_parent_tagger=ztag,
        zll_region_model="cvsl_all_hier3_65" if hier else None,
        zll_score_split=zscore,
        zll_hier3_split=hier,
        bottom_subinterval=bottom_subinterval.parse(r, target, has_tt, has_z),
        zll_sv_mass_binning=zll_sv_mass_binning,
        blep_sv_merged_parents=sv_merged_parents,
        blep_sv_complement_merged=sv_complement_merged,
        wprobe_score_split=None,
        cdi_txt=cdi,
        b_jets_cdi=files["b"],
        c_jets_cdi=files["c"],
        l_jets_cdi=files["l"],
        cdi_fixing_strategy="ordered",
        plot_flavor=",".join(flavours),
        plot_comparison=reference,
        plot_comparison_resolved=resolved,
        show_reference_uncertainty=r.boolean(
            "plotting", "show_reference_uncertainty", "true"
        ),
        output_format=formats[0],
        plot_formats=formats,
        correlation_profile=r.choice(
            "plotting",
            "correlation_profile",
            {"compact", "standard", "full"},
            "standard",
        ),
        correlation_annotation_threshold=threshold,
        lumi_label=r.get("plotting", "lumi_label", "") or None,
        blep_tagging_reference_category=tagging_reference,
        blep_selection_name="WAnti90" if partition else selection,
        blep_include_complement=bool(partition),
        blep_rate_model="shared_parent",
        zll_light_65_policy=light_policy,
        zll_light_65_setting=light_setting,
        lhscan_explicit=r.has("fit", "do_lhscan"),
        effective_ini_values=MappingProxyType({
            key: value for key, value in r.effective_values.items()
            if key != ("fit", "do_lhscan") or r.has("fit", "do_lhscan")
        }),
    )
