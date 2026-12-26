"""Input diagnostics of a Postprocess input collection, configured by one YAML (configs/diagnostics.yml).

The YAML names the input collection (through its Postprocess configuration), the nominal samples of each topology,
the region categories of each population (the keys of the [regions.*] sections of a fit settings INI), named
generator comparisons and named plot requests. Every request is one `kind` of existing figure family:

    controls      Data/MC of the FastFrames selection controls, stacked by process (merged files, all/)
    composition   b/c/light and ordered W-pair composition, Z HIER3, W1/W2 marginals, W SV states, fine SV Data/MC
    efficiencies  exclusive and cumulative PCBT efficiencies; with comparisons, the alternative's and the truth SFs
    templates     main-process generator comparison of the fit-input templates (yields, unit-area shapes, responses)

A request is expanded into units (one layout of samples each), which run independently: a missing input stops only
its unit. Every unit is recorded in <output_root>/execution.csv with SUCCESS, NOT_REQUESTED, UNAVAILABLE_SOURCE,
INVALID_CONFIGURATION or EXECUTION_ERROR. `--redraw` re-renders a unit from its saved numbers without ROOT.
"""
from __future__ import annotations

import csv
from dataclasses import dataclass, field, fields
import json
from pathlib import Path
import sys
import time
import traceback

import yaml

from config_tools.settings import INTERVALS, InputLayout, SettingsError, Sources, read_regions, read_settings
from sample_naming import SOURCE_REGISTRY, is_mapped_primary_stem
from template_mapping import MappedTemplate

KINDS = ("controls", "composition", "efficiencies", "templates")
POPULATIONS = ("blep", "wprobe", "zll")
TOPOLOGY = {"blep": "ttbar", "wprobe": "ttbar", "zll": "zll"}
EFFICIENCY_POPULATIONS = {"blep": ("blep",), "wprobe": ("w1", "w2"), "zll": ("zll",)}
DATA = {"ttbar": "data", "zll": "Zll_data"}
REQUEST_KEYS = {
    "controls": {"variables"},
    "composition": {"figures"},
    "efficiencies": set(),
    "templates": {"select", "views", "scale"},
}
COMMON_KEYS = {"kind", "enabled", "populations", "comparisons"}
SELECT_KEYS = {"blep": {"pt", "pcbt", "child", "flavours"}, "zll": {"pt", "pcbt", "child", "flavours"},
               "wprobe": {"w1_pt", "w2_pt", "w1_pcbt", "w2_pcbt", "child", "pairs"}}
STATUSES = ("SUCCESS", "NOT_REQUESTED", "NOT_APPLICABLE", "UNAVAILABLE_SOURCE", "INVALID_CONFIGURATION",
            "EXECUTION_ERROR")


class ConfigError(ValueError):
    """A mistake in the diagnostics configuration."""


class NotApplicable(Exception):
    """A request that does not apply to the selected fit settings (the reason is recorded and printed)."""


@dataclass(frozen=True)
class Request:
    name: str
    kind: str
    populations: tuple[str, ...]
    comparisons: tuple[str, ...]
    options: dict


@dataclass(frozen=True)
class Unit:
    request: Request
    folder: Path                      # relative to the output root
    layout: InputLayout
    populations: tuple[str, ...]
    samples: str                      # what was compared, for the record


@dataclass
class Config:
    path: Path
    inputs: Path                      # the input collection (splitByPt/, all/)
    output_root: Path
    run_period: str
    tagger: str
    pt_edges: tuple
    formats: tuple[str, ...]
    samples: dict                     # topology -> {data, nominal, backgrounds}
    regions: dict                     # population -> BlepRegions | WprobeRegions | ZllRegions
    comparisons: dict                 # name -> (topology, reference, alternatives)
    plots: dict                       # name -> Request
    settings: object = None           # exact fit-input mode: the fit Settings replace samples/regions/comparisons
    records: list = field(default_factory=list)


# ------------------------------------------------------------------------------------------------ configuration
def _mapping(value, where):
    if not isinstance(value, dict):
        raise ConfigError(f"{where}: expected a mapping")
    return value


def _list(value, where):
    values = value if isinstance(value, list) else [value]
    if not values or any(v in (None, "") for v in values):
        raise ConfigError(f"{where}: expected a non-empty value or list")
    return values


def _unknown(entry, allowed, where):
    extra = sorted(set(entry) - set(allowed))
    if extra:
        raise ConfigError(f"{where}.{extra[0]}: unknown key (allowed: {', '.join(sorted(allowed))})")


def _source(stem, topology, where):
    """A main-process sample of `topology`: a primary source or a mapped product (yield owner x template owner)."""
    mapping = MappedTemplate.from_stem(stem, topology) if is_mapped_primary_stem(stem, topology) else None
    if mapping is None and (stem not in SOURCE_REGISTRY or SOURCE_REGISTRY[stem].topology != topology
                            or not SOURCE_REGISTRY[stem].fit_primary):
        known = [s for s, src in SOURCE_REGISTRY.items() if src.topology == topology and src.fit_primary]
        raise ConfigError(f"{where} = {stem}: not a {topology} main-process sample ({', '.join(known)} or a mapped "
                          "product <templates>Shape_<yields>Yield)")
    return mapping


def _topology_of(stem):
    for topology in ("ttbar", "zll"):
        if stem in SOURCE_REGISTRY and SOURCE_REGISTRY[stem].topology == topology or is_mapped_primary_stem(stem,
                                                                                                         topology):
            return topology
    raise ConfigError(f"{stem}: unknown sample (sample_naming.SOURCE_REGISTRY or a mapped product)")


def output_below(path, inputs):
    """The YAML output_root, relative to the input collection `inputs` unless absolute."""
    with Path(path).open() as stream:
        out = Path(str((yaml.safe_load(stream) or {}).get("output_root", "diagnostics"))).expanduser()
    return out if out.is_absolute() else Path(inputs) / out


def load(path, *, output_root=None, inputs=None):
    """Read and check one diagnostics YAML (every name, selection and option) before any ROOT file is opened."""
    path = Path(path).expanduser().resolve()
    with path.open() as stream:
        data = _mapping(yaml.safe_load(stream), str(path))
    _unknown(data, {"postprocess_config", "inputs", "output_root", "run_period", "tagger", "pt", "formats", "samples",
                    "regions", "comparisons", "plots", "studies"}, "diagnostics")
    base = path.parent
    if inputs is None and data.get("inputs"):
        inputs = base / Path(data["inputs"]).expanduser()
    if inputs is None:
        from production.context import load_context

        production = base / Path(str(data.get("postprocess_config", "postprocess.yml"))).expanduser()
        inputs = load_context(production).output_root
    inputs = Path(inputs).expanduser().resolve()
    out = Path(output_root or data.get("output_root", "diagnostics")).expanduser()
    out = out if out.is_absolute() else (Path.cwd() if output_root else inputs) / out
    run_period = data.get("run_period", "run3")
    tagger = data.get("tagger", "GN2v01")
    if run_period not in ("run3", "run2") or tagger != "GN2v01":
        raise ConfigError("run_period: run3 or run2; tagger: GN2v01 (the ttbar and Z calibration regions)")
    try:
        pt = tuple(int(v) for v in _list(data.get("pt"), "pt"))
    except (TypeError, ValueError):
        raise ConfigError("pt: whole-GeV bin edges, e.g. [20, 40, 60, 140, 400]") from None
    if len(pt) < 2 or any(b <= a for a, b in zip(pt, pt[1:])):
        raise ConfigError("pt: at least two increasing edges")
    formats = tuple(_list(data.get("formats", ["png", "pdf"]), "formats"))
    if not set(formats) <= {"png", "pdf"}:
        raise ConfigError("formats: png and/or pdf")

    samples = {}
    for topology, entry in _mapping(data.get("samples"), "samples").items():
        if topology not in ("ttbar", "zll"):
            raise ConfigError(f"samples.{topology}: ttbar or zll")
        where = f"samples.{topology}"
        _unknown(_mapping(entry, where), {"data", "nominal", "backgrounds"}, where)
        _source(entry.get("nominal"), topology, f"{where}.nominal")
        if entry.get("data", DATA[topology]) != DATA[topology]:
            raise ConfigError(f"{where}.data: {DATA[topology]}")
        backgrounds = tuple(_list(entry.get("backgrounds"), f"{where}.backgrounds"))
        for stem in backgrounds:
            src = SOURCE_REGISTRY.get(stem)
            if src is None or src.topology != topology or src.role != "background":
                raise ConfigError(f"{where}.backgrounds: {stem} is not a {topology} background sample")
        samples[topology] = dict(data=DATA[topology], nominal=entry["nominal"], backgrounds=backgrounds)
    try:
        regions = dict(zip(POPULATIONS, read_regions(f"{path} regions", _mapping(data.get("regions"), "regions"),
                                                     tagger)))
    except SettingsError as error:
        raise ConfigError(str(error)) from None
    regions = {k: v for k, v in regions.items() if v is not None}
    for population in regions:
        if TOPOLOGY[population] not in samples:
            raise ConfigError(f"regions.{population}: no samples.{TOPOLOGY[population]}")

    comparisons = {}
    for name, entry in _mapping(data.get("comparisons", {}), "comparisons").items():
        where = f"comparisons.{name}"
        _unknown(_mapping(entry, where), {"reference", "alternatives"}, where)
        reference = entry.get("reference")
        topology = _topology_of(str(reference))
        stems = [reference, *_list(entry.get("alternatives"), f"{where}.alternatives")]
        for stem in stems:
            _source(stem, topology, where)
        if len(set(stems)) != len(stems):
            raise ConfigError(f"{where}: the reference and the alternatives must differ")
        if topology not in samples:
            raise ConfigError(f"{where}: no samples.{topology} (backgrounds and data of the comparison)")
        comparisons[name] = (topology, reference, tuple(stems[1:]))

    config = Config(path, inputs, out.resolve(), run_period, tagger, pt, formats, samples, regions, comparisons, {})
    for name, entry in _mapping(data.get("plots"), "plots").items():
        config.plots[name] = _request(config, name, _mapping(entry, f"plots.{name}"))
    return config


def _request(config, name, entry):
    where = f"plots.{name}"
    kind = entry.get("kind")
    if kind not in KINDS:
        raise ConfigError(f"{where}.kind: one of {', '.join(KINDS)}")
    _unknown(entry, COMMON_KEYS | REQUEST_KEYS[kind], where)
    available = tuple(p for p in POPULATIONS if p in config.regions)
    populations = tuple(_list(entry.get("populations", list(available)), f"{where}.populations"))
    unknown = [p for p in populations if p not in available]
    if unknown:
        raise ConfigError(f"{where}.populations: {unknown[0]} not configured (regions: {', '.join(available)})")
    comparisons = tuple(_list(entry["comparisons"], f"{where}.comparisons")) if "comparisons" in entry else ()
    for comparison in comparisons:
        if comparison not in config.comparisons:
            raise ConfigError(f"{where}.comparisons: {comparison} is not in comparisons")
        if config.comparisons[comparison][0] not in {TOPOLOGY[p] for p in populations}:
            raise ConfigError(f"{where}.comparisons: {comparison} compares "
                              f"{config.comparisons[comparison][0]} samples, none of populations {list(populations)}")
    if kind == "templates" and not comparisons:
        raise ConfigError(f"{where}: kind templates needs comparisons")
    options = {"enabled": entry.get("enabled", True)}
    if not isinstance(options["enabled"], bool):
        raise ConfigError(f"{where}.enabled: true or false")
    if kind == "controls" and "variables" in entry:
        from plot_tools.selection_controls import VARIABLES

        variables = _list(entry["variables"], f"{where}.variables")
        known = {v[0] for p in populations for v in VARIABLES[p]}
        if set(variables) - known:
            raise ConfigError(f"{where}.variables: {sorted(set(variables) - known)[0]} unknown; booked controls: "
                              + ", ".join(sorted(known)))
        options["variables"] = tuple(variables)
    if kind == "composition":
        from plot_tools.input_composition import COMPOSITION_FIGURES

        figures = tuple(_list(entry.get("figures", list(COMPOSITION_FIGURES)), f"{where}.figures"))
        if set(figures) - set(COMPOSITION_FIGURES):
            raise ConfigError(f"{where}.figures: choose from {', '.join(COMPOSITION_FIGURES)}")
        options["figures"] = figures
    if kind == "templates":
        from plot_tools.input_templates import VIEWS

        views = tuple(_list(entry.get("views", list(VIEWS)), f"{where}.views"))
        if set(views) - set(VIEWS):
            raise ConfigError(f"{where}.views: choose from {', '.join(VIEWS)}")
        scale = entry.get("scale", "linear")
        if scale not in ("linear", "log"):
            raise ConfigError(f"{where}.scale: linear or log")
        options.update(views=views, log=scale == "log", select=_select(config, populations, entry.get("select"),
                                                                       where))
    return Request(name, kind, populations, comparisons, options)


def _select(config, populations, select, where):
    """'representative' (one pT cell, the SV-binned and subdivided parents), 'all', or a mapping of exact bins of the
    configured grid: pt, pcbt, child, flavours (b-enhanced, Z+jets); w1_pt, w2_pt, w1_pcbt, w2_pcbt, child, pairs
    (W probes: ordered pairs, never a jet-level flavour)."""
    if select in (None, "representative", "all"):
        return select or "representative"
    select = _mapping(select, f"{where}.select")
    bins = {tuple(b) for b in zip(config.pt_edges, config.pt_edges[1:])}
    out = {}
    for population in populations:
        allowed = SELECT_KEYS[population]
        extra = sorted(set(select) - allowed)
        if extra:
            hint = (" (W probes are ordered pairs: use w1_pt, w2_pt, w1_pcbt, w2_pcbt and pairs)"
                    if population == "wprobe" else "")
            raise ConfigError(f"{where}.select.{extra[0]}: not a selection of {population}{hint}")
    for key, value in select.items():
        values = _list(value, f"{where}.select.{key}")
        if key.endswith("pt"):
            cells = [tuple(values)] if not isinstance(values[0], list) else [tuple(v) for v in values]
            for cell in cells:
                if tuple(map(int, cell)) not in bins:
                    raise ConfigError(f"{where}.select.{key} = {list(cell)}: not a bin of pt = {list(config.pt_edges)} "
                                      "(the inputs are projected only on these bins)")
            out[key] = {tuple(map(int, cell)) for cell in cells}
        elif key.endswith("pcbt"):
            if set(values) - set(INTERVALS):
                raise ConfigError(f"{where}.select.{key}: PCBT intervals {', '.join(INTERVALS)}")
            out[key] = {INTERVALS[v] for v in values}
        elif key == "flavours":
            if set(values) - {"b", "c", "l"}:
                raise ConfigError(f"{where}.select.flavours: b, c, l")
            out["classes"] = {"light" if v == "l" else v for v in values}
        elif key == "pairs":
            pairs = {a + b for a in "bcl" for b in "bcl"}
            if set(values) - pairs:
                raise ConfigError(f"{where}.select.pairs: ordered (W1, W2) flavour pairs, e.g. cc, cl, lc")
            out["classes"] = set(values)
        else:
            out[key] = set(map(str, values))
    return out


# ------------------------------------------------------------------------------------------------ layouts and units
def layout(config, topology, nominal, alternative=None):
    """The InputLayout of one topology with `nominal` as main process; with `alternative`, the observation is that
    MC (alt_mc: truth references and template comparisons), otherwise the data."""
    entry = config.samples[topology]
    sources = Sources(nominal, entry["backgrounds"], None if alternative else entry["data"], alternative,
                      _source(nominal, topology, nominal), alternative and _source(alternative, topology, alternative))
    ttbar = topology == "ttbar"
    return InputLayout(
        settings_file=str(config.path), fit_target="alt_mc" if alternative else "data", topology=topology,
        tagger=config.tagger, run_period=config.run_period, postprocess_root=str(config.inputs),
        pt_edges=config.pt_edges, ttbar=sources if ttbar else None, zll=None if ttbar else sources,
        blep=config.regions.get("blep") if ttbar else None, wprobe=config.regions.get("wprobe") if ttbar else None,
        zll_regions=None if ttbar else config.regions.get("zll"), dilepton=None, dilepton_regions=None)


def combined(config, layouts):
    """One layout of the nominal samples of every topology (a single composition.csv and efficiencies.csv)."""
    from dataclasses import replace

    by = {l.topology: l for l in layouts}
    if len(by) == 1:
        return layouts[0]
    return replace(by["ttbar"], topology="combined", zll=by["zll"].zll, zll_regions=by["zll"].zll_regions)


def units(config, request):
    """The independent units of one request."""
    tops = list(dict.fromkeys(TOPOLOGY[p] for p in request.populations))
    pops = lambda topology: tuple(p for p in request.populations if TOPOLOGY[p] == topology)
    if config.settings is not None:                     # exact fit-input mode: the settings' own layout
        s = config.settings
        populations = tuple(p for p in request.populations if (s.ttbar if TOPOLOGY[p] == "ttbar" else s.zll))
        if not populations:
            raise NotApplicable(f"the fit has no {' or '.join(request.populations)} regions")
        if request.kind == "templates" or request.comparisons:
            # Generator comparisons: in settings mode the nominal against the alternative of an MC-to-MC fit.
            if s.fit_target != "alt_mc" or request.kind == "controls":
                raise NotApplicable("generator comparison: with --settings only for an MC-to-MC fit (its nominal vs "
                                    "alternative); run without --settings for the diagnostics.yml comparisons")
            return [Unit(request, Path(request.name) / p, s, (p,), "settings nominal vs alternative")
                    for p in populations]
        if request.kind == "controls":                 # merged files per topology: one missing file stops one
            tops = list(dict.fromkeys(TOPOLOGY[p] for p in populations))
            return [Unit(request, Path(request.name), s, tuple(p for p in populations if TOPOLOGY[p] == t),
                         "settings") for t in tops]
        return [Unit(request, Path(request.name), s, populations, "settings")]
    out = []
    if not request.comparisons:
        nominal = [layout(config, t, config.samples[t]["nominal"]) for t in tops]
        if request.kind == "controls":
            return [Unit(request, Path(request.name), l, pops(l.topology), "samples") for l in nominal]
        return [Unit(request, Path(request.name), combined(config, nominal), request.populations, "samples")]
    for name in request.comparisons:
        topology, reference, alternatives = config.comparisons[name]
        mine = pops(topology)
        if request.kind in ("controls", "composition"):
            for stem in (reference, *alternatives):
                out.append(Unit(request, Path(request.name) / name / stem, layout(config, topology, stem), mine, stem))
        elif request.kind == "efficiencies":
            for stem in alternatives:
                out.append(Unit(request, Path(request.name) / name / stem, layout(config, topology, reference, stem),
                                mine, f"{reference} vs {stem}"))
        else:
            for stem in alternatives:
                for population in mine:
                    out.append(Unit(request, Path(request.name) / name / stem / population,
                                    layout(config, topology, reference, stem), (population,),
                                    f"{reference} vs {stem}"))
    return out


# ------------------------------------------------------------------------------------------------ execution
def _model(unit):
    from config_tools.model import build_model
    from config_tools.trex_config import settings_blocks

    model = build_model(unit.layout)
    blocks = settings_blocks(unit.layout, model)
    regions = {b["Region"]: b for b in blocks if b["_kind"] == "Region"}
    return model, regions


def _routes(model, names):
    samples = {name: {} for name in names}
    for sample in model.mc():
        if sample.region.name in samples:
            samples[sample.region.name][sample.name] = sample
    return samples


def selected_regions(model, population, select):
    from config_tools.model import representative_regions

    if select == "representative":
        return representative_regions(model, population)
    regions = [r for r in model.regions if r.family == population]
    if select == "all":
        return [r.name for r in regions]

    def keep(r):
        pts, pcbts = ((r.pt[0], r.pt[1]), r.pcbt) if population == "wprobe" else ((r.pt,), r.pcbt)
        for jet, prefix in enumerate(("w1_", "w2_") if population == "wprobe" else ("",)):
            if f"{prefix}pt" in select and pts[jet] not in select[f"{prefix}pt"]:
                return False
            if f"{prefix}pcbt" in select and pcbts[jet] not in select[f"{prefix}pcbt"]:
                return False
        return "child" not in select or (r.child or "") in select["child"]

    chosen = [r.name for r in regions if keep(r)]
    if not chosen:
        children = sorted({r.child for r in regions if r.child})
        raise ConfigError(f"no {population} region matches the selection {select} (children: {', '.join(children)})")
    return chosen


def definition(config, unit):
    """What the numbers of one unit depend on: the input collection, the physical layout (samples, pT grid, region
    subdivisions) and the physical selection of the request; presentation options (views, scale, figures, formats)
    are not part of it."""
    layout = {f.name: repr(getattr(unit.layout, f.name)) for f in fields(InputLayout) if f.name != "settings_file"}
    options = {key: repr(unit.request.options.get(key)) for key in ("select", "variables")}
    return dict(inputs=str(config.inputs), kind=unit.request.kind, layout=layout, options=options)


def _record_path(unit, output):
    return output / f"extraction_{unit.layout.topology}.json"


def check_definition(config, unit, output):
    """Refuse to redraw numbers extracted for another physical definition than the current configuration's."""
    path = _record_path(unit, output)
    if not path.is_file():
        raise FileNotFoundError(f"{path}: no extraction record (rerun the extraction before --redraw)")
    record, current = json.loads(path.read_text()), definition(config, unit)
    saved = record["definition"]
    changed = [key for key in ("inputs", "kind") if saved.get(key) != current[key]]
    changed += [f"{group}.{key}" for group in ("layout", "options") for key in current[group]
                if saved.get(group, {}).get(key) != current[group][key]]
    missing = sorted(set(unit.populations) - set(record["populations"]))
    if missing or changed:
        raise ConfigError(f"{output}: the saved numbers were extracted for another definition "
                          f"({', '.join(changed + [f'population {p}' for p in missing])} changed); "
                          "rerun the extraction (without --redraw)")


def run_unit(config, unit, output, redraw=False):
    """Make (or, with redraw, re-render from saved numbers) the figures of one unit."""
    request, formats = unit.request, config.formats
    if redraw:
        check_definition(config, unit, output)
        return redraw_unit(config, unit, output)
    _record_path(unit, output).unlink(missing_ok=True)       # a failed extraction leaves no valid record
    if request.kind == "controls":
        from plot_tools.selection_controls import run

        run(unit.layout, Path(config.inputs) / "all", output, unit.populations, formats,
            request.options.get("variables"))
    elif request.kind == "efficiencies":
        from plot_tools.input_composition import efficiencies

        efficiencies(unit.layout, output, formats,
                     tuple(e for p in unit.populations for e in EFFICIENCY_POPULATIONS[p]))
    elif request.kind == "composition":
        from plot_tools.input_composition import run

        model, regions = _model(unit)
        names = [r.name for r in model.regions if r.family in unit.populations]
        fine_sv = "sv_datamc" in request.options["figures"]          # fine SV Data/MC: b-enhanced and Z+jets
        data_routes = {s.region.name: (s.files, s.histograms) for s in model.samples
                       if fine_sv and s.is_data and s.region.name in names and s.region.family != "wprobe"}
        run(output, regions, _routes(model, names), model.regions, unit.layout.split_dir, formats,
            unit.populations, data_routes, request.options["figures"])
    else:
        from plot_tools.distributions import generator_label
        from plot_tools.input_templates import compare_templates

        model, regions = _model(unit)
        population, = unit.populations
        names = selected_regions(model, population, request.options["select"])
        sources = unit.layout.ttbar if TOPOLOGY[population] == "ttbar" else unit.layout.zll
        labels = (generator_label(sources), generator_label(sources, "alternative"))
        select = request.options["select"]
        classes = select.get("classes") if isinstance(select, dict) else None
        compare_templates(unit.layout, regions, _routes(model, names), {r.name: r for r in model.regions
                                                                         if r.name in names},
                          labels, output, views=request.options["views"], classes=classes,
                          log=request.options["log"], formats=formats)
    _record_path(unit, output).write_text(json.dumps(dict(populations=list(unit.populations),
                                                          definition=definition(config, unit)), indent=1))


def redraw_unit(config, unit, output):
    """Re-render one unit from the numbers saved by its last extraction (no ROOT): comparison companions (controls,
    template yields and shapes), composition.csv and efficiencies.csv."""
    from plot_tools.distributions import redraw_comparison

    if not output.is_dir():
        raise FileNotFoundError(f"{output}: no saved numbers (run the extraction first)")
    kind = unit.request.kind
    if kind in ("controls", "templates"):
        log = unit.request.options.get("log")
        found = sorted(p for p in output.rglob("*.json") if p.with_suffix(".csv").is_file())
        if not found:
            raise FileNotFoundError(f"{output}: no saved comparison numbers")
        for meta_path in found:
            meta = json.loads(meta_path.read_text())
            if meta.get("kind") != "comparison":
                continue
            stem = meta_path.with_suffix("")
            if stem.parent.name == "numbers":             # controls: the figure sits beside numbers/
                stem = stem.parent.parent / stem.name
            redraw_comparison(meta_path.with_suffix(".csv"), meta, stem, config.formats,
                              meta.get("log", False) if log is None else (log and meta.get("unit") != "fraction"))
    elif kind == "composition":
        from plot_tools.input_composition import read_rows, render_rows

        rows = read_rows(output / "composition.csv")
        topology = output / "wprobe" / "sv_topology_yields.csv"
        shares = None
        if topology.is_file():
            shares = {}
            for r in csv.DictReader(topology.open()):
                v = [float(r[k]) for k in ("no_sv", "both_svs", "one_sv")]
                shares[r["pair"]] = dict(zip(("No SV", "Both SVs", "One SV"), [x / sum(v) for x in v]))
        figures = unit.request.options["figures"]
        render_rows(rows, output, config.formats, shares, unit.populations,
                    figures=[f for f in figures if f != "sv_datamc"])
        if "sv_datamc" in figures:
            from config_tools.model import build_model
            from plot_tools.input_composition import sv_datamc

            regions = build_model(unit.layout).regions
            for product in sorted(output.glob("*/sv_mass_pcbt*_product.csv")):
                family, pcbt = product.parent.name, product.name.removeprefix("sv_mass_pcbt").split("_pt")[0]
                binning = next(r.binning for r in regions if r.family == family and "_".join(r.pcbt) == pcbt)
                sv_datamc(product, product.with_name(product.name.removesuffix("_product.csv")), family,
                          pcbt.split("_")[0], thresholds=[float(e) / 1000 for e in binning[2:-1]],
                          formats=config.formats)
    else:
        from plot_tools.input_composition import render_efficiencies

        read = lambda name: list(csv.DictReader((output / name).open())) if (output / name).is_file() else []
        rows = read("efficiencies.csv")
        if not rows:
            raise FileNotFoundError(f"{output}/efficiencies.csv: no saved efficiencies")
        render_efficiencies(rows, read("truth_sf_by_population.csv"), output, config.formats)


def classify(error):
    if isinstance(error, (ConfigError, SettingsError)):
        return "INVALID_CONFIGURATION"
    if isinstance(error, FileNotFoundError):
        return "UNAVAILABLE_SOURCE"
    return "EXECUTION_ERROR"


def run(config, names=None, families=None, redraw=False, dry_run=False):
    """Run (or list, or redraw) the selected requests; returns the execution rows."""
    rows = []
    for name, request in config.plots.items():
        chosen = (names is None or name in names) and request.options["enabled"]
        populations = tuple(p for p in request.populations if not families or p in families)
        if not chosen or not populations:
            reason = ("not selected (--plots)" if names is not None and name not in names else
                      "enabled: false" if not request.options["enabled"] else "no selected population (--family)")
            rows.append(dict(request=name, kind=request.kind, unit=name, populations="", samples="", output="",
                             status="NOT_REQUESTED", reason=reason, seconds=""))
            continue
        request = Request(request.name, request.kind, populations, request.comparisons, request.options)
        try:
            todo = units(config, request)
        except NotApplicable as reason:
            rows.append(dict(request=name, kind=request.kind, unit=name, populations=" ".join(populations),
                             samples="", output="", status="NOT_APPLICABLE", reason=str(reason), seconds=""))
            print(f"{name}: not applicable: {reason}")
            continue
        except (ConfigError, SettingsError) as error:
            rows.append(dict(request=name, kind=request.kind, unit=name, populations=" ".join(populations),
                             samples="", output="", status="INVALID_CONFIGURATION", reason=str(error), seconds=""))
            continue
        for unit in todo:
            if not unit.populations:
                continue
            output = config.output_root / unit.folder
            row = dict(request=name, kind=request.kind, unit=str(unit.folder), populations=" ".join(unit.populations),
                       samples=unit.samples, output=str(output))
            if dry_run:
                rows.append(dict(row, status="NOT_REQUESTED", reason="dry run", seconds=""))
                print(f"{unit.folder}: {request.kind} {' '.join(unit.populations)} [{unit.samples}] -> {output}")
                continue
            start = time.time()
            try:
                run_unit(config, unit, output, redraw)
                status, reason = "SUCCESS", "redrawn from saved numbers" if redraw else ""
            except Exception as error:                     # one failing unit must not hide the others
                status, reason = classify(error), f"{type(error).__name__}: {error}"
                if status == "EXECUTION_ERROR":
                    traceback.print_exc()
            rows.append(dict(row, status=status, reason=reason, seconds=f"{time.time() - start:.1f}"))
            print(f"[{status}] {unit.folder} ({rows[-1]['seconds']} s){': ' + reason if reason else ''}", flush=True)
    return rows


def write_record(config, rows, name="execution.csv"):
    """Record the units of this run in <output_root>/<name>; units of earlier runs that this one did not run (another
    --plots or --family selection) keep their rows."""
    config.output_root.mkdir(parents=True, exist_ok=True)
    path = config.output_root / name
    key = lambda r: (r["request"], r["unit"], r["populations"])
    ran = {key(r) for r in rows if r["status"] != "NOT_REQUESTED"}
    if path.is_file() and name != "plan.csv":
        earlier = [r for r in csv.DictReader(path.open()) if key(r) not in ran and r["status"] != "NOT_REQUESTED"]
        requests = {r["request"] for r in earlier}
        recorded = earlier + [r for r in rows if r["status"] != "NOT_REQUESTED" or r["request"] not in requests]
    else:
        recorded = rows
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(recorded[0]))
        writer.writeheader()
        writer.writerows(recorded)
    counts = {s: sum(r["status"] == s for r in rows) for s in STATUSES}
    print(f"diagnostics: {', '.join(f'{k} {v}' for k, v in counts.items() if v)} -> {path}")
    if counts["INVALID_CONFIGURATION"] or counts["EXECUTION_ERROR"]:
        return 2
    return 1 if counts["UNAVAILABLE_SOURCE"] else 0


def study_context(path, section, topology, *, output_root=None, inputs=None):
    """The Postprocess context of one study of the `studies` section of a diagnostics YAML: the production
    configuration it names with the study added (validated as before); output_dir is made absolute below the
    diagnostics output_root."""
    from production.context import _context_from_data

    config = load(path, output_root=output_root, inputs=inputs)
    with config.path.open() as stream:
        studies = (yaml.safe_load(stream) or {}).get("studies", {})
    if section not in studies or topology not in studies[section]:
        raise ConfigError(f"{config.path}: no studies.{section}.{topology}")
    base = config.path.parent
    production = base / Path(str(yaml.safe_load(config.path.read_text()).get("postprocess_config", "postprocess.yml")))
    with production.expanduser().open() as stream:
        data = yaml.safe_load(stream)
    study = {top: dict(entry, output_dir=str(config.output_root / entry["output_dir"]))
             for top, entry in studies[section].items()}
    return _context_from_data(production.expanduser().resolve(), {**data, "diagnostics": {section: study}},
                              required_job=section, required_topology=topology,
                              output_root_override=config.inputs)


def main(argv=None, default_config=None):
    import argparse

    parser = argparse.ArgumentParser(
        prog="runDiagnostics.py", description="Input diagnostics of the Postprocess input collection, as configured "
        "in a diagnostics YAML (default Postprocess/configs/diagnostics.yml). No fit settings, TREx config or fit.")
    parser.add_argument("--config", type=Path, default=default_config, help="diagnostics YAML")
    parser.add_argument("--plots", action="append", metavar="NAME", help="only these plot requests (repeatable)")
    parser.add_argument("--family", action="append", choices=POPULATIONS, help="only these populations (repeatable)")
    parser.add_argument("--redraw", action="store_true", help="re-render from the saved numbers (no ROOT)")
    parser.add_argument("--dry-run", action="store_true", help="check the configuration and list the units")
    parser.add_argument("--output-root", type=Path, help="write below this directory instead of output_root")
    parser.add_argument("--inputs", type=Path, help="read this input collection instead of the configured one")
    parser.add_argument("--settings", type=Path, help="exact fit-input mode: the samples, regions and alternative of "
                        "this fit settings INI instead of the YAML samples, regions and comparisons")
    args = parser.parse_args(argv)
    try:
        config = load(args.config, output_root=args.output_root, inputs=args.inputs)
        if args.settings:
            # The fit settings give the input collection; the output is below it (or --output-root), per fit.
            config.settings = read_settings(args.settings, postprocess_root=args.inputs)
            config.inputs = Path(config.settings.postprocess_root)
            if args.output_root is None:
                config.output_root = output_below(config.path, config.inputs)
            config.output_root = config.output_root / config.settings.fit_name
        if not config.inputs.is_dir():
            raise ConfigError(f"input collection {config.inputs} does not exist: pass --inputs DIR (or --settings with "
                              "its postprocess_root), or set output_root in the Postprocess configuration")
        unknown = sorted(set(args.plots or ()) - set(config.plots))
        if unknown:
            raise ConfigError(f"--plots {unknown[0]}: not a request of {config.path} ({', '.join(config.plots)})")
    except (ConfigError, SettingsError, OSError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2
    print(f"diagnostics: {config.path}\ninputs: {config.inputs}\noutput: {config.output_root}")
    rows = run(config, set(args.plots) if args.plots else None, args.family, args.redraw, args.dry_run)
    if args.redraw and "ROOT" in sys.modules:
        print("WARNING: ROOT was imported during the redraw", file=sys.stderr)
    return write_record(config, rows, "plan.csv" if args.dry_run else "redraw.csv" if args.redraw else "execution.csv")
