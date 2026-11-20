"""Zll fitted-template mapping at fixed flavour × pT × PCBT parent.

The yield owner supplies the parent integral and its total Sumw2. The shape
owner supplies deterministic conditional bin probabilities, including score
children. Yield-source Sumw2 is distributed over those bins in proportion to
their mapped yield, so Sherpa Sumw2 never enters the published statistical
uncertainty.
"""

from __future__ import annotations
import json
import math
import os
from pathlib import Path
import re
import uuid
from template_mapping import MappedTemplate

SV = re.compile(
    r"^(jet1_SV_mass_pt(?P<low>\d+)to(?P<high>\d+))(?P<child>.*?)_(?P<region>Zll_basic_final_(?:GN2v01_|GN2Flip_)?passPCBTWP(?:100|90|85|77|70|65)(?:_pcbt65_raw_gn2)?(?:_[bcl])?)$"
)
HIER = re.compile(
    r"^jet1_SV_mass_pt(?P<low>\d+)to(?P<high>\d+)_(?:RAW_HIGH|RAW_LOW_C_HIGH|RAW_LOW_C_LOW)(?P<flavour>_[bcl])?$"
)
RAW_SPLIT_REGION = re.compile(
    r"^(?P<region>Zll_basic_final_(?:GN2v01_|GN2Flip_)?passPCBTWP65)"
    r"_pcbt65_raw_gn2(?P<flavour>_[bcl])?$"
)


def parent_path(path: str) -> str:
    name = path.rsplit("/", 1)[-1]
    match = SV.fullmatch(name)
    if match:
        raw_region = path.split("/", 2)[1] if path.startswith("pTSplits/") else ""
        raw = RAW_SPLIT_REGION.fullmatch(raw_region)
        if raw:
            base_region = raw["region"] + (raw["flavour"] or "")
            return (
                f"pTSplits/{base_region}/"
                f"{match[1]}_{base_region}"
            )
        return f"pTSplits/{match['region']}/{match[1]}_{match['region']}"
    match = HIER.fullmatch(name)
    if match and path.startswith("pTSplits/ZllCalibrationJoint65/"):
        region = "Zll_basic_final_GN2v01_passPCBTWP65" + (match["flavour"] or "")
        return (
            f"pTSplits/{region}/jet1_SV_mass_pt{match['low']}to{match['high']}_{region}"
        )
    raise ValueError(f"Unknown fitted Zll SV histogram identity: {path}")


def _keys(directory, prefix=""):
    seen = set()
    for key in directory.GetListOfKeys():
        name = key.GetName()
        if name in seen:
            continue
        seen.add(name)
        obj = directory.Get(name)
        path = prefix + name
        if obj.InheritsFrom("TDirectory"):
            yield from _keys(obj, path + "/")
        else:
            yield path, obj


def _kept(path, drop_regions):
    """False for a pTSplits object in a template region the mapping leaves out."""
    return not (path.startswith("pTSplits/") and any(key in path for key in drop_regions))


def _recorded_drop_regions(mapped_file):
    """Regions a mapped file declares as left out; malformed records fail later."""
    record = mapped_file.Get("template_mapping")
    if not record or record.ClassName() != "TObjString":
        return ()
    try:
        return tuple(json.loads(str(record.GetString().Data())).get("drop_regions", ()))
    except (TypeError, json.JSONDecodeError):
        return ()


def _point(hist, context):
    if not hist or not hist.InheritsFrom("TH1") or hist.GetDimension() != 1:
        raise ValueError(
            f"{context}: required one-dimensional histogram missing or wrong class"
        )
    if hist.GetSumw2N() == 0 and (
        hist.GetEntries() != 0
        or any(hist.GetBinContent(i) != 0 for i in range(hist.GetNbinsX() + 2))
    ):
        raise ValueError(f"{context}: missing Sumw2")
    values = []
    variance = 0.0
    for b in range(hist.GetNbinsX() + 2):
        y = float(hist.GetBinContent(b))
        e = float(hist.GetBinError(b))
        # Signed-weight generators (Sherpa) legitimately give negative fine
        # bins; only non-finite values and negative errors are invalid here.
        # Category- and parent-level positivity is required by the caller.
        if not math.isfinite(y) or not math.isfinite(e) or e < 0:
            raise ValueError(
                f"{context}: invalid bin {b}, value={y}, error={e}"
            )
        values.append(y)
        variance += e * e
    total = math.fsum(values)
    if total < 0:
        raise ValueError(f"{context}: negative histogram integral {total}")
    return total, variance


def _abs_total(hist):
    """Sum of |bin content| (including flow): the MC-stat allocation weight.

    MG parent Sumw2 is allocated to mapped bins in proportion to the Sherpa
    conditional |yield|.  Without signed fine bins this is exactly the
    conditional probability; with them it keeps every allocated variance
    non-negative and the parent histogram closes exactly to the MG Sumw2.
    """
    return math.fsum(abs(float(hist.GetBinContent(i))) for i in range(hist.GetNbinsX() + 2))


def _write(output, path, obj):
    directory = output
    for part in path.split("/")[:-1]:
        directory = directory.GetDirectory(part) or directory.mkdir(part)
    directory.cd()
    obj.Write(path.rsplit("/", 1)[-1])


def _axes(hist):
    if not hist or not hist.InheritsFrom("TH1") or hist.GetDimension() != 1:
        return None
    return tuple(
        float(hist.GetXaxis().GetBinLowEdge(index))
        for index in range(1, hist.GetNbinsX() + 2)
    )


def _coarsens(child_edges, parent_edges, tol=1e-9):
    """True when a child axis is the parent axis or an exact coarsening of it.

    HIER3 children are projected directly on the fitted SV cells, while the
    unsplit parent keeps the fine SV axis; the conditional probability only
    needs integrals, so an exact edge subset with the same range is valid.
    """
    if child_edges is None or parent_edges is None:
        return False
    if abs(child_edges[0] - parent_edges[0]) > tol or abs(child_edges[-1] - parent_edges[-1]) > tol:
        return False
    return all(any(abs(c - p) <= tol for p in parent_edges) for c in child_edges)


def _close(actual, expected, context):
    if not math.isfinite(actual) or not math.isclose(
        actual, expected, rel_tol=1e-10, abs_tol=1e-10
    ):
        raise ValueError(
            f"Mapped value does not close: {context}, "
            f"actual={actual}, expected={expected}"
        )


def validate_mapped_file(
    templates: Path,
    yields: Path,
    mapped: Path,
    *,
    require_binning: bool = False,
) -> dict:
    """Independently verify a mapped ROOT file against both exact owners."""
    import ROOT

    templates, yields, mapped = map(Path, (templates, yields, mapped))
    for path in (templates, yields, mapped):
        if not path.is_file():
            raise FileNotFoundError(f"Mapped validation input is missing: {path}")
    files = [ROOT.TFile.Open(str(path), "READ") for path in (templates, yields, mapped)]
    if any(not root_file or root_file.IsZombie() for root_file in files):
        for root_file in files:
            if root_file:
                root_file.Close()
        raise ValueError(
            f"Cannot open mapped validation ROOT files: {templates}, {yields}, {mapped}"
        )
    shape_file, yield_file, mapped_file = files
    try:
        shape_objects = {
            path: obj for path, obj in _keys(shape_file)
            if path.startswith("pTSplits/")
        }
        yield_objects = {
            path: obj for path, obj in _keys(yield_file)
            if path.startswith("pTSplits/")
        }
        mapped_objects = {
            path: obj for path, obj in _keys(mapped_file)
            if path.startswith("pTSplits/")
        }
        drop_regions = _recorded_drop_regions(mapped_file)
        shape_objects = {
            path: obj for path, obj in shape_objects.items()
            if _kept(path, drop_regions)
        }
        if not shape_objects:
            raise ValueError(f"No pTSplits objects in template source: {templates}")
        if set(mapped_objects) != set(shape_objects):
            raise ValueError(
                "Mapped pTSplits inventory differs from the template source: "
                f"missing={sorted(set(shape_objects) - set(mapped_objects))[:5]}, "
                f"extra={sorted(set(mapped_objects) - set(shape_objects))[:5]}"
            )

        fit_paths = {
            path for path in shape_objects
            if path.rsplit("/", 1)[-1].startswith("jet1_SV_mass_pt")
        }
        required_parents = {parent_path(path) for path in fit_paths}
        yield_parents = {
            parent_path(path) for path in yield_objects
            if path.rsplit("/", 1)[-1].startswith("jet1_SV_mass_pt")
        }
        if required_parents != yield_parents:
            raise ValueError(
                "Mapped validation parent sets differ: "
                f"templates-only={sorted(required_parents - yield_parents)[:5]}, "
                f"yields-only={sorted(yield_parents - required_parents)[:5]}"
            )
        if not required_parents:
            raise ValueError("No fitted Zll parents in the mapped source")

        mapping_object = mapped_file.Get("template_mapping")
        if not mapping_object or mapping_object.ClassName() != "TObjString":
            raise ValueError(f"Missing template_mapping provenance in {mapped}")
        try:
            provenance = json.loads(str(mapping_object.GetString().Data()))
        except (TypeError, json.JSONDecodeError) as exc:
            raise ValueError(f"Invalid template_mapping provenance in {mapped}") from exc
        for role, expected in (("templates", templates), ("yields", yields)):
            recorded = provenance.get(role)
            if not isinstance(recorded, str) or Path(recorded).resolve() != expected.resolve():
                raise ValueError(
                    f"Mapped provenance {role} owner differs in {mapped}: "
                    f"recorded={recorded!r}, expected={expected}"
                )
        if provenance.get("statistics") != (
            "yield_source_parent_sumw2_allocated_by_normalized_"
            "template_bin_yield; independent_per_bin_mcstat"
        ):
            raise ValueError(f"Unexpected mapped statistical contract in {mapped}")
        if provenance.get("preserve") != ["flavour", "pt", "pcbt"]:
            raise ValueError(f"Mapped source does not preserve flavour/pT/PCBT: {mapped}")

        binning_obj = shape_file.Get("zll_sv_binning")
        mapped_binning_obj = mapped_file.Get("zll_sv_binning")
        if require_binning and not binning_obj:
            raise ValueError(f"Shared Zll SV-binning provenance is missing: {templates}")
        expected_top_level = {"pTSplits", "template_mapping"}
        if binning_obj:
            expected_top_level.add("zll_sv_binning")
        actual_top_level = {
            str(key.GetName()) for key in mapped_file.GetListOfKeys() or ()
        }
        if actual_top_level != expected_top_level:
            raise ValueError(
                f"Mapped ROOT top-level inventory differs in {mapped}: "
                f"expected={sorted(expected_top_level)}, "
                f"actual={sorted(actual_top_level)}"
            )
        binning = None
        if binning_obj:
            if (
                binning_obj.ClassName() != "TObjString"
                or not mapped_binning_obj
                or mapped_binning_obj.ClassName() != "TObjString"
            ):
                raise ValueError(f"Mapped file lost Zll SV-binning provenance: {mapped}")
            binning = json.loads(str(binning_obj.GetString().Data()))
            copied_binning = json.loads(str(mapped_binning_obj.GetString().Data()))
            if copied_binning != binning:
                raise ValueError(f"Mapped Zll SV-binning provenance differs: {mapped}")
            if not isinstance(binning.get("edges_by_parent"), dict):
                raise ValueError(f"Invalid Zll SV-binning provenance: {templates}")
            if not required_parents.issubset(binning["edges_by_parent"]):
                missing = sorted(required_parents - set(binning["edges_by_parent"]))
                raise ValueError(
                    f"Zll SV-binning provenance misses mapped parents: {missing[:5]}"
                )

        parent_yields = {}
        for parent in sorted(required_parents):
            shape_parent = shape_file.Get(parent)
            yield_parent = yield_file.Get(parent)
            output_parent = mapped_file.Get(parent)
            shape_total, _ = _point(shape_parent, f"{templates}:{parent}")
            target_total, target_variance = _point(yield_parent, f"{yields}:{parent}")
            output_total, output_variance = _point(output_parent, f"{mapped}:{parent}")
            if _axes(shape_parent) != _axes(yield_parent) or _axes(output_parent) != _axes(yield_parent):
                raise ValueError(f"Mapped parent axes differ: {parent}")
            _close(output_total, target_total, f"{mapped}:{parent} SumW")
            _close(output_variance, target_variance, f"{mapped}:{parent} Sumw2")
            parent_yields[parent] = target_total

        max_content_residual = 0.0
        max_variance_residual = 0.0
        for path in sorted(shape_objects):
            shape_hist = shape_objects[path]
            output_hist = mapped_objects[path]
            if shape_hist.ClassName() != output_hist.ClassName():
                raise TypeError(f"Mapped ROOT class differs at {path}")
            if path not in fit_paths:
                yield_hist = yield_objects.get(path)
                if not yield_hist:
                    raise ValueError(f"Required yield-source object missing: {yields}:{path}")
                if yield_hist.ClassName() != output_hist.ClassName():
                    raise TypeError(f"Yield-source ROOT class differs at {path}")
                if output_hist.InheritsFrom("TH1"):
                    if _axes(yield_hist) != _axes(output_hist):
                        raise ValueError(f"Copied yield-source axes differ at {path}")
                    for index in range(output_hist.GetNbinsX() + 2):
                        _close(
                            float(output_hist.GetBinContent(index)),
                            float(yield_hist.GetBinContent(index)),
                            f"{mapped}:{path} bin {index} SumW",
                        )
                        _close(
                            float(output_hist.GetBinError(index)) ** 2,
                            float(yield_hist.GetBinError(index)) ** 2,
                            f"{mapped}:{path} bin {index} Sumw2",
                        )
                continue

            parent = parent_path(path)
            shape_parent = shape_file.Get(parent)
            yield_parent = yield_file.Get(parent)
            parent_shape_total, _ = _point(shape_parent, f"{templates}:{parent}")
            _, target_variance = _point(yield_parent, f"{yields}:{parent}")
            _point(shape_hist, f"{templates}:{path}")
            _point(output_hist, f"{mapped}:{path}")
            if parent_shape_total <= 0:
                raise ValueError(f"Invalid conditional-shape denominator: {templates}:{parent}")
            if (
                not _coarsens(_axes(shape_hist), _axes(shape_parent))
                or not _coarsens(_axes(output_hist), _axes(yield_parent))
                or _axes(output_hist) != _axes(shape_hist)
            ):
                raise ValueError(f"Mapped conditional axes differ: {path}")
            for index in range(shape_hist.GetNbinsX() + 2):
                shape_value = float(shape_hist.GetBinContent(index))
                expected_value = parent_yields[parent] * shape_value / parent_shape_total
                expected_variance = target_variance * abs(shape_value) / _abs_total(shape_parent)
                actual_value = float(output_hist.GetBinContent(index))
                actual_error = float(output_hist.GetBinError(index))
                if not math.isfinite(actual_error) or actual_error < 0:
                    raise ValueError(f"Invalid mapped uncertainty: {mapped}:{path}, bin={index}")
                actual_variance = actual_error * actual_error
                _close(actual_value, expected_value, f"{mapped}:{path} bin {index} SumW")
                _close(actual_variance, expected_variance, f"{mapped}:{path} bin {index} Sumw2")
                max_content_residual = max(
                    max_content_residual, abs(actual_value - expected_value)
                )
                max_variance_residual = max(
                    max_variance_residual, abs(actual_variance - expected_variance)
                )

        return {
            "parents": len(required_parents),
            "fit_histograms": len(fit_paths),
            "pTSplits_objects": len(mapped_objects),
            "max_content_residual": max_content_residual,
            "max_variance_residual": max_variance_residual,
            "zll_binning_parents": (
                len(binning["edges_by_parent"]) if binning is not None else None
            ),
        }
    finally:
        for root_file in files:
            root_file.Close()


def map_file(templates: Path, yields: Path, output: Path, *, overwrite=False, drop_regions=()):
    """Map one file; drop_regions names template regions the yield owner never produced."""
    import ROOT

    for path in (templates, yields):
        if not Path(path).is_file():
            raise FileNotFoundError(f"Mapping source missing: {path}")
    output = Path(output)
    if output.exists() and not overwrite:
        raise FileExistsError(
            f"Mapped output exists: {output}; use --force to replace it"
        )
    a, b = ROOT.TFile.Open(str(templates)), ROOT.TFile.Open(str(yields))
    if not a or a.IsZombie() or not b or b.IsZombie():
        raise ValueError(f"Cannot open mapping ROOT sources: {templates}, {yields}")
    output.parent.mkdir(parents=True, exist_ok=True)
    tmp = output.with_name("." + output.name + ".mapping-" + uuid.uuid4().hex)
    mapped = []
    parents = {}
    try:
        # The shape owner defines required conditional objects. Missing matching
        # yield parents are fatal, including exact pT/PCBT/physical tagger identity.
        all_objects = list(_keys(a))
        for key in drop_regions:
            if not any(path.startswith("pTSplits/") and key in path for path, _ in all_objects):
                raise ValueError(f"Declared drop region absent from {templates}: {key}")
        objects = [(path, obj) for path, obj in all_objects if _kept(path, drop_regions)]
        required = {
            parent_path(path)
            for path, obj in objects
            if path.startswith("pTSplits/")
            and path.rsplit("/", 1)[-1].startswith("jet1_SV_mass_pt")
        }
        target_parents = {
            parent_path(path)
            for path, obj in _keys(b)
            if path.startswith("pTSplits/")
            and path.rsplit("/", 1)[-1].startswith("jet1_SV_mass_pt")
        }
        if required != target_parents:
            raise ValueError(
                f"Mapping parent sets differ: templates-only={sorted(required - target_parents)[:4]}, yields-only={sorted(target_parents - required)[:4]}"
            )
        for parent in sorted(required):
            shape_hist, yield_hist = a.Get(parent), b.Get(parent)
            shape, sv = _point(shape_hist, f"{templates}:{parent}")
            target, tv = _point(yield_hist, f"{yields}:{parent}")
            axes = [
                tuple(
                    h.GetXaxis().GetBinLowEdge(i) for i in range(1, h.GetNbinsX() + 2)
                )
                for h in (shape_hist, yield_hist)
            ]
            if axes[0] != axes[1]:
                raise ValueError(
                    f"Mapping parent axes differ: {templates}, {yields}, {parent}"
                )
            if shape <= 0:
                if target != 0 or sv != 0 or tv != 0:
                    raise ValueError(
                        f"Invalid mapping denominator: {templates}:{parent}, template={shape}, yield={target}"
                    )
                parents[parent] = (
                    1.0,
                    1.0,
                    0.0,
                    0.0,
                )  # A proven structurally empty parent; no invented shape.
            else:
                parents[parent] = (
                    target / shape,
                    tv,
                    target,
                    tv,
                )
        out = ROOT.TFile.Open(str(tmp), "RECREATE")
        if not out or out.IsZombie():
            raise ValueError(f"Cannot create {tmp}")
        try:
            for path, obj in objects:
                if not path.startswith("pTSplits/"):
                    continue
                if path.rsplit("/", 1)[-1].startswith("jet1_SV_mass_pt"):
                    parent = parent_path(path)
                    scale, target_variance, _, _ = parents[parent]
                    child_yield, _ = _point(obj, f"{templates}:{path}")
                    parent_shape_yield, _ = _point(
                        a.Get(parent), f"{templates}:{parent}"
                    )
                    if child_yield > parent_shape_yield + max(
                        1e-10, 1e-10 * parent_shape_yield
                    ):
                        raise ValueError(
                            f"Conditional child exceeds its unsplit parent: "
                            f"{templates}:{path}, child={child_yield}, "
                            f"parent={parent_shape_yield}"
                        )
                    copy = obj.Clone()
                    copy.SetDirectory(0)
                    parent_hist = a.Get(parent)
                    axes = lambda h: tuple(
                        float(h.GetXaxis().GetBinLowEdge(index))
                        for index in range(1, h.GetNbinsX() + 2)
                    )
                    if not _coarsens(axes(obj), axes(parent_hist)):
                        raise ValueError(
                            f"Conditional child axes differ from its unsplit parent: "
                            f"{templates}:{path}"
                        )
                    if copy.GetSumw2N() == 0:
                        copy.Sumw2()
                    parent_abs = _abs_total(parent_hist)
                    for i in range(copy.GetNbinsX() + 2):
                        shape_bin = float(obj.GetBinContent(i))
                        mapped_bin = shape_bin * scale
                        # Independent per-bin MC-stat parameters are the
                        # TREx-compatible representation.  Allocate the MG
                        # parent variance by deterministic conditional yield
                        # probability; this closes to the MG parent Sumw2 for
                        # an exhaustive partition and never reads Sherpa errors.
                        variance = (
                            target_variance * abs(shape_bin) / parent_abs
                            if parent_shape_yield > 0
                            else 0.0
                        )
                        if variance < 0 or not math.isfinite(variance):
                            raise ValueError(
                                f"Invalid yield-source variance allocation: "
                                f"{templates}:{path}, bin={i}, variance={variance}"
                            )
                        copy.SetBinContent(i, mapped_bin)
                        copy.SetBinError(i, math.sqrt(variance))
                    _write(out, path, copy)
                    mapped.append(path)
                else:
                    # Non-fit projections belong to the calibration/yield source.
                    target = b.Get(path)
                    if not target:
                        raise ValueError(
                            f"Required yield object missing: {yields}:{path}"
                        )
                    _write(out, path, target)
            out.cd()
            ROOT.TObjString(
                json.dumps(
                    dict(
                        yields=str(yields),
                        templates=str(templates),
                        preserve=["flavour", "pt", "pcbt"],
                        statistics=(
                            "yield_source_parent_sumw2_allocated_by_normalized_"
                            "template_bin_yield; independent_per_bin_mcstat"
                        ),
                        **({"drop_regions": list(drop_regions)} if drop_regions else {}),
                    ),
                    sort_keys=True,
                )
            ).Write("template_mapping")
            binning = a.Get("zll_sv_binning")
            if binning:
                out.cd()
                binning.Write("zll_sv_binning", ROOT.TObject.kOverwrite)
        finally:
            out.Close()
        validation = validate_mapped_file(templates, yields, tmp)
        if not parents:
            raise ValueError("No Zll fit parents mapped")
        os.replace(tmp, output)
        return dict(
            parents=len(parents),
            histograms=len(mapped),
            output=str(output),
            validation=validation,
        )
    finally:
        a.Close()
        b.Close()
        tmp.unlink(missing_ok=True)


def run_mapping(context, topology, options):
    products = context.data.get("mappings", {})
    if options.only:
        if options.only not in products:
            raise ValueError(
                f"Unknown mapping product {options.only!r}; expected {list(products)}"
            )
        products = {options.only: products[options.only]}
    selected = [(name, p) for name, p in products.items() if p["topology"] == topology]
    if not selected:
        raise ValueError(f"No explicit mapping products configured for {topology}")
    if not options.dry_run:
        from zll_shape_binning import require_shared_zll_binning

        split_directory = context.split_output_dir("zll")
        require_shared_zll_binning(
            split_directory / name for name in context.split_files("zll")
        )
    for name, p in selected:
        contract = MappedTemplate(p["yields"], p["templates"])
        for period in p["periods"]:
            folder = context.split_output_dir(topology)
            shape = folder / f"{contract.templates}_{period}.root"
            yields = folder / f"{contract.yields}_{period}.root"
            out = folder / f"{contract.stem}_{period}.root"
            print(f"Map {name}: yields={yields}, templates={shape} -> {out}")
            if not options.dry_run:
                print(map_file(
                    shape, yields, out, overwrite=options.force,
                    drop_regions=tuple(p.get("drop_regions", ())),
                ))
