"""Map conditional templates while retaining physical parent yields.

The yield owner supplies the parent integral and its total Sumw2. The shape
owner supplies deterministic conditional bin probabilities, including score
children. Yield-source Sumw2 is distributed over those bins in proportion to
their mapped yield, so Sherpa Sumw2 never enters the published statistical
uncertainty.
"""

from __future__ import annotations
from bisect import bisect_left
import json
import math
import os
from pathlib import Path
import re
import uuid
from sample_naming import split_name
from template_mapping import MappedTemplate, STATISTICS

SV = re.compile(
    r"^(jet1_SV_mass_pt(?P<low>\d+)to(?P<high>\d+))(?P<child>.*?)_(?P<region>Zll_basic_final_(?:GN2v01_|GN2Flip_)?passPCBTWP(?:100|90|85|77|70|65)(?:_pcbt65_raw_gn2)?(?:_[bcl])?)$"
)
BLEP_SV = re.compile(
    r"^(jet_bLep_SV_mass_pt(?P<low>\d+)to(?P<high>\d+))(?P<child>.*?)_(?P<region>Electron_basic_final_HyPER_B(?:_WMax2_lt_WP90|_WAnti90)?_passPCBTWP(?:100|90|85|77|70|65)(?:_[bcl])?)$"
)
BLEP_DB = re.compile(
    r"^jet_bLep_Db_pt(?P<low>\d+)to(?P<high>\d+)_(?P<region>Electron_basic_final_HyPER_B_WMax2_lt_WP90_passPCBTWP65_Db[LMH])(?P<flavour>_[bcl])?$"
)
W_PAIR = re.compile(
    r"^jet_bLep_SV_mass_ptW1_(?P<low1>\d+)to(?P<high1>\d+)_ptW2_(?P<low2>\d+)to(?P<high2>\d+)_(?P<region>(?:Muon|ElectronW)_basic_final_HyPER_B_PCBTWP(?:100|90|85|77|70|65)_PCBTWP(?:100|90|85|77|70|65)(?:_[bcl]{2})?)$"
)
W_SCORE = re.compile(
    r"^average_SV_mass_Wjets_HyPER_ptW1_(?P<low1>\d+)to(?P<high1>\d+)_ptW2_(?P<low2>\d+)to(?P<high2>\d+)_GN2_(?:lt6|ge6)_(?P<region>(?:Muon|ElectronW)_basic_final_HyPER_B_PCBTWP(?:100|90|85|77|70|65)_PCBTWP(?:100|90|85|77|70|65)(?:_[bcl]{2})?)$"
)
HIER = re.compile(
    r"^jet1_SV_mass_pt(?P<low>\d+)to(?P<high>\d+)_(?:RAW_HIGH|RAW_LOW_C_HIGH|RAW_LOW_C_LOW)(?P<flavour>_[bcl])?$"
)
# Raw-GN2 children of the Zll 65-0 parent: produced only by earlier productions, mapped when an existing release has them.
RAW_SPLIT_REGION = re.compile(
    r"^(?P<region>Zll_basic_final_(?:GN2v01_|GN2Flip_)?passPCBTWP65)"
    r"_pcbt65_raw_gn2(?P<flavour>_[bcl])?$"
)


def parent_path(path: str, topology: str = "zll") -> str:
    name = path.rsplit("/", 1)[-1]
    if topology == "ttbar":
        match = BLEP_SV.fullmatch(name)
        if match:
            region = path.split("/", 2)[1]
            if "_mLB_" in match["child"]:
                base_region = match["region"]
                return f"pTSplits/{base_region}/{match[1]}_{base_region}"
            return f"pTSplits/{region}/{match[1]}_{region}"
        match = BLEP_DB.fullmatch(name)
        if match:
            base_region = match["region"].replace(
                f"_Db{match['region'][-1]}", ""
            ) + (match["flavour"] or "")
            return (
                f"pTSplits/{base_region}/"
                f"jet_bLep_SV_mass_pt{match['low']}to{match['high']}_{base_region}"
            )
        match = W_PAIR.fullmatch(name)
        if match:
            region = path.split("/", 2)[1]
            return f"pTSplits/{region}/{name}"
        match = W_SCORE.fullmatch(name)
        if match:
            region = match["region"]
            parent_name = (
                f"jet_bLep_SV_mass_ptW1_{match['low1']}to{match['high1']}"
                f"_ptW2_{match['low2']}to{match['high2']}_{region}"
            )
            return f"pTSplits/{region}/{parent_name}"
        raise ValueError(f"Unknown fitted ttbar histogram identity: {path}")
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


def _mapping_parent(path, topology):
    if not path.startswith("pTSplits/"):
        return None
    name = path.rsplit("/", 1)[-1]
    if topology == "zll":
        return parent_path(path) if name.startswith("jet1_SV_mass_pt") else None
    if (
        name.startswith("jet_bLep_SV_mass_pt")
        or name.startswith("jet_bLep_Db_pt")
        or name.startswith("average_SV_mass_Wjets_HyPER_ptW1_")
    ):
        try:
            return parent_path(path, topology)
        except ValueError:
            # FastFrames outputs also retain diagnostic-only bLep categories.
            # The maintained Fit routes are the exact WAnti90, mLB, raw-D_b,
            # and ordered W-pair identities handled above.
            return None
    return None


def _fit_views(objects, topology):
    """Return the flavour-resolved fit templates and the inclusive views they fully cover.

    An inclusive fit histogram (no flavour suffix) is the same physical population as its flavour components, so its
    mapped content and Sumw2 are the sums of the mapped components. Mapping it with its own inclusive parent would
    impose the template owner's flavour mixture on the yield owner and break inclusive = b + c + l. Zll flavour
    components live in <region>_<f>/ (SV) or next to the inclusive histogram (HIER3); Zll non-fit objects pass through.
    """
    exclusive, components, inclusive = {}, {}, {}
    flavour = re.compile(r"_[bcl]{1,2}$" if topology == "ttbar" else r"_[bcl]$")
    for path, obj in objects.items():
        if _mapping_parent(path, topology) is None:
            if topology != "ttbar":
                exclusive[path] = obj
            continue
        directory, name = path.rsplit("/", 1)
        suffix = flavour.search(name)
        if suffix is None:
            inclusive[path] = obj
            continue
        tag = suffix[0]
        if directory.endswith(tag):
            directory = directory.removesuffix(tag)
        elif topology == "ttbar":
            raise ValueError(f"Inconsistent ttbar mapped flavour suffix: {path}")
        exclusive[path] = obj
        components.setdefault(directory + "/" + name.removesuffix(tag), {})[tag] = path
    groups = {}
    for path in inclusive:
        expected = {"_" + f for f in "bcl"}
        if "/Muon_" in path:
            expected = {left + right for left in expected for right in "bcl"}
        found = components.get(path, {})
        if found.keys() != expected:
            raise ValueError(f"Incomplete flavour partition for {path}: missing={sorted(expected - found.keys())}")
        groups[path] = tuple(found[tag] for tag in sorted(expected))
    return exclusive, inclusive, groups


def _validate_ttbar_partitions(root_file, objects, *, check_sumw2=False):
    """Check the yield closure of the shape inputs and both moments after mapping."""
    children = {}
    for path, histogram in objects.items():
        parent = _mapping_parent(path, "ttbar")
        if parent is not None and path != parent:
            children.setdefault(parent, []).append((path, histogram))
    for path, members in children.items():
        histogram = _physical_parent(root_file, path, objects, "ttbar")
        parent = _point(histogram, f"{root_file.GetName()}:{path}", signed=True)
        moments = [_point(obj, f"{root_file.GetName()}:{child}", signed=True) for child, obj in members]
        _close(math.fsum(point[0] for point in moments), parent[0],
               f"{root_file.GetName()}:{path} conditional partition SumW")
        if check_sumw2:
            _close(math.fsum(point[1] for point in moments), parent[1],
                   f"{root_file.GetName()}:{path} conditional partition Sumw2")


def _scalar_child(path, topology):
    if topology != "ttbar":
        return False
    return path.rsplit("/", 1)[-1].startswith("jet_bLep_Db_pt")


def _physical_parent(root_file, path, objects, topology):
    """Read a physical parent, summing its exhaustive bLep mLB children if needed."""
    histogram = root_file.Get(path)
    if histogram:
        return histogram
    if topology != "ttbar" or "_passPCBTWP100" not in path:
        raise ValueError(f"Required physical parent histogram is missing: {path}")

    directory, name = path.rsplit("/", 1)
    parent_match = re.fullmatch(
        r"(?P<pt>jet_bLep_SV_mass_pt\d+to\d+)_(?P<region>Electron_basic_final_HyPER_B.*_passPCBTWP100(?:_[bcl])?)",
        name,
    )
    if not parent_match:
        raise ValueError(f"Cannot construct the PCBT100 parent from {path}")
    child_prefix = f"{parent_match['pt']}_mLB_"
    region_suffix = f"_{parent_match['region']}"
    children = [
        (child_path, obj)
        for child_path, obj in objects.items()
        if child_path.startswith(f"{directory}/")
        and child_path.rsplit("/", 1)[-1].startswith(child_prefix)
        and child_path.rsplit("/", 1)[-1].endswith(region_suffix)
    ]
    expected = {"0to60", "60to100", "100to150", "150toinf"}
    found = {
        child_path.rsplit("_mLB_", 1)[1].split("_", 1)[0]
        for child_path, _ in children
    }
    if found != expected:
        raise ValueError(
            f"Cannot construct the PCBT100 parent from mLB children at {path}: "
            f"expected={sorted(expected)}, found={sorted(found)}"
        )
    first = children[0][1]
    aggregate = first.Clone("mapped_physical_parent")
    aggregate.SetDirectory(0)
    aggregate.Reset("ICES")
    axis = _axes(first)
    for child_path, child in children:
        if child.ClassName() != first.ClassName() or _axes(child) != axis:
            raise ValueError(f"Incompatible mLB child axes while building {path}: {child_path}")
        if child.GetSumw2N() == 0 and child.GetEntries():
            raise ValueError(f"Missing Sumw2 in physical-parent child {child_path}")
        aggregate.Add(child)
    return aggregate


def _recorded_drop_regions(mapped_file):
    """Regions a mapped file declares as left out; malformed records fail later."""
    record = mapped_file.Get("template_mapping")
    if not record or record.ClassName() != "TObjString":
        return ()
    try:
        return tuple(
            json.loads(str(record.GetString().Data())).get("drop_regions", ())
        )
    except (TypeError, json.JSONDecodeError):
        return ()


def _recorded_yield_drop_regions(mapped_file):
    record = mapped_file.Get("template_mapping")
    if not record or record.ClassName() != "TObjString":
        return ()
    try:
        return tuple(
            json.loads(str(record.GetString().Data())).get("yield_drop_regions", ())
        )
    except (AttributeError, TypeError, json.JSONDecodeError):
        return ()


def _point(hist, context, *, signed=False):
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
    if not math.isfinite(total) or not math.isfinite(variance) or (total < 0 and not signed):
        raise ValueError(f"{context}: invalid histogram moments: SumW={total}, SumW2={variance}")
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
    if child_edges == parent_edges:
        return True
    return all(
        (index := bisect_left(parent_edges, edge - tol)) < len(parent_edges)
        and abs(parent_edges[index] - edge) <= tol
        for edge in child_edges
    )


def _close(actual, expected, context):
    if not math.isfinite(actual) or not math.isclose(
        actual, expected, rel_tol=1e-10, abs_tol=1e-10
    ):
        raise ValueError(
            f"Mapped value does not close: {context}, "
            f"actual={actual}, expected={expected}"
        )


def _parent_contract(topology):
    if topology == "ttbar":
        return "ttbar_blep_selection_flavour_pt_pcbt_and_ordered_wpair"
    if topology == "zll":
        return "zll_flavour_pt_pcbt"
    raise ValueError(f"Unsupported mapping topology: {topology}")


def _zll_capability_drops(yield_stem, template_stem):
    """(template, yield) histogram-name fragments to omit when only one owner has GN2Flip information
    (sample_naming.SOURCE_REGISTRY gn2flip: Powheg+Pythia8 Z+jets books the GN2v01 parents only)."""
    from sample_naming import SOURCE_REGISTRY

    unsupported = ("_GN2Flip_", "_pcbt65_raw_gn2")
    yields_flip, templates_flip = (SOURCE_REGISTRY[stem].gn2flip for stem in (yield_stem, template_stem))
    if templates_flip and not yields_flip:
        return unsupported, ()
    if yields_flip and not templates_flip:
        return (), unsupported
    return (), ()


def _retain_yield_parent(shape, sv, target, tv, fallback, context):
    """Choose once for the whole physical parent, including its children."""
    if fallback == "yields" and (
        (shape <= 0 and (target > 0 or sv > 0))
        or target < 0
        or (target == 0 and tv > 0)
    ):
        return True
    if shape <= 0 and (shape < 0 or target != 0 or sv != 0 or tv != 0):
        raise ValueError(f"Invalid mapping denominator: {context}, template={shape}, yield={target}")
    if target == 0 and tv > 0:
        raise ValueError(f"Zero-net yield parent has nonzero SumW2: {context}")
    return False


def _ttbar_compatible_views(shape_objects, yield_objects):
    if shape_objects.keys() != yield_objects.keys():
        raise ValueError(
            "ttbar conditional inventories differ: "
            f"templates-only={sorted(shape_objects.keys() - yield_objects.keys())[:5]}, "
            f"yields-only={sorted(yield_objects.keys() - shape_objects.keys())[:5]}"
        )
    for path, hist in shape_objects.items():
        reference = yield_objects[path]
        if hist.ClassName() != reference.ClassName() or _axes(hist) != _axes(reference):
            raise ValueError(f"Incompatible ttbar conditional histogram: {path}")


def validate_mapped_file(
    templates: Path,
    yields: Path,
    mapped: Path,
    *,
    topology: str = "zll",
    period: str | None = None,
    fallback: str | None = None,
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
        yield_drop_regions = _recorded_yield_drop_regions(mapped_file)
        yield_objects = {
            path: obj for path, obj in yield_objects.items()
            if _kept(path, yield_drop_regions)
        }
        shape_objects = {
            path: obj for path, obj in shape_objects.items()
            if _kept(path, drop_regions)
        }
        shape_objects, inclusive, inclusive_groups = _fit_views(shape_objects, topology)
        yield_objects, _, _ = _fit_views(yield_objects, topology)
        if topology == "ttbar":
            _ttbar_compatible_views(shape_objects, yield_objects)
        if not shape_objects:
            raise ValueError(f"No fitted pTSplits objects in template source: {templates}")
        expected_paths = shape_objects.keys() | inclusive.keys()
        if mapped_objects.keys() != expected_paths:
            raise ValueError(
                "Mapped pTSplits inventory differs from the template source: "
                f"missing={sorted(expected_paths - mapped_objects.keys())[:5]}, "
                f"extra={sorted(mapped_objects.keys() - expected_paths)[:5]}"
            )

        fit_paths = {path for path in shape_objects if _mapping_parent(path, topology)}
        required_parents = {
            _mapping_parent(path, topology) for path in fit_paths
        }
        yield_parents = {
            _mapping_parent(path, topology) for path in yield_objects
            if _mapping_parent(path, topology)
        }
        if required_parents != yield_parents:
            raise ValueError(
                "Mapped validation parent sets differ: "
                f"templates-only={sorted(required_parents - yield_parents)[:5]}, "
                f"yields-only={sorted(yield_parents - required_parents)[:5]}"
            )
        if not required_parents:
            raise ValueError(f"No fitted {topology} parents in the mapped source")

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
        if topology == "zll":
            expected_template_drop, expected_yield_drop = _zll_capability_drops(
                split_name(Path(provenance["yields"]).name)[0], split_name(Path(provenance["templates"]).name)[0])
            if tuple(drop_regions) != expected_template_drop:
                raise ValueError(f"Mapped Zll template capability filter differs in {mapped}")
            if tuple(yield_drop_regions) != expected_yield_drop:
                raise ValueError(f"Mapped Zll yield capability filter differs in {mapped}")
        if provenance.get("statistics") != STATISTICS:
            raise ValueError(f"Unexpected mapped statistical contract in {mapped}")
        representative = (
            "ttbar_nonallhad" if topology == "ttbar" else "Zll_Z_jets_Sherpa"
        )
        expected_preserve = list(
            MappedTemplate(representative, representative).preserve
        )
        if provenance.get("preserve") != expected_preserve:
            raise ValueError(f"Mapped source has an invalid physical parent contract: {mapped}")
        if provenance.get("topology", topology) != topology:
            raise ValueError(f"Mapped source topology differs in {mapped}")
        if provenance.get("parent_contract", _parent_contract(topology)) != _parent_contract(topology):
            raise ValueError(f"Mapped source parent contract differs in {mapped}")
        if period is not None and provenance.get("period", period) != period:
            raise ValueError(f"Mapped source period differs in {mapped}")

        recorded_policy = provenance.get("fallback", "strict")
        if recorded_policy not in ("strict", "yields") or (
            recorded_policy == "yields" and topology != "ttbar"
        ) or (fallback is not None and fallback != recorded_policy):
            raise ValueError(f"Mapped fallback policy differs in {mapped}: {recorded_policy!r}")
        retained = {}

        expected_top_level = {"pTSplits", "template_mapping"}
        actual_top_level = {
            str(key.GetName()) for key in mapped_file.GetListOfKeys() or ()
        }
        if actual_top_level != expected_top_level:
            raise ValueError(
                f"Mapped ROOT top-level inventory differs in {mapped}: "
                f"expected={sorted(expected_top_level)}, "
                f"actual={sorted(actual_top_level)}"
            )
        parent_yields = {}
        for parent in sorted(required_parents):
            shape_parent = _physical_parent(
                shape_file, parent, shape_objects, topology
            )
            yield_parent = _physical_parent(
                yield_file, parent, yield_objects, topology
            )
            output_parent = _physical_parent(
                mapped_file, parent, mapped_objects, topology
            )
            shape_total, shape_variance = _point(shape_parent, f"{templates}:{parent}", signed=topology == "ttbar")
            target_total, target_variance = _point(yield_parent, f"{yields}:{parent}", signed=recorded_policy == "yields")
            output_total, output_variance = _point(output_parent, f"{mapped}:{parent}", signed=recorded_policy == "yields")
            if _axes(shape_parent) != _axes(yield_parent) or _axes(output_parent) != _axes(yield_parent):
                raise ValueError(f"Mapped parent axes differ: {parent}")
            if _retain_yield_parent(
                shape_total, shape_variance, target_total, target_variance,
                recorded_policy, f"{templates}:{parent}",
            ):
                retained[parent] = [target_total, target_variance, shape_total, shape_variance]
            _close(output_total, target_total, f"{mapped}:{parent} SumW")
            _close(output_variance, target_variance, f"{mapped}:{parent} Sumw2")
            parent_yields[parent] = target_total

        if provenance.get("retained_parents", {}) != retained:
            raise ValueError(f"Mapped fallback parent provenance differs in {mapped}")

        max_content_residual = 0.0
        max_variance_residual = 0.0
        conditional_abs = {}
        for path in fit_paths:
            parent = _mapping_parent(path, topology)
            if parent != path:
                conditional_abs[parent] = conditional_abs.get(parent, 0.0) + _abs_total(
                    shape_objects[path]
                )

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

            parent = _mapping_parent(path, topology)
            shape_parent = _physical_parent(
                shape_file, parent, shape_objects, topology
            )
            yield_parent = _physical_parent(
                yield_file, parent, yield_objects, topology
            )
            parent_shape_total, _ = _point(shape_parent, f"{templates}:{parent}", signed=topology == "ttbar")
            _, target_variance = _point(yield_parent, f"{yields}:{parent}", signed=recorded_policy == "yields")
            _point(shape_hist, f"{templates}:{path}", signed=topology == "ttbar")
            _point(output_hist, f"{mapped}:{path}", signed=topology == "ttbar")
            if parent in retained:
                nominal = yield_objects[path]
                if _axes(output_hist) != _axes(nominal) or any(
                    output_hist.GetBinContent(i) != nominal.GetBinContent(i)
                    or output_hist.GetBinError(i) != nominal.GetBinError(i)
                    for i in range(nominal.GetNbinsX() + 2)
                ):
                    raise ValueError(f"Retained yield-owner histogram differs: {mapped}:{path}")
                continue
            if parent_shape_total == 0 and any(
                shape_hist.GetBinContent(i) or shape_hist.GetBinError(i)
                for i in range(shape_hist.GetNbinsX() + 2)
            ):
                raise ValueError(f"Nonzero template in structurally empty parent: {templates}:{path}")
            scalar_child = _scalar_child(path, topology)
            if not scalar_child and (
                not _coarsens(_axes(shape_hist), _axes(shape_parent))
                or not _coarsens(_axes(output_hist), _axes(yield_parent))
                or _axes(output_hist) != _axes(shape_hist)
            ):
                raise ValueError(f"Mapped conditional axes differ: {path}")
            variance_weight = (
                conditional_abs.get(parent, 0.0)
                if topology == "ttbar" and parent != path
                else _abs_total(shape_parent)
            )
            for index in range(shape_hist.GetNbinsX() + 2):
                shape_value = float(shape_hist.GetBinContent(index))
                expected_value = (
                    parent_yields[parent] * shape_value / parent_shape_total if parent_shape_total else 0.0
                )
                expected_variance = (
                    target_variance * abs(shape_value) / variance_weight
                    if variance_weight > 0
                    else 0.0
                )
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

        if topology == "ttbar":
            _validate_ttbar_partitions(
                mapped_file, {path: mapped_objects[path] for path in fit_paths}, check_sumw2=True,
            )
        for path, component_paths in inclusive_groups.items():
            histogram = mapped_objects[path]
            parts = [mapped_objects[part] for part in component_paths]
            if histogram.ClassName() != inclusive[path].ClassName() or any(
                _axes(part) != _axes(histogram) for part in parts
            ):
                raise ValueError(f"Incompatible axes or class of mapped inclusive histogram: {path}")
            for i in range(histogram.GetNbinsX() + 2):
                _close(histogram.GetBinContent(i), math.fsum(part.GetBinContent(i) for part in parts),
                       f"{mapped}:{path} bin {i} inclusive SumW")
                _close(histogram.GetBinError(i) ** 2, math.fsum(part.GetBinError(i) ** 2 for part in parts),
                       f"{mapped}:{path} bin {i} inclusive Sumw2")

        return {
            "parents": len(required_parents),
            "retained_parents": len(retained),
            "retained_sumw": math.fsum(point[0] for point in retained.values()),
            "fit_histograms": len(fit_paths),
            "pTSplits_objects": len(mapped_objects),
            "max_content_residual": max_content_residual,
            "max_variance_residual": max_variance_residual,
        }
    finally:
        for root_file in files:
            root_file.Close()


def map_file(
    templates: Path,
    yields: Path,
    output: Path,
    *,
    topology="zll",
    period="run3",
    mapping_contract: MappedTemplate | None = None,
    overwrite=False,
    drop_regions=(),
    yield_drop_regions=(),
    fallback="strict",
):
    """Map one file; drop_regions names template regions the yield owner never produced."""
    import ROOT

    if fallback not in ("strict", "yields") or (fallback == "yields" and topology != "ttbar"):
        raise ValueError("Yield-owner fallback is supported only for ttbar")
    if mapping_contract is None:
        representative = (
            "ttbar_nonallhad" if topology == "ttbar" else "Zll_Z_jets_Sherpa"
        )
        mapping_contract = MappedTemplate(representative, representative)
    if mapping_contract.topology != topology:
        raise ValueError("Mapping contract topology differs from requested topology")

    for path in (templates, yields):
        if not Path(path).is_file():
            raise FileNotFoundError(f"Mapping source missing: {path}")
    output = Path(output)
    if output.resolve() in {Path(source).resolve() for source in (templates, yields)}:
        raise ValueError(f"Mapped output must be separate from its sources: {output}")
    if (output.exists() or output.is_symlink()) and not overwrite:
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
    retained = {}
    try:
        # The shape owner defines required conditional objects. Missing matching
        # yield parents are fatal, including exact pT/PCBT/physical tagger identity.
        all_objects = list(_keys(a))
        for key in drop_regions:
            if not any(path.startswith("pTSplits/") and key in path for path, _ in all_objects):
                raise ValueError(f"Declared drop region absent from {templates}: {key}")
        all_yield_objects = list(_keys(b))
        for key in yield_drop_regions:
            if not any(path.startswith("pTSplits/") and key in path for path, _ in all_yield_objects):
                raise ValueError(f"Declared yield drop region absent from {yields}: {key}")
        objects = [(path, obj) for path, obj in all_objects if _kept(path, drop_regions)]
        shape_objects = dict(objects)
        yield_objects = {
            path: obj for path, obj in all_yield_objects
            if path.startswith("pTSplits/") and _kept(path, yield_drop_regions)
        }
        shape_objects, inclusive, inclusive_groups = _fit_views(shape_objects, topology)
        yield_objects, _, _ = _fit_views(yield_objects, topology)
        if topology == "ttbar":
            _ttbar_compatible_views(shape_objects, yield_objects)
        objects = list(shape_objects.items())
        required = {
            _mapping_parent(path, topology)
            for path, obj in objects
            if _mapping_parent(path, topology)
        }
        target_parents = {
            _mapping_parent(path, topology)
            for path in yield_objects
            if _mapping_parent(path, topology)
        }
        if required != target_parents:
            raise ValueError(
                f"Mapping parent sets differ: templates-only={sorted(required - target_parents)[:4]}, "
                f"yields-only={sorted(target_parents - required)[:4]}"
            )
        conditional_abs = {}
        for path, obj in objects:
            parent = _mapping_parent(path, topology)
            if parent and parent != path:
                conditional_abs[parent] = conditional_abs.get(parent, 0.0) + _abs_total(obj)
        for parent in sorted(required):
            shape_hist = _physical_parent(a, parent, shape_objects, topology)
            yield_hist = _physical_parent(b, parent, yield_objects, topology)
            shape, sv = _point(shape_hist, f"{templates}:{parent}", signed=topology == "ttbar")
            target, tv = _point(yield_hist, f"{yields}:{parent}", signed=fallback == "yields")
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
            if _retain_yield_parent(shape, sv, target, tv, fallback, f"{templates}:{parent}"):
                retained[parent] = [target, tv, shape, sv]
            if shape <= 0:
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
        if topology == "ttbar":
            _validate_ttbar_partitions(a, shape_objects)
            _validate_ttbar_partitions(b, yield_objects, check_sumw2=True)
        out = ROOT.TFile.Open(str(tmp), "RECREATE")
        if not out or out.IsZombie():
            raise ValueError(f"Cannot create {tmp}")
        try:
            sums, component_groups = {}, {}
            for path, components in inclusive_groups.items():
                histogram = inclusive[path].Clone()
                histogram.SetDirectory(0)
                histogram.Reset("ICES")
                if not histogram.GetSumw2N():
                    histogram.Sumw2()
                sums[path] = histogram
                component_groups.update((component, path) for component in components)
            for path, obj in objects:
                if not path.startswith("pTSplits/"):
                    continue
                parent = _mapping_parent(path, topology)
                if parent:
                    if parent in retained:
                        copy = yield_objects[path]
                    else:
                        scale, target_variance, _, _ = parents[parent]
                        child_yield, _ = _point(obj, f"{templates}:{path}", signed=topology == "ttbar")
                        parent_hist = _physical_parent(a, parent, shape_objects, topology)
                        parent_shape_yield, _ = _point(parent_hist, f"{templates}:{parent}", signed=topology == "ttbar")
                        if topology == "zll" and parent != path and child_yield > parent_shape_yield + max(
                            1e-10, 1e-10 * parent_shape_yield
                        ):
                            raise ValueError(
                                f"Conditional child exceeds its unsplit parent: "
                                f"{templates}:{path}, child={child_yield}, "
                                f"parent={parent_shape_yield}"
                            )
                        copy = obj.Clone()
                        copy.SetDirectory(0)
                        axes = lambda h: tuple(
                            float(h.GetXaxis().GetBinLowEdge(index))
                            for index in range(1, h.GetNbinsX() + 2)
                        )
                        if not _scalar_child(path, topology) and not _coarsens(axes(obj), axes(parent_hist)):
                            raise ValueError(
                                f"Conditional child axes differ from its unsplit parent: "
                                f"{templates}:{path}"
                            )
                        if copy.GetSumw2N() == 0:
                            copy.Sumw2()
                        parent_abs = (
                            conditional_abs.get(parent, 0.0)
                            if topology == "ttbar" and parent != path
                            else _abs_total(parent_hist)
                        )
                        if parent_abs <= 0 and parent_shape_yield != 0:
                            raise ValueError(
                                f"No nonzero conditional-template support for {templates}:{parent}"
                            )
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
                    if path in component_groups:
                        aggregate = sums[component_groups[path]]
                        if _axes(aggregate) != _axes(copy) or not aggregate.Add(copy):
                            raise ValueError(f"Cannot add mapped component {path} to {component_groups[path]}")
                else:
                    # Non-fit projections belong to the calibration/yield source.
                    target = b.Get(path)
                    if not target:
                        raise ValueError(
                            f"Required yield object missing: {yields}:{path}"
                        )
                    _write(out, path, target)
            for path, histogram in sums.items():
                _write(out, path, histogram)
            out.cd()
            ROOT.TObjString(
                json.dumps(
                    dict(
                        yields=str(yields),
                        templates=str(templates),
                        statistics=STATISTICS,
                        topology=topology,
                        period=period,
                        parent_contract=mapping_contract.parent_contract,
                        preserve=list(mapping_contract.preserve),
                        **(dict(fallback=fallback, retained_parents=retained)
                           if topology == "ttbar" else {}),
                        **({"drop_regions": list(drop_regions)} if drop_regions else {}),
                        **({"yield_drop_regions": list(yield_drop_regions)} if yield_drop_regions else {}),
                    ),
                    sort_keys=True,
                )
            ).Write("template_mapping")
        finally:
            out.Close()
        validation = validate_mapped_file(
            templates, yields, tmp, topology=topology, period=period, fallback=fallback
        )
        if not parents:
            raise ValueError(f"No {topology} fit parents mapped")
        if overwrite:
            os.replace(tmp, output)
        else:
            os.link(tmp, output)  # publish the validated file without replacing a concurrent output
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
    """Map conditional templates onto explicit physical yield-owner parents."""
    from sample_naming import SOURCE_REGISTRY, merged_name

    period = options.period or "run3"
    contract = MappedTemplate(options.yields, options.templates)
    for role, stem in (("Yield", options.yields), ("Template", options.templates)):
        source = SOURCE_REGISTRY[stem]
        if source.topology != topology:
            raise ValueError(f"{role} owner {stem} does not belong to {topology}")
        if period not in source.periods:
            raise ValueError(f"{role} owner {stem} has no {period} product")
    folder = context.split_output_dir(topology)
    shape = folder / merged_name(contract.templates, period)
    yields = folder / merged_name(contract.yields, period)
    out = folder / merged_name(contract.stem, period)
    missing = [str(path) for path in (shape, yields) if not path.is_file()]
    if missing:
        print("Missing owner input(s) (run make-inputs first): " + ", ".join(missing))
        if not options.dry_run:
            raise FileNotFoundError("map-templates needs both owners in splitByPt/: " + ", ".join(missing))
    # Powheg+Pythia8 Zll production has GN2v01 support only. Preserve this
    # registered source capability explicitly when the shape owner has the
    # extra Flip and raw-score parents.
    drop_regions, yield_drop_regions = (
        _zll_capability_drops(options.yields, options.templates)
        if topology == "zll"
        else ((), ())
    )
    print(
        f"Map {topology} yields={yields}, templates={shape} -> {out}"
        + (
            f"; omit unsupported template regions {drop_regions}"
            if drop_regions else ""
        )
        + (
            f"; omit unsupported yield regions {yield_drop_regions}"
            if yield_drop_regions else ""
        )
    )
    if options.dry_run:
        return
    if out.exists() or out.is_symlink():
        if options.resume:
            try:
                print(validate_mapped_file(
                    shape, yields, out, topology=topology, period=period, fallback=options.fallback
                ))
                print(f"Resume: keeping validated mapped input {out}")
                return
            except (OSError, ValueError, TypeError) as error:
                raise ValueError(f"Resume cannot reuse {out}: {error}") from error
        elif not options.force:
            raise FileExistsError(
                f"Mapped output exists: {out}; use --resume to validate/reuse it "
                "or --force to replace it"
            )
    print(map_file(
        shape, yields, out, topology=topology, period=period,
        mapping_contract=contract,
        overwrite=options.force, drop_regions=drop_regions,
        fallback=options.fallback,
        yield_drop_regions=yield_drop_regions,
    ))
