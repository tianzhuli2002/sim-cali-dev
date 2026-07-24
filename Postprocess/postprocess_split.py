from __future__ import annotations

import os
from pathlib import Path
import tempfile
from typing import Any

from postprocess_context import PostprocessContext, PtScheme


def _root_objects(ROOT, root_file, directory="", name_substrings=()):
    result = []
    current = root_file.GetDirectory(directory) if directory else root_file
    if not current:
        return result
    for key in current.GetListOfKeys() or []:
        path = f"{directory}/{key.GetName()}" if directory else key.GetName()
        class_name = key.GetClassName()
        if class_name in {"TDirectory", "TDirectoryFile"}:
            result.extend(_root_objects(ROOT, root_file, path, name_substrings))
            continue
        if name_substrings and not any(token in key.GetName() for token in name_substrings):
            continue
        obj = key.ReadObj()
        if obj.InheritsFrom("TDirectory"):
            result.extend(_root_objects(ROOT, root_file, path, name_substrings))
        elif obj.InheritsFrom("TH1") or obj.InheritsFrom("THnBase"):
            entry = {"path": path, "class": obj.ClassName()}
            if obj.InheritsFrom("TH1"):
                entry["integral"] = float(obj.Integral())
                entry["sumw2"] = (
                    float(ROOT.Postprocess.histogramSumw2(obj))
                    if obj.GetSumw2N() and hasattr(ROOT, "Postprocess")
                    else float(sum(obj.GetSumw2())) if obj.GetSumw2N() else 0.0
                )
                axis_getters = (obj.GetXaxis, obj.GetYaxis, obj.GetZaxis)
                entry["axes"] = [
                    {"axis": axis, "nbins": int(axis_getters[axis]().GetNbins()), "xmin": float(axis_getters[axis]().GetXmin()), "xmax": float(axis_getters[axis]().GetXmax())}
                    for axis in range(obj.GetDimension())
                ]
            result.append(entry)
    return result


def _float_vector(ROOT, values):
    vector = ROOT.std.vector("float")()
    for value in values:
        vector.push_back(value)
    return vector


def _split_bins(ROOT, definitions):
    result = ROOT.std.vector("SplitBin")()
    for low, high, label, include_overflow in definitions:
        item = ROOT.SplitBin()
        item.low, item.high, item.label, item.includeOverflow = low, high, label, include_overflow
        result.push_back(item)
    return result


def _run_backend(ROOT, process, topology: str, edges, filename: str) -> dict[str, int]:
    edges = _float_vector(ROOT, edges)
    statuses: dict[str, int] = {}
    if topology == "ttbar":
        statuses["w_pt"] = int(process.splitByPt(filename, "average_SV_mass_Wjets_HyPER_vs_jet_W1_HyPER_pt_vs_jet_W2_HyPER_pt", edges, True))
        statuses["blep_pt"] = int(process.splitByPt(filename, "jet_bLep_HyPER_SV_mass_vs_jet_bLep_HyPER_pt", edges, True))
        for base in (
            "jet_bLep_HyPER_SV_mass_vs_jet_bLep_HyPER_pt_vs_probe_HyPER_m_lb",
        ):
            statuses[f"secondary:{base}"] = int(process.splitByPtAndVariable(filename, base, edges, _split_bins(ROOT, ((0, 60, "0to60", False), (60, 100, "60to100", False), (100, 150, "100to150", False), (150, 200, "150toinf", True))), "mLB", "jet_bLep_SV_mass", True, ""))
        statuses["secondary:raw_gn2"] = int(process.splitByPtAndVariable(filename, "jet_bLep_HyPER_SV_mass_vs_jet_bLep_HyPER_pt_vs_probe_HyPER_GN2_b_discriminant", edges, _split_bins(ROOT, ((-99, -3, "ltm3", False), (-3, -1.34, "m3tom1p34", False))), "GN2", "jet_bLep_SV_mass", True, "Electron_basic_final_HyPER_B_passPCBTWP100"))
        for base, region in (("average_SV_mass_Wjets_HyPER_vs_jet_W1_HyPER_pt_vs_jet_W2_HyPER_pt_vs_probe_W1_HyPER_GN2", "PCBTWP65_PCBTWP"), ("average_SV_mass_Wjets_HyPER_vs_jet_W1_HyPER_pt_vs_jet_W2_HyPER_pt_vs_probe_W2_HyPER_GN2", "_PCBTWP65")):
            statuses[f"secondary:{base}"] = int(process.splitByTwoJetPtAndVariableND(filename, base, edges, _split_bins(ROOT, ((-99, 6, "lt6", False), (6, 0, "ge6", True))), "GN2", "average_SV_mass_Wjets_HyPER", True, region))
        if statuses["w_pt"] + statuses["blep_pt"] <= 0:
            raise RuntimeError(f"No required ttbar pT parent objects matched in {filename}")
    else:
        statuses["zll_pt"] = int(process.splitByPtZll(filename, "jet1_SV_mass_vs_jet1_pt_", edges, True))
        specs = (
            ("jet1_SV_mass_vs_jet1_pt_vs_jet1_GN2v01_score", ((-99, 3.5, "lt6", False), (3.5, 0, "ge6", True)), "GN2", "GN2v01_passPCBTWP65"),
            ("jet1_SV_mass_vs_jet1_pt_vs_jet1_GN2Flip_score", ((-99, 3.5, "lt6", False), (3.5, 0, "ge6", True)), "GN2Flip", "GN2Flip_passPCBTWP65"),
            ("jet1_SV_mass_vs_jet1_pt_vs_mZjet1", ((0, 150, "0to150", False), (150, 250, "150to250", False), (250, 400, "250to400", False), (400, 0, "400toinf", True)), "MZJ", "GN2v01_passPCBTWP100"),
            ("jet1_SV_mass_vs_jet1_pt_vs_mZjet1", ((0, 150, "0to150", False), (150, 250, "150to250", False), (250, 400, "250to400", False), (400, 0, "400toinf", True)), "MZJ", "GN2Flip_passPCBTWP100"),
            ("jet1_SV_mass_vs_jet1_pt_vs_jet1_GN2v01_score", ((-99, -3, "ltm3", False), (-3, -1.34, "m3tom1p34", False)), "GN2", "GN2v01_passPCBTWP100"),
            ("jet1_SV_mass_vs_jet1_pt_vs_jet1_GN2Flip_score", ((-99, -3, "ltm3", False), (-3, -1.34, "m3tom1p34", False)), "GN2Flip", "GN2Flip_passPCBTWP100"),
        )
        for base, bins, split_name, region in specs:
            statuses[f"secondary:{split_name}:{region}"] = int(process.splitByPtAndVariable(filename, base, edges, _split_bins(ROOT, bins), split_name, "jet1_SV_mass", True, region))
        if statuses["zll_pt"] <= 0:
            raise RuntimeError(f"No required Zll pT parent objects matched in {filename}")
    failed = {name: value for name, value in statuses.items() if value < 0}
    if failed:
        raise RuntimeError(f"C++ splitter failure for {filename}: {failed}")
    return statuses


def split_schemes_for(topology: str, context: PostprocessContext) -> tuple[PtScheme, ...]:
    if topology == "ttbar":
        return (context.schemes["common"],)
    if topology == "zll":
        return (context.schemes["common"], context.schemes["zll_native"])
    raise ValueError(f"Unsupported split topology {topology!r}")


def describe_split(context: PostprocessContext, topology: str) -> dict[str, Any]:
    sources = [context.merged_dir / name for name in context.sample_files(topology)]
    schemes = split_schemes_for(topology, context)
    return {
        "job": "pt-split",
        "topology": topology,
        "input_directory": str(context.merged_dir),
        "output_directory": str(context.split_dir),
        "files": [str(path) for path in sources],
        "missing_required_files": [str(path) for path in sources if not path.is_file()],
        "schemes": [
            {
                "name": scheme.name,
                "edges": list(scheme.edges),
                "intervals": [list(pair) for pair in zip(scheme.edges, scheme.edges[1:])],
                "pt_flow": {"underflow": scheme.underflow, "overflow": scheme.overflow},
            }
            for scheme in schemes
        ],
        "zll_pt_eta": (
            {
                "parent": "jet1_SV_mass_vs_jet1_pt_vs_jet1_abs_eta_",
                "eta_intervals": [[0.0, 0.8], [0.8, 1.6], [1.6, 2.5]],
                "output": "pTSplits/*/jet1_SV_mass_pt<lo>to<hi>_eta<lo>to<hi>_*",
            }
            if topology == "zll" else None
        ),
        "publication": "fresh temporary ROOT file, validation, atomic rename",
    }


def _compile_backend(ROOT):
    ROOT.gROOT.SetBatch(True)
    build_tmp = None
    if not hasattr(ROOT, "Postprocess"):
        build_tmp = tempfile.TemporaryDirectory(prefix="simcali-postprocess-aclic-")
        ROOT.gSystem.SetBuildDir(build_tmp.name, True)
        cpp = Path(__file__).parent / "PostprocessingCpp" / "Postprocessing.cpp"
        result = ROOT.gROOT.ProcessLine(f".L {cpp}+")
        if result != 0 or not hasattr(ROOT, "Postprocess"):
            if build_tmp is not None:
                build_tmp.cleanup()
            raise RuntimeError(f"ACLiC failed to compile {cpp} (code={result})")
    return build_tmp


def _finite_histograms(ROOT, output: Path) -> None:
    root_file = ROOT.TFile.Open(str(output), "READ")
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Splitter did not produce a readable temporary output: {output}")
    try:
        for entry in _root_objects(ROOT, root_file, "pTSplits"):
            obj = root_file.Get(entry["path"])
            if not obj or not obj.InheritsFrom("TH1"):
                continue
            cell = int(ROOT.Postprocess.firstNonFiniteCell(obj))
            if cell >= 0:
                raise RuntimeError(
                    f"Non-finite split content/error in {output}:{entry['path']} cell={cell}"
                )
    finally:
        root_file.Close()


def _run_scheme(ROOT, process, topology: str, scheme: PtScheme, filename: str) -> dict[str, int]:
    process.setIncludeFinalPtOverflow(scheme.overflow == "include_final")
    statuses = _run_backend(ROOT, process, topology, scheme.edges, filename)
    if topology == "zll":
        eta_edges = _float_vector(ROOT, (0.0, 0.8, 1.6, 2.5))
        eta_status = int(process.splitByPtEtaZll(
            filename,
            "jet1_SV_mass_vs_jet1_pt_vs_jet1_abs_eta_",
            _float_vector(ROOT, scheme.edges),
            eta_edges,
            True,
        ))
        statuses["pt_abs_eta"] = eta_status
        if eta_status <= 0:
            raise RuntimeError(
                f"No required Zll pT x |eta| parent objects matched in {filename} for {scheme.name}"
            )
    failed = {name: value for name, value in statuses.items() if value < 0}
    if failed:
        raise RuntimeError(f"C++ splitter failure for {filename}, scheme={scheme.name}: {failed}")
    return statuses


def _source_parent_patterns(topology: str) -> tuple[str, ...]:
    if topology == "ttbar":
        return (
            "average_SV_mass_Wjets_HyPER_vs_jet_W1_HyPER_pt_vs_jet_W2_HyPER_pt",
            "jet_bLep_HyPER_SV_mass_vs_jet_bLep_HyPER_pt",
        )
    return ("jet1_SV_mass_vs_jet1_pt_",)


def _matching_key_paths(root_file, directory: str, pattern: str) -> list[str]:
    current = root_file.GetDirectory(directory)
    if not current:
        return []
    matches = []
    for key in current.GetListOfKeys() or []:
        path = f"{directory}/{key.GetName()}"
        if key.GetClassName() in {"TDirectory", "TDirectoryFile"}:
            matches.extend(_matching_key_paths(root_file, path, pattern))
        elif pattern in key.GetName():
            matches.append(path)
    return matches


def _pt_eta_metadata(ROOT, source_file, source: Path) -> dict[str, Any]:
    pattern = "jet1_SV_mass_vs_jet1_pt_vs_jet1_abs_eta_"
    matches = _matching_key_paths(source_file, "NOSYS", pattern)
    if not matches:
        raise RuntimeError(f"Zll pT x eta source histogram is missing in {source}: {pattern}")
    representative = source_file.Get(matches[0])
    if not representative or not representative.InheritsFrom("TH3"):
        raise RuntimeError(f"Zll pT x eta source is not TH3 in {source}: {matches[0]}")

    # This production split uses positive intervals, so the source must be an
    # explicit |eta| axis.  A signed eta parent requires symmetric integration
    # and must never be treated as absolute eta merely because of its name.
    axis = representative.GetZaxis()
    title = str(axis.GetTitle())
    xmin, xmax = float(axis.GetXmin()), float(axis.GetXmax())
    title_marks_absolute = "|" in title or "abs" in title.lower()
    if xmin < 0.0 or not title_marks_absolute:
        raise RuntimeError(
            f"Zll pT x eta parent has unverified eta semantics in {source}: "
            f"axis title={title!r}, range=[{xmin}, {xmax}]; expected explicit absolute eta"
        )
    return {
        "parent_pattern": pattern,
        "axis_index": 2,
        "axis_title": title,
        "axis_range": [xmin, xmax],
        "axis_semantics": "absolute_eta",
        "selected_intervals": [[0.0, 0.8], [0.8, 1.6], [1.6, 2.5]],
        "representative_parent": matches[0],
        "matched_parent_histograms": len(matches),
    }


def run_split(context: PostprocessContext, topology: str) -> list[Path]:
    """Create the complete topology-specific split output transactionally."""
    sources = [context.merged_dir / name for name in context.sample_files(topology)]
    missing = [str(path) for path in sources if not path.is_file()]
    if missing:
        raise FileNotFoundError(
            f"pt-split {topology}: missing configured required input file(s): {missing}"
        )
    if not sources:
        raise RuntimeError(f"pt-split {topology}: zero configured input files")
    try:
        import ROOT
    except Exception as exc:
        raise RuntimeError(f"PyROOT is required to execute pT splitting: {exc}") from exc

    build_tmp = _compile_backend(ROOT)
    try:
        context.split_dir.mkdir(parents=True, exist_ok=True)
        outputs: list[Path] = []
        schemes = split_schemes_for(topology, context)
        for source in sources:
            temp_subdir = f".{context.data['paths']['split_subdir']}.tmp-{os.getpid()}-{source.stem}"
            temp_dir = context.results_dir / temp_subdir
            temp_dir.mkdir()
            temp_output = temp_dir / source.name
            try:
                process = ROOT.Postprocess(str(context.results_dir), context.data["paths"]["merged_subdir"], temp_subdir)
                for scheme in schemes:
                    _run_scheme(ROOT, process, topology, scheme, source.name)
                _finite_histograms(ROOT, temp_output)
                output_file = ROOT.TFile.Open(str(temp_output), "READ")
                objects = _root_objects(ROOT, output_file, "pTSplits")
                output_file.Close()
                if not objects:
                    raise RuntimeError(f"pt-split {topology}: zero pTSplits objects written for {source}")

                # Check each scheme independently. Zll schemes overlap, so their
                # projections must never be combined into a single closure sum.
                from validate_pt_splitting import validate_file
                for scheme in schemes:
                    checked, maximum, failures = validate_file(
                        source,
                        temp_output,
                        topology,
                        list(scheme.edges),
                        1.0e-9,
                        scheme.overflow == "include_final",
                    )
                    if checked == 0:
                        raise RuntimeError(f"pt-split {topology}: closure selected zero parent histograms for {source} ({scheme.name})")
                    if failures:
                        raise RuntimeError(f"pt-split closure failed for {source} ({scheme.name}): {failures[0]}")
                    print(
                        f"Closure passed: file={source} topology={topology} "
                        f"scheme={scheme.name} histograms={checked} "
                        f"max_relative_difference={maximum:.3e}"
                    )

                source_file = ROOT.TFile.Open(str(source), "READ")
                source_parent_counts = {
                    pattern: len(_matching_key_paths(source_file, "NOSYS", pattern))
                    for pattern in _source_parent_patterns(topology)
                }
                if not any(source_parent_counts.values()):
                    raise RuntimeError(f"No configured split parent histograms found in {source}")
                if topology == "zll":
                    _pt_eta_metadata(ROOT, source_file, source)
                source_file.Close()
                final = context.split_dir / source.name
                os.replace(temp_output, final)
                outputs.append(final)
            finally:
                for child in temp_dir.iterdir() if temp_dir.exists() else ():
                    child.unlink()
                if temp_dir.exists():
                    temp_dir.rmdir()
        return outputs
    finally:
        if build_tmp is not None:
            build_tmp.cleanup()
