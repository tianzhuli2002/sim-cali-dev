"""Exact experimental tagged-mLB projections, with parent and SumW2 closure.

The final [150,inf) category includes overflow. Negative/invalid mLB underflow
must be empty; it is never silently removed. SV flow categories remain intact.
"""
import math

from projection_core import (_read_parent, _reset, _value, _range, _write_histogram,
                             _snapshot, _assert_equal, _sum_snapshots)
from ttbar_projection import (_ttbar_electron_reduced_parent, _set_electron_selection_range,
                              PCBT_RANK, MLB_BINS, ZLL_FLAVOURS)
from selection_catalogue import require_selection


def project_tagged_mlb(source, output, is_data, selections, settings, *, write=False):
    if not settings:
        return {"closure_checks": 0, "components": []}
    region = "ElectronCalibrationParent" if is_data else "ElectronCalibrationTruthParent"
    variables = ("jet_bLep_HyPER_SV_mass", "jet_bLep_HyPER_pt",
                 "jet_bLep_HyPER_GN2_quantile", "max_W_HyPER_GN2_WP_rank",
                 "probe_HyPER_m_lb") + (() if is_data else ("jet_bLep_HyPER_fit_flavour",))
    parent = _read_parent(source, region, variables)
    records = []
    flavours = ((None, None),) if is_data else ((None, None), *tuple(enumerate(ZLL_FLAVOURS)))
    try:
        for low, high in settings["pt_bins"]:
            reduced, axes = _ttbar_electron_reduced_parent(parent, low, high, is_data)
            try:
                for token in selections:
                    selection = require_selection(token, fit_approved=True)
                    root_region = selection.root_region
                    for wp in settings["parents"]:
                        for code, flavour in flavours:
                            _reset(reduced)
                            _set_electron_selection_range(reduced, selection, axes["selection"])
                            _value(reduced.GetAxis(axes["rank"]), PCBT_RANK[str(wp)])
                            if code is not None:
                                _value(reduced.GetAxis(axes["flavour"]), code)
                            baseline = reduced.Projection(axes["sv"])
                            baseline.SetDirectory(0)
                            expected = _snapshot(baseline)
                            parts = []
                            suffix = "" if flavour is None else f"_{flavour}"
                            child = f"{root_region}_passPCBTWP{wp}{suffix}"
                            for mlb_low, mlb_high, label in MLB_BINS:
                                _range(reduced.GetAxis(axes["mlb"]), mlb_low, mlb_high)
                                projected = reduced.Projection(axes["sv"])
                                name = f"jet_bLep_SV_mass_pt{low:g}to{high:g}_mLB_{label}_{child}"
                                projected.SetDirectory(0)
                                projected_snapshot = _snapshot(projected)
                                if write:
                                    _write_histogram(output, "pTSplits", child, name, projected)
                                actual = output.Get(f"pTSplits/{child}/{name}")
                                if not actual or not actual.InheritsFrom("TH1D"):
                                    raise RuntimeError(f"Missing/wrong tagged-mLB histogram {output.GetName()}:pTSplits/{child}/{name}")
                                actual_snapshot = _snapshot(actual)
                                if any(not math.isfinite(v) for snapshot in (projected_snapshot, actual_snapshot) for vector in snapshot for v in vector):
                                    raise RuntimeError(f"Non-finite tagged-mLB contents/errors: {child}/{name}")
                                _assert_equal(projected_snapshot, actual_snapshot, f"Tagged mLB exact projection {child}/{name}")
                                parts.append(_snapshot(actual))
                                records.append({"selection": token, "wp": str(wp), "pt": [low, high],
                                                "flavour": flavour, "category": label,
                                                "yield_with_sv_flows": actual.Integral(0, actual.GetNbinsX()+1),
                                                "sumw2_with_sv_flows": sum(actual.GetBinError(i)**2 for i in range(actual.GetNbinsX()+2))})
                                if not write:
                                    projected.Delete()
                            _assert_equal(expected, _sum_snapshots(parts),
                                          f"Tagged mLB exhaustive partition {child} pT={low}-{high}; check invalid mLB underflow")
                            baseline.Delete()
            finally:
                reduced.Delete()
    finally:
        parent.Delete()
    return {"closure_checks": len(records), "components": records}
