"""Selection-level Data/MC controls and process yields of the calibration populations (input diagnostics, kind
controls).

FastFrames books control histograms with exactly the selection of each calibration parent (same event integral):

    blep     ElectronCalibrationControlDiagnosticsReco   electron parent selection, before the A90 W-jet veto
    wprobe   MuonCalibrationControlDiagnostics           muon parent selection
    zll      ZllCalibrationControlDiagnostics            Z+jets selection

They carry no truth-flavour, PCBT or W-tag axis: they are drawn against the nominal MC stacked by physics process
(the fit's nominal sample, or the yield owner of a mapped one, and the fit backgrounds) with the MC statistical band;
no fitted correction applies. Continuous controls fold under/overflow into the outer bins; categorical ones must have
none, except an integer overflow drawn as the last bin "≥N". <population>/yields.csv gives the process yields of the
parent selection (once-per-event controls) and, when the split fit inputs exist, of the fitted regions (every model
route, fit range). The ttbar samples are inclusive non-all-hadronic: single- and dileptonic ttbar are not separated.
"""
from __future__ import annotations

import csv
from contextlib import ExitStack
from pathlib import Path

import numpy as np

from sample_naming import SOURCE_REGISTRY
from . import distribution_style as st
from . import scientific_style as ss
from .distribution_render import Distribution, save_comparison, write_numbers
from .distributions import GENERATOR, generator_label, open_root

PT, MET = r"$p_{\mathrm{T}}$", r"$E_{\mathrm{T}}^{\mathrm{miss}}$ [GeV]"
# population: (topology, FastFrames region, histogram prefix, parent-selection note)
POPULATIONS = {
    "blep": ("ttbar", "ElectronCalibrationControlDiagnosticsReco", "", "electron parent selection, before W-jet veto"),
    "wprobe": ("ttbar", "MuonCalibrationControlDiagnostics", "", "muon parent selection"),
    "zll": ("zll", "ZllCalibrationControlDiagnostics", "zll_control_", "dilepton selection"),
}
# Once-per-event controls: the first gives the event yield, the others must have the same integral (with flow).
# The W1/W2 controls are per jet and never count events.
EVENT_CONTROLS = {"blep": ("n_jets", "el1_pt", "el1_eta", "bHad_pt"), "wprobe": ("n_jets", "mu1_pt", "hyper_mult3"),
                  "zll": ("njets", "mll", "lepton1_pt", "probe_abs_eta")}
FITTED_UNIT = {"blep": "events", "wprobe": "events (W pairs)", "zll": "events"}
# (histogram, axis label, log y, kind): x continuous, mev continuous booked in MeV (drawn in GeV), int integer, sv SV
# mass in MeV with No SV below 0, rank PCBT interval 1-6, state encoded W-pair SV mass. Up to the 2026-12 productions
# `met` was filled in MeV on a 0-500 axis (all overflow): a control without in-range entries is skipped, not drawn.
VARIABLES = {
    "blep": [("el1_pt", f"Electron {PT} [GeV]", True, "x"), ("el1_eta", r"Electron $\eta$", False, "x"),
             ("met", MET, True, "mev"), ("transverse_mass", r"$m_{\mathrm{T}}^{W}$ [GeV]", True, "x"),
             ("n_jets", "Number of jets", True, "int"), ("bLep_pt", f"Probe-jet {PT} [GeV]", True, "x"),
             ("bLep_eta", r"Probe-jet $\eta$", False, "x"), ("bHad_pt", f"Hadronic-top b-jet {PT} [GeV]", True, "x"),
             ("bHad_eta", r"Hadronic-top b-jet $\eta$", False, "x"), ("m_lb", r"$m_{\ell b}$ [GeV]", True, "x"),
             ("bLep_sv_mass", r"Probe-jet $m_{\mathrm{SV}}$ [GeV]", True, "sv"),
             ("bHad_gn2", r"Hadronic-top b-jet $D_b$", True, "x"), ("max_w_gn2", r"Larger W-jet $D_b$", True, "x"),
             ("min_w_gn2", r"Smaller W-jet $D_b$", True, "x")],
    "wprobe": [("mu1_pt", f"Muon {PT} [GeV]", True, "x"), ("mu1_eta", r"Muon $\eta$", False, "x"),
               ("met", MET, True, "mev"), ("transverse_mass", r"$m_{\mathrm{T}}^{W}$ [GeV]", True, "x"),
               ("n_jets", "Number of jets", True, "int"), ("w1_pt", f"W1 {PT} [GeV]", True, "x"),
               ("w2_pt", f"W2 {PT} [GeV]", True, "x"), ("hyper_mult3", "HyPER mult3 score", True, "x"),
               ("w1_pcbt_rank", "W1 PCBT interval", True, "rank"), ("w2_pcbt_rank", "W2 PCBT interval", True, "rank"),
               ("encoded_sv_mass", "SV state of the two W jets", True, "state")],
    "zll": [("mll", r"$m_{\ell\ell}$ [GeV]", False, "x"), ("zpt", f"{PT}" + r"$^{Z}$ [GeV]", True, "x"),
            ("lepton1_pt", f"Leading-lepton {PT} [GeV]", True, "x"),
            ("lepton2_pt", f"Subleading-lepton {PT} [GeV]", True, "x"),
            ("lepton1_eta", r"Leading-lepton $\eta$", False, "x"),
            ("lepton2_eta", r"Subleading-lepton $\eta$", False, "x"), ("njets", "Number of jets", True, "int"),
            ("probe_pt", f"Probe-jet {PT} [GeV]", True, "x"), ("probe_abs_eta", r"Probe-jet $|\eta|$", False, "x"),
            ("probe_sv_mass", r"Probe-jet $m_{\mathrm{SV}}$ [GeV]", True, "sv"),
            ("pcbt_rank", "Probe-jet GN2Flip PCBT interval", True, "rank")],
}
GN2FLIP_ONLY = {"pcbt_rank"}          # the Z+jets rank control is booked from the GN2Flip quantile
RANK = dict(enumerate(("100", "90", "85", "77", "70", "65"), start=1))   # GN2 continuous quantile -> PCBT interval
# encoded W-pair SV mass (MeV): No SV -1000; both jets with an SV: mean mass; one SV: 10 GeV + mass (W1), 20 GeV + mass (W2)
SV_STATES = (("No SV", -1000.0, 0.0), ("Both SVs", 0.0, 10000.0), ("W1 SV only", 10000.0, 20000.0),
             ("W2 SV only", 20000.0, 30000.0))
# Physics process of the fit backgrounds (sample_naming.SOURCE_REGISTRY stems); the nominal is the main process.
BACKGROUND_PROCESS = {"W_jets_Sherpa": "W_jets", "Z_jets_Sherpa": "Z_jets", "single_top": "single_top",
                      "diboson": "diboson", "Zll_VBS": "VBS", "Zll_W_jets_Sherpa": "W_jets", "Zll_ttbar": "ttbar",
                      "Zll_single_top": "single_top", "Zll_WW": "diboson", "Zll_WZ": "diboson", "Zll_ZZ": "diboson"}
MAIN_PROCESS = {"ttbar": "ttbar", "zll": "Z_jets"}


def _read(handle, path):
    """(sumw, sumw2, edges) of one TH1, flow bins included (index 0 and -1)."""
    h = handle.Get(path)
    if not h or not h.InheritsFrom("TH1") or h.GetDimension() != 1:
        raise FileNotFoundError(f"{handle.GetName()}: no one-dimensional histogram {path}")
    n = h.GetNbinsX()
    values = np.array([h.GetBinContent(i) for i in range(n + 2)])
    variances = np.array([h.GetBinError(i) ** 2 for i in range(n + 2)])
    return values, variances, np.array([h.GetXaxis().GetBinLowEdge(i) for i in range(1, n + 2)])


def _sum(reads, what):
    """Sum of (sumw, sumw2, edges) reads with identical axes."""
    edges = reads[0][2]
    if any(not np.array_equal(r[2], edges) for r in reads):
        raise ValueError(f"{what}: inputs with different binning: {[list(r[2]) for r in reads]}")
    return sum(r[0] for r in reads), sum(r[1] for r in reads), edges


def _display(hist, kind, overflow):
    """Displayed (contents, variances) and Distribution axis arguments; categorical flow is never folded blindly.
    overflow: whether any input of the figure has overflow (an integer last bin is then "≥N")."""
    values, variances, edges = hist
    if kind == "state":
        inside = [np.r_[False, (edges[:-1] >= lo) & (edges[1:] <= hi), False] for _, lo, hi in SV_STATES]
        if not np.isclose(sum(values[m].sum() for m in inside), values.sum(), rtol=1e-9, atol=1e-9):
            raise ValueError("encoded W-pair SV content outside the four SV states")
        return tuple(np.array([x[m].sum() for m in inside]) for x in (values, variances)), {
            "labels": [s[0] for s in SV_STATES]}
    v, w = values[1:-1].copy(), variances[1:-1].copy()
    if kind in ("x", "mev"):
        v[[0, -1]] += values[[0, -1]]
        w[[0, -1]] += variances[[0, -1]]
        return (v, w), {"edges": edges / 1000 if kind == "mev" else edges}
    if values[0] or (values[-1] and kind != "int"):
        raise ValueError(f"categorical control ({kind}) with under/overflow {values[0]:g}, {values[-1]:g}")
    v[-1] += values[-1]                        # integer overflow: last bin "≥N"
    w[-1] += variances[-1]
    if kind == "sv":
        if edges[0] >= 0 or edges[1] != 0:
            raise ValueError(f"SV-mass control needs a No SV bin below 0, got edges {edges[:3]}")
        return (v, w), {"labels": ["No SV"] + [f"{a / 1000:g}–{b / 1000:g}" for a, b in zip(edges[1:-1], edges[2:])]}
    integers = np.ceil(edges[:-1]).astype(int)     # the one integer inside each [low, high) bin
    if np.any(integers >= edges[1:]) or np.any(integers + 1 < edges[1:]):
        raise ValueError(f"integer control with bins not holding exactly one integer: {edges}")
    if kind == "int":
        return (v, w), {"labels": [str(i) for i in integers[:-1]] + [("≥" if overflow else "") + str(integers[-1])]}
    # rank -1 (jet index missing) is reported in the note by run(), not drawn; any other value outside 1-6 is an error
    keep = np.isin(integers, list(RANK))
    if np.any(v[~keep & (integers != -1)]):
        raise ValueError(f"PCBT-rank control with content outside ranks -1, 1-6: {v[~keep]}")
    return (v[keep], w[keep]), {"labels": [ss.PCBT_TEXT[RANK[i]] for i in integers[keep]]}


def processes(settings, sources, topology, nominal):
    """{process: (run-tagged stems, generator)} of the prediction with `nominal` (a stem) as the main process."""
    out = {}
    for stem in (nominal, *sources.backgrounds):
        process = MAIN_PROCESS[topology] if stem == nominal else BACKGROUND_PROCESS[stem]
        generator = (generator_label(sources) if stem == sources.nominal else GENERATOR[stem]) if stem == nominal \
            else SOURCE_REGISTRY[stem].generator
        stems, generators = out.get(process, ((), ()))
        out[process] = (stems + (settings.stem(stem),), generators + (generator,) * (generator not in generators))
    return {p: (s, " + ".join(g)) for p, (s, g) in out.items()}


def fitted_yields(settings, family, observed=False, stems=None):
    """{stem: (sumw, sumw2)} in the fitted regions of one population: every MC (or observed) route of the model in
    its fit range, read from the split fit inputs; `stems` replaces the files of the routes (e.g. a component)."""
    from config_tools.model import build_model

    out = {}
    with ExitStack() as stack:
        handles = {}
        for sample in build_model(settings).samples:
            if sample.region.family != family or bool(sample.probes) == observed:
                continue
            lo, hi = sample.region.binning[0], sample.region.binning[-1]
            for stem in stems or sample.files:
                if stem not in handles:
                    handles[stem] = open_root(stack, Path(settings.split_dir) / f"{stem}.root")
                for path in sample.histograms:
                    values, variances, edges = _read(handles[stem], path)
                    if lo not in edges or hi not in edges:
                        raise ValueError(f"{stem}:{path}: fit range {lo}..{hi} not on the axis {list(edges)}")
                    fit = slice(list(edges).index(lo) + 1, list(edges).index(hi) + 1)
                    sumw, sumw2 = out.get(stem, (0.0, 0.0))
                    out[stem] = (sumw + values[fit].sum(), sumw2 + variances[fit].sum())
    return out


def _rows(family, stage, unit, procs, counts, observed, data_label, source):
    """Yield-table rows: processes by decreasing yield, the prediction, the observation ({stem: (sumw, sumw2)})."""
    total = {p: np.sum([counts[s] for s in stems], axis=0) for p, (stems, _) in procs.items()}
    prediction = np.sum(list(total.values()), axis=0)
    rows = [[family, stage, unit, p, procs[p][1], *total[p], total[p][0] / prediction[0], source(procs[p][0])]
            for p in sorted(total, key=lambda p: -total[p][0])]
    rows.append([family, stage, unit, "prediction", "", *prediction, 1.0, ""])
    return rows + [[family, stage, unit, data_label, "", *np.sum(list(observed.values()), axis=0), "",
                    source(tuple(observed))]]


def run(settings, all_dir: Path, output: Path, families, formats, variables=None):
    """Write the control figures, their numbers and the process yields of the selected populations (`variables`:
    only these control histograms; the yields table is always written)."""
    for family in families:
        topology, region, prefix, note = POPULATIONS[family]
        sources = settings.ttbar if topology == "ttbar" else settings.zll
        if sources is None:
            continue
        procs = processes(settings, sources, topology, sources.yield_owner("nominal"))
        pseudo = settings.fit_target != "data"
        observed_stem = sources.yield_owner("alternative") if pseudo else sources.data
        observed = [settings.stem(s) for s in (observed_stem, *(sources.backgrounds if pseudo else ()))]
        data_label = "Pseudo-data" if pseudo else "Data"
        main = MAIN_PROCESS[topology]
        title = (f"{ss.POPULATION[family]} · {note}\n{st.class_style('process:' + main)['label']}: {procs[main][1]}"
                 + (f" (fit: {generator_label(sources)})" if sources.mapped_nominal else "")
                 + (f" · pseudo-data: {GENERATOR[observed_stem]}" if pseudo else ""))
        out, rows, cache = Path(output) / family, [], {}
        path = lambda name: f"NOSYS/{region}/{prefix}{name}_{region}"
        with ExitStack() as stack:
            handles = {s: open_root(stack, Path(all_dir) / f"{s}.root")
                       for s in {*observed, *(s for stems, _ in procs.values() for s in stems)}}
            read = lambda s, name: cache.get((s, name)) or cache.setdefault((s, name), _read(handles[s], path(name)))
            events = {}
            for s in handles:
                sums = [read(s, name)[0].sum() for name in EVENT_CONTROLS[family]]
                if not np.allclose(sums, sums[0], rtol=1e-9, atol=1e-9):
                    raise ValueError(f"{s}: once-per-event controls {EVENT_CONTROLS[family]} integrate to {sums}")
                events[s] = read(s, EVENT_CONTROLS[family][0])[0].sum(), read(s, EVENT_CONTROLS[family][0])[1].sum()
            rows += _rows(family, "parent", "events", procs, events, {s: events[s] for s in observed}, data_label.lower(),
                          lambda stems: " + ".join(f"{s}:{path(EVENT_CONTROLS[family][0])}" for s in stems))
            for variable, xlabel, log, kind in VARIABLES[family]:
                if variable in GN2FLIP_ONLY and settings.tagger != "GN2Flip" or variables and variable not in variables:
                    continue
                hists = {p: _sum([read(s, variable) for s in stems], f"{variable} {p}") for p, (stems, _) in procs.items()}
                data = _sum([read(s, variable) for s in observed], f"{variable} {data_label}")
                every = [*hists.values(), data]
                _sum(every, variable)
                if kind in ("x", "mev") and not any(h[0][1:-1].any() for h in every):
                    print(f"controls: {family}/{variable} skipped: all entries outside the booked axis "
                          f"{data[2][0]:g}..{data[2][-1]:g} (MET in MeV on a GeV axis before the 2026-12 booking fix)")
                    continue
                overflow = any(h[0][-1] for h in every)
                shown = {p: _display(h, kind, overflow) for p, h in hists.items()}
                # stack: backgrounds by yield (smallest at the bottom), the population's main process on top
                order = sorted(shown, key=lambda p: (p == main, shown[p][0][0].sum()))
                parts = {f"process:{p}": shown[p][0][0] for p in order}
                (n, n_var), axis = _display(data, kind, overflow)
                folded = kind in ("x", "mev") and any(h[0][[0, -1]].any() for h in every)
                missing = [h[0][1:-1][np.ceil(h[2][:-1]) == -1].sum() if kind == "rank" else 0 for h in every]
                extra = (f"\nnot drawn, no jet (rank −1): {data_label.lower()} {missing[-1]:.3g}, MC {sum(missing[:-1]):.2g}"
                         if any(missing) else "")
                band = np.sqrt(sum(s[0][1] for s in shown.values()))
                if kind in ("x", "mev", "int"):           # drop the empty outer bins of the booked axis
                    nonempty = np.flatnonzero(n + sum(np.abs(v) for v in parts.values()))
                    keep = slice(nonempty[0], nonempty[-1] + 1)
                    parts, n, n_var, band = {k: v[keep] for k, v in parts.items()}, n[keep], n_var[keep], band[keep]
                    axis = {k: (v[keep.start:keep.stop + 1] if k == "edges" else v[keep]) for k, v in axis.items()}
                d = Distribution(sum(parts.values()), parts, data=n, band=band, band_label="MC stat. unc.",
                                 data_label=data_label, data_err=np.sqrt(n_var) if pseudo else None, **axis)
                note = title + ("\nunder/overflow in the outer bins" if folded else "") + extra
                save_comparison(d, note, xlabel, out / variable, f"{data_label} / MC", formats, log=log)
                write_numbers(out / "numbers" / f"{variable}.csv", {"nominal": d},
                              dict(kind="comparison", note=note, xlabel=xlabel, ratio_label=f"{data_label} / MC",
                                   unit=d.unit, data_label=data_label, band_label=d.band_label, log=log))
        if Path(settings.split_dir).is_dir():
            fit_procs = processes(settings, sources, topology, sources.nominal)
            rows += _rows(family, "fitted", FITTED_UNIT[family], fit_procs, fitted_yields(settings, family),
                          fitted_yields(settings, family, observed=True), data_label.lower(),
                          lambda stems: f"{settings.split_dir}/{{{','.join(stems)}}}.root: fitted {family} routes")
        else:
            print(f"controls: {settings.split_dir} not found: no fitted-region yields for {family}")
        out.mkdir(parents=True, exist_ok=True)
        with (out / "yields.csv").open("w", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(["population", "selection_stage", "counting_unit", "process", "generator",
                             "weighted_yield", "sumw2", "fraction", "source"])
            writer.writerows([[repr(float(x)) if isinstance(x, (float, np.floating)) else x for x in r] for r in rows])
        print(f"controls: {family} -> {out}")
