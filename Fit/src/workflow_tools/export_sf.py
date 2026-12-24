"""`exportsf`: the fitted SFs with an external generator-modelling systematic, in the CDI text format.

The fit is read, not changed. [systematics] generator_modelling is a CSV `sf,component,shift` of signed relative SF
shifts (0.05 = +5 %) for every tagged SF (flavours b, c, l; PCBT 90, 85, 77, 70, 65; every [binning] pt bin) and every
component. Written under <trex output>/exportsf/:

  <flavour>_<fit name>.txt           CDI text format that config_tools.cdi.cdi_records parses: central_value(SF, stat%)
                                     and one sys(<component>, <signed %>) per component (usys for names ending in
                                     _MCstat or _stat: uncorrelated per bin), for the exclusive intervals
                                     and the derived 100-90 AntiSF
  <fit name>_uncertainties.csv       SF, stat, signed absolute component shifts and total per (flavour, PCBT, pT)
  <fit name>_covariance.csv          C_tot = C_stat + sum_c v_c v_c^T of the tagged SFs, v_c,k = SF_k shift_c,k

The 100-90 AntiSF stat is the fit-covariance propagation of plotsf (fitted_antisf). Its shift for a correlated component is
exact: the AntiSF re-evaluated with every tagged SF of the flavour and pT multiplied by (1 + shift), minus the nominal AntiSF,
relative to the nominal; for an uncorrelated component it is the quadrature of the single-bin re-evaluations. A component is fully correlated across SFs; components are independent.
"""

from __future__ import annotations

import argparse
import csv
import math
import os
from pathlib import Path

import numpy as np

from config_tools import fit_paths, settings as settings_module
from config_tools.cdi import _PCBT_DESCRIPTOR
from config_tools.efficiency import efficiencies, sf_name, sf_parameter
from config_tools.settings import FLAVOURS, TAGGED, UNTAGGED
from messages import info
from plot_tools.sf_result_lookup import fit_result, fitted_antisf, resolve_sf_point

ANALYSIS = {"b": "simultaneous_ttbar_Zll,bottom", "c": "simultaneous_ttbar_Zll,charm",
            "l": "simultaneous_ttbar_Zll,light"}   # this simultaneous b/c/light calibration, not the official single-flavour methods
ETA = "0<abseta<2.5"
FORBIDDEN_IN_COMPONENT = set(",()%\n\r")      # the CDI sys(...) syntax of cdi_records
UNCORRELATED_SUFFIXES = ("_MCstat", "_stat")    # components written as usys(...): independent per bin (e.g. MC statistics)


def uncorrelated(component) -> bool:
    return component.endswith(UNCORRELATED_SUFFIXES)


def read_generator_table(path, expected_sfs) -> tuple[list[str], dict]:
    """Read and validate the generator-modelling CSV: returns (components, {(sf, component): shift})."""
    path = str(path)
    if not os.path.isfile(path):
        raise FileNotFoundError(f"generator-modelling table not found: {path}")
    expected = set(expected_sfs)
    shifts, first_row = {}, {}
    with open(path, newline="") as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames is None or set(reader.fieldnames) != {"sf", "component", "shift"} \
                or len(reader.fieldnames) != 3:
            raise ValueError(f"{path}: columns must be exactly sf,component,shift; found {reader.fieldnames}")
        for row in reader:
            where = f"{path}, row {reader.line_num}"
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"{where}: wrong number of fields: {row}")
            sf, component, text = row["sf"], row["component"], row["shift"]
            who = f"SF {sf!r}, component {component!r}"
            if sf not in expected:
                raise ValueError(f"{where}, {who}: not a tagged SF of this fit (flavours b,c,l; PCBT "
                                 f"{','.join(TAGGED)}; every [binning] pt bin), e.g. {sorted(expected)[0]}")
            if not component or component != component.strip() or FORBIDDEN_IN_COMPONENT & set(component):
                raise ValueError(f"{where}, {who}: component names must be non-empty, without surrounding blanks "
                                 f"or any of , ( ) % (the CDI sys(...) syntax)")
            try:
                shift = float(text)
            except ValueError:
                raise ValueError(f"{where}, {who}: shift {text!r} is not a number") from None
            if not math.isfinite(shift):
                raise ValueError(f"{where}, {who}: non-finite shift {text!r}")
            if shift <= -1.0:
                raise ValueError(f"{where}, {who}: shift {shift} <= -1 would make the shifted SF non-positive")
            if (sf, component) in shifts:
                raise ValueError(f"{where}, {who}: duplicate of row {first_row[(sf, component)]}")
            shifts[(sf, component)] = shift
            first_row[(sf, component)] = reader.line_num
    components = sorted({component for _, component in shifts})
    if not components:
        raise ValueError(f"{path}: no rows")
    for component in components:
        missing = sorted(expected - {sf for sf, c in shifts if c == component})
        if missing:
            raise ValueError(f"{path}: component {component!r} has no row for {len(missing)} tagged SF(s), first "
                             f"{missing[0]!r}; every tagged SF needs a row for every component (write an explicit 0)")
    return components, shifts


def antisf_component_shift(antisf, sf_values, deltas) -> float:
    """Relative shift of the AntiSF when every tagged SF (keyed by interval) is multiplied by (1 + delta): the exact
    re-evaluation minus the nominal, relative to the nominal."""
    zero = {k: 0.0 for k in TAGGED}
    nominal = antisf.evaluate(sf_values, sf_errors=zero)[0]
    if nominal == 0:
        raise RuntimeError(f"zero nominal AntiSF ({antisf.flavour}, pT {antisf.pt}): relative shift undefined")
    shifted = antisf.evaluate({k: sf_values[k] * (1 + deltas[k]) for k in TAGGED}, sf_errors=zero)[0]
    return (shifted - nominal) / nominal


def total_covariance(stat_covariance, sf_values, component_shifts) -> np.ndarray:
    """C_tot = C_stat + sum_c v_c v_c^T with v_c,k = SF_k delta_c,k for correlated components, and + diag(v_c^2) for
    uncorrelated ones (names ending in UNCORRELATED_SUFFIXES).  component_shifts: component -> deltas (rows: SFs)."""
    total = np.array(stat_covariance, dtype=float)
    for component, deltas in component_shifts.items():
        v = np.asarray(sf_values, dtype=float) * np.asarray(deltas, dtype=float)
        total += np.diag(v * v) if uncorrelated(component) else np.outer(v, v)
    return total


def _percent(value) -> str:
    return f"{100.0 * value:.12g}%"


def write_cdi(path, flavour, tagger, rows, components) -> None:
    """One flavour, rows = dicts pcbt, pt, sf, stat (absolute), shifts (component -> relative)."""
    lines = [f"Analysis({ANALYSIS[flavour]},{tagger},Continuous,AntiKt4EMPFlowJets){{", ""]
    for row in rows:
        if not (math.isfinite(row["sf"]) and row["sf"] > 0 and math.isfinite(row["stat"]) and row["stat"] >= 0):
            raise RuntimeError(f"{flavour}-jet PCBT {row['pcbt']} pT {row['pt']}: SF {row['sf']}, stat {row['stat']} "
                               "cannot be written (the CDI uncertainties are percentages of a positive SF)")
        lines.append(f"    bin({row['pt'][0]}<pt<{row['pt'][1]},{ETA},{_PCBT_DESCRIPTOR[row['pcbt']]})")
        lines.append("    {")
        lines.append(f"        central_value({row['sf']:.12g},{100.0 * row['stat'] / row['sf']:.12g})")
        lines += [f"        {'usys' if uncorrelated(c) else 'sys'}({c},{_percent(row['shifts'][c])})" for c in components]
        lines += ["    }", ""]
    lines.append("}")
    Path(path).write_text("\n".join(lines) + "\n")


def write_uncertainties(path, rows, components) -> None:
    with open(path, "w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["flavour", "pcbt", "pt_low", "pt_high", "sf", "stat", *components, "total"])
        for row in rows:
            absolute = [row["sf"] * row["shifts"][c] for c in components]
            total = math.sqrt(row["stat"] ** 2 + sum(a * a for a in absolute))
            writer.writerow([row["flavour"], row["pcbt"], row["pt"][0], row["pt"][1], repr(row["sf"]),
                             repr(row["stat"]), *(repr(a) for a in absolute), repr(total)])


def write_covariance(path, names, matrix) -> None:
    with open(path, "w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["", *names])
        for name, line in zip(names, matrix):
            writer.writerow([name, *(repr(float(v)) for v in line)])


def collect(args, shifts, components):
    """All (flavour, pcbt incl. 100, pT) rows with SF, stat and relative component shifts, and the covariance inputs
    of the tagged SFs (names, values, stat covariance, component deltas)."""
    result = fit_result(args)
    fit_file = str(fit_paths.resolve_fit_result_file(args))
    rows = []
    names, values, parameters = [], [], []
    deltas = {c: [] for c in components}
    for flavour in FLAVOURS:
        for pt in args.pt_bins:
            point = {}
            for pcbt in TAGGED:
                name = sf_name(flavour, pcbt, pt)
                value, error = resolve_sf_point(args, flavour, pcbt, pt[0], pt[1], name, fit_file,
                                                fit_name=args.fit_name)
                point[pcbt] = (float(value), abs(float(error)))
                names.append(name)
                values.append(float(value))
                parameters.append(sf_parameter(args, flavour, pcbt, pt))
                for c in components:
                    deltas[c].append(shifts[(name, c)])
            sf_values = {k: v[0] for k, v in point.items()}
            antisf = efficiencies(args).antisf(flavour, pt)
            anti_value, anti_stat = fitted_antisf(args, flavour, pt, sf_values)
            anti_shifts = {}
            for c in components:
                bin_deltas = {k: shifts[(sf_name(flavour, k, pt), c)] for k in TAGGED}   # not `deltas` (outer per-component lists)
                if uncorrelated(c):
                    # independent per tagged bin: quadrature of the single-bin propagations (unsigned)
                    anti_shifts[c] = math.sqrt(sum(antisf_component_shift(antisf, sf_values, {j: (bin_deltas[k] if j == k else 0.0)
                                                                                              for j in TAGGED}) ** 2
                                                   for k in TAGGED))
                else:
                    anti_shifts[c] = antisf_component_shift(antisf, sf_values, bin_deltas)
            rows.append({"flavour": flavour, "pcbt": UNTAGGED, "pt": pt, "sf": anti_value, "stat": anti_stat,
                         "shifts": anti_shifts})
            for pcbt in TAGGED:
                rows.append({"flavour": flavour, "pcbt": pcbt, "pt": pt, "sf": point[pcbt][0],
                             "stat": point[pcbt][1],
                             "shifts": {c: shifts[(sf_name(flavour, pcbt, pt), c)] for c in components}})
    stat = np.array([[result.cov(a, b) for b in parameters] for a in parameters], dtype=float)
    return rows, names, values, stat, deltas


def main(argv=None) -> int:
    parser = settings_module.add_arguments(argparse.ArgumentParser(description=__doc__.split("\n")[0]))
    args = settings_module.from_arguments(parser.parse_args(argv))
    if args.generator_modelling is None:
        raise SystemExit(f"{args.settings_file}: exportsf needs a [systematics] section with generator_modelling = "
                         "<CSV of sf,component,shift>")
    if args.tagger != "GN2v01":
        raise SystemExit(f"{args.settings_file}: exportsf writes direct-tag CDI files (tagger GN2v01), not {args.tagger}")
    expected = [sf_name(f, k, pt) for f in FLAVOURS for k in TAGGED for pt in args.pt_bins]
    components, shifts = read_generator_table(args.generator_modelling, expected)
    rows, names, values, stat, deltas = collect(args, shifts, components)
    out = fit_paths.resolve_trex_output_dir(args) / "exportsf"
    out.mkdir(exist_ok=True)
    for flavour in FLAVOURS:
        write_cdi(out / f"{flavour}_{args.fit_name}.txt", flavour, args.tagger,
                  [r for r in rows if r["flavour"] == flavour], components)
    write_uncertainties(out / f"{args.fit_name}_uncertainties.csv", rows, components)
    total = total_covariance(stat, values, deltas)
    write_covariance(out / f"{args.fit_name}_covariance.csv", names, total)
    info(f"exportsf: {len(rows)} intervals, components {components}, written to {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
