#!/usr/bin/env python3
"""Extract comparable W-probe fit results, pulls and correlations."""

from __future__ import annotations

import argparse
import csv
import math
import os
from pathlib import Path
import re
import subprocess

import yaml


ROOT_PREFIX = Path("/data/leet/build/root_build")
PARAMETER_RE = re.compile(r"^(\S+)\s+([+-]?[0-9.eE+-]+)\s+\+([0-9.eE+-]+)\s+-([0-9.eE+-]+)$")


def _write(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise RuntimeError(f"Refusing to write empty comparison table {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def _parameters(fit_dir: Path) -> dict[str, tuple[float, float]]:
    name = fit_dir.name
    path = fit_dir / "Fits" / f"{name}.txt"
    if not path.is_file():
        raise FileNotFoundError(f"Missing completed fit result {path}")
    result = {}
    for line in path.read_text().splitlines():
        match = PARAMETER_RE.match(line.strip())
        if match:
            result[match.group(1)] = (float(match.group(2)), float(match.group(3)))
    if not result:
        raise RuntimeError(f"No fitted parameters parsed from {path}")
    return result


def _root_status(fit_dir: Path) -> dict[str, float]:
    root_file = (fit_dir / "Fits" / f"{fit_dir.name}.root").resolve()
    command = (
        f'TFile f("{root_file}"); auto r=(RooFitResult*)f.Get("RooEvaluatorWrapper"); '
        'if(!r) return 2; '
        'std::cout<<"RESULT "<<r->status()<<" "<<r->covQual()<<" "'
        '<<r->edm()<<" "<<r->minNll()<<" "<<r->floatParsFinal().getSize()<<std::endl;'
    )
    env = os.environ.copy()
    env["ROOTSYS"] = str(ROOT_PREFIX)
    env["PATH"] = f"{ROOT_PREFIX / 'bin'}:{env.get('PATH', '')}"
    env["LD_LIBRARY_PATH"] = f"{ROOT_PREFIX / 'lib'}:{env.get('LD_LIBRARY_PATH', '')}"
    completed = subprocess.run(
        [str(ROOT_PREFIX / "bin/root"), "-l", "-b", "-q", "-e", command],
        check=False, text=True, capture_output=True, env=env,
    )
    line = next((line for line in completed.stdout.splitlines() if line.startswith("RESULT ")), None)
    if line is None:
        raise RuntimeError(
            f"Could not read RooFitResult from {root_file} (ROOT exit {completed.returncode}): "
            f"{completed.stdout}{completed.stderr}"
        )
    _, status, cov, edm, nll, free = line.split()
    return {"fit_status": int(status), "covariance_quality": int(cov),
            "edm": float(edm), "min_nll": float(nll), "free_parameters": int(free)}


def _correlations(fit_dir: Path):
    loader = getattr(yaml, "CSafeLoader", yaml.SafeLoader)
    content = yaml.load((fit_dir / "CorrelationMatrix.yaml").read_text(), Loader=loader)
    parameters = content[0]["parameters"]
    rows = content[1]["correlation_rows"]
    if len(parameters) != len(rows) or any(len(row) != len(parameters) for row in rows):
        raise RuntimeError(f"Malformed correlation matrix in {fit_dir}")
    return parameters, rows


def _group(name: str) -> str:
    if name.startswith("SFc_"): return "SF_c"
    if name.startswith("SFl_"): return "SF_l"
    if name.startswith("SFb_"): return "SF_b"
    if name.startswith(("Norm_W", "Ratio_W")): return "W_probe"
    if name.startswith("Norm_bLep_c"): return "Norm_bLep_c"
    return "other"


def _max_correlation(model: str, correlations, left: str, right: str) -> dict:
    names, matrix = correlations
    candidates = []
    for i, first in enumerate(names):
        for j, second in enumerate(names):
            if _group(first) == left and _group(second) == right:
                candidates.append((abs(float(matrix[i][j])), float(matrix[i][j]), first, second))
    if not candidates:
        return {"model": model, "group_1": left, "group_2": right,
                "parameter_1": "fixed_or_absent", "parameter_2": "fixed_or_absent",
                "correlation": "", "absolute_correlation": ""}
    absolute, value, first, second = max(candidates)
    return {"model": model, "group_1": left, "group_2": right,
            "parameter_1": first, "parameter_2": second,
            "correlation": value, "absolute_correlation": absolute}


def _truth(config: Path) -> dict[str, float]:
    path = config.with_suffix("").with_name(config.stem + "_diagnostics") / "wprobe_truth_nf_maps.csv"
    if not path.is_file():
        return {}
    with path.open(newline="") as stream:
        return {row["normfactor"]: float(row["truth_value"]) for row in csv.DictReader(stream)}


def _copy_csv_rows(path: Path, model: str) -> list[dict]:
    if not path.is_file():
        return []
    with path.open(newline="") as stream:
        return [{"model": model, **row} for row in csv.DictReader(stream)]


def _plots(output: Path, fit_rows, parameter_rows, truth_rows, correlation_rows):
    import matplotlib.pyplot as plt

    selected = {"SFc_pcbt90_20_40", "SFc_pcbt85_20_40", "SFc_pcbt77_20_40", "SFc_pcbt65_20_40"}
    rows = [row for row in parameter_rows if row["parameter"] in selected]
    fig, ax = plt.subplots(figsize=(9, 5))
    labels = sorted(selected)
    models = list(dict.fromkeys(row["model"] for row in rows))
    width = 0.8 / max(len(models), 1)
    for offset, model in enumerate(models):
        index = {row["parameter"]: row for row in rows if row["model"] == model}
        x = [i + (offset - (len(models)-1)/2)*width for i in range(len(labels))]
        ax.errorbar(x, [float(index[label]["value"]) for label in labels],
                    yerr=[float(index[label]["uncertainty"]) for label in labels],
                    fmt="o", label=model)
    ax.set_xticks(range(len(labels)), [label.replace("SFc_pcbt", "c ") for label in labels], rotation=25)
    ax.set_ylabel("fitted scale factor"); ax.legend(fontsize=8); fig.tight_layout()
    fig.savefig(output / "wprobe_fit_sf_comparison.png", dpi=160); plt.close(fig)

    def pull_plot(filename, rows, title):
        rows = list(rows)
        fig, ax = plt.subplots(figsize=(max(8, len(rows)*0.25), 5))
        ax.axhline(0, color="black", lw=1)
        ax.scatter(range(len(rows)), [float(row["pull"]) for row in rows], s=14)
        ax.set_xticks(range(len(rows)), [f'{row["model"]}:{row["parameter"]}' for row in rows],
                      rotation=75, ha="right", fontsize=7)
        ax.set_ylabel("(fit - truth) / fit uncertainty"); ax.set_title(title); fig.tight_layout()
        fig.savefig(output / filename, dpi=160); plt.close(fig)
    pull_plot("wprobe_fit_truth_pulls.png", truth_rows, "W-probe truth closure")
    nf_rows = [row for row in parameter_rows if row["parameter"].startswith(("Norm_W", "Ratio_W"))]
    pull_plot("wprobe_fit_nf_pulls.png",
              ({**row, "pull": (float(row["value"])-1)/float(row["uncertainty"])} for row in nf_rows),
              "W-probe factor pulls from unity")

    fig, ax = plt.subplots(figsize=(9, 4.8))
    labels = [f'{r["model"]}\n{r["group_1"]}/{r["group_2"]}' for r in correlation_rows]
    values = [float(r["absolute_correlation"]) if r["absolute_correlation"] != "" else 0 for r in correlation_rows]
    ax.bar(range(len(labels)), values); ax.set_xticks(range(len(labels)), labels, rotation=55, ha="right", fontsize=8)
    ax.set_ylabel("maximum |correlation|"); fig.tight_layout()
    fig.savefig(output / "wprobe_fit_correlation_summary.png", dpi=160); plt.close(fig)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", action="append", nargs=3, metavar=("LABEL", "FIT_DIR", "CONFIG"), required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args(argv)
    output = args.output_dir
    parameter_rows = []; fit_rows = []; truth_rows = []; correlation_rows = []; attachment_rows = []
    for model, fit_text, config_text in args.model:
        fit_dir, config = Path(fit_text), Path(config_text)
        params = _parameters(fit_dir); status = _root_status(fit_dir)
        w_count = sum(name.startswith(("Norm_W", "Ratio_W")) for name in params)
        fit_rows.append({"model": model, **status, "wprobe_parameters": w_count,
                         "mc_stat_nuisances": sum(name.startswith("gamma_stat_") for name in params),
                         "Norm_bLep_c_20_140": params["Norm_bLep_c_20_140"][0],
                         "Norm_bLep_c_20_140_unc": params["Norm_bLep_c_20_140"][1],
                         "Norm_bLep_c_140_400": params["Norm_bLep_c_140_400"][0],
                         "Norm_bLep_c_140_400_unc": params["Norm_bLep_c_140_400"][1]})
        for name, (value, uncertainty) in params.items():
            if name.startswith("gamma_stat_"): continue
            parameter_rows.append({"model": model, "parameter": name, "family": _group(name),
                                   "value": value, "uncertainty": uncertainty})
        truth = _truth(config)
        for name, value in truth.items():
            if name in params:
                fitted, uncertainty = params[name]
                truth_rows.append({"model": model, "parameter": name, "truth": value,
                                   "fit": fitted, "uncertainty": uncertainty,
                                   "pull": (fitted-value)/uncertainty})
        correlations = _correlations(fit_dir)
        for groups in (("SF_c", "W_probe"), ("SF_l", "W_probe"),
                       ("SF_b", "W_probe"), ("Norm_bLep_c", "W_probe"),
                       ("Norm_bLep_c", "SF_c")):
            correlation_rows.append(_max_correlation(model, correlations, *groups))
        attachment_rows.extend(_copy_csv_rows(config.with_suffix(".normfactor_attachments.csv"), model))
    output.mkdir(parents=True, exist_ok=True)
    _write(output / "wprobe_fit_comparison.csv", fit_rows)
    _write(output / "wprobe_parameter_inventory.csv", parameter_rows)
    _write(output / "wprobe_attachment_inventory.csv", attachment_rows)
    _write(output / "wprobe_truth_comparison.csv", truth_rows)
    _write(output / "wprobe_correlation_summary.csv", correlation_rows)
    _plots(output, fit_rows, parameter_rows, truth_rows, correlation_rows)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
