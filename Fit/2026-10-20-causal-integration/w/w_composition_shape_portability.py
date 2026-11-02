#!/usr/bin/env python3
"""Compare coarse selected-pair composition and auxiliary response by generator.

Uses the retained v2 event/source tables only.  Pair pT is coarsened to
20--60/60--400 GeV, and the auxiliary state is reduced to the common-support
joint categories no-SV, SV+c-leg fail-PCBT65, and SV+c-leg pass-PCBT65.
The rows are source-level diagnostics, not likelihood fits.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
SOURCE = HERE / "source"
OUT = HERE / "results" / "W_COMPOSITION_SHAPE_PORTABILITY.csv"
GENERATORS = {
    "Pythia": SOURCE / "W_ROLE_SOURCE_PythiaSL.csv",
    "Herwig": SOURCE / "W_ROLE_SOURCE_HerwigSL.csv",
    "Sherpa": SOURCE / "W_ROLE_SOURCE_SherpaSL.csv",
}
PT_COARSE = {"20_40": "low", "40_60": "low", "60_140": "high", "140_400": "high"}
PT_GROUPS = ("lowxlow", "lowxhigh", "highxhigh")
AUX_CATEGORIES = ("noSV", "SV_cfail", "SV_cpass")


def load_source() -> pd.DataFrame:
    frames = []
    for gen, path in GENERATORS.items():
        if not path.is_file():
            raise FileNotFoundError(path)
        df = pd.read_csv(path)
        required = {
            "pair", "W1_pt", "W2_pt", "W1_pcbt", "W2_pcbt", "sv_state",
            "events", "sumw", "sumw2",
        }
        missing = required - set(df.columns)
        if missing:
            raise RuntimeError(f"{path}: missing source columns {sorted(missing)}")
        df = df[df.pair.isin(("ll", "lc", "cl"))].copy()
        df = df[df.W1_pt.isin(PT_COARSE) & df.W2_pt.isin(PT_COARSE)].copy()
        df["generator"] = gen
        df["pt1_coarse"] = df.W1_pt.map(PT_COARSE)
        df["pt2_coarse"] = df.W2_pt.map(PT_COARSE)
        pair = df[["pt1_coarse", "pt2_coarse"]].apply(
            lambda row: "".join(sorted(row.tolist())), axis=1
        )
        df["pt_group"] = pair.map({
            "lowlow": "lowxlow", "highlow": "lowxhigh",
            "lowhigh": "lowxhigh", "highhigh": "highxhigh",
        })
        df["one_charm"] = df.pair.isin(("lc", "cl"))
        df["charm_leg_pcbt"] = np.where(
            df.pair.eq("lc"), df.W2_pcbt, df.W1_pcbt
        )
        df["aux_category"] = np.where(
            df.sv_state.eq("none"), "noSV",
            np.where(df.charm_leg_pcbt.eq("65_0"), "SV_cfail", "SV_cpass"),
        )
        for col in ("sumw", "sumw2"):
            if not np.all(np.isfinite(df[col])):
                raise RuntimeError(f"{path}: non-finite {col}")
        if (df.sumw2 < 0).any():
            raise RuntimeError(f"{path}: negative Sumw2")
        frames.append(df)
    return pd.concat(frames, ignore_index=True)


def composition(df: pd.DataFrame, gen: str, group: str) -> tuple[float, float, float, float]:
    subset = df[(df.generator == gen) & (df.pt_group == group)]
    yields = subset.groupby("pair")[["sumw", "sumw2"]].sum()
    one = float(yields.loc[["lc", "cl"], "sumw"].sum())
    light = float(yields.loc["ll", "sumw"])
    v_one = float(yields.loc[["lc", "cl"], "sumw2"].sum())
    v_light = float(yields.loc["ll", "sumw2"])
    total = one + light
    if not np.isfinite(total) or total <= 0:
        raise RuntimeError(f"invalid selected-pair denominator for {gen}/{group}: {total}")
    fraction = one / total
    variance = ((1.0 - fraction) ** 2 * v_one + fraction ** 2 * v_light) / total ** 2
    neff = total ** 2 / (v_one + v_light)
    return fraction, float(np.sqrt(max(variance, 0.0))), one, neff


def auxiliary(df: pd.DataFrame, gen: str, group: str) -> tuple[np.ndarray, np.ndarray]:
    subset = df[(df.generator == gen) & (df.pt_group == group) & df.one_charm]
    sums = subset.groupby("aux_category")[["sumw", "sumw2"]].sum()
    y = np.array([float(sums.loc[c, "sumw"]) if c in sums.index else 0.0 for c in AUX_CATEGORIES])
    v = np.array([float(sums.loc[c, "sumw2"]) if c in sums.index else 0.0 for c in AUX_CATEGORIES])
    total = float(y.sum())
    if not np.isfinite(total) or total <= 0 or np.any(v < 0):
        raise RuntimeError(f"invalid auxiliary distribution for {gen}/{group}")
    p = y / total
    # Delta-method covariance for weighted category fractions; Sumw2 is the
    # retained independent-event variance for each mutually-exclusive cell.
    cov = np.empty((len(y), len(y)))
    for i in range(len(y)):
        for j in range(len(y)):
            coeff_i = np.eye(len(y))[i] - p[i]
            coeff_j = np.eye(len(y))[j] - p[j]
            cov[i, j] = np.sum(coeff_i * coeff_j * v) / total ** 2
    neff = y ** 2 / np.maximum(v, np.finfo(float).tiny)
    return p, cov


def main() -> None:
    if OUT.exists():
        raise FileExistsError(f"refusing to overwrite {OUT}")
    df = load_source()
    rows = []
    for group in PT_GROUPS:
        c = {gen: composition(df, gen, group) for gen in GENERATORS}
        a = {gen: auxiliary(df, gen, group) for gen in GENERATORS}
        pythia = a["Pythia"][0]
        d_hw = a["Herwig"][0] - pythia
        d_sh = a["Sherpa"][0] - pythia
        cov_hw = a["Herwig"][1] + a["Pythia"][1]
        cov_sh = a["Sherpa"][1] + a["Pythia"][1]
        c_hw = c["Herwig"][0] - c["Pythia"][0]
        c_sh = c["Sherpa"][0] - c["Pythia"][0]
        c_hw_err = np.hypot(c["Herwig"][1], c["Pythia"][1])
        c_sh_err = np.hypot(c["Sherpa"][1], c["Pythia"][1])
        norm_hw = float(np.linalg.norm(d_hw))
        norm_sh = float(np.linalg.norm(d_sh))
        cosine = float(d_hw @ d_sh / (norm_hw * norm_sh)) if norm_hw * norm_sh else np.nan
        for gen in GENERATORS:
            frac, err, one_yield, neff = c[gen]
            probs, cov = a[gen]
            aux_neff = []
            subset = df[(df.generator == gen) & (df.pt_group == group) & df.one_charm]
            sums = subset.groupby("aux_category")[["sumw", "sumw2"]].sum()
            for category in AUX_CATEGORIES:
                sw = float(sums.loc[category, "sumw"]) if category in sums.index else 0.0
                sw2 = float(sums.loc[category, "sumw2"]) if category in sums.index else 0.0
                aux_neff.append(sw ** 2 / sw2 if sw2 > 0 else 0.0)
            rows.append({
                "method": "SOURCE-LEVEL",
                "pt_group": group,
                "generator": gen,
                "one_charm_fraction_ll_lc_cl": frac,
                "one_charm_fraction_error_sumw2": err,
                "one_charm_yield": one_yield,
                "selected_pair_neff": neff,
                **{f"aux_P_{name}": float(probs[i]) for i, name in enumerate(AUX_CATEGORIES)},
                **{f"aux_Neff_{name}": aux_neff[i] for i, name in enumerate(AUX_CATEGORIES)},
                "delta_C_vs_Pythia": 0.0 if gen == "Pythia" else c_hw if gen == "Herwig" else c_sh,
                "delta_C_error": 0.0 if gen == "Pythia" else c_hw_err if gen == "Herwig" else c_sh_err,
                "delta_A_L2_vs_Pythia": 0.0 if gen == "Pythia" else norm_hw if gen == "Herwig" else norm_sh,
                "delta_A_L1_vs_Pythia": 0.0 if gen == "Pythia" else float(np.abs(d_hw).sum()) if gen == "Herwig" else float(np.abs(d_sh).sum()),
                "A_over_abs_C": np.nan if gen == "Pythia" or (c_hw if gen == "Herwig" else c_sh) == 0 else (norm_hw / abs(c_hw) if gen == "Herwig" else norm_sh / abs(c_sh)),
                "delta_A_composition_cov_chi2": 0.0 if gen == "Pythia" else float((d_hw if gen == "Herwig" else d_sh) @ np.linalg.pinv(cov_hw if gen == "Herwig" else cov_sh) @ (d_hw if gen == "Herwig" else d_sh)),
                "delta_A_vs_Pythia": "|".join(f"{x:.8g}" for x in (np.zeros_like(pythia) if gen == "Pythia" else d_hw if gen == "Herwig" else d_sh)),
                "HW_Sherpa_aux_direction_cosine": cosine,
                "HW_Sherpa_C_shift_ratio": c_sh / c_hw if c_hw else np.nan,
                "HW_Sherpa_A_norm_ratio": norm_sh / norm_hw if norm_hw else np.nan,
                "common_aux_support_min_Neff": np.nan,
            })
    out = pd.DataFrame(rows)
    # Replace the diagnostic placeholder by the smallest category effective count
    # over the three generators for each pT group.
    for group in PT_GROUPS:
        mask = out.pt_group == group
        cols = [f"aux_Neff_{c}" for c in AUX_CATEGORIES]
        out.loc[mask, "common_aux_support_min_Neff"] = float(out.loc[mask, cols].to_numpy().min())
    OUT.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(OUT, index=False)
    print(out[["pt_group", "generator", "one_charm_fraction_ll_lc_cl", "one_charm_fraction_error_sumw2",
               "delta_C_vs_Pythia", "delta_A_L2_vs_Pythia", "A_over_abs_C",
               "HW_Sherpa_aux_direction_cosine", "HW_Sherpa_C_shift_ratio",
               "common_aux_support_min_Neff"]].to_string(index=False))
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
