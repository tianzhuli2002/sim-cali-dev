#!/usr/bin/env python3

import os
import argparse
import yaml
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt


def load_correlation_matrix(directory):
    filepath = os.path.join(directory, "CorrelationMatrix.yaml")

    if not os.path.exists(filepath):
        raise FileNotFoundError(f"Could not find {filepath}")

    with open(filepath) as f:
        data = yaml.safe_load(f)

    if isinstance(data, list):
        merged = {}
        for item in data:
            if isinstance(item, dict):
                merged.update(item)
        data = merged

    params = data["parameters"]
    rows = data["correlation_rows"]

    corr = pd.DataFrame(rows, index=params, columns=params)

    print("Matrix shape:", corr.shape)
    print("Symmetric:", np.allclose(corr.values, corr.values.T))

    diag = np.diag(corr.values)
    print("Diagonal min/max:", diag.min(), diag.max())

    return params, corr


def plot_subset(corr, params, prefixes, outpath, title):
    keep = [p for p in params if p.startswith(prefixes)]

    print(f"\nPlotting {title}")
    print(f"Number of parameters: {len(keep)}")

    if len(keep) == 0:
        print("WARNING: No parameters found for this selection, skipping.")
        return

    sub = corr.loc[keep, keep]

    fig, ax = plt.subplots(figsize=(0.28 * len(keep), 0.28 * len(keep)))

    im = ax.imshow(
        sub.values,
        vmin=-1,
        vmax=1,
        cmap="coolwarm",
        interpolation="nearest",
        rasterized=True   
    )

    fig.colorbar(im, ax=ax, label="Correlation")

    ax.set_xticks(range(len(keep)))
    ax.set_yticks(range(len(keep)))

    ax.set_xticklabels(keep, rotation=90, fontsize=6)
    ax.set_yticklabels(keep, fontsize=6)

    # ---- ADD TEXT ANNOTATION HERE ----
    threshold = 0.10  # 10%

    for i in range(sub.shape[0]):
        for j in range(sub.shape[1]):
            val = sub.values[i, j]

            if abs(val) >= threshold:
                text = f"{val*100:.0f}"  # percentage, no decimals

                ax.text(
                    j, i, text,
                    ha="center", va="center",
                    fontsize=5,
                    color="black" if abs(val) < 0.7 else "white"
                )

    ax.set_title(title)
    plt.tight_layout()
    plt.savefig(outpath, bbox_inches="tight")
    plt.close()

    print(f"Saved -> {outpath}")


def main():
    parser = argparse.ArgumentParser(
        description="Plot subsets of a correlation matrix from CorrelationMatrix.yaml"
    )
    parser.add_argument(
        "directory",
        help="Path to directory containing CorrelationMatrix.yaml"
    )

    args = parser.parse_args()
    directory = args.directory

    params, corr = load_correlation_matrix(directory)

    # Output paths
    out1 = os.path.join(directory, "corr_SFb_SFc_Norm_bLep.pdf")
    out2 = os.path.join(directory, "corr_SFb_SFc_Norm_W.pdf")

    # 1) SFb + SFc + Norm_bLep
    plot_subset(
        corr=corr,
        params=params,
        prefixes=("SFb_", "SFc_", "Norm_bLep_"),
        outpath=out1,
        title="SFb, SFc and Norm_bLep correlations",
    )

    # 2) SFb + SFc + Norm_W
    plot_subset(
        corr=corr,
        params=params,
        prefixes=("SFb_", "SFc_", "Norm_W_"),
        outpath=out2,
        title="SFb, SFc and Norm_W correlations",
    )


if __name__ == "__main__":
    main()