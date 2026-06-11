from __future__ import annotations

import argparse
from pathlib import Path
import sys

try:
    from .plotting_utils import (
        divide_value_lists,
        draw_ratio_compare,
        draw_series_compare,
        get_histogram,
        histogram_to_arrays,
        open_root_file,
    )
except ImportError:
    from plotting_utils import (  # type: ignore
        divide_value_lists,
        draw_ratio_compare,
        draw_series_compare,
        get_histogram,
        histogram_to_arrays,
        open_root_file,
    )


def plot_series_for_mode(nom, alt, mode, normalisation, y_title="Yield"):
    if normalisation in {"pcbt-efficiency", "electron-pcbt-efficiency"} and y_title == "Yield":
        y_title = "Efficiency-corrected yield"
    if mode == "yield":
        return nom, alt, ("Nominal", "Alternative"), "Alt / Nom", y_title
    if mode == "alt-over-nom" and normalisation in {"pcbt-efficiency", "electron-pcbt-efficiency"}:
        return nom, alt, ("Nominal", "Alternative"), "Alt / Nom", y_title
    if mode == "alt-over-nom":
        ratio = divide_value_lists(alt, nom)
        ones = [1.0 for _ in ratio]
        return ones, ratio, ("Nominal", "Alt/Nom"), "Alt/Nom", "Alt / Nom"
    raise ValueError(f"Unsupported plotting mode: {mode}")


def translate_compat_args(argv):
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument("--mode")
    parser.add_argument("--normalisation")
    parser.add_argument("--only-flavour")
    parser.add_argument("--only-region-regex")
    known, _ = parser.parse_known_args(argv)

    translated = list(argv)
    replacements = {
        "normalised-alt-over-nom": "alt-over-nom",
        "split-ratio": "alt-over-nom",
        "yield-vs-pt": "yield",
        "pcbt-efficiency": "electron-pcbt-efficiency",
    }
    for idx, token in enumerate(translated):
        if token in replacements:
            translated[idx] = replacements[token]
    for old, new in (
        ("--mode", "--plot-mode"),
        ("--only-flavour", "--flavour"),
        ("--only-region-regex", "--region-regex"),
    ):
        translated = [new if token == old else token for token in translated]
    if known.normalisation and "--normalisation" not in translated:
        translated.extend(["--normalisation", known.normalisation])
    return translated


def build_parser():
    parser = argparse.ArgumentParser(
        description="Compare one nominal ROOT histogram with one alternative ROOT histogram."
    )
    parser.add_argument("--nominal", required=True, help="Nominal ROOT file.")
    parser.add_argument("--alt", required=True, help="Alternative ROOT file.")
    parser.add_argument("--hist", required=True, help="Histogram path inside both ROOT files.")
    parser.add_argument("--output", required=True, help="Output image path.")
    parser.add_argument("--title", default="", help="Plot title. Defaults to the histogram path.")
    parser.add_argument("--x-title", default="", help="X-axis title. Defaults to the histogram x-axis title.")
    parser.add_argument("--plot-mode", default="yield", choices=("yield", "alt-over-nom"))
    parser.add_argument("--normalisation", default="yield")
    parser.add_argument("--flavour", default="", help="Compatibility filter label; not applied by this generic plotter.")
    parser.add_argument("--region-regex", default="", help="Compatibility label; not applied by this generic plotter.")
    return parser


def main(argv=None):
    argv = sys.argv[1:] if argv is None else list(argv)
    args = build_parser().parse_args(translate_compat_args(argv))

    nominal_file = open_root_file(args.nominal, "nominal")
    alt_file = open_root_file(args.alt, "alternative")
    try:
        nominal_hist = get_histogram(nominal_file, args.hist)
        alt_hist = get_histogram(alt_file, args.hist)
        title = args.title or args.hist
        x_title = args.x_title or nominal_hist.GetXaxis().GetTitle() or args.hist
        if args.plot_mode == "yield":
            draw_ratio_compare(nominal_hist, alt_hist, Path(args.output), title, x_title)
        else:
            x_values, _, nominal, _ = histogram_to_arrays(nominal_hist)
            _, _, alternative, _ = histogram_to_arrays(alt_hist)
            series_nominal, series_alt, _labels, ratio_title, y_title = plot_series_for_mode(
                nominal,
                alternative,
                args.plot_mode,
                args.normalisation,
            )
            draw_series_compare(
                x_values,
                series_nominal,
                series_alt,
                Path(args.output),
                title=title,
                x_title=x_title,
                y_title=y_title,
                ratio_title=ratio_title,
            )
    finally:
        nominal_file.Close()
        alt_file.Close()


if __name__ == "__main__":
    main()
