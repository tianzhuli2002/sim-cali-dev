"""Deprecated compatibility wrapper for plotAltNomTtbarSL.py."""

import argparse
import sys

from plot_utils import divide_value_lists
from plotAltNomTtbarSL import main as ttbar_sl_main


def plot_series_for_mode(nom, alt, mode, normalisation, y_title="Yield"):
    """Compatibility helper retained for older tests and notebooks."""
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


def translate_legacy_args(argv):
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument("--channel", choices=["inclusive", "ee", "mumu"])
    parser.add_argument("--mode")
    parser.add_argument("--normalisation")
    parser.add_argument("--only-gn2", action="store_true")
    parser.add_argument("--only-mlb", action="store_true")
    parser.add_argument("--only-score", action="store_true")
    parser.add_argument("--only-flavour")
    parser.add_argument("--only-region-regex")
    parser.add_argument("--only-electron", action="store_true")
    parser.add_argument("--only-muon", action="store_true")
    parser.add_argument("--pt-axis")
    parser.add_argument("--debug-efficiency", action="store_true")
    parser.add_argument("--pair-value")
    parser.add_argument("--pair-pt-mode")
    parser.add_argument("--pairwise", action="store_true")
    known, _ = parser.parse_known_args(argv)

    translated = list(argv)
    replacements = {
        "ee": "electron",
        "mumu": "muon",
        "inclusive": "both",
        "normalised-alt-over-nom": "split-ratio",
        "alt-over-nom": "yield-vs-pt",
        "yield": "yield-vs-pt",
        "pcbt-efficiency": "electron-pcbt-efficiency",
    }

    for idx, token in enumerate(translated):
        if token in replacements:
            translated[idx] = replacements[token]
    for old, new in (
        ("--mode", "--plot"),
        ("--only-flavour", "--flavour"),
        ("--only-region-regex", "--region-regex"),
    ):
        translated = [new if token == old else token for token in translated]
    if known.only_electron and "--channel" not in translated:
        translated.extend(["--channel", "electron"])
    if known.only_muon and "--channel" not in translated:
        translated.extend(["--channel", "muon"])
    strip_options = {"--only-electron", "--only-muon", "--debug-efficiency"}
    strip_value_options = {"--pt-axis", "--pair-value", "--pair-pt-mode"}
    cleaned = []
    skip_next = False
    for token in translated:
        if skip_next:
            skip_next = False
            continue
        if token in strip_options:
            continue
        if token in strip_value_options:
            skip_next = True
            continue
        cleaned.append(token)
    translated = cleaned

    if known.only_gn2 and "--split" not in translated:
        translated.extend(["--split", "gn2"])
    if known.only_mlb and "--split" not in translated:
        translated.extend(["--split", "mlb"])
    if known.only_score and "--split" not in translated:
        translated.extend(["--split", "score"])
    if known.pairwise:
        raise SystemExit(
            "ERROR: --pairwise moved to PlotMuonPairwiseAltNom.py; "
            "run that script directly for muon pair heatmaps."
        )
    return translated


def main(argv=None):
    argv = sys.argv[1:] if argv is None else list(argv)
    print("WARNING: PlotAltNom.py is deprecated; use plotAltNomTtbarSL.py")
    ttbar_sl_main(translate_legacy_args(argv))


if __name__ == "__main__":
    main()
