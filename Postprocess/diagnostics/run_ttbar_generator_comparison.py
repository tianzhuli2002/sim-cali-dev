#!/usr/bin/env python3
"""Prefit Run-3 ttbar generator comparisons against collision data."""

from __future__ import annotations

from contextlib import ExitStack
from pathlib import Path

from generator_comparison import RootSource, run_prefit_data


# ============================================================
# CONFIGURATION
# ============================================================

ROOTDIR = Path(
    "/data/leet/FFTutorial/sim_cali_postprocess_16_9/all"
)

OUTPUT = (
    Path(__file__).resolve().parent.parent
    / "diagnostics_output"
    / "ttbar_generator_data_comparison"
)

DATA = (
    "Data",
    ROOTDIR / "data_run3.root",
)

GENERATORS = [
    ("Powheg+Pythia", ROOTDIR / "ttbar_nonallhad_run3.root"),
    ("Powheg+Herwig", ROOTDIR / "ttbar_nonallhad_Herwig_run3.root"),
    ("Sherpa", ROOTDIR / "ttbar_nonallhad_Sherpa_run3.root"),
]

BACKGROUNDS = [
    ("W+jets", ROOTDIR / "W_jets_Sherpa_run3.root"),
    ("Z+jets", ROOTDIR / "Z_jets_Sherpa_run3.root"),
    ("Single-top", ROOTDIR / "single_top_run3.root"),
    ("Diboson", ROOTDIR / "diboson_run3.root"),
]

NORMALISATIONS = ("absolute", "unit_area")


# ============================================================
# HISTOGRAM DEFINITIONS
# ============================================================

def hist(region: str, variable: str) -> str:
    return f"NOSYS/{region}/{variable}_{region}"


ELECTRON = "ElectronCalibrationControlDiagnosticsReco"
BQUALITY = "Electron_basic_final_HyPER_BQualityDiagnosticsReco"
BGN2 = "Electron_basic_final_HyPER_BGN2ProbabilitiesReco"

MUON = "MuonCalibrationControlDiagnostics"
WRAW = "MuonCalibrationRawGN2Parent"


# Format:
#   (output group, plot name, ROOT histogram path)
#
# Every histogram below was identified in the common
# Run-3 ROOT histogram inventory.

PLOTS = [
    # Electron channel: event kinematics
    ("electron", "electron_pt", hist(ELECTRON, "el1_pt")),
    ("electron", "met", hist(ELECTRON, "met")),
    ("electron", "transverse_mass",
     hist(ELECTRON, "transverse_mass")),
    ("electron", "n_jets",
     hist(BQUALITY, "ttbar_b_quality_nJets")),

    # Electron channel: leptonic b
    ("blep", "pt", hist(ELECTRON, "bLep_pt")),
    ("blep", "eta", hist(ELECTRON, "bLep_eta")),
    ("blep", "sv_mass", hist(ELECTRON, "bLep_sv_mass")),
    ("blep", "mlb",
     hist(BGN2, "jet_bLep_HyPER_mLB_compact")),
    ("blep", "gn2_cvsb",
     hist(BGN2, "jet_bLep_HyPER_GN2_cvsb")),
    ("blep", "gn2_cvslight",
     hist(BGN2, "jet_bLep_HyPER_GN2_c_vs_light")),

    # Electron channel: hadronic b
    ("bhad", "pt", hist(ELECTRON, "bHad_pt")),
    ("bhad", "eta", hist(ELECTRON, "bHad_eta")),
    ("bhad", "gn2", hist(ELECTRON, "bHad_gn2")),

    # Electron channel: hadronic W jets
    ("wjets", "min_gn2",
     hist(ELECTRON, "min_w_gn2")),
    ("wjets", "max_gn2",
     hist(ELECTRON, "max_w_gn2")),
    ("wjets", "w1_raw_gn2",
     hist(ELECTRON, "w1_raw_gn2")),
    ("wjets", "w2_raw_gn2",
     hist(ELECTRON, "w2_raw_gn2")),

    # Muon channel: event kinematics
    ("muon", "muon_pt", hist(MUON, "mu1_pt")),
    ("muon", "met", hist(MUON, "met")),
    ("muon", "transverse_mass",
     hist(MUON, "transverse_mass")),

    # Muon channel: W-probe observables
    ("muon_wjets", "sv_mass",
     hist(MUON, "encoded_sv_mass")),
    ("muon_wjets", "w1_pt",
     hist(WRAW, "jet_W1_HyPER_pt")),
    ("muon_wjets", "w2_pt",
     hist(WRAW, "jet_W2_HyPER_pt")),
    ("muon_wjets", "w1_gn2",
     hist(WRAW, "probe_W1_HyPER_GN2")),
    ("muon_wjets", "w2_gn2",
     hist(WRAW, "probe_W2_HyPER_GN2")),
]


# ============================================================
# VALIDATION
# ============================================================

def validate_inputs() -> None:
    """Check all inputs and ROOT histogram paths before plotting."""

    inputs = [DATA, *GENERATORS, *BACKGROUNDS]

    missing_files = [
        str(path)
        for _, path in inputs
        if not path.is_file()
    ]

    if missing_files:
        raise FileNotFoundError(
            "Missing ROOT input files:\n"
            + "\n".join(missing_files)
        )

    missing_histograms = []

    with ExitStack() as stack:
        sources = [
            (label, stack.enter_context(RootSource(label, path)))
            for label, path in inputs
        ]

        for group, name, histogram_path in PLOTS:
            for label, source in sources:
                if not source.file.Get(histogram_path):
                    missing_histograms.append(
                        f"{group}/{name} | {label} | "
                        f"{histogram_path}"
                    )

    if missing_histograms:
        raise RuntimeError(
            "Missing ROOT histograms:\n"
            + "\n".join(missing_histograms)
        )


# ============================================================
# PLOT GENERATION
# ============================================================

def main() -> None:
    validate_inputs()

    total = len(PLOTS) * len(NORMALISATIONS)
    completed = 0

    print(f"Generating {total} generator-comparison plots")
    print(f"Output directory: {OUTPUT}")

    skipped = []

    for group, name, histogram_path in PLOTS:

        # Check that the actual data histogram contains usable
        # regular-bin yields before making either comparison.
        with RootSource(DATA[0], DATA[1]) as data_source:
            data_hist = data_source.histogram(histogram_path)

            data_values = [
                float(data_hist.GetBinContent(i))
                for i in range(
                    1,
                    data_hist.GetNbinsX() + 1
                )
            ]

            data_integral = sum(data_values)
            nonzero_bins = sum(
                value != 0.0 for value in data_values
            )

        if data_integral <= 0:
            reason = (
                f"Data integral={data_integral:.6g}, "
                f"nonzero bins={nonzero_bins}"
            )

            print(
                f"[SKIP] {group}/{name}: {reason}"
            )

            skipped.append(
                (group, name, histogram_path, reason)
            )

            continue

        for normalisation in NORMALISATIONS:
            output = (
                OUTPUT
                / group
                / f"{name}_{normalisation}"
            )

            try:
                run_prefit_data(
                    GENERATORS,
                    DATA,
                    BACKGROUNDS,
                    histogram_path,
                    output,
                    normalisation=normalisation,
                )

            except ValueError as exc:
                # A generator + background prediction may also
                # have a non-positive integral. Only skip this
                # specific normalisation failure.
                if (
                    normalisation != "unit_area"
                    or "Cannot unit-normalise histogram"
                    not in str(exc)
                ):
                    raise

                reason = str(exc)

                print(
                    f"[SKIP] {group}/{name} "
                    f"({normalisation}): {reason}"
                )

                skipped.append(
                    (
                        group,
                        name,
                        histogram_path,
                        reason,
                    )
                )

                continue

            completed += 1
            print(
                f"[{completed}/{total}] "
                f"{group}/{name} ({normalisation})"
            )

    print(f"Completed: {completed} plots")
    print(f"Skipped: {len(skipped)}")

    if skipped:
        import csv

        report = OUTPUT / "skipped_histograms.csv"

        with report.open("w", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow([
                "group",
                "variable",
                "histogram_path",
                "reason",
            ])
            writer.writerows(skipped)

        print(f"Skipped-histogram report: {report}")

    print(f"Results: {OUTPUT}")


if __name__ == "__main__":
    main()
