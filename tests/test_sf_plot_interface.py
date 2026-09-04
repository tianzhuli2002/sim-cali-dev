"""Rendering contracts for the public scale-factor plotting settings."""

from __future__ import annotations

import configparser
from pathlib import Path
from types import SimpleNamespace
import sys
import tempfile
import unittest
from unittest.mock import patch

import matplotlib

matplotlib.use("Agg")

ROOT = Path(__file__).resolve().parents[1]
FIT_SRC = ROOT / "Fit" / "src"
if str(FIT_SRC) not in sys.path:
    sys.path.insert(0, str(FIT_SRC))
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from config_tools import arguments_utils  # noqa: E402
from plot_tools import all_in_one_scale_factor, truth_scale_factor  # noqa: E402
from plot_tools.sf_axis_limits import apply_fit_row_limits  # noqa: E402
from plot_tools.sf_plot_style import add_sf_legend  # noqa: E402


class _RecordingAxis:
    def __init__(self):
        self.errorbars = []

    def errorbar(self, *args, **kwargs):
        self.errorbars.append((args, kwargs))


def _parse_with_plotting(source: Path, *, reference: str, uncertainty: bool):
    config = configparser.ConfigParser(interpolation=None)
    config.read(source)
    config["plotting"]["reference"] = reference
    config["plotting"]["show_reference_uncertainty"] = str(uncertainty).lower()
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / source.name
        with path.open("w") as stream:
            config.write(stream)
        parser = arguments_utils.parser_arguments()
        namespace = parser.parse_args(["--settings", str(path)])
        return arguments_utils.args_from_config(namespace, parser)


class ScaleFactorPlotInterfaceTests(unittest.TestCase):
    def test_reference_uncertainties_do_not_change_fitted_axis_limits(self):
        import matplotlib.pyplot as plt

        def cdi_limits(show):
            fig, ax = plt.subplots()
            args = SimpleNamespace(compare_cdi=True, show_reference_uncertainty=show)
            with patch.object(
                all_in_one_scale_factor,
                "get_plot_values",
                return_value=([1.0], [0.05], [30.0], [10.0]),
            ), patch.object(
                all_in_one_scale_factor,
                "CDI_SFs_reader",
                return_value=([(20, 40)], [1.0], [5.0]),
            ), patch.object(
                all_in_one_scale_factor,
                "CDI_pt_bins",
                return_value=([30.0], [10.0]),
            ):
                all_in_one_scale_factor.plotting(
                    90, "l", [ax, None, None], args, [20, 40]
                )
            limits = ax.get_ylim()
            plt.close(fig)
            return limits

        def truth_limits(show):
            fig, ax = plt.subplots()
            args = SimpleNamespace(show_reference_uncertainty=show)
            with patch.object(
                truth_scale_factor,
                "get_plot_values",
                return_value=([1.0], [0.05], [30.0], [10.0]),
            ), patch.object(
                truth_scale_factor.truth_reference, "truth_sf_pcbt",
                return_value=SimpleNamespace(ratio=1.0, ratio_error=5.0),
            ):
                truth_scale_factor.plotting(
                    90, "l", [ax, None, None], args, [20, 40]
                )
            limits = ax.get_ylim()
            plt.close(fig)
            return limits

        self.assertEqual(cdi_limits(True), cdi_limits(False))
        self.assertEqual(truth_limits(True), truth_limits(False))
        self.assertLess(cdi_limits(True)[1], 1.2)
        self.assertLess(truth_limits(True)[1], 1.2)

    def test_comparison_axis_limits_ignore_reference_envelope(self):
        import matplotlib.pyplot as plt

        row = {
            "fit_label": "fit",
            "flavour": "c",
            "wp": 77,
            "pt_low": 20.0,
            "pt_high": 40.0,
            "pt_center": 30.0,
            "sf": 1.0,
            "sf_error": 0.05,
            "reference_sf": 1.0,
            "reference_error": 5.0,
        }
        fig, ax = plt.subplots()
        apply_fit_row_limits(ax, [row])
        self.assertLess(ax.get_ylim()[1], 1.2)
        plt.close(fig)

    def test_plotsf_saves_every_configured_format(self):
        args = SimpleNamespace(
            plot_flavor="l",
            reco_alg="HyPER",
            zll_parent_tagger="GN2Flip",
            isRun2=False,
            output_format="pdf",
            output_formats=("pdf", "png"),
            plot_reference_resolved="none",
        )
        with tempfile.TemporaryDirectory() as directory, patch.object(
            all_in_one_scale_factor, "_fit_output_dir", return_value=directory
        ), patch.object(all_in_one_scale_factor, "plotting"):
            all_in_one_scale_factor.save_figure(90, args, [20, 40])
            stem = Path(directory) / "SFsPlots" / "PCBT_HyPER" / "scale_factor_pcbt90_l"
            for suffix in ("pdf", "png"):
                output = stem.with_suffix(f".{suffix}")
                self.assertTrue(output.is_file(), output)
                self.assertGreater(output.stat().st_size, 0)

    def test_reference_none_has_no_fake_legend_series(self):
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots()
        add_sf_legend(ax, None, flavours=["l"])
        self.assertEqual([text.get_text() for text in ax.get_legend().get_texts()], ["Fit SFs"])
        plt.close(fig)

    def test_reference_uncertainty_setting_parses_for_each_backend(self):
        data = ROOT / "Fit" / "settings_zll.ini"
        alt = ROOT / "Fit" / "settings_zll_alt.ini"
        for source, reference in ((data, "cdi"), (alt, "truth")):
            for uncertainty in (True, False):
                with self.subTest(reference=reference, uncertainty=uncertainty):
                    args = _parse_with_plotting(
                        source, reference=reference, uncertainty=uncertainty
                    )
                    self.assertEqual(args.plot_reference_resolved, reference)
                    self.assertEqual(args.show_reference_uncertainty, uncertainty)

        args = _parse_with_plotting(data, reference="none", uncertainty=False)
        self.assertEqual(args.plot_reference_resolved, "none")

    def test_truth_backend_honours_reference_uncertainty_toggle(self):
        for show in (True, False):
            axis = _RecordingAxis()
            args = SimpleNamespace(show_reference_uncertainty=show)
            with patch.object(
                truth_scale_factor, "get_plot_values", return_value=([1.0], [0.1], [30.0], [10.0])
            ), patch.object(
                truth_scale_factor.truth_reference, "truth_sf_pcbt",
                return_value=SimpleNamespace(ratio=1.1, ratio_error=0.2),
            ), patch.object(truth_scale_factor, "format_sf_axis"), patch.object(
                truth_scale_factor, "apply_fit_array_limits"
            ):
                truth_scale_factor.plotting(90, "l", [axis, None, None], args, [20, 40])
            self.assertEqual(axis.errorbars[1][1]["yerr"], [0.2] if show else None)

    def test_cdi_backend_honours_reference_uncertainty_toggle(self):
        for show in (True, False):
            axis = _RecordingAxis()
            args = SimpleNamespace(compare_cdi=True, show_reference_uncertainty=show)
            with patch.object(
                all_in_one_scale_factor,
                "get_plot_values",
                return_value=([1.0], [0.1], [30.0], [10.0]),
            ), patch.object(
                all_in_one_scale_factor,
                "CDI_SFs_reader",
                return_value=([(20, 40)], [1.1], [0.2]),
            ), patch.object(
                all_in_one_scale_factor,
                "CDI_pt_bins",
                return_value=([30.0], [10.0]),
            ), patch.object(all_in_one_scale_factor, "format_sf_axis"), patch.object(
                all_in_one_scale_factor, "apply_fit_array_limits"
            ):
                all_in_one_scale_factor.plotting(90, "l", [axis, None, None], args, [20, 40])
            self.assertEqual(axis.errorbars[1][1]["yerr"], [0.2] if show else None)


if __name__ == "__main__":
    unittest.main(verbosity=2)
