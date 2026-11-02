"""Behavioural contracts for the canonical production configuration."""

from pathlib import Path
from dataclasses import FrozenInstanceError
import configparser
import json
import sys
import tempfile
import unittest
from types import SimpleNamespace
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "Fit/src"), str(ROOT / "Postprocess")]
from config_tools import arguments_utils as au
from config_tools.parameter_policy import sf_setting_for_parameter
from config_tools.samples_utils import resolve_yield_source_samples
from template_mapping import MappedTemplate


def read(name="settings_combined.ini"):
    c = configparser.ConfigParser(interpolation=None)
    c.read(ROOT / "Fit" / name)
    return c


def parse(c):
    with tempfile.TemporaryDirectory() as d:
        p = Path(d) / "settings.ini"
        with p.open("w") as f:
            c.write(f)
        return au.args_from_config(SimpleNamespace(settings_file=str(p)))


class CanonicalConfigurationTests(unittest.TestCase):
    def reject(self, c, message):
        with self.assertRaisesRegex(ValueError, message):
            parse(c)

    def test_canonical_ttbar_is_the_accepted_bnf3_ax0_model(self):
        reference = read("settings/ttbar_herwig_validation.ini")
        expected = parse(reference)
        for name in ("settings_ttbar_sl.ini", "settings_combined.ini", "settings_combined_alt.ini"):
            with self.subTest(settings=name):
                config = read(name)
                self.assertEqual(dict(config["ttbar"]), dict(reference["ttbar"]))
                actual = parse(config)
                for key in ("blep_norms", "wprobe_norms", "blep_score_split"):
                    self.assertEqual(getattr(actual, key), getattr(expected, key))

    def test_profile_does_not_select_sf_policies(self):
        c = read()
        c["scale_factors"]["c"] = "fixed:1.12"
        a = parse(c)
        self.assertEqual(a.scale_factor_settings["c"].fixed_value, 1.12)
        self.assertEqual(a.fit_model.calibration_profile, "combined")

    def test_hier3_requires_its_nominal_gn2_parent_and_maintained_settings_are_explicit(self):
        for name in ("settings_combined.ini", "settings_zll.ini", "settings_zll_factorised.ini"):
            with self.subTest(settings=name):
                config = read(name)
                self.assertEqual(config["zll"]["tagger"], "GN2v01")
                self.assertTrue(parse(config).zll_hier3_split)
        config = read("settings_combined.ini")
        config["zll"]["tagger"] = "GN2Flip"
        self.reject(
            config,
            r"\[zll\]\.hier3 currently requires tagger=GN2v01.*not a disjoint partition of GN2Flip PCBT65",
        )

    def test_hier3_reco_parent_is_explicit_for_data_and_matches_mc_first_six_axes(self):
        from postprocess_context import load_context

        config = load_context(ROOT / "Postprocess/configs/postprocess.yml")
        joint = config.split_settings("zll")["joint_hier3"]
        self.assertEqual(
            joint["data_parent_files"], ["Zll_data_run2.root", "Zll_data_run3.root"]
        )
        fastframes = yaml.safe_load((ROOT / "FastFramesConfig/ZllCalibration.yml").read_text())
        parents = {entry["name"]: entry for entry in fastframes["regions"]}
        truth = parents["ZllCalibrationGN2NominalPtJointTruth"]
        reco = parents["ZllCalibrationGN2NominalPtJointReco"]
        self.assertEqual(reco["selection"], "Zll_pass_calibration_NOSYS")
        self.assertEqual(
            [item["definition"] for item in reco["variables"]],
            [item["definition"] for item in truth["variables"][:6]],
        )
        self.assertEqual(reco["histograms_nd"][0]["variables"], truth["histograms_nd"][0]["variables"][:6])
        self.assertNotIn("jet_Zll_probe_fit_flavour", reco["histograms_nd"][0]["variables"])

    def test_configuration_and_mappings_are_immutable(self):
        a = parse(read())
        with self.assertRaises(FrozenInstanceError):
            a.fit_target = "alt_mc"
        with self.assertRaises(TypeError):
            a.scale_factor_settings["c"] = None

    def test_unknown_section_key_and_enum(self):
        for section, key, value in [
            ("unknown", "x", "1"),
            ("fit", "typo", "true"),
            ("fit", "target", "pseudo"),
            ("ttbar", "blep_complement", "yes"),
        ]:
            with self.subTest(section=section, key=key):
                c = read()
                if not c.has_section(section):
                    c.add_section(section)
                c[section][key] = value
                self.reject(c, "Unknown|unknown|expected")

    def test_no_implicit_legacy_loader(self):
        c = read()
        c["normalisation.wprobe"] = {"model": "shared_ll_lc_cl"}
        self.reject(c, "legacy loader")

    def test_bad_edges_and_missing_topology(self):
        c = read()
        c["ttbar"]["pt_bins"] = "20,40,40,400"
        self.reject(c, "increasing|distinct")
        c = read()
        c.remove_section("zll")
        self.reject(c, "must be present")

    def test_alternative_source_is_required(self):
        c = read("settings_zll_alt.ini")
        del c["samples"]["zll_alternative"]
        self.reject(c, "zll_alternative.*required")

    def test_light_65_modes_and_irrelevant_fields(self):
        for mode, expected in [
            ("free", "float"),
            ("fixed", "fixed"),
            ("constrain", "gaussian"),
            ("tie_to_70", "float"),
        ]:
            with self.subTest(mode=mode):
                c = read("settings_zll_alt.ini")
                c["zll"]["light_65"] = mode
                if mode == "constrain":
                    c["zll"]["light_65_sigma"] = "0.20"
                a = parse(c)
                p = sf_setting_for_parameter(a, "l", "65")
                self.assertEqual(p.mode, expected)
                if mode == "constrain":
                    self.assertEqual(p.sigma_relative, 0.2)
                if mode == "fixed":
                    self.assertEqual(p.fixed_value, 1.0)
        c = read("settings_zll_alt.ini")
        c["zll"]["light_65"] = "constrain"
        self.reject(c, "light_65_sigma.*required")
        c = read("settings_zll_alt.ini")
        c["zll"]["light_65_sigma"] = ".2"
        self.reject(c, "only relevant")

    def test_free_overrides_global_truth_only_for_65(self):
        c = read("settings_zll_alt.ini")
        c["scale_factors"]["l"] = "truth"
        c["zll"]["light_65"] = "free"
        a = parse(c)
        self.assertEqual(sf_setting_for_parameter(a, "l", "65").mode, "float")
        self.assertEqual(sf_setting_for_parameter(a, "l", "70").mode, "truth")

    def test_invalid_sf_and_duplicate_policy(self):
        c = read()
        c["scale_factors"]["c"] = "auto"
        self.reject(c, "expected float")
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "settings.ini"
            p.write_text("[scale_factors]\nc=float\nc=truth\n")
            with self.assertRaisesRegex(ValueError, "already exists"):
                au.args_from_config(SimpleNamespace(settings_file=str(p)))

    def test_explicit_source_roles_are_independent(self):
        c = read("settings_combined_alt.ini")
        a = parse(c)
        self.assertEqual(a.fit_model.ttbar_sl.nominal_source, "ttbar_nonallhad_Sherpa")
        self.assertEqual(a.fit_model.zll.alternative_source, "Zll_Z_jets_MadGraph")
        self.assertEqual(a.fit_model.zll.nominal_source, "Zll_Z_jets_Sherpa")

    def test_yield_template_ownership_and_denominator(self):
        c = read("settings_zll_alt.ini")
        c["samples"]["zll_yields"] = "Zll_Z_jets_MadGraph"
        a = parse(c)
        self.assertEqual(
            a.fit_model.zll.nominal_source, "Zll_Z_jets_SherpaShape_MadGraphYield"
        )
        sources = resolve_yield_source_samples(
            a, "zll", source_kind="nominal", with_run_tag=False
        )
        self.assertEqual(sources[0], "Zll_Z_jets_MadGraph")
        del c["samples"]["zll_templates"]
        self.reject(c, "supply zll_yields and zll_templates together")

    def test_unknown_source_does_not_pass_by_generator_substring(self):
        c = read("settings_zll_alt.ini")
        c["samples"]["zll_nominal"] = "Zll_Z_jets_Sherpa_typo"
        c["samples"]["zll_templates"] = "Zll_Z_jets_Sherpa_typo"
        c["samples"]["zll_yields"] = "Zll_Z_jets_Sherpa_typo"
        self.reject(c, "Unknown primary source")

    def test_corrected_sherpa_components_are_required_and_explicit(self):
        c = read("settings/ttbar_sherpa_validation.ini")
        a = parse(c)
        self.assertEqual(a.sample_owners["ttbar_fixed"], "ttbar_dilep_PPy8_fixed")
        del c["samples"]["ttbar_fixed"]
        self.reject(c, "supply ttbar_calibrated and ttbar_fixed together")

    def test_renaming_fit_does_not_change_sources(self):
        c = read("settings_zll_alt.ini")
        a = parse(c)
        c["fit"]["name"] = "Herwig_Sherpa_Pythia"
        b = parse(c)
        self.assertEqual(a.fit_model, b.fit_model)

    def test_postprocess_keeps_exact_source_and_projection_implementations(self):
        import yaml
        from postprocess_context import load_context

        before = yaml.safe_load(
            (ROOT / "Fit/validation/config_refactor/before/postprocess.yml").read_text()
        )
        after = load_context(ROOT / "Postprocess/configs/postprocess.yml")
        for top in ("ttbar", "zll"):
            old_merge = before["jobs"]["merge"][top]
            new_merge = after.merge_settings(top)
            self.assertEqual(old_merge["source_dir"], new_merge["source_dir"])
            self.assertEqual(old_merge["output_dir"], new_merge["output_dir"])
            for name, entry in old_merge["outputs"].items():
                self.assertEqual(new_merge["outputs"][name], entry)

            old_split = before["jobs"]["split"][top]
            new_split = after.split_settings(top)
            for key, value in old_split.items():
                self.assertEqual(new_split[key], value, f"{top}.{key}")

        self.assertEqual(
            after.merge_settings("zll")["outputs"]["Zll_Z_jets_Powheg_Pythia_run3.root"],
            {
                "source_dir": "/home/leet/FF/output_histograms_sim_cali_Zll_Powheg_16_10",
                "inputs": ["Zll_Z_jets_Powheg_Pythia_run3.root"],
            },
        )
        self.assertEqual(
            after.split_settings("zll")["joint_hier3"]["parent_files"],
            ["Zll_Z_jets_Powheg_Pythia_run3.root"],
        )
        self.assertEqual(
            after.data["mappings"]["zll_madgraph_sherpa"]["statistics"],
            "yield_source",
        )

    def test_production_job_imports_do_not_import_diagnostics(self):
        import subprocess

        code = "import postprocess_jobs,sys;assert 'postprocess_diagnostics' not in sys.modules"
        import os

        env = {**os.environ, "PYTHONPATH": str(ROOT / "Postprocess") + ":" + str(ROOT)}
        subprocess.run([sys.executable, "-c", code], check=True, cwd=ROOT, env=env)


if __name__ == "__main__":
    unittest.main(verbosity=2)
