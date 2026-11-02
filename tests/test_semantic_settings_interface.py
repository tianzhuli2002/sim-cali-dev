from __future__ import annotations

import argparse
import configparser
from pathlib import Path
import sys
import tempfile
import unittest
import warnings


ROOT = Path(__file__).resolve().parents[1]
FIT_SRC = ROOT / "Fit" / "src"
for import_root in (ROOT, FIT_SRC):
    if str(import_root) not in sys.path:
        sys.path.insert(0, str(import_root))

from config_tools import legacy_settings as arguments_utils
from config_tools.resolved_settings import resolved_settings_payload
from config_tools.legacy_settings import write_resolved_settings
from config_tools.trex_model import build_model


EXAMPLES = ROOT / "Fit/settings/examples/physics_models"
LEGACY_SHARED = ROOT / "Fit/settings/fullstat_run3/ttbar_base.ini"
CDI = ROOT / "Fit/comb_CDI/CalibrationResults/analyses/2026-03-RUN3-MC23-official"
CAMPAIGN = ROOT / "Fit/2026-10-01-fit-campaign"
B1 = ROOT / "Fit/settings/fullstat_run3/experimental/ttbar_sherpa_blep_b1_process_owned.ini"


def parse(path: Path):
    return arguments_utils.args_from_config(argparse.Namespace(
        settings_file=str(path), mode="development", dry_run=True,
        postprocess_root_override=None,
    ))


class SemanticSettingsInterfaceTests(unittest.TestCase):
    def test_canonical_examples_resolve_to_semantic_choices(self):
        shared = parse(EXAMPLES / "ttbar_shared_w_composition.ini")
        one_charm = parse(EXAMPLES / "ttbar_one_charm_composition.ini")
        zll = parse(EXAMPLES / "zll_direct_gn2v01.ini")

        self.assertTrue(shared.blep_include_complement)
        self.assertEqual(shared.blep_selection_name, "WAnti90")
        self.assertEqual(shared.blep_wmax_transfer.transfer_process, "nominal_ttbar")
        self.assertEqual(shared.wprobe_norms.rate_model, "per_pt_pair")
        self.assertEqual(shared.wprobe_norms.composition_model, "fixed")
        self.assertEqual(one_charm.wprobe_norms.composition_model, "one_charm_ratio")
        self.assertEqual(zll.zll_parent_tagger, "GN2v01")
        self.assertEqual(zll.zll_norms.rate_model, "per_flavour_pt")
        self.assertEqual(zll.zll_score_split.threshold, 0.90)

    def test_legacy_settings_warn_but_resolve_to_same_model(self):
        legacy_config = configparser.ConfigParser(interpolation=None)
        legacy_config.read(LEGACY_SHARED)
        # Keep this equivalence focused on the settings-to-model translation;
        # make CDI policy irrelevant to construction of the comparison model.
        legacy_config.set("scale_factors", "b", "float")
        legacy_config.set("scale_factors", "c", "float")
        legacy_config.set("scale_factors", "l", "float")
        legacy_config.set("paths", "postprocess_root", "/data/leet/FFTutorial/sim_cali_postprocess_5_9")
        legacy_config.set("paths", "output_root", "/tmp/settings_equivalence")
        legacy_config.set("cdi", "base_dir", str(CDI))
        canonical_config = configparser.ConfigParser(interpolation=None)
        canonical_config.read_dict({section: dict(legacy_config[section])
                                    for section in legacy_config.sections()})

        blep = {key: legacy_config.get("normalisation.blep", key)
                for key in ("bottom", "bottom_pt_bins", "charm", "charm_pt_bins", "light", "light_pt_bins")}
        wprobe = {key: legacy_config.get("normalisation.wprobe", key)
                  for key in ("model", "pt_bins")}
        canonical_config.remove_section("normalisation.blep")
        canonical_config.remove_section("normalisation.wprobe")
        canonical_config.remove_option("regions", "blep_selection")
        canonical_config.remove_section("region_split.blep_untagged_mlb")
        canonical_config.add_section("ttbar.blep")
        canonical_config.set("ttbar.blep", "enabled", "true")
        canonical_config.set("ttbar.blep", "selection", "WAnti90")
        canonical_config.set("ttbar.blep", "include_complement", "false")
        canonical_config.set("ttbar.blep", "rate_model", "shared_parent")
        for key, value in blep.items():
            canonical_config.set("ttbar.blep", key, value)
        canonical_config.add_section("ttbar.blep.untagged_mlb")
        canonical_config.set("ttbar.blep.untagged_mlb", "enabled", "true")
        canonical_config.set("ttbar.blep.untagged_mlb", "preset", "run3_four_bins")
        canonical_config.add_section("ttbar.wprobe")
        canonical_config.set("ttbar.wprobe", "enabled", "true")
        canonical_config.set("ttbar.wprobe", "rate_model", "per_pt_pair")
        canonical_config.set("ttbar.wprobe", "composition_model", "fixed")
        canonical_config.set("ttbar.wprobe", "pt_bins", wprobe["pt_bins"])

        with tempfile.TemporaryDirectory() as temp_dir:
            canonical_path = Path(temp_dir) / "canonical.ini"
            legacy_path = Path(temp_dir) / "legacy.ini"
            with legacy_path.open("w", encoding="utf-8") as stream:
                legacy_config.write(stream)
            with canonical_path.open("w", encoding="utf-8") as stream:
                canonical_config.write(stream)
            with self.assertWarnsRegex(FutureWarning, "Legacy Fit physics settings"):
                old = parse(legacy_path)
            new = parse(canonical_path)

            old_model = build_model(old)
            new_model = build_model(new)
            self.assertEqual(old_model.regions, new_model.regions)
            self.assertEqual(old_model.samples, new_model.samples)
            self.assertEqual(old_model.norm_factors, new_model.norm_factors)
            self.assertEqual(
                (old.wprobe_norms.rate_model, old.wprobe_norms.composition_model),
                (new.wprobe_norms.rate_model, new.wprobe_norms.composition_model),
            )
            self.assertEqual(len(old_model.regions), len(new_model.regions))
            self.assertEqual(len(old_model.samples), len(new_model.samples))
            self.assertEqual(len(old_model.norm_factors), len(new_model.norm_factors))

    def test_invalid_semantic_combinations_fail_loudly(self):
        original = (EXAMPLES / "ttbar_shared_w_composition.ini").read_text(encoding="utf-8")
        cases = (
            (original.replace("include_complement = true", "include_complement = false"),
             "requires include_complement=true"),
            (original.replace("transfer_process = nominal_ttbar", "transfer_process = all_samples"),
             "supports only nominal_ttbar"),
            (original.replace("composition_model = fixed", "composition_model = fixed") +
             "\n[ttbar.wprobe.one_charm]\npolicy = float\ngrouping = charm_pt\ncharm_pt_bins = [20, 40]\n",
             "invalid when composition_model=fixed"),
        )
        for content, message in cases:
            with self.subTest(message=message), tempfile.TemporaryDirectory() as temp_dir:
                path = Path(temp_dir) / "invalid.ini"
                path.write_text(content, encoding="utf-8")
                with self.assertRaisesRegex(ValueError, message):
                    parse(path)

    def test_reconstruction_transfer_is_not_silently_enabled(self):
        content = (EXAMPLES / "ttbar_shared_w_composition.ini").read_text(encoding="utf-8")
        content += "\n[ttbar.wprobe.reconstruction]\nenabled = true\n"
        with tempfile.TemporaryDirectory() as temp_dir:
            path = Path(temp_dir) / "future_reconstruction.ini"
            path.write_text(content, encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "not implemented"):
                parse(path)

    def test_cvs_light_threshold_is_configurable_only_on_source_axis_edges(self):
        original = (EXAMPLES / "zll_direct_gn2v01.ini").read_text(encoding="utf-8")
        with tempfile.TemporaryDirectory() as temp_dir:
            path = Path(temp_dir) / "zll_threshold.ini"
            path.write_text(original.replace("threshold = 0.90", "threshold = 0.88"), encoding="utf-8")
            self.assertEqual(parse(path).zll_score_split.threshold, 0.88)
            path.write_text(original.replace("threshold = 0.90", "threshold = 0.91"), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "exact"):
                parse(path)

    def test_raw_gn2_fixed_preset_does_not_expose_a_fake_threshold(self):
        original = (EXAMPLES / "ttbar_one_charm_composition.ini").read_text(encoding="utf-8")
        with tempfile.TemporaryDirectory() as temp_dir:
            path = Path(temp_dir) / "raw_gn2_threshold.ini"
            path.write_text(original.replace("preset = threshold_6", "preset = threshold_6\nthreshold = 8"), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "Unknown semantic settings"):
                parse(path)

    def test_snapshot_describes_process_owned_transfer(self):
        args = parse(EXAMPLES / "ttbar_shared_w_composition.ini")
        payload = resolved_settings_payload(args)
        transfer = payload["ttbar"]["blep"]["transfer"]
        self.assertEqual(transfer["process_owner"], "nominal_ttbar")
        self.assertTrue(transfer["conserves_parent_yield"])
        self.assertEqual(transfer["unrelated_backgrounds"], "unchanged")
        with tempfile.TemporaryDirectory() as temp_dir:
            config = Path(temp_dir) / "generated.config"
            snapshot = write_resolved_settings(args, config)
            self.assertTrue(snapshot.is_file())
            self.assertIn("composition_model: fixed", snapshot.read_text(encoding="utf-8"))

    def test_campaign_reference_b_l_ep_matches_validated_b1_submodel(self):
        reference = parse(CAMPAIGN / "settings/alt_mc/ttbar/TT_A01_comp_sharedW_ref.ini")
        validated = parse(B1)
        for field in (
            "blep_norms", "blep_wmax_transfer", "blep_selection_name",
            "blep_include_complement", "blep_tagging_reference_category",
            "electron_fail90_mlb", "blep_score_split",
        ):
            with self.subTest(field=field):
                self.assertEqual(getattr(reference, field), getattr(validated, field))
        self.assertNotEqual(
            reference.wprobe_norms.composition_model,
            validated.wprobe_norms.composition_model,
            "B1's experimental W composition is intentionally not copied into TT_A01",
        )

    def test_global_tagger_is_rejected_and_combined_tagger_is_direct(self):
        content = (EXAMPLES / "ttbar_shared_w_composition.ini").read_text(encoding="utf-8")
        content = content.replace("[fit]\n", "[fit]\ntagger = GN2v01\n", 1)
        with tempfile.TemporaryDirectory() as temp_dir:
            path = Path(temp_dir) / "global_tagger.ini"
            path.write_text(content, encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "fit-global tagger"):
                parse(path)

        combined = (CAMPAIGN / "settings/alt_mc/combined/CB_A00_direct_ref.ini").read_text(encoding="utf-8")
        with tempfile.TemporaryDirectory() as temp_dir:
            path = Path(temp_dir) / "mixed_tagger.ini"
            path.write_text(combined.replace("tagger = GN2v01", "tagger = GN2Flip"), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "combined fits require direct"):
                parse(path)

    def test_zll_taggers_are_topology_local(self):
        direct_text = (EXAMPLES / "zll_direct_gn2v01.ini").read_text(encoding="utf-8")
        flip_text = direct_text.replace("tagger = GN2v01", "tagger = GN2Flip")
        with tempfile.TemporaryDirectory() as temp_dir:
            direct_path = Path(temp_dir) / "direct.ini"
            flip_path = Path(temp_dir) / "flip.ini"
            direct_path.write_text(direct_text, encoding="utf-8")
            flip_path.write_text(flip_text, encoding="utf-8")
            direct = parse(direct_path)
            flip = parse(flip_path)
        self.assertEqual(direct.calibration_profile, flip.calibration_profile)
        self.assertEqual(direct.zll_parent_tagger, "GN2v01")
        self.assertEqual(flip.zll_parent_tagger, "GN2Flip")
        self.assertEqual(direct.zll_norms, flip.zll_norms)
        self.assertEqual(direct.scale_factor_settings, flip.scale_factor_settings)

    def test_resolved_snapshot_records_absolute_inputs_and_normfactor_attachments(self):
        args = parse(CAMPAIGN / "settings/alt_mc/ttbar/TT_A01_comp_sharedW_ref.ini")
        with tempfile.TemporaryDirectory() as temp_dir:
            config = Path(temp_dir) / "generated.config"
            config.write_text(
                "NormFactor: SFb_pcbt90_20_40\n"
                "  Nominal: 1\n"
                "  Min: 0.1\n"
                "  Max: 3\n"
                "  Samples: ttbar_signal_A90, ttbar_signal_X90\n\n",
                encoding="utf-8",
            )
            payload = resolved_settings_payload(args, config)
        files = payload["samples"]["resolved_files"]["ttbar"]["observed"]
        self.assertTrue(files["ttbar_nonallhad"]["merged_exists"])
        self.assertTrue(Path(files["ttbar_nonallhad"]["splitByPt"]).is_absolute())
        self.assertIn("SFb_pcbt90_20_40", payload["generated_norm_factors"])
        self.assertEqual(
            payload["generated_norm_factor_records"][0]["samples"],
            ["ttbar_signal_A90", "ttbar_signal_X90"],
        )


if __name__ == "__main__":
    unittest.main()
