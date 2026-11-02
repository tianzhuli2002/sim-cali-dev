"""Keep the checked-in Postprocess inputs aligned with active FastFrames YAML."""

from pathlib import Path
import tempfile
import unittest

import yaml

from postprocess_context import load_context


REPO = Path(__file__).resolve().parents[1]
POSTPROCESS = REPO / "Postprocess" / "configs" / "postprocess.yml"


class PostprocessConfigAlignmentTests(unittest.TestCase):
    def test_active_zll_source_matches_fastframes_output_family(self):
        with POSTPROCESS.open() as stream:
            postprocess = yaml.safe_load(stream)
        with (REPO / "FastFramesConfig" / "ZllCalibration.yml").open() as stream:
            fastframes = yaml.safe_load(stream)
        configured_source = Path(
            postprocess["samples"]["zll"]["source_dir"]
        ).name
        fastframes_output = Path(
            fastframes["general"]["output_path_histograms"]
        ).name
        self.assertEqual(configured_source, fastframes_output)

    def test_configs_use_the_maintained_hadd_setup(self):
        config_dir = REPO / "Postprocess" / "configs"
        for name in ("postprocess.yml",):
            with self.subTest(config=name):
                path = config_dir / name
                context = load_context(path)
                setup = context.resolve_config_path(
                    context.execution["hadd_setup"]
                )
                self.assertEqual(setup, REPO / "Postprocess" / "hadd_setup.sh")
                self.assertTrue(setup.is_file(), setup)

    def test_output_root_override_is_resolved_for_isolated_production(self):
        context = load_context(
            POSTPROCESS, output_root_override="/tmp/postprocess-test-output"
        )
        self.assertEqual(context.output_root, Path("/tmp/postprocess-test-output"))
        self.assertEqual(
            context.merged_dir,
            Path("/tmp/postprocess-test-output") / "all",
        )

    def test_k1_closure_profile_can_disable_optional_raw_gn2_children(self):
        with POSTPROCESS.open() as stream:
            config = yaml.safe_load(stream)
        config["projections"]["ttbar"]["raw_gn2_pairs"] = []
        with tempfile.TemporaryDirectory(prefix="postprocess-empty-raw-gn2-") as folder:
            path = Path(folder) / "postprocess.yml"
            with path.open("w") as stream:
                yaml.safe_dump(config, stream)
            context = load_context(path)
        self.assertEqual(context.split_raw_gn2_pairs("ttbar"), ())
        self.assertEqual(context.split_selections("ttbar"), ("base", "WAnti90"))


if __name__ == "__main__":
    unittest.main()
