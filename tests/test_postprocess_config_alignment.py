"""Keep the checked-in Postprocess inputs aligned with active FastFrames YAML."""

from pathlib import Path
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
            postprocess["jobs"]["merge"]["zll"]["source_dir"]
        ).name
        fastframes_output = Path(
            fastframes["general"]["output_path_histograms"]
        ).name
        self.assertEqual(configured_source, fastframes_output)

    def test_configs_use_the_maintained_hadd_setup(self):
        config_dir = REPO / "Postprocess" / "configs"
        for name in ("postprocess.yml", "postprocess_ttbar_sherpa.yml"):
            with self.subTest(config=name):
                path = config_dir / name
                context = load_context(path)
                setup = context.resolve_config_path(
                    context.execution["hadd_setup"]
                )
                self.assertEqual(setup, REPO / "Postprocess" / "hadd_setup.sh")
                self.assertTrue(setup.is_file(), setup)


if __name__ == "__main__":
    unittest.main()
