from __future__ import annotations

from collections import Counter
import os
from pathlib import Path
import re
import sys
import unittest

import yaml
from sample_naming import (
    DEPRECATED_ACTIVE_STEMS,
    MIGRATION_STEMS,
    TTBAR_STEMS,
    UNUSED_VALIDATION_STEMS,
    ZLL_STEMS,
    is_mapped_primary_stem,
)

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "Fit" / "src"))
from config_tools import arguments_utils
from config_tools.fit_model import classify_sample, resolve_fit_model


ROOT = Path(__file__).resolve().parents[1]
TTBAR = ROOT / "FastFramesConfig/TtbarSingleLeptonCalibration.yml"
ZLL = ROOT / "FastFramesConfig/ZllCalibration.yml"
POSTPROCESS = ROOT / "Postprocess/configs/postprocess.yml"
DATASETS = Path(os.environ.get("SIM_CALI_DATASETS", "/data/leet/ntuples/datasets.txt"))
ACTIVE_SETTINGS = tuple(
    ROOT / "Fit" / name
    for name in (
        "settings_combined.ini", "settings_combined_alt.ini",
        "settings_ttbar_sl.ini", "settings_ttbar_sl_alt_base.ini",
        "settings_ttbar_sl_alt_charm_factorised.ini",
        "settings_zll.ini", "settings_zll_alt.ini",
        "settings_zll_factorised.ini", "settings_zll_alt_factorised.ini",
    )
)

CAMPAIGN_FROM_TAG = {"r13144": "mc20a", "r13145": "mc20d", "r13167": "mc20e"}
CAMPAIGN_FROM_SIMULATION_TAG = {
    "4159": "mc23a",
    "4162": "mc23d",
    "4369": "mc23e",
}
YEAR_FROM_CAMPAIGN = {"mc20a": "2016", "mc20d": "2017", "mc20e": "2018"}
VALID_SIMULATION_TYPES = {"data", "fullsim", "fastsim"}


def load(path: Path) -> dict:
    with path.open() as source:
        return yaml.safe_load(source)


def pair_map(config: dict) -> dict[tuple[int, str], str]:
    result = {}
    for sample in config["samples"]:
        for dsid in sample["dsids"]:
            for campaign in sample["campaigns"]:
                key = (dsid, campaign)
                if key in result:
                    raise AssertionError(f"duplicate {key}: {result[key]} and {sample['name']}")
                result[key] = sample["name"]
    return result


def supplied_datasets(
    active_maps: dict[Path, dict[tuple[int, str], str]],
) -> list[tuple[str, int | None, str | None, str]]:
    result = []
    # datasets.txt also contains diagnostic productions. Restrict this coverage
    # check to exact DSID/campaign pairs used by the active FastFrames configs.
    active_pairs = {
        "ttbar": set(active_maps[TTBAR]),
        "zll": set(active_maps[ZLL]),
    }
    active_dsids = {
        dsid for pairs in active_pairs.values() for dsid, _ in pairs
    }
    for dataset in DATASETS.read_text().splitlines():
        if "periodAllYear" in dataset:
            year = re.search(r"grp(1[5-8])_", dataset).group(1)
            result.append((dataset, None, None, f"20{year}"))
            continue
        dsid = int(re.search(r"user\.leet\.(\d+)\.", dataset).group(1))
        if dsid not in active_dsids:
            continue
        release = re.search(r"_(r\d+)(?:_|\.)", dataset)
        simulation = re.search(r"_s(\d+)_r\d+", dataset)
        campaign = (
            CAMPAIGN_FROM_TAG.get(release.group(1))
            if release
            else None
        )
        if campaign is None and simulation:
            campaign = CAMPAIGN_FROM_SIMULATION_TAG.get(simulation.group(1))
        if campaign is None:
            raise AssertionError(
                f"Cannot resolve campaign tags for active dataset: {dataset}"
            )
        available_channels = [
            channel
            for channel, pairs in active_pairs.items()
            if (dsid, campaign) in pairs
        ]
        if not available_channels:
            continue
        if len(available_channels) == 1:
            channel = available_channels[0]
        elif "CNF_1LS_X" in dataset:
            channel = "ttbar"
        elif any(token in dataset for token in ("CNF_2LOSZ_", "TtNT_2L_2Lsys")):
            channel = "zll"
        else:
            raise AssertionError(
                f"Cannot resolve active dataset channel: {dataset}"
            )
        result.append((dataset, dsid, campaign, channel))
    return result


class FastFramesSampleConfigTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.configs = {path: load(path) for path in (TTBAR, ZLL)}
        cls.maps = {path: pair_map(config) for path, config in cls.configs.items()}

    def test_sample_structure_and_uniqueness(self) -> None:
        for path, config in self.configs.items():
            samples = config.get("samples")
            self.assertIsInstance(samples, list, path)
            names = [sample.get("name") for sample in samples]
            self.assertFalse([name for name in names if not name], path)
            self.assertFalse([name for name, count in Counter(names).items() if count > 1], path)
            for sample in samples:
                with self.subTest(path=path.name, sample=sample["name"]):
                    self.assertIn(sample.get("simulation_type"), VALID_SIMULATION_TYPES)
                    self.assertTrue(sample.get("dsids"))
                    self.assertTrue(sample.get("campaigns"))
                    self.assertEqual(len(sample["dsids"]), len(set(sample["dsids"])))
                    self.assertEqual(len(sample["campaigns"]), len(set(sample["campaigns"])))
                    if sample["simulation_type"] == "data":
                        self.assertEqual(sample["dsids"], [0])
                        year = sample["name"].rsplit("_", 1)[-1]
                        self.assertEqual(sample["campaigns"], [year])

    def test_supplied_dataset_coverage(self) -> None:
        if not DATASETS.is_file():
            self.skipTest(
                f"external dataset inventory is unavailable: {DATASETS}; "
                "set SIM_CALI_DATASETS to validate it"
            )
        seen = Counter()
        for dataset, dsid, campaign, channel in supplied_datasets(self.maps):
            if dsid is None:
                expected = "Zll_data_" + channel
                self.assertIn(expected, {s["name"] for s in self.configs[ZLL]["samples"]})
                seen[dataset] += 1
                continue
            targets = (TTBAR,) if channel == "ttbar" else (ZLL,)
            for target in targets:
                self.assertIn((dsid, campaign), self.maps[target], dataset)
            seen[dataset] += 1
        self.assertTrue(seen)
        self.assertTrue(all(count == 1 for count in seen.values()))

    def test_channel_names_are_collision_safe_and_canonical(self) -> None:
        for path, stems in ((TTBAR, TTBAR_STEMS + UNUSED_VALIDATION_STEMS), (ZLL, ZLL_STEMS)):
            for sample in self.configs[path]["samples"]:
                stem = sample["name"].rsplit("_", 1)[0]
                self.assertIn(stem, stems, sample["name"])
        self.assertTrue(all(sample["name"].startswith("Zll_") for sample in self.configs[ZLL]["samples"]))

    def test_exact_migration_examples(self) -> None:
        self.assertEqual(MIGRATION_STEMS["ttbar"]["ttbar_singlelep"], "ttbar_nonallhad")
        self.assertEqual(MIGRATION_STEMS["ttbar"]["Wenu_1_jets"], "W_jets_Sherpa")
        self.assertEqual(MIGRATION_STEMS["zll"]["Zee_1_jets"], "Zll_Z_jets_Sherpa")
        self.assertEqual(MIGRATION_STEMS["zll"]["data"], "Zll_data")
        canonical = set(TTBAR_STEMS + ZLL_STEMS + UNUSED_VALIDATION_STEMS)
        for channel, mapping in MIGRATION_STEMS.items():
            for old, new in mapping.items():
                with self.subTest(channel=channel, old=old):
                    self.assertIn(new, canonical)

    def test_run2_campaign_and_cross_section_configuration(self) -> None:
        for path, config in self.configs.items():
            general = config["general"]
            self.assertTrue({"mc20a", "mc20d", "mc20e"} <= set(general["luminosity"]))
            campaign_files = {
                campaign: files
                for item in general["xsection_files"]
                for campaign in item["campaigns"]
                for files in [item["files"]]
            }
            for campaign in ("mc20a", "mc20d", "mc20e"):
                self.assertTrue(any("PMGxsecDB_mc16.txt" in item for item in campaign_files[campaign]))

    def test_postprocess_uses_exact_canonical_inputs(self) -> None:
        merge = load(POSTPROCESS)["samples"]
        for channel in ("ttbar", "zll"):
            all_inputs = []
            for output, spec in merge[channel]["outputs"].items():
                self.assertIn("inputs", spec, output)
                self.assertNotIn("datasets", spec, output)
                self.assertTrue(spec["inputs"], output)
                all_inputs.extend(spec["inputs"])
            self.assertEqual(len(all_inputs), len(set(all_inputs)), channel)
        configured_zll_inputs = {
            name for spec in merge["zll"]["outputs"].values() for name in spec["inputs"]
        }
        if DATASETS.is_file():
            for dataset, dsid, campaign, channel in supplied_datasets(self.maps):
                if channel != "zll" or dsid is None or campaign not in {"mc23a", "mc23d", "mc23e"}:
                    continue
                expected = self.maps[ZLL][(dsid, campaign)] + ".root"
                self.assertIn(expected, configured_zll_inputs, dataset)

        for path, channel in ((TTBAR, "ttbar"), (ZLL, "zll")):
            input_counts = Counter(
                name
                for spec in merge[channel]["outputs"].values()
                for name in spec["inputs"]
            )

            def component_is_active(sample_name: str) -> bool:
                stem, year = sample_name.rsplit("_", 1)
                run_period = (
                    "run2" if year in {"2015", "2016", "2017", "2018"}
                    else "run3"
                )
                return (
                    stem not in UNUSED_VALIDATION_STEMS
                    and f"{stem}_{run_period}.root" in merge[channel]["outputs"]
                )

            for sample in self.configs[path]["samples"]:
                expected = sample["name"] + ".root"
                if not component_is_active(sample["name"]):
                    self.assertEqual(input_counts[expected], 0, expected)
                else:
                    self.assertEqual(input_counts[expected], 1, expected)
            active_outputs = {
                sample["name"] + ".root"
                for sample in self.configs[path]["samples"]
                if component_is_active(sample["name"])
            }
            separately_sourced_outputs = {
                output
                for output, spec in merge[channel]["outputs"].items()
                if "source_dir" in spec and output not in active_outputs
            }
            self.assertEqual(
                set(input_counts) - active_outputs,
                separately_sourced_outputs,
                channel,
            )

        active_text = "\n".join(path.read_text() for path in (TTBAR, ZLL, POSTPROCESS))
        self.assertNotRegex(active_text, r"ZjetsCalib\.")
        self.assertNotRegex(active_text, r"Period[ADE]")

    def test_fit_settings_and_source_model_use_only_canonical_names(self) -> None:
        allowed = set(TTBAR_STEMS + ZLL_STEMS)
        for path in ACTIVE_SETTINGS:
            parser = arguments_utils.parser_arguments()
            args = arguments_utils.args_from_config(
                parser.parse_args(["--settings", str(path)]), parser
            )
            groups = args.sample_groups
            sources = args.sample_sources
            for value in (*groups.values(), *sources.values()):
                for token in (item.strip() for item in value.split(",") if item.strip()):
                    is_mapped_source = any(
                        is_mapped_primary_stem(token, topology)
                        for topology in ("ttbar", "zll")
                    )
                    self.assertTrue(
                        token in allowed or is_mapped_source,
                        f"{path.name}: {token}",
                    )
            model = resolve_fit_model(args)
            self.assertEqual(model.calibration_profile, args.calibration_profile)

        for deprecated in DEPRECATED_ACTIVE_STEMS:
            self.assertEqual(classify_sample(deprecated).role, "other", deprecated)


if __name__ == "__main__":
    unittest.main()
