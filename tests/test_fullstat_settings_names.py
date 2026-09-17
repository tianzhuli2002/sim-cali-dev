from __future__ import annotations

import configparser
import re
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
SETTINGS = REPO / "Fit" / "settings" / "fullstat_run3"

EXPECTED = {
    "ttbar_base.ini",
    "ttbar_base_plus_raw_gn2.ini",
    "ttbar_base_plus_raw_gn2_extended.ini",
    "ttbar_base_plus_raw_gn2_factorised_one_charm.ini",
    "ttbar_base_plus_raw_gn2_factorised_one_charm_cvsb_pcbt100.ini",
    "ttbar_base_plus_raw_gn2_d1c_max_100x90.ini",
    "ttbar_base_plus_raw_gn2_exact1c_100x90.ini",
    "ttbar_base_plus_raw_gn2_ordered_c_vs_light_100x90.ini",
    "ttbar_base_plus_raw_gn2_factorised_one_charm_d1c_100x90.ini",
    "ttbar_base_plus_raw_gn2_factorised_one_charm_d1c_all_parents.ini",
    "ttbar_base_plus_raw_gn2_factorised_one_charm_d1c_all_parents_migration_float.ini",
    "ttbar_base_plus_raw_gn2_factorised_one_charm_d1c_all_parents_migration_g10.ini",
    "ttbar_base_plus_raw_gn2_factorised_one_charm_d1c_all_parents_migration_g20.ini",
    "ttbar_base_plus_raw_gn2_factorised_one_charm_d1c_all_parents_migration_g30.ini",
    "ttbar_base_plus_raw_gn2_factorised_one_charm_d1c_all_parents_migration_per_parent_blep_charm_g10.ini",
    "ttbar_base_plus_raw_gn2_factorised_one_charm_d1c_all_parents_migration_per_parent_blep_charm_g20.ini",
    "zll_base_independent_norms.ini",
    "zll_base_factorised_norms.ini",
    "zll_base_independent_norms_plus_c_vs_light_90to85.ini",
    "zll_base_factorised_norms_plus_c_vs_light_90to85.ini",
    "zll_base_independent_norms_plus_c_vs_light_90to85_85to77.ini",
    "zll_base_independent_norms_plus_c_vs_light_90to85_ternary.ini",
}


class FullstatSettingsNamesTest(unittest.TestCase):
    def test_descriptive_settings_are_present_and_numbered_ids_are_absent(self):
        names = {path.name for path in SETTINGS.glob("*.ini")}
        self.assertTrue(EXPECTED <= names, sorted(EXPECTED - names))
        opaque = sorted(name for name in names if re.match(r"^[TZ]\d", name))
        self.assertEqual(opaque, [])

    def test_every_descriptive_setting_is_parseable_and_self_identifies(self):
        for name in sorted(EXPECTED):
            with self.subTest(name=name):
                config = configparser.ConfigParser(interpolation=None)
                self.assertEqual(config.read(SETTINGS / name), [str(SETTINGS / name)])
                self.assertTrue(config.has_section("fit"))
                self.assertTrue(config.get("fit", "name"))
                self.assertTrue(config.has_section("paths"))
                self.assertTrue(config.get("paths", "output_root"))


if __name__ == "__main__":
    unittest.main()
