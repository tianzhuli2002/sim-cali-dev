from __future__ import annotations

import tempfile
import unittest
from pathlib import Path
import sys

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))

import rename_fullstat_settings as migrate  # noqa: E402


class RenameFullstatSettingsTests(unittest.TestCase):
    def _repo(self, root: Path) -> Path:
        settings = root / "Fit/settings/fullstat_run3"
        settings.mkdir(parents=True)
        for index, (old, _) in enumerate(migrate.RENAMES.items()):
            (settings / old).write_text(
                f"[fit]\nname = synthetic_{index}\n\n[paths]\noutput_root = out_{index}\n"
            )

        (root / "Fit").mkdir(exist_ok=True)
        (root / "Fit/README.md").write_text(
            migrate.FIT_README_OLD + "\n"
        )

        tests = root / "tests"
        tests.mkdir()
        (tests / "test_d1c_migration.py").write_text(
            'value = REPO / "Fit/settings/fullstat_run3/T6.ini"\n'
        )
        (tests / "test_zll_score_parent_contract.py").write_text(
            '\n'.join((
                'Z3 = REPO / "Fit" / "settings" / "fullstat_run3" / "Z3.ini"',
                'a = _parse(Z3)',
                'b = Z3.read_text()',
                'c = "Z3_fold.ini"',
                'd = "Z3_bad.ini"',
                '',
            ))
        )
        (tests / "test_zll_fullstat_settings_contract.py").write_text(
            '"""Static regression for the intended full-statistics Z0--Z5 model matrix."""\n'
        )
        return root

    def test_apply_preserves_ini_bytes_and_updates_references(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = self._repo(Path(tmp))
            before = {
                old: (root / migrate.SETTINGS_REL / old).read_bytes()
                for old in migrate.RENAMES
            }
            migrate.check_ready(root)
            migrate.apply_migration(root)
            migrate.verify_migration(root)

            for old, new in migrate.RENAMES.items():
                self.assertFalse((root / migrate.SETTINGS_REL / old).exists())
                self.assertEqual(
                    (root / migrate.SETTINGS_REL / new).read_bytes(), before[old]
                )

            d1c = (root / "tests/test_d1c_migration.py").read_text()
            self.assertIn("ttbar_base_plus_raw_gn2_factorised_one_charm_d1c_all_parents.ini", d1c)
            self.assertNotIn("T6.ini", d1c)

            zll = (root / "tests/test_zll_score_parent_contract.py").read_text()
            self.assertIn("ZLL_FACTORISED_SPLIT", zll)
            self.assertNotIn("Z3.ini", zll)

    def test_mixed_state_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = self._repo(Path(tmp))
            old = root / migrate.SETTINGS_REL / "T0.ini"
            new = root / migrate.SETTINGS_REL / migrate.RENAMES["T0.ini"]
            new.write_bytes(old.read_bytes())
            with self.assertRaisesRegex(RuntimeError, "Mixed settings state"):
                migrate.check_ready(root)
            with self.assertRaisesRegex(RuntimeError, "Both old and new settings"):
                migrate.apply_migration(root)


if __name__ == "__main__":
    unittest.main()
