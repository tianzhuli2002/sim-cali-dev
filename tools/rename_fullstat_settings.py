#!/usr/bin/env python3
"""Rename opaque full-statistics settings files to descriptive names.

This migration is intentionally separate from the git patch so the patch itself
is additive and robust against unrelated source edits.  The migration preserves
all INI bytes, updates the small set of maintained source references that use
those filenames, and verifies that no maintained text file still references an
old numbered filename.

Usage:
    python3 tools/rename_fullstat_settings.py --check
    python3 tools/rename_fullstat_settings.py --apply
    python3 tools/rename_fullstat_settings.py --verify
"""
from __future__ import annotations

import argparse
from pathlib import Path
import re
import sys


SETTINGS_REL = Path("Fit/settings/fullstat_run3")

RENAMES = {
    "T0.ini": "ttbar_base.ini",
    "T1.ini": "ttbar_base_plus_raw_gn2.ini",
    "T2.ini": "ttbar_base_plus_raw_gn2_extended.ini",
    "T3.ini": "ttbar_base_plus_raw_gn2_factorised_one_charm.ini",
    "T4_MAX.ini": "ttbar_base_plus_raw_gn2_d1c_max_100x90.ini",
    "T4_EXACT.ini": "ttbar_base_plus_raw_gn2_exact1c_100x90.ini",
    "T4_ORDERED.ini": "ttbar_base_plus_raw_gn2_ordered_c_vs_light_100x90.ini",
    "T5.ini": "ttbar_base_plus_raw_gn2_factorised_one_charm_d1c_100x90.ini",
    "T6.ini": "ttbar_base_plus_raw_gn2_factorised_one_charm_d1c_all_parents.ini",
    "T7_FLOAT.ini": (
        "ttbar_base_plus_raw_gn2_factorised_one_charm_d1c_all_parents_"
        "migration_float.ini"
    ),
    "T7_G10.ini": (
        "ttbar_base_plus_raw_gn2_factorised_one_charm_d1c_all_parents_"
        "migration_g10.ini"
    ),
    "T7_G20.ini": (
        "ttbar_base_plus_raw_gn2_factorised_one_charm_d1c_all_parents_"
        "migration_g20.ini"
    ),
    "T7_G30.ini": (
        "ttbar_base_plus_raw_gn2_factorised_one_charm_d1c_all_parents_"
        "migration_g30.ini"
    ),
    "T7_PARENT_G10.ini": (
        "ttbar_base_plus_raw_gn2_factorised_one_charm_d1c_all_parents_"
        "migration_per_parent_blep_charm_g10.ini"
    ),
    "T7_PARENT_G20.ini": (
        "ttbar_base_plus_raw_gn2_factorised_one_charm_d1c_all_parents_"
        "migration_per_parent_blep_charm_g20.ini"
    ),
    "Z0.ini": "zll_base_independent_norms.ini",
    "Z1.ini": "zll_base_factorised_norms.ini",
    "Z2.ini": "zll_base_independent_norms_plus_c_vs_light_90to85.ini",
    "Z3.ini": "zll_base_factorised_norms_plus_c_vs_light_90to85.ini",
    "Z4.ini": (
        "zll_base_independent_norms_plus_c_vs_light_90to85_85to77.ini"
    ),
    "Z5.ini": (
        "zll_base_independent_norms_plus_c_vs_light_90to85_ternary.ini"
    ),
}

D1C_OLD = 'REPO / "Fit/settings/fullstat_run3/T6.ini"'
D1C_NEW = (
    'REPO / "Fit/settings/fullstat_run3/'
    'ttbar_base_plus_raw_gn2_factorised_one_charm_d1c_all_parents.ini"'
)

ZLL_OLD_DECL = 'Z3 = REPO / "Fit" / "settings" / "fullstat_run3" / "Z3.ini"'
ZLL_NEW_DECL = "\n".join(
    (
        "ZLL_FACTORISED_SPLIT = (",
        '    REPO / "Fit" / "settings" / "fullstat_run3"',
        '    / "zll_base_factorised_norms_plus_c_vs_light_90to85.ini"',
        ")",
    )
)

FIT_README_OLD = (
    "defaults. The full-statistics matrix settings are in\n"
    "`Fit/settings/fullstat_run3/` (`T0.ini`–`T7_PARENT_G20.ini` and `Z0.ini`–`Z5.ini`)."
)
FIT_README_NEW = (
    "defaults. The full-statistics matrix settings are in `Fit/settings/fullstat_run3/`\n"
    "and use descriptive filenames; `Fit/settings/fullstat_run3/README.md` summarises\n"
    "the change represented by each file relative to its baseline."
)

ZLL_CONTRACT_TEXT = '''"""Static regression for the intended full-statistics Zll model matrix."""

from __future__ import annotations

import configparser
from pathlib import Path
import unittest

REPO = Path(__file__).resolve().parents[1]
SETTINGS = REPO / "Fit" / "settings" / "fullstat_run3"

INDEPENDENT_BASE = "zll_base_independent_norms"
FACTORISED_BASE = "zll_base_factorised_norms"
INDEPENDENT_SPLIT_9085 = "zll_base_independent_norms_plus_c_vs_light_90to85"
FACTORISED_SPLIT_9085 = "zll_base_factorised_norms_plus_c_vs_light_90to85"
INDEPENDENT_SPLIT_9085_8577 = (
    "zll_base_independent_norms_plus_c_vs_light_90to85_85to77"
)
INDEPENDENT_TERNARY_9085 = (
    "zll_base_independent_norms_plus_c_vs_light_90to85_ternary"
)


def _read(name: str) -> configparser.ConfigParser:
    config = configparser.ConfigParser(interpolation=None)
    if not config.read(SETTINGS / f"{name}.ini"):
        raise FileNotFoundError(name)
    return config


class ZllFullstatSettingsContractTests(unittest.TestCase):
    def test_common_physical_contract(self):
        for name in (
            INDEPENDENT_BASE,
            FACTORISED_BASE,
            INDEPENDENT_SPLIT_9085,
            FACTORISED_SPLIT_9085,
            INDEPENDENT_SPLIT_9085_8577,
            INDEPENDENT_TERNARY_9085,
        ):
            config = _read(name)
            self.assertEqual(config.get("fit", "topology"), "zll")
            self.assertEqual(config.get("fit", "target"), "alt_mc")
            self.assertEqual(config.get("zll", "tagger"), "GN2Flip")
            self.assertEqual(config.get("scale_factors", "b"), "truth")
            self.assertEqual(config.get("scale_factors", "c"), "truth")
            self.assertEqual(config.get("scale_factors", "l"), "float")
            self.assertEqual(
                config.get("zll_samples", "nominal"), "Zll_Z_jets_Sherpa"
            )
            self.assertEqual(
                config.get("zll_samples", "alternative"), "Zll_Z_jets_MadGraph"
            )

    def test_model_matrix(self):
        expected = {
            INDEPENDENT_BASE: ("independent_flavours", False, None),
            FACTORISED_BASE: ("factorised_to_light", False, None),
            INDEPENDENT_SPLIT_9085: ("independent_flavours", True, "90-85"),
            FACTORISED_SPLIT_9085: ("factorised_to_light", True, "90-85"),
            INDEPENDENT_SPLIT_9085_8577: (
                "independent_flavours", True, "90-85, 85-77"
            ),
            INDEPENDENT_TERNARY_9085: (
                "independent_flavours", True, "90-85"
            ),
        }
        for name, (model, enabled, parents) in expected.items():
            config = _read(name)
            self.assertEqual(config.get("normalisation.zll", "model"), model)
            self.assertEqual(
                config.getboolean("region_split.zll_c_vs_light", "enabled"),
                enabled,
            )
            if parents is not None:
                self.assertEqual(
                    config.get("region_split.zll_c_vs_light", "parents"),
                    parents,
                )

        # Internal fit identifiers are intentionally retained so existing
        # TREx output directories remain reusable after the filename migration.
        self.assertEqual(
            _read(INDEPENDENT_SPLIT_9085).get("fit", "name"),
            "fullstat_run3_Z2",
        )
        self.assertAlmostEqual(
            _read(FACTORISED_SPLIT_9085).getfloat(
                "region_split.zll_c_vs_light", "threshold"
            ),
            0.88,
        )
        self.assertEqual(
            _read(INDEPENDENT_TERNARY_9085).get(
                "region_split.zll_c_vs_light", "mode"
            ),
            "multi_bin",
        )
        self.assertEqual(
            _read(INDEPENDENT_TERNARY_9085).get(
                "region_split.zll_c_vs_light", "edges"
            ),
            "[0.80, 0.88]",
        )


if __name__ == "__main__":
    unittest.main()
'''

TEXT_SUFFIXES = {".py", ".md", ".sh", ".ini", ".yml", ".yaml", ".toml", ".txt"}
SKIP_PARTS = {
    ".git",
    "__pycache__",
    "diagnostics_output",
    "old_fit_results",
    "legacy",
}
SKIP_FILES = {
    Path("tools/rename_fullstat_settings.py"),
    Path("tests/test_rename_fullstat_settings.py"),
}


def _replace_once(path: Path, old: str, new: str) -> bool:
    text = path.read_text()
    if new in text and old not in text:
        return False
    count = text.count(old)
    if count != 1:
        raise RuntimeError(
            f"Expected exactly one migration target in {path}: {old!r}; found {count}"
        )
    path.write_text(text.replace(old, new, 1))
    return True


def _rewrite_references(repo: Path) -> list[Path]:
    changed: list[Path] = []

    d1c = repo / "tests/test_d1c_migration.py"
    if _replace_once(d1c, D1C_OLD, D1C_NEW):
        changed.append(d1c)

    zll = repo / "tests/test_zll_score_parent_contract.py"
    text = zll.read_text()
    if ZLL_NEW_DECL not in text:
        if text.count(ZLL_OLD_DECL) != 1:
            raise RuntimeError(
                f"Expected one Z3 declaration in {zll}; found {text.count(ZLL_OLD_DECL)}"
            )
        text = text.replace(ZLL_OLD_DECL, ZLL_NEW_DECL, 1)
        text = text.replace("_parse(Z3)", "_parse(ZLL_FACTORISED_SPLIT)")
        text = text.replace("Z3.read_text()", "ZLL_FACTORISED_SPLIT.read_text()")
        text = text.replace('"Z3_fold.ini"', '"zll_fold.ini"')
        text = text.replace('"Z3_bad.ini"', '"zll_bad.ini"')
        zll.write_text(text)
        changed.append(zll)

    zll_contract = repo / "tests/test_zll_fullstat_settings_contract.py"
    old_contract = zll_contract.read_text()
    if old_contract != ZLL_CONTRACT_TEXT:
        if "Z0--Z5" not in old_contract and "\"Z0\"" not in old_contract:
            raise RuntimeError(
                f"Refusing to overwrite unexpected Zll settings contract: {zll_contract}"
            )
        zll_contract.write_text(ZLL_CONTRACT_TEXT)
        changed.append(zll_contract)

    fit_readme = repo / "Fit/README.md"
    text = fit_readme.read_text()
    if FIT_README_NEW not in text:
        if text.count(FIT_README_OLD) != 1:
            raise RuntimeError(
                f"Expected one full-statistics matrix sentence in {fit_readme}; "
                f"found {text.count(FIT_README_OLD)}"
            )
        fit_readme.write_text(text.replace(FIT_README_OLD, FIT_README_NEW, 1))
        changed.append(fit_readme)

    return changed


def _iter_maintained_text(repo: Path):
    for root_name in ("Fit", "Postprocess", "tests", "docs", "tools"):
        root = repo / root_name
        if not root.exists():
            continue
        for path in root.rglob("*"):
            if not path.is_file() or path.suffix.lower() not in TEXT_SUFFIXES:
                continue
            if any(part in SKIP_PARTS for part in path.parts):
                continue
            if path.relative_to(repo) in SKIP_FILES:
                continue
            yield path


def stale_references(repo: Path) -> list[tuple[Path, str]]:
    tokens = tuple(RENAMES)
    stale: list[tuple[Path, str]] = []
    for path in _iter_maintained_text(repo):
        try:
            text = path.read_text()
        except UnicodeDecodeError:
            continue
        for token in tokens:
            if token in text:
                stale.append((path, token))
    return stale


def state(repo: Path) -> tuple[list[str], list[str], list[str]]:
    settings = repo / SETTINGS_REL
    old = [name for name in RENAMES if (settings / name).exists()]
    new = [name for name in RENAMES.values() if (settings / name).exists()]
    missing = [
        new_name
        for new_name in RENAMES.values()
        if not (settings / new_name).exists()
    ]
    return old, new, missing


def apply_migration(repo: Path) -> None:
    repo = repo.resolve()
    settings = repo / SETTINGS_REL
    if not settings.is_dir():
        raise RuntimeError(f"Missing settings directory: {settings}")

    for old_name, new_name in RENAMES.items():
        old = settings / old_name
        new = settings / new_name
        if old.exists() and new.exists():
            raise RuntimeError(
                f"Both old and new settings exist; refusing ambiguous migration: "
                f"{old_name} / {new_name}"
            )
        if old.exists():
            before = old.read_bytes()
            old.rename(new)
            if new.read_bytes() != before:
                raise RuntimeError(f"INI contents changed during rename: {old_name}")
        elif not new.exists():
            raise RuntimeError(
                f"Neither old nor new settings file exists: {old_name} / {new_name}"
            )

    _rewrite_references(repo)
    verify_migration(repo)


def verify_migration(repo: Path) -> None:
    repo = repo.resolve()
    settings = repo / SETTINGS_REL
    old, _, missing = state(repo)
    if old:
        raise RuntimeError(f"Numbered settings still present: {', '.join(sorted(old))}")
    if missing:
        raise RuntimeError(
            f"Descriptive settings missing: {', '.join(sorted(missing))}"
        )

    stale = stale_references(repo)
    if stale:
        details = "\n".join(
            f"  {path.relative_to(repo)}: {token}" for path, token in stale
        )
        raise RuntimeError(
            "Maintained text still references numbered settings filenames:\n"
            + details
        )


def check_ready(repo: Path) -> None:
    repo = repo.resolve()
    old, new, missing = state(repo)
    if len(old) == len(RENAMES) and not new:
        print(f"READY: {len(old)} numbered settings files can be renamed.")
        return
    if not old and not missing:
        print("ALREADY_MIGRATED: descriptive settings are present.")
        return
    raise RuntimeError(
        "Mixed settings state; refusing automatic migration. "
        f"old_present={len(old)} new_present={len(new)} missing_new={len(missing)}"
    )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--repo",
        default=str(Path(__file__).resolve().parents[1]),
        help="Repository root (default: inferred from this script).",
    )
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true", help="Check migration readiness.")
    mode.add_argument("--apply", action="store_true", help="Perform the migration.")
    mode.add_argument("--verify", action="store_true", help="Verify the migrated state.")
    return parser


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    repo = Path(args.repo).expanduser().resolve()
    if args.apply:
        apply_migration(repo)
        print("MIGRATION_OK")
    elif args.verify:
        verify_migration(repo)
        print("VERIFY_OK")
    else:
        check_ready(repo)
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except RuntimeError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        raise SystemExit(2)
