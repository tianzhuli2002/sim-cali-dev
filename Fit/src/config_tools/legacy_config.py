"""Explicit historical INI generation; not part of the normal Fit parser."""

import argparse
import configparser
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace
import warnings
from . import legacy_settings


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--settings", required=True)
    parser.add_argument(
        "--original-base-dir",
        help="Explicit original directory for archived relative paths",
    )
    parser.add_argument("--dry-run", action="store_true")
    cli = parser.parse_args()
    path = Path(cli.settings).resolve()
    config = configparser.ConfigParser(interpolation=None)
    with path.open() as f:
        config.read_file(f)
    origin = (
        Path(cli.original_base_dir).resolve() / path.name
        if cli.original_base_dir
        else path
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FutureWarning)
        legacy_settings._translate_semantic_settings(config)
        settings = legacy_settings._settings_from_config(
            config,
            str(origin),
            SimpleNamespace(mode="development", dry_run=cli.dry_run),
        )
    settings = replace(settings, settings_file=str(path))
    if cli.dry_run:
        print(
            f"Historical settings: {path}\nOriginal path base: {origin.parent}\nFit: {settings.fit_name}"
        )
        return 0
    from .generate_config import build_config

    build_config(settings)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
