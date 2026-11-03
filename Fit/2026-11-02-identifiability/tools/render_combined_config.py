#!/usr/bin/env python3
"""Render the combined TREx config for the identifiability study without publishing.

Uses the maintained build_model/write_out_config and the structural config
audit.  The histogram-reference audit is NOT run here because the MG-yield x
Sherpa-shape hybrid file is intentionally virtual (built in trex_like from the
explicit MG and Sherpa split files); trex_like fails hard on every missing
child or parent histogram instead.  Output is written only to this campaign.
"""
import sys
from pathlib import Path

import config_tools.arguments_utils as arguments_utils
from config_tools import config_audit
from config_tools.generate_config import write_out_config
from config_tools.trex_model import build_model

OUT = Path(__file__).resolve().parents[1] / "generated_combined" / "combined_identifiability.config"


def main():
    parser = arguments_utils.parser_arguments()
    cli = parser.parse_args(["--settings", str(Path(__file__).resolve().parents[1] / "settings_combined_identifiability.ini")])
    args = arguments_utils.args_from_config(cli, parser)
    model = build_model(args)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    write_out_config(OUT, model.job, model.fit, model.regions, model.samples, model.norm_factors)
    config_audit.audit_config_file(OUT)
    print(f"Model: {len(model.regions)} regions, {len(model.samples)} samples, {len(model.norm_factors)} NormFactors")
    print(f"Wrote {OUT} (structural audit passed; histogram audit delegated to trex_like)")


if __name__ == "__main__":
    sys.exit(main())
