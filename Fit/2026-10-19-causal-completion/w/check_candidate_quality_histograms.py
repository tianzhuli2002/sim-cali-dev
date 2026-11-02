#!/usr/bin/env python3
"""Inspect exact active ttbar candidate HistoFiles for M-quality histograms."""
from __future__ import annotations

import json
import re
from pathlib import Path

import uproot


FILES = (
    Path("/data/leet/FFTutorial/sim_cali_postprocess_5_9/splitByPt/data_run3.root"),
    Path("/data/leet/FFTutorial/sim_cali_postprocess_5_9/splitByPt/ttbar_nonallhad_run3.root"),
    Path("/data/leet/FFTutorial/sim_cali_postprocess_5_9/splitByPt/ttbar_nonallhad_Herwig_run3.root"),
    Path("/data/leet/FFTutorial/sim_cali_postprocess_5_9/splitByPt/W_jets_Sherpa_run3.root"),
    Path("/data/leet/FFTutorial/sim_cali_postprocess_5_9/splitByPt/Z_jets_Sherpa_run3.root"),
    Path("/data/leet/FFTutorial/sim_cali_postprocess_5_9/splitByPt/single_top_run3.root"),
    Path("/data/leet/FFTutorial/sim_cali_postprocess_5_9/splitByPt/diboson_run3.root"),
)
PATTERN = re.compile(r"max.*hyper|w_hyper_mjj|wprobe_score_split", re.IGNORECASE)
OUTPUT = Path(__file__).resolve().parent / "W_QUALITY_CANDIDATE_HISTOGRAM_KEY_CHECK.json"


def main() -> None:
    missing = [str(path) for path in FILES if not path.is_file()]
    if missing:
        raise FileNotFoundError(f"required candidate HistoFile(s) missing: {missing}")
    result = {"pattern": PATTERN.pattern, "files": {}}
    for path in FILES:
        with uproot.open(path) as root_file:
            keys = [str(key) for key in root_file.keys(recursive=True, cycle=False)]
            matched = [key for key in keys if PATTERN.search(key)]
            result["files"][str(path)] = {
                "root_directory_type": type(root_file).__name__,
                "key_count": len(keys),
                "matched_quality_keys": matched,
            }
    result["all_files_lack_candidate_quality_keys"] = all(
        not item["matched_quality_keys"] for item in result["files"].values()
    )
    OUTPUT.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(f"Inspected {len(FILES)} exact candidate HistoFiles; wrote {OUTPUT}")
    for path, item in result["files"].items():
        print(f"{Path(path).name}: keys={item['key_count']} matches={len(item['matched_quality_keys'])}")


if __name__ == "__main__":
    main()
