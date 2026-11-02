#!/usr/bin/env python3
"""Uniform product-fit scoring (2026-10-22 audit scorer) written into this campaign.

Usage: python tools/score_combined.py OUTSTEM RESULT.root[:SCENARIO] ...
"""
import sys
from pathlib import Path

FIT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(FIT / '2026-10-22-architecture-audit/t0'))
import score_product_fits as spf  # noqa: E402

spf.NUISANCES = spf.NUISANCES + ('alpha_Zll_BottomCV65_PowhegLogit',)
out = Path(sys.argv[1]).resolve()
out.mkdir(parents=True, exist_ok=True)
spf.OUT = out
spf.main(sys.argv[2:])
