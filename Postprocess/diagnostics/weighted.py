"""Small signed-weight counters shared by the compact-parent diagnostics."""

from __future__ import annotations

from dataclasses import dataclass
import math


@dataclass(slots=True)
class WeightedCount:
    """A Sumw/Sumw2 pair with the analysis effective-entry convention."""

    sumw: float = 0.0
    sumw2: float = 0.0

    def add(self, sumw: float, sumw2: float) -> None:
        if not math.isfinite(sumw) or not math.isfinite(sumw2) or sumw2 < 0.0:
            raise RuntimeError(f"Invalid weighted count: Sumw={sumw}, Sumw2={sumw2}")
        self.sumw += float(sumw)
        self.sumw2 += float(sumw2)

    @property
    def neff(self) -> float:
        return self.sumw * self.sumw / self.sumw2 if self.sumw2 > 0.0 else 0.0

    @property
    def effective_entries(self) -> float:
        return self.neff
