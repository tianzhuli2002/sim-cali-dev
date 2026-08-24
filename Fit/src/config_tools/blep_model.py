"""Direct bLep flavour normalisations and their exact pT attachments."""

from __future__ import annotations

from dataclasses import dataclass

from .fit_settings import BlepNormSettings, ParameterSetting


@dataclass(frozen=True)
class BlepFactorSpec:
    name: str
    flavour: str
    interval: tuple[int, int]
    children: tuple[tuple[int, int], ...]
    setting: ParameterSetting


def _intervals(edges):
    return tuple((int(low), int(high)) for low, high in zip(edges[:-1], edges[1:]))


def factor_specs(settings: BlepNormSettings, native_edges) -> tuple[BlepFactorSpec, ...]:
    native = _intervals(native_edges)
    specs = []
    for flavour in ("b", "c", "l"):
        for interval in _intervals(settings.pt_bins(flavour)):
            children = tuple(
                child for child in native
                if interval[0] <= child[0] and child[1] <= interval[1]
            )
            if not children or children[0][0] != interval[0] or children[-1][1] != interval[1]:
                raise ValueError(f"Incomplete bLep pT coverage for {flavour} {interval}")
            specs.append(BlepFactorSpec(
                f"Norm_bLep_{flavour}_{interval[0]}_{interval[1]}",
                flavour, interval, children, settings.setting(flavour),
            ))
    return tuple(specs)
