"""CDI scale factors of the exclusive PCBT intervals from the formatted CDI text files.

A fit pT bin uses the CDI interval with the same edges. The configured CDI files do not all use the fit grid
20, 40, 60, 140, 400 GeV; for those bins the CDI interval at the same position of the grid is used (the
correspondence below). Any other fit bin without an identical CDI interval is an error.

The uncertainty is the quadrature sum of the statistical and every listed sys/usys component.
"""

from __future__ import annotations

import math
import os
import re

CDI_CORRESPONDENCE = {
    "c": {(140, 400): (140, 250)},
    "l": {(20, 40): (20, 50), (40, 60): (50, 100), (60, 140): (100, 150), (140, 400): (150, 300)},
}
_PCBT_DESCRIPTOR = {
    "65": "FixedCutBEff_65<tagweight",
    "70": "FixedCutBEff_70<tagweight<FixedCutBEff_65",
    "77": "FixedCutBEff_77<tagweight<FixedCutBEff_70",
    "85": "FixedCutBEff_85<tagweight<FixedCutBEff_77",
    "90": "FixedCutBEff_90<tagweight<FixedCutBEff_85",
    "100": "tagweight<FixedCutBEff_90",
}
_NUMBER = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?|[-+]?nan"
_BIN = re.compile(r"bin\((\d+)<pt<(\d+),([^)]+)\)\s*{([^}]*)}")
_CENTRAL = re.compile(rf"central_value\(\s*({_NUMBER})\s*,\s*({_NUMBER})%?\s*\)", re.IGNORECASE)
_SYST = re.compile(rf"\bu?sys\(\s*([^,()\n]+),\s*({_NUMBER})%\s*\)", re.IGNORECASE)
_SYST_ENTRY = re.compile(r"\bu?sys\(", re.IGNORECASE)
_CACHE = {}


def cdi_file(settings, flavour: str) -> str:
    if settings.cdi is None:
        raise ValueError("this fit has no [cdi] section")
    name = settings.cdi.files[flavour]
    return name if os.path.isabs(name) else os.path.join(settings.cdi.base_dir, name)


def cdi_records(settings, flavour: str, pcbt: str) -> list[dict]:
    """All CDI bins of one exclusive interval, ordered in pT: dicts with pt_lo, pt_hi, sf and total err."""
    path = cdi_file(settings, flavour)
    key = (path, str(pcbt))
    if key not in _CACHE:
        if not os.path.isfile(path):
            raise FileNotFoundError(f"CDI file not found: {path}")
        with open(path) as stream:
            text = stream.read()
        records = []
        for low, high, descriptor, content in _BIN.findall(text):
            if _PCBT_DESCRIPTOR[str(pcbt)] not in descriptor.replace(" ", ""):
                continue
            central = _CENTRAL.search(content)
            if not central:
                continue
            sf, stat = float(central.group(1)), float(central.group(2))
            if not math.isfinite(sf) or not math.isfinite(stat):
                raise ValueError(f"non-finite CDI value in {path}, bin {low}-{high}")
            components = _SYST.findall(content)
            if len(components) != len(_SYST_ENTRY.findall(content)):
                raise ValueError(f"invalid CDI systematic in {path}, bin {low}-{high}, PCBT {pcbt}")
            relative = [stat, *(float(value) for _, value in components)]
            if not all(map(math.isfinite, relative)):
                raise ValueError(f"non-finite CDI uncertainty in {path}, bin {low}-{high}, PCBT {pcbt}")
            records.append({"pt_lo": int(low), "pt_hi": int(high), "sf": sf,
                            "err": sf * math.sqrt(sum(v * v for v in relative)) / 100.0})
        records.sort(key=lambda r: (r["pt_lo"], r["pt_hi"]))
        if not records:
            raise RuntimeError(f"no CDI records for {flavour} PCBT {pcbt} in {path}")
        for previous, current in zip(records, records[1:]):
            if previous["pt_hi"] != current["pt_lo"]:
                raise RuntimeError(f"non-contiguous CDI bins in {path}: {previous} then {current}")
        _CACHE[key] = records
    return _CACHE[key]


def cdi_bin(settings, flavour: str, pcbt: str, pt) -> tuple[int, int]:
    """The CDI interval that stands for one fit pT bin: the identical bin, else the documented CDI_CORRESPONDENCE."""
    pt = (int(pt[0]), int(pt[1]))
    bins = {(r["pt_lo"], r["pt_hi"]) for r in cdi_records(settings, flavour, pcbt)}
    if pt in bins:
        return pt
    target = CDI_CORRESPONDENCE.get(flavour, {}).get(pt)
    if target in bins:
        return target
    raise RuntimeError(f"no CDI {flavour} interval for fit bin {pt[0]}-{pt[1]} GeV (PCBT {pcbt}) in "
                       f"{cdi_file(settings, flavour)}; add an explicit correspondence to cdi.CDI_CORRESPONDENCE "
                       "only if it is physically justified")


def cdi_sf(settings, flavour: str, pcbt: str, pt) -> tuple[float, float]:
    """CDI central value and total uncertainty for one fit pT bin (on the interval cdi_bin names)."""
    target = cdi_bin(settings, flavour, pcbt, pt)
    record = next(r for r in cdi_records(settings, flavour, pcbt) if (r["pt_lo"], r["pt_hi"]) == target)
    return record["sf"], record["err"]
