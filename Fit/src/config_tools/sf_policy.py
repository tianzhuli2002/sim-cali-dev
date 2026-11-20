"""Resolve explicit tagged-PCBT policies on the existing calibration grid."""

import re
from types import MappingProxyType

from selection_catalogue import PCBT_WORKING_POINTS


_RULE = re.compile(r'([bcl])(?:_pcbt_(90|85|77|70|65))?(?:_pt_(\d+)_(\d+))?')


def resolve_sf_policies(reader, target, native, *, light_policy="float", light_setting=None):
    """Return exact coordinate overrides; reject equal-specificity ambiguity."""
    section = "scale_factor_policy"
    if not reader.config.has_section(section):
        return MappingProxyType({})
    grid = tuple(zip(native, native[1:]))
    rules = []
    for key in reader.config[section]:
        match = _RULE.fullmatch(key)
        if match is None:
            raise ValueError(f"[{section}].{key}: expected b|c|l[_pcbt_WP][_pt_LOW_HIGH]; AntiSF100 is derived")
        flavour, wp, low, high = match.groups()
        pt = (int(low), int(high)) if low else None
        if pt is not None and pt not in grid:
            raise ValueError(f"[{section}].{key}: pT interval must be one exact SF bin in {grid}")
        setting = reader.policy(section, key, target, cdi=True)
        rules.append((key, flavour, wp, pt, setting, int(wp is not None) + int(pt is not None)))
    result = {}
    for flavour in "bcl":
        for wp in PCBT_WORKING_POINTS:
            for pt in grid:
                matches = [rule for rule in rules if rule[1] == flavour and rule[2] in (None, wp) and rule[3] in (None, pt)]
                if not matches:
                    continue
                specificity = max(rule[5] for rule in matches)
                winners = [rule for rule in matches if rule[5] == specificity]
                if any(rule[4] != winners[0][4] for rule in winners[1:]):
                    raise ValueError(f"[{section}]: contradictory equal-specificity rules {[r[0] for r in winners]} at {flavour}/PCBT{wp}/pT{pt}")
                if flavour == "l" and wp == "65" and (light_setting is not None or light_policy == "tie_to_70"):
                    raise ValueError(f"[{section}]: {winners[0][0]} overlaps [zll].light_65; use light_65=inherit for shared SF overrides")
                result[(flavour, wp, *pt)] = winners[0][4]
    return MappingProxyType(result)
