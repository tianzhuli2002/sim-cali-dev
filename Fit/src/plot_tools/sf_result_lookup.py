import copy
import os
import re

from messages import info, warn

from config_tools.fit_model import config_path


_FIXED_SF_INFO_SHOWN = set()


def read_nominal_from_config(args, normfactor_name, fit_name=None):
    if fit_name is None:
        fit_name = getattr(args, "fit_name", "")

    if not fit_name:
        return None

    args_config = copy.copy(args)
    args_config.fit_name = fit_name
    cfg = config_path(args_config, "")

    try:
        with open(cfg) as handle:
            in_block = False
            for line in handle:
                if f"NormFactor: {normfactor_name}" in line:
                    in_block = True
                    continue
                if not in_block:
                    continue

                stripped = line.strip()
                if stripped.startswith("Nominal:"):
                    match = re.search(r"Nominal:\s*([\d.eE+-]+)", stripped)
                    if match:
                        return float(match.group(1)), 0.0
                    return None

                if stripped.startswith("NormFactor:") or stripped.startswith("Sample:"):
                    return None
    except (FileNotFoundError, OSError):
        return None

    return None


def read_fit_result_parameter(filename, parameter_name):
    if not filename or not os.path.exists(filename):
        return None

    with open(filename) as handle:
        for line in handle:
            if parameter_name in line:
                values = line.split()
                return float(values[1]), float(values[2])

    return None


def info_fixed_sf_once(args, flav):
    policy = (getattr(args, "parameter_policies", {}) or {}).get(f"SF_{flav}", "float")

    if policy in {"float", "constrain"}:
        return

    key = (getattr(args, "fit_name", ""), flav, policy)
    if key in _FIXED_SF_INFO_SHOWN:
        return

    _FIXED_SF_INFO_SHOWN.add(key)
    info(
        f"SF_{flav} is fixed ({policy}); plotting will use generated config Nominal values "
        "when the fit result omits that parameter."
    )


def resolve_sf_point(args, flav, wp, bin_lo, bin_hi, parameter_name, fit_result_file, *, fit_name=None):
    result = read_fit_result_parameter(fit_result_file, parameter_name)
    if result is not None:
        return result

    config_result = read_nominal_from_config(args, parameter_name, fit_name)
    if config_result is not None:
        info_fixed_sf_once(args, flav)
        return config_result

    policy = (getattr(args, "parameter_policies", {}) or {}).get(f"SF_{flav}", "float")
    if policy in {"float", "constrain"}:
        warn(f"Floating SF value not found for SF_{flav} WP={wp}, pT={bin_lo}-{bin_hi}.")
    else:
        warn(
            f"Fixed SF_{flav} value not found in fit result or generated config for "
            f"WP={wp}, pT={bin_lo}-{bin_hi}."
        )
    return None
