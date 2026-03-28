import config_tools.arguments_utils as arguments_utils
from messages import fail, info, warn
import re
import math
import os

def _bin_matches_wp(bin_descriptor: str, wp: str) -> bool:
    expr = (bin_descriptor or "").replace(" ", "")
    wp = str(wp)

    if wp == "65":
        return "FixedCutBEff_65<tagweight" in expr

    if wp == "70":
        return "FixedCutBEff_70<tagweight<FixedCutBEff_65" in expr

    if wp == "77":
        return "FixedCutBEff_77<tagweight<FixedCutBEff_70" in expr

    if wp == "85":
        return "FixedCutBEff_85<tagweight<FixedCutBEff_77" in expr

    if wp == "90":
        return "FixedCutBEff_90<tagweight<FixedCutBEff_85" in expr

    if wp == "100":
        return "tagweight<FixedCutBEff_90" in expr

    return False




# Function to calculate sum in quadrature
def sum_in_quadrature(values):
    return math.sqrt(sum(val**2 for val in values))


def comb_CDI_txt_filename(args, flav, WP):
    WP = str(WP)
    if flav=="b":
        b_jets_cdi = args.b_jets_cdi
        b_jets_cdi = b_jets_cdi.replace("{WP}",WP)
        return b_jets_cdi
    if flav=="c":
        c_jets_cdi = args.c_jets_cdi
        c_jets_cdi = c_jets_cdi.replace("{WP}",WP)
        return c_jets_cdi
    if flav=="l":
        l_jets_cdi = args.l_jets_cdi
        l_jets_cdi = l_jets_cdi.replace("{WP}",WP)
        return l_jets_cdi

def cdi_txt_filename(args, base_dir, flav, WP):
    if args.local_cdi_txt:
        return f"{base_dir}/{flav}_Fixed{WP}.txt"
    else:
        comb_cdi_name = comb_CDI_txt_filename(args, flav, WP)
        # Support direct absolute file paths from settings (preferred for EOS inputs).
        if os.path.isabs(comb_cdi_name):
            return comb_cdi_name
        # Backwards-compatible relative layout under cdi_txt directory.
        # Many settings already include the flavour folder (e.g. "bjets/..." or
        # "negative_tags/..."), so avoid accidentally doubling the prefix.
        comb_cdi_name = (comb_cdi_name or "").lstrip("/")
        if comb_cdi_name.startswith(("bjets/", "cjets/", "ljets/", "negative_tags/", "taujets/")):
            return f"{base_dir}/{comb_cdi_name}"
        if comb_cdi_name.startswith((f"{flav}jets/",)):
            return f"{base_dir}/{comb_cdi_name}"
        return f"{base_dir}/{flav}jets/{comb_cdi_name}"
    

# Read the file
def CDI_SFs_reader(flav, WP):

    parser = arguments_utils.parser_arguments()
    args = parser.parse_args()

    # Set input paramters to values given by settings.ini
    if args.settings_file:
        args = arguments_utils.args_from_config(args, parser)
    else:
        fail("Please, provide settings.ini file")
        exit(1)

    # Initialize lists
    pTcdi = []
    SFCDI = []
    effSFCDI = []

    # Regular expressions to match the desired patterns
    bin_pattern = re.compile(
        r"bin\((\d+)<pt<(\d+),([^)]+)\)\s*{([^}]*)}"
    )  # Matches bin with its descriptor and contents
    central_value_pattern = re.compile(
        r"central_value\(\s*([\d.]+)\s*,\s*([\d.]+)%?\s*\)"
    )
    sys_pattern = re.compile(r"sys\([a-zA-Z0-9_]+,([\d.-]+)%\)")
    usys_pattern = re.compile(r"usys\([a-zA-Z0-9_]+,([\d.-]+)%\)")
    if args.local_cdi_txt:
        base_dir = f"{os.getcwd()}/CDI"
    else:
        cdi_base = (args.cdi_txt or "").strip()
        if os.path.isabs(cdi_base):
            base_dir = cdi_base
        else:
            base_dir = f"{os.getcwd()}/{cdi_base}"
    cdi_txt_flav_txt = cdi_txt_filename(args, base_dir, flav, WP)
    with open(
        cdi_txt_flav_txt, "r"
    ) as file:  # Replace with your actual file name
        content = file.read()

        # Find all bin matches
        bins = bin_pattern.findall(content)
        for b in bins:
            pt_min = int(b[0])
            pt_max = int(b[1])
            bin_descriptor = b[2]
            bin_content = b[3]

            if not _bin_matches_wp(bin_descriptor, WP):
                continue

            # Append pt range to pTcdi
            if pt_min not in pTcdi:
                pTcdi.append(pt_min)
            if pt_max not in pTcdi:
                pTcdi.append(pt_max)

            # Extract central_value for this bin
            central_value_match = central_value_pattern.search(bin_content)
            if central_value_match:
                central_value = float(central_value_match.group(1))
                central_percent = float(central_value_match.group(2))
                SFCDI.append(central_value)

                # Extract all sys and usys values for this bin
                sys_percentages = [float(s) for s in sys_pattern.findall(bin_content)]
                usys_percentages = [float(u) for u in usys_pattern.findall(bin_content)]

                # Check if we should use only statistical or include systematics
                show_cdi_uncertainty = getattr(args, 'show_cdi_uncertainty', True)
                
                if show_cdi_uncertainty:
                    # Calculate combined stat+syst uncertainty in absolute units
                    stat_abs = central_value * central_percent / 100.0
                    syst_abs = [central_value * p / 100.0 for p in sys_percentages + usys_percentages]
                    effSFCDI_val = sum_in_quadrature([stat_abs] + syst_abs)
                else:
                    # Only statistical uncertainty (absolute)
                    effSFCDI_val = central_value * central_percent / 100.0
                
                effSFCDI.append(effSFCDI_val)

    # Sort pTcdi and remove duplicates
    pTcdi = sorted(set(pTcdi))

    return pTcdi, SFCDI, effSFCDI


# Cache parsed CDI files to avoid rereading
_CDI_FILE_CACHE = {}


def _build_cdi_maps_from_path(cdi_path):
    """Parse a CDI txt file and return a mapping of WP->list of (pt_lo, pt_hi, sf).

    Returned structure:
      { 'pass': { wp: [ (pt_lo, pt_hi, sf), ... ], ... }, 'fail': [ (pt_lo, pt_hi, sf), ... ] }
    """
    if cdi_path in _CDI_FILE_CACHE:
        return _CDI_FILE_CACHE[cdi_path]

    bin_pattern = re.compile(r"bin\((\d+)<pt<(\d+),([^)]+)\)\s*{([^}]*)}")
    central_value_pattern = re.compile(r"central_value\(\s*([\d.]+|-?nan)\s*,\s*([\d.]+|-?nan)%?\s*\)")

    maps = {"pass": {}, "fail": []}

    with open(cdi_path, "r") as fh:
        content = fh.read()
        bins = bin_pattern.findall(content)
        for b in bins:
            pt_min = int(b[0])
            pt_max = int(b[1])
            bin_descriptor = b[2]
            bin_content = b[3]

            # Check all WPs including 100 (fail region)
            for wp in ["90", "85", "77", "70", "65", "100"]:
                if not _bin_matches_wp(bin_descriptor, wp):
                    continue
                m_c = central_value_pattern.search(bin_content)
                if not m_c:
                    continue

                val_str = m_c.group(1)
                if val_str.lower() in ["nan", "-nan"]:
                    central_value = 1.0
                else:
                    central_value = float(val_str)

                if wp == "100":
                    maps["fail"].append((pt_min, pt_max, central_value))
                else:
                    maps["pass"].setdefault(wp, []).append((pt_min, pt_max, central_value))

    # Sort ranges for deterministic behavior
    for wp in maps["pass"]:
        maps["pass"][wp].sort(key=lambda x: (x[0], x[1]))
    maps["fail"].sort(key=lambda x: (x[0], x[1]))

    _CDI_FILE_CACHE[cdi_path] = maps
    return maps


def map_light_pt_to_cdi_range(light_lo: float, light_hi: float, flavour: str):
    """Map analysis (light-jet) pT bin to target CDI pT range for b/c mapping.

    Uses the explicit mapping rules (range-based) requested by the user.
    Returns a tuple (cdi_lo, cdi_hi).
    """
    lo = float(light_lo)
    hi = float(light_hi)
    flavour = str(flavour)

    # Explicit table-driven mapping
    if lo >= 20 and hi <= 50:
        return 20, 40
    if lo >= 50 and hi <= 100:
        return 40, 60
    if lo >= 100 and hi <= 150:
        return 60, 140
    if lo >= 150 and hi <= 300:
        return (140, 400) if flavour == "b" else (140, 250)
    # For bins above 300 (or unusual inputs), saturate to highest CDI bin
    if lo >= 300:
        return (140, 400) if flavour == "b" else (140, 250)

    # Fallback: use center-based mapping to nearest defined mapping
    center = 0.5 * (lo + hi)
    if center < 50:
        return 20, 40
    if center < 100:
        return 40, 60
    if center < 150:
        return 60, 140
    return (140, 400) if flavour == "b" else (140, 250)


def get_cdi_sf_for_light_bin_from_path(base_dir: str, cdi_rel: str, flavour: str, wp: str, bin_lo: float, bin_hi: float):
    """Return the CDI SF (central value) for the CDI bin mapped from a light pT [bin_lo, bin_hi).

    Parameters:
      - base_dir: base CDI directory (as configured in settings.cdi_txt)
      - cdi_rel: relative path to the CDI txt for the flavour (as in settings)
      - flavour: 'b' or 'c'
      - wp: working point string (e.g. '70') or '100' for fail
      - bin_lo, bin_hi: light-bin edges (numeric)

    Returns central_value (float) or None if not found.
    """
    # Resolve absolute path
    if os.path.isabs(cdi_rel):
        cdi_path = cdi_rel
    else:
        cdi_path = os.path.join(base_dir, cdi_rel)

    if not os.path.exists(cdi_path):
        raise FileNotFoundError(f"CDI file not found: {cdi_path}")

    maps = _build_cdi_maps_from_path(cdi_path)

    # Map analysis light bin to CDI target range
    target_lo, target_hi = map_light_pt_to_cdi_range(bin_lo, bin_hi, flavour)

    # Look for exact match in pass/fail maps depending on wp
    if wp == "100":
        bins = maps.get("fail", [])
    else:
        bins = maps.get("pass", {}).get(str(wp), [])

    # Try exact match first
    for (plo, phi, sf) in bins:
        if plo == target_lo and phi == target_hi:
            return float(sf)

    # Fallback: choose bin with maximum numeric overlap with the mapped target interval
    best_sf = None
    best_overlap = -1.0
    for (plo, phi, sf) in bins:
        overlap_lo = max(plo, target_lo)
        overlap_hi = min(phi, target_hi)
        overlap = max(0.0, overlap_hi - overlap_lo)
        if overlap > best_overlap:
            best_overlap = overlap
            best_sf = float(sf)
        elif overlap == best_overlap and best_sf is None:
            best_sf = float(sf)

    if best_sf is not None:
        return best_sf

    # If no bins found for this WP, try global fallbacks: use nearest available WP or fail bins
    # Prefer any pass bin for the flavour then fail bins as last resort
    all_pass_bins = []
    for wpbins in maps.get("pass", {}).values():
        all_pass_bins.extend(wpbins)
    if all_pass_bins:
        # pick nearest by lower-edge distance
        all_pass_bins.sort(key=lambda x: (abs(x[0] - target_lo), x[0]))
        return float(all_pass_bins[0][2])

    fail_bins = maps.get("fail", [])
    if fail_bins:
        fail_bins.sort(key=lambda x: (abs(x[0] - target_lo), x[0]))
        return float(fail_bins[0][2])

    return None


def get_cdi_sf_for_light_bin(args, flavour: str, wp: str, bin_lo: float, bin_hi: float):
    """Wrapper that uses an `args` object (from arguments_utils) to resolve CDI paths and returns the mapped CDI SF.

    This mirrors the older `CDI_SFs_reader` usage pattern but performs explicit range mapping.
    """
    # Determine base_dir similar to CDI_SFs_reader
    if getattr(args, 'local_cdi_txt', False):
        base_dir = f"{os.getcwd()}/CDI"
    else:
        cdi_base = (getattr(args, 'cdi_txt', '') or '').strip()
        if os.path.isabs(cdi_base):
            base_dir = cdi_base
        else:
            base_dir = f"{os.getcwd()}/{cdi_base}"

    # Determine relative filename for flavour
    if flavour == 'b':
        cdi_rel = getattr(args, 'b_jets_cdi', '')
    elif flavour == 'c':
        cdi_rel = getattr(args, 'c_jets_cdi', '')
    else:
        cdi_rel = getattr(args, 'l_jets_cdi', '')

    if not cdi_rel:
        raise RuntimeError(f"No CDI filename configured for flavour {flavour}")

    return get_cdi_sf_for_light_bin_from_path(base_dir, cdi_rel, flavour, wp, bin_lo, bin_hi)
