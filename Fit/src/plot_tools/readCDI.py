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
