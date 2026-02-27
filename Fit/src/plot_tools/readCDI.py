import config_tools.arguments_utils as arguments_utils
from messages import fail, info, warn
import re
import math
import os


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
        fail(f"local_cdi_txt is {args.local_cdi_txt} but not fully supported yet")
        fail("the SF values in your plots will be all 1")
        comb_cdi_name = comb_CDI_txt_filename(args,flav, WP)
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
        r"bin\((\d+)<pt<(\d+),[^)]+\)\s*{([^}]*)}"
    )  # Matches bin with its contents
    central_value_pattern = re.compile(
        r"central_value\(\s*([\d.]+)\s*,\s*([\d.]+)%?\s*\)"
    )
    sys_pattern = re.compile(r"sys\([a-zA-Z0-9_]+,([\d.-]+)%\)")
    usys_pattern = re.compile(r"usys\([a-zA-Z0-9_]+,([\d.-]+)%\)")
    if args.local_cdi_txt:
        base_dir =f"{os.getcwd()}/CDI"
    else:
        base_dir = f"{os.getcwd()}/{args.cdi_txt}/"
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
            bin_content = b[2]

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
                    # Calculate combined stat+syst uncertainty
                    total_percentages = [central_percent] + [
                        central_value * p / 100 for p in sys_percentages + usys_percentages
                    ]
                    effSFCDI_val = sum_in_quadrature(total_percentages)
                else:
                    # Only statistical uncertainty
                    effSFCDI_val = central_value * central_percent / 100
                
                effSFCDI.append(effSFCDI_val)

    # Sort pTcdi and remove duplicates
    pTcdi = sorted(set(pTcdi))

    return pTcdi, SFCDI, effSFCDI
