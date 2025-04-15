import re
import math


# Function to calculate sum in quadrature
def sum_in_quadrature(values):
    return math.sqrt(sum(val**2 for val in values))


# Read the file


def CDI_SFs_reader(flav, WP):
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
    base_dir = "/afs/cern.ch/user/v/vvecchio/workarea/Calib/simult/myanalysis-fastframes/Fit/CDI"
    with open(
        f"{base_dir}/{flav}_Fixed{WP}.txt", "r"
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

                # Calculate the effective scale factor error for this bin, including usys values
                total_percentages = [central_percent] + [
                    central_value * p / 100 for p in sys_percentages + usys_percentages
                ]
                effSFCDI_val = sum_in_quadrature(total_percentages)
                effSFCDI.append(effSFCDI_val)

    # Sort pTcdi and remove duplicates
    pTcdi = sorted(set(pTcdi))

    return pTcdi, SFCDI, effSFCDI
