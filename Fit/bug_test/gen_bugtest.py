#!/usr/bin/env python3

from pathlib import Path

# --------------------------------------------------
# Configuration
# --------------------------------------------------

OUTPUT_FILE = "normfactors_generated.config"

# Number of SFs to generate
N_SFS = 1000   # increase to find crash threshold

# Base SF name
SF_PREFIX = "SF"

# Bounds (must match line_filler.py)
NOMINAL = 1.0
MIN = 0.1
MAX = 3.0

# Samples the SFs apply to
SAMPLES = [
    "b_jets_pass_pcbt90_20_60",
]

# --------------------------------------------------
# Generation
# --------------------------------------------------

def main():
    lines = []

    # lines.append("# Auto-generated NormFactorBlock")
    # lines.append("# When changing bounds, also need to change in \"line_filler.py\"")
    # lines.append("# The global norm factor bounds are defined in \"line_filler.py\"")
    # lines.append("")
    #lines.append("NormFactorBlock:")

    samples_str = ",".join(SAMPLES)

    for i in range(1, N_SFS + 1):
        sf_name = f"{SF_PREFIX}_{i:03d}"

        lines.append("NormFactor: {}".format(sf_name))
        lines.append("  Nominal: {}".format(NOMINAL))
        lines.append("  Min: {}".format(MIN))
        lines.append("  Max: {}".format(MAX))
        lines.append("  Samples: {}".format(samples_str))
        lines.append(" ")

    Path(OUTPUT_FILE).write_text("\n".join(lines))
    print(f"Wrote {N_SFS} norm factors to {OUTPUT_FILE}")


if __name__ == "__main__":
    main()
