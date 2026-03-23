import config_tools.arguments_utils as arguments_utils
from plot_tools import altMCvsNominal as am
import sys

parser = arguments_utils.parser_arguments()
sys.argv = ["debug_truth_sf_65.py", "--settings_file", "settings_LCali_plotTruth.ini"]
args = parser.parse_args()
args = arguments_utils.args_from_config(args, parser)

jet_pt_bins = []
for ptrange in args.jet_pt:
    jet_pt_bins.append(args.jet_pt[ptrange][0])
jet_pt_bins.append(args.jet_pt[list(args.jet_pt)[-1]][1])

WP = 65
for flav in ["l", "c", "b"]:
    eff_nom, err_nom = am.get_effMC_values(WP, flav, args, jet_pt_bins)
    eff_alt, err_alt = am.get_effMC_alt_values(WP, flav, args, jet_pt_bins)
    ratios = [ (a / n) if n != 0 else float('nan') for a, n in zip(eff_alt, eff_nom) ]
    print(f"flavour={flav} WP={WP}")
    for i in range(len(jet_pt_bins)-1):
        lo, hi = jet_pt_bins[i], jet_pt_bins[i+1]
        print(f"  pT[{lo},{hi}]: eff_nom={eff_nom[i]:.6f} eff_alt={eff_alt[i]:.6f} ratio={ratios[i]:.6f}")
