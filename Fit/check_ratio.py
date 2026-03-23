import sys; sys.path.insert(0, 'src')
import config_tools.arguments_utils as au, config_tools.effmc_utils as effmc_utils
import copy

parser = au.parser_arguments()
sys.argv = ['check_ratio.py', '--settings', 'settings_LCali_full_preweighted_test_fixbc_cdi_prepared_new.ini']
args = parser.parse_args()
args = au.args_from_config(args, parser)

jet_pt_bins = [20, 50, 100, 150, 300]
flav = 'l'; wp_eff = '90'

tokens = [t.strip() for t in args.samples.split(',') if t.strip()]
args_sh = copy.copy(args); args_sh.samples = ','.join([s for s in tokens if 'Zll_Z_jets' in s and 'MadGraph' not in s])
args_mg = copy.copy(args); args_mg.samples = ','.join([s for s in tokens if 'MadGraph' in s and 'Zll' in s])

print("Sherpa:", args_sh.samples, " | MG:", args_mg.samples)
for i in range(len(jet_pt_bins)-1):
    esh, _ = effmc_utils.get_mc_eff_pt_sim(flav, args_sh, wp_eff, jet_pt_bins[i], jet_pt_bins[i+1])
    emg, _ = effmc_utils.get_mc_eff_pt_sim(flav, args_mg, wp_eff, jet_pt_bins[i], jet_pt_bins[i+1], zll_alt=True)
    print(f"  pT=[{jet_pt_bins[i]},{jet_pt_bins[i+1]}]  e_Sh={float(esh):.6f}  e_MG={float(emg):.6f}  ratio={float(esh)/float(emg):.4f}")
