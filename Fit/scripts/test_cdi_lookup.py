#!/usr/bin/env python3
# Ensure src/ is on PYTHONPATH when running this ad-hoc test
import sys, os
proj_root = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
sys.path.insert(0, os.path.join(proj_root, 'src'))

from plot_tools.readCDI import get_cdi_sf_for_light_bin_from_path

base_dir = "/data/leet/FFTutorial/myanalysis-fastframes/Fit/comb_CDI/CalibrationResults/analyses/2025-RUN3-MC23-official"
# relative files from settings
b_rel = "bjets/ttbar_pdf/continuous/btag_ttbarPDF_v1.0_24-2-02_GN2v01_FixedCutBEff_Continuous_17Oct2024_RUN3-updated-formatted.txt"
c_rel = "cjets/ttbarC/continuous/ttbar1+2lepC_GN2v01_FixedCutBEff_PFlow_Continuous_4bins_RUN3_25Sep24-updated-formatted.txt"

pairs = [(20,50),(50,100),(100,150),(150,300),(300,400)]
for flav, rel in [('b', b_rel), ('c', c_rel)]:
    print(f"\nTesting flavour={flav}")
    for lo, hi in pairs:
        try:
            sf = get_cdi_sf_for_light_bin_from_path(base_dir, rel, flav, '70', lo, hi)
            print(f"light [{lo},{hi}] -> SF={sf}")
        except Exception as e:
            print(f"ERROR: {e}")
