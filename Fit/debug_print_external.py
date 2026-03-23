#!/usr/bin/env python3
import os
from types import SimpleNamespace
from src.plot_tools.all_in_one_scale_factor import external_sf_reader

# Path to external CDI file used in settings
external_path = "LCali/LightCalibration_AntiKt4EMPFlowJets_BTagging201903_GN2_Continuous_CDI.txt"
args = SimpleNamespace()
args.external_sf_file = external_path
args.show_cdi_uncertainty = True

flavours = ['l','c','b']
wps = [90,85,77,70,65]

print(f"Using external SF file: {external_path}\n")
for flav in flavours:
    print(f"--- flavour: {flav} ---")
    for wp in wps:
        edges, sfs, errs = external_sf_reader(args, flav, wp)
        print(f"WP={wp}: edges_len={len(edges)}, sfs_len={len(sfs)}, errs_len={len(errs)}")
        print(f" edges={edges}")
        print(f" sfs={sfs}")
        print(f" errs={errs}\n")

print("Done.")
