#!/usr/bin/env python3
from src.plot_tools.readCDI import _bin_matches_wp
import re

path = 'LCali/LightCalibration_AntiKt4EMPFlowJets_BTagging201903_GN2_Continuous_CDI.txt'
content = open(path,'r').read()
bin_pattern = re.compile(r"bin\((\d+)<pt<(\d+),([^)]+)\)\s*{([^}]*)}")

bins = bin_pattern.findall(content)
for b in bins:
    desc = b[2].replace(' ','')
    print('descriptor:', desc)
    for wp in [90,85,77,70,65]:
        m = _bin_matches_wp(desc, str(wp))
        print(f'  matches WP {wp}: {m}')
    print()
