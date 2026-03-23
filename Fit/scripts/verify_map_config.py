#!/usr/bin/env python3
import re
import os

config_path = os.path.join(os.path.dirname(__file__), '..', 'trex-output-sim', 'configs_pcbt', 'config_PCBT_HyPER_LCali_full_preweighted_test_fixbc_cdi_prepared_mapMG.config')

with open(config_path) as f:
    txt = f.read()

# Parse NormFactor blocks
blocks = re.split(r"\n(?=NormFactor:)", txt)
map_blocks = []
for b in blocks:
    if b.strip().startswith('NormFactor: Map_'):
        # extract name
        m = re.search(r"NormFactor:\s*(\S+)", b)
        name = m.group(1) if m else '<noname>'
        nom_m = re.search(r"Nominal:\s*([0-9.eE+\-]+)", b)
        nominal = float(nom_m.group(1)) if nom_m else None
        samples_m = re.search(r"Samples:\s*(.+)", b)
        samples = samples_m.group(1).strip() if samples_m else ''
        map_blocks.append((name, nominal, samples, b))

bad_targets = []
missing_samples = []
all_samples = set()
# collect defined sample names
for line in txt.splitlines():
    if line.strip().startswith('Sample: '):
        all_samples.add(line.strip().split(':',1)[1].strip())

for name, nominal, samples, block in map_blocks:
    # sample list could be comma-separated
    samp_list = [s.strip() for s in samples.split(',') if s.strip()]
    for s in samp_list:
        if not s.startswith('Zll_Zjets_'):
            bad_targets.append((name, s))
        if s not in all_samples:
            missing_samples.append((name, s))

print(f"Found {len(map_blocks)} Map_ NormFactor blocks")
if map_blocks:
    noms = [m for _,m,__ ,__ in map_blocks if m is not None]
    print(f"Nominal values: min={min(noms):.6g}, max={max(noms):.6g}")

if bad_targets:
    print('\nBlocks targeting non-Zll_Zjets samples:')
    for b,s in bad_targets:
        print(f" - {b} -> {s}")
else:
    print('\nAll Map_ NormFactors target only Zll_Zjets_* samples')

if missing_samples:
    print('\nBlocks referencing samples not defined elsewhere in config:')
    for b,s in missing_samples:
        print(f" - {b} -> {s}")
else:
    print('\nAll referenced samples are defined in the config')

# check that SFl NormFactors still include both Zll_Zjets_ and Zll_bkg_
sfl_bad = []
for line in txt.splitlines():
    if line.strip().startswith('NormFactor: SFl_'):
        block_text = line
        # read following 6 lines for Samples line
        # find Samples: in next 8 lines
        idx = txt.splitlines().index(line)
        window = txt.splitlines()[idx:idx+12]
        for w in window:
            if w.strip().startswith('Samples:'):
                samples = w.split(':',1)[1]
                if 'Zll_Zjets_' not in samples or 'Zll_bkg_' not in samples:
                    sfl_bad.append((line.strip(), samples.strip()))
                break

if sfl_bad:
    print('\nSFl NormFactors missing expected sample patterns:')
    for a,b in sfl_bad:
        print(f" - {a} -> {b}")
else:
    print('\nSFl NormFactors include both Zll_Zjets_ and Zll_bkg_ sample groups')

print('\nDone')
