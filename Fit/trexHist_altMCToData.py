#!/usr/bin/env python3
import math
import ROOT
import sys

ROOT.gROOT.SetBatch(True)

filename = sys.argv[1]

f = ROOT.TFile.Open(filename, "UPDATE")
if not f or f.IsZombie():
    raise RuntimeError(f"Cannot open {filename}")

# Enter the only top-level directory
top_keys = f.GetListOfKeys()
if top_keys.GetEntries() != 1:
    raise RuntimeError("Expected exactly one top-level directory")

top_dir = f.Get(top_keys.At(0).GetName())

# Enter the only _data_ directory
data_dir = None
for key in top_dir.GetListOfKeys():
    name = key.GetName()
    low = name.lower()
    if ("_data_" in low) or low.startswith("data_") or low.startswith("data"):
        obj = top_dir.Get(name)
        if obj and obj.InheritsFrom("TDirectory"):
            data_dir = obj
            break

if not data_dir:
    raise RuntimeError(f"No _data_ directory found in {filename}")

# Enter nominal (only directory inside)
nominal = data_dir.Get("nominal")
if not nominal:
    raise RuntimeError("No nominal directory found")

# Loop over histograms inside nominal 
key_names = [k.GetName() for k in nominal.GetListOfKeys()]

for name in key_names:
    obj = nominal.Get(name)
    if not obj or not obj.InheritsFrom("TH1"):
        continue

    print(f"Poissonizing: {name}")

    ncells = obj.GetNcells()
    for i in range(ncells):
        c = float(obj.GetBinContent(i))
        n = int(round(c))
        if n < 0:
            n = 0
        obj.SetBinContent(i, n)
        obj.SetBinError(i, math.sqrt(n))

    nominal.cd()
    obj.Write(name, ROOT.TObject.kOverwrite)

f.Write("", ROOT.TObject.kOverwrite)
f.Close()

print("Done.")