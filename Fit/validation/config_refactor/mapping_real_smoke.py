"""Map a small explicit real-input subset; never publish into production roots."""

from pathlib import Path
import json
import math
import ROOT
from mapped_templates import map_file

ROOTDIR = Path(__file__).resolve().parent / "mapping_smoke"
ROOTDIR.mkdir(exist_ok=True)
SOURCE = Path("/data/leet/FFTutorial/sim_cali_postprocess_16_10/splitByPt")
region = "Zll_basic_final_GN2v01_passPCBTWP100_l"
names = [f"jet1_SV_mass_pt20to40_{region}"]
for stem, dest in [
    ("Zll_Z_jets_Sherpa", "templates"),
    ("Zll_Z_jets_MadGraph", "yields"),
]:
    path = SOURCE / (stem + "_run3.root")
    src = ROOT.TFile.Open(str(path))
    if not src or src.IsZombie():
        raise ValueError(path)
    out = ROOT.TFile.Open(str(ROOTDIR / (dest + ".root")), "RECREATE")
    folder = out.mkdir("pTSplits").mkdir(region)
    try:
        for name in names:
            h = src.Get("pTSplits/" + region + "/" + name)
            if not h:
                raise ValueError(f"{path}: missing {name}")
            folder.cd()
            h.Write()
    finally:
        out.Close()
        src.Close()
result = map_file(
    ROOTDIR / "templates.root",
    ROOTDIR / "yields.root",
    ROOTDIR / "mapped.root",
    overwrite=True,
)
files = [
    ROOT.TFile.Open(str(ROOTDIR / (name + ".root")))
    for name in ("templates", "yields", "mapped")
]
try:
    histograms = [f.Get("pTSplits/" + region + "/" + names[0]) for f in files]
    totals = [
        math.fsum(h.GetBinContent(i) for i in range(h.GetNbinsX() + 2))
        for h in histograms
    ]
    variances = [
        math.fsum(h.GetBinError(i) ** 2 for i in range(h.GetNbinsX() + 2))
        for h in histograms
    ]
    difference = max(
        abs(
            histograms[0].GetBinContent(i) / totals[0]
            - histograms[2].GetBinContent(i) / totals[2]
        )
        for i in range(histograms[0].GetNbinsX() + 2)
    )
    assert totals[0] > 0 and totals[1] > 0
    assert math.isclose(totals[1], totals[2], rel_tol=1e-10)
    assert math.isclose(variances[1], variances[2], rel_tol=1e-10)
    assert difference < 1e-12
    result.update(
        template_sumw=totals[0],
        yield_sumw=totals[1],
        mapped_sumw=totals[2],
        yield_sumw2=variances[1],
        mapped_sumw2=variances[2],
        max_conditional_difference=difference,
    )
finally:
    for f in files:
        f.Close()
(ROOTDIR / "result.json").write_text(json.dumps(result, indent=2) + "\n")
print(result)
