import ROOT
import os

ROOT.gROOT.SetBatch(True)

# -----------------------
# Configuration
# -----------------------

root_dir = "/data/leet/FFTutorial/Simons_hists/postFastFrames/splitByPt"

mc_files = [
    "Zll_Z_jets_run2.root",
    "Zll_diboson_run2.root",
    "Zll_ttbar_dilep_run2.root",
]

pt_bins = {
    "20_60": (20, 60),
    "60_400": (60, 400),
}

wps = ["90", "85", "77", "70", "65"]
passfail = ["pass", "fail"]
flavours = ["b", "c", "l"]

yield_epsilon = 1e-6

# -----------------------
# Helpers
# -----------------------

def open_root(path):
    f = ROOT.TFile.Open(path)
    if not f or f.IsZombie():
        raise RuntimeError(f"Cannot open {path}")
    return f

def hist_integral(h):
    return h.Integral(0, h.GetNbinsX() + 1)

# -----------------------
# Main
# -----------------------

files = {f: open_root(os.path.join(root_dir, f)) for f in mc_files}

print("\n=== MC YIELD CHECK PER REGION ===\n")

bad_regions = set()

for pt_key, (pt_low, pt_high) in pt_bins.items():
    for wp in wps:
        for pf in passfail:
            for flav in flavours:

                region = f"Zll_basic_final_{pf}PCBTWP{wp}_{flav}"
                hist_name = f"jet1_SV_mass_pt{pt_low}to{pt_high}_{region}"
                hist_path = f"pTSplits/{region}/{hist_name}"

                total_yield = 0.0
                missing = False

                for fname, f in files.items():
                    h = f.Get(hist_path)
                    if not h:
                        print(f"[MISSING HIST] {fname}:{hist_path}")
                        missing = True
                        continue
                    total_yield += hist_integral(h)

                status = []

                if missing:
                    status.append("MISSING")
                if total_yield < 0:
                    status.append("NEGATIVE_MC")
                elif abs(total_yield) < yield_epsilon:
                    status.append("ZERO_MC")

                status_str = "OK" if not status else ",".join(status)

                print(
                    f"{region:<55} "
                    f"MC yield = {total_yield:12.4e}  [{status_str}]"
                )

                if status:
                    bad_regions.add(region)

# -----------------------
# Cleanup
# -----------------------

for f in files.values():
    f.Close()

# -----------------------
# Summary
# -----------------------

print("\n=== SUMMARY ===")
if not bad_regions:
    print("All regions have valid MC yields.")
else:
    print("Problematic regions (remove or merge):")
    for r in sorted(bad_regions):
        print(f"  - {r}")
