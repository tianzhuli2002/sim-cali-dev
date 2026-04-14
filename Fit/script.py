import uproot
import numpy as np

f = uproot.open("FitResult.direct_run3.AntiKt4EMPFlowJet.PeriodADE(1).root")

# find relevant histograms
for key in f.keys():
    if "GN2v01_Continuous_SF" in key and "TagBin_NOM" in key:
        print("Found:", key)

        h = f[key]

        values = h.values()
        x_edges = h.axis(0).edges()
        y_edges = h.axis(1).edges()

        print("Shape:", values.shape)

        # print bin-by-bin
        for ix in range(values.shape[0]):
            for iy in range(values.shape[1]):
                print(f"x:[{x_edges[ix]:.2f},{x_edges[ix+1]:.2f}] "
                      f"y:[{y_edges[iy]:.2f},{y_edges[iy+1]:.2f}] "
                      f"= {values[ix, iy]:.6f}")