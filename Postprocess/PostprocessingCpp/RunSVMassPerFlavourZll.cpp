#include "Postprocessing.h"

int RunSVMassPerFlavourZll(){
    std::string resultsDirectory = "/data/leet/FFTutorial/Simons_hists/postFastFrames/";
    Postprocess process{resultsDirectory};
    
    // Enable ratios + SV-mass-optimized settings
    process.produceSVMassPerFlavourPlotsZll(
        "Zll_Z_jets_run2.root", 
        true,   // ← drawRatio = true (enables bottom panel)
        1,      // ← rebinFactor = 2 (coarser bins for stability)
        0.0,    // ← ratioYMin (allow ratios < 1)
        10.0     // ← ratioYMax (allow upward fluctuations)
    );
    
    return 0;
}