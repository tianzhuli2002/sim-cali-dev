#include "Postprocessing.h"

int RunSVMassPerFlavourZll(){
    std::string resultsDirectory = "/data/leet/FFTutorial/Simons_hists/postFastFrames/"; //"/data/leet/FFTutorial/Simons_hists/postFastFrames/";
    Postprocess process{resultsDirectory};
    //process.produceSVMassPerFlavourPlots("ttbar_nonallhad_run2.root");
    process.produceSVMassPerFlavourPlotsZll("Zll_Z_jets_Powheg_run2.root", false);
    //process.produceSVMassPerFlavourSuperPlot("ttbar_nonallhad_run2.root");
    return 0;
}