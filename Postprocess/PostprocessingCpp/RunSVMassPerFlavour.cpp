#include "Postprocessing.h"

int RunSVMassPerFlavour(){
    std::string resultsDirectory = "../../../results/";
    Postprocess process{resultsDirectory};
    process.produceSVMassPerFlavourPlots("ttbar_2018.root");
    process.produceSVMassPerFlavourSuperPlot("ttbar_2018.root");
    return 0;
}