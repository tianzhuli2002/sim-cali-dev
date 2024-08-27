#include "Postprocessing.h"

int RunSVMassPerFlavour(){
    std::string resultsDirectory = "../../../results/";
    Postprocess process{resultsDirectory};
    process.produceSVMassPerFlavourPlots("ttbar_2016.root");
    return 0;
}