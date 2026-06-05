#include "Postprocessing.h"

int RunSVMassPerFlavour(){
    std::string resultsDirectory = "/data/sdellasa/QT_SimCalib/ntuples/postFastFrames/";
    Postprocess process{resultsDirectory};
    process.produceSVMassPerFlavourPlots("ttbar_nonallhad_run2.root");
    process.produceSVMassPerFlavourSuperPlot("ttbar_nonallhad_run2.root");
    return 0;
}