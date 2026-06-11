#include "Postprocessing.h"
#include "PostprocessingPaths.h"

int RunSVMassPerFlavour(const char* resultsDir = ""){
    std::string resultsDirectory = PostprocessPaths::resolveResultsDirectory(resultsDir);
    if (resultsDirectory.empty()) {
        return 1;
    }
    Postprocess process{resultsDirectory};
    VecStr rootFiles = PostprocessPaths::rootFiles(resultsDirectory, {"ttbar_nonallhad_run2.root"}, false);
    for (const std::string& rootFile : rootFiles) {
        process.produceSVMassPerFlavourPlots(rootFile);
        process.produceSVMassPerFlavourSuperPlot(rootFile);
    }
    if (rootFiles.empty()) {
        std::cerr << "Warning: ttbar_nonallhad_run2.root is not present in " << resultsDirectory << "/all" << std::endl;
    }
    return 0;
}
