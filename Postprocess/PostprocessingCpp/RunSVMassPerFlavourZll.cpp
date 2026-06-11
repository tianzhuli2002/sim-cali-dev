#include "Postprocessing.h"
#include "PostprocessingPaths.h"

int RunSVMassPerFlavourZll(const char* resultsDir = ""){
    std::string resultsDirectory = PostprocessPaths::resolveResultsDirectory(resultsDir);
    if (resultsDirectory.empty()) {
        return 1;
    }
    Postprocess process{resultsDirectory};

    VecStr rootFiles = PostprocessPaths::rootFiles(resultsDirectory, {"Zll_Z_jets_run2.root"}, false);
    for (const std::string& rootFile : rootFiles) {
        process.produceSVMassPerFlavourPlotsZll(
            rootFile,
            true,
            1,
            0.0,
            10.0
        );
    }
    if (rootFiles.empty()) {
        std::cerr << "Warning: Zll_Z_jets_run2.root is not present in " << resultsDirectory << "/all" << std::endl;
    }
    
    return 0;
}
