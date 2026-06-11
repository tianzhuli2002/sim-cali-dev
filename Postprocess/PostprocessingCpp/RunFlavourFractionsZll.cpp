#include "Postprocessing.h"
#include "PostprocessingPaths.h"

#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

int RunFlavourFractionsZll(const char* resultsDir = "") {
    std::string resultsDirectory = PostprocessPaths::resolveResultsDirectory(resultsDir);
    if (resultsDirectory.empty()) {
        return 1;
    }
    Postprocess process{resultsDirectory};

    VecStr jetNames = {"jet1"};
    VecStr productionFiles = PostprocessPaths::rootFiles(
        resultsDirectory,
        {"Zll_Z_jets_run2.root"},
        false
    );
    if (productionFiles.empty()) {
        std::cerr << "Warning: Zll_Z_jets_run2.root is not present in "
                  << resultsDirectory << "/all" << std::endl;
        return 0;
    }

    process.calculateFlavourFractionsZll(productionFiles.front(), "Zll_basic_final", jetNames);
    gSystem->mkdir("plots", kTRUE);

    const std::string allDir = resultsDirectory + "/all";
    const bool hasSherpa = PostprocessPaths::pathExists(allDir + "/Zll_Z_jets_run2.root");
    const bool hasMadGraph = PostprocessPaths::pathExists(allDir + "/Zll_Z_jets_MadGraph_run2.root");
    if (hasSherpa && hasMadGraph) {
        process.compareFlavourFractions(
            "Zll_Z_jets_run2.root", allDir,
            "Zll_Z_jets_MadGraph_run2.root", allDir,
            "Zll_basic_final",
            "plots/flavComp_Sherpa_vs_MGPy8.png",
            jetNames,
            "Sherpa", "MG+Py8"
        );

        process.produceMSVRatioPlots(
            "Zll_Z_jets_run2.root", allDir,
            "Zll_Z_jets_MadGraph_run2.root", allDir,
            "Zll_basic_final", "jet1", "plots/mSV_ratio_Sherpa_vs_MGPy8",
            "all", true, true
        );
    }

    const char* compareEnv = std::getenv("POSTPROCESS_COMPARE_INPUT_DIR");
    if (!compareEnv) compareEnv = std::getenv("POSTPROCESS_ALT_INPUT_DIR");
    if (compareEnv && std::string(compareEnv).size() > 0 && hasSherpa) {
        const std::string compareBase = PostprocessPaths::normaliseBaseDir(compareEnv);
        const std::string compareAll = compareBase + "/all";
        if (PostprocessPaths::pathExists(compareAll + "/Zll_Z_jets_run2.root")) {
            process.compareFlavourFractions(
                "Zll_Z_jets_run2.root", allDir,
                "Zll_Z_jets_run2.root", compareAll,
                "Zll_basic_final",
                "plots/flavComp_direct_vs_flip.png",
                jetNames,
                "Direct", "Flip"
            );

            process.produceMSVRatioPlots(
                "Zll_Z_jets_run2.root", allDir,
                "Zll_Z_jets_run2.root", compareAll,
                "Zll_basic_final", "jet1", "plots/mSV_ratio_direct_vs_flip",
                "all", true, true,
                "Direct", "Flip", true
            );
        } else {
            std::cerr << "Warning: POSTPROCESS_COMPARE_INPUT_DIR/POSTPROCESS_ALT_INPUT_DIR does not contain "
                      << "all/Zll_Z_jets_run2.root; skipping alternative-directory comparisons." << std::endl;
        }
    }

    std::cout << "Finished!" << std::endl;
    return 0;
}
