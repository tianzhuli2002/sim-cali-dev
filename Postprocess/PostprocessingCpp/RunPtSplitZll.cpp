#include "Postprocessing.h"
#include "PostprocessingPaths.h"
#include <string>
#include <vector>
#include <iostream>

// ROOT macro entry point
// Usage (from PostprocessingCpp/):
//   root -l -b -q 'Postprocessing.cpp+' 'RunPtSplitZll.cpp(true)'
//
// Notes:
// - `resultsDirectory` must contain:
//     resultsDirectory/all/<your merged .root files>
//     resultsDirectory/splitByPt/ (will be created/filled)
// - This macro only slices the Zll 2D hist `jet1_SV_mass_vs_jet1_pt`.
int RunPtSplitZll(bool writeToNewFile = true, const char* resultsDir = "") {
    std::string resultsDirectory = PostprocessPaths::resolveResultsDirectory(resultsDir);
    if (resultsDirectory.empty()) {
        return 1;
    }
    if (writeToNewFile) {
        PostprocessPaths::ensureOutputDirectory(resultsDirectory, "splitByPt");
    }
    Postprocess process{resultsDirectory};

    std::vector<std::string> fallbackRootFiles = {
        "Zll_data_run2.root",
        "Zll_VBS_run2.root", "Zll_WZ_run2.root", "Zll_ZZ_run2.root", "Zll_Z_jets_run2.root", "Zll_ttbar_run2.root",
        "Zll_WW_run2.root", "Zll_Wjets_Sh_run2.root", "Zll_Z_jets_MadGraph_run2.root", "Zll_stop_run2.root"
    };
    std::vector<std::string> rootFiles = PostprocessPaths::rootFiles(resultsDirectory, fallbackRootFiles, false);
    if (rootFiles.empty()) {
        std::cerr << "Warning: no Zll ROOT files found in " << resultsDirectory << "/all" << std::endl;
        return 0;
    }

    using VecFloat = std::vector<float>;

    // Existing non-configurable Zll pT split workflow. Keep these edge sets as-is.
    const std::vector<VecFloat> ptEdgeSets = {
        {20, 40, 60, 140, 400},
        {20, 50, 100, 150, 300, 500}
    };

    for (const auto& ptEdges : ptEdgeSets) {
        for (const auto& rootFile : rootFiles) {
            process.splitByPtZll(
                rootFile,
                "jet1_SV_mass_vs_jet1_pt_",
                ptEdges,
                writeToNewFile
            );
        }
    }

    std::cout << "Finished Zll jet1 pT splitting!" << std::endl;
    return 0;
}
