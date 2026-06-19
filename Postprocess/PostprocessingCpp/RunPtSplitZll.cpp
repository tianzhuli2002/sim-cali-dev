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
// - This macro projects all supported Zll pT split templates from available parent histograms.
int RunPtSplitZll(bool writeToNewFile = true, const char* resultsDir = "") {
    std::string resultsDirectory = PostprocessPaths::resolveResultsDirectory(resultsDir);
    if (resultsDirectory.empty()) {
        return 1;
    }
    if (writeToNewFile) {
        PostprocessPaths::ensureOutputDirectory(resultsDirectory, "splitByPt");
    }
    Postprocess process{resultsDirectory};

    std::vector<std::string> rootFiles = PostprocessPaths::rootFiles(resultsDirectory);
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
            process.splitByPtAndVariable(
                rootFile,
                "jet1_SV_mass_vs_jet1_pt_vs_jet1_GN2v01_score",
                ptEdges,
                {
                    {-99, 6, "lt6", false},
                    {6, 0, "ge6", true},
                },
                "GN2",
                "jet1_SV_mass",
                writeToNewFile
            );
            process.splitByPtAndVariable(
                rootFile,
                "jet1_SV_mass_vs_jet1_pt_vs_jet1_GN2Flip_score",
                ptEdges,
                {
                    {-99, 6, "lt6", false},
                    {6, 0, "ge6", true},
                },
                "GN2Flip",
                "jet1_SV_mass",
                writeToNewFile
            );
            process.splitByPtAndVariable(
                rootFile,
                "jet1_SV_mass_vs_jet1_pt_vs_mZjet1",
                ptEdges,
                {
                    {0, 150, "0to150", false},
                    {150, 250, "150to250", false},
                    {250, 400, "250to400", false},
                    {400, 0, "400toinf", true},
                },
                "MZJ",
                "jet1_SV_mass",
                writeToNewFile
            );
            process.splitByPtAndVariable(
                rootFile,
                "jet1_SV_mass_vs_jet1_pt_vs_jet1_GN2v01_score",
                ptEdges,
                {
                    {-99, -3, "ltm3", false},
                    {-3, -1.34, "m3tom1p34", false},
                },
                "GN2",
                "jet1_SV_mass",
                writeToNewFile
            );
            process.splitByPtAndVariable(
                rootFile,
                "jet1_SV_mass_vs_jet1_pt_vs_jet1_GN2Flip_score",
                ptEdges,
                {
                    {-99, -3, "ltm3", false},
                    {-3, -1.34, "m3tom1p34", false},
                },
                "GN2Flip",
                "jet1_SV_mass",
                writeToNewFile
            );
        }
    }

    std::cout << "Finished Zll jet1 pT splitting!" << std::endl;
    return 0;
}
