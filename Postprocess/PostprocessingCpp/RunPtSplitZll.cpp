#include "Postprocessing.h"
#include "PostprocessingPaths.h"
#include <string>
#include <vector>
#include <iostream>

namespace {

struct PtOnlySplitSpec {
    std::string inputHistBase;
};

} // namespace

// ROOT macro entry point
// Usage (from PostprocessingCpp/):
//   root -l -b -q 'Postprocessing.cpp+' 'RunPtSplitZll.cpp(true)'
//
// Notes:
// - `resultsDirectory` must contain:
//     resultsDirectory/<input subdir>/<your merged .root files>
//     resultsDirectory/<output subdir>/ (will be created/filled)
// - This macro projects all supported Zll pT split templates from available parent histograms.
int RunPtSplitZll(bool writeToNewFile = true, const char* resultsDir = "") {
    std::string resultsDirectory = PostprocessPaths::resolveResultsDirectory(resultsDir);
    if (resultsDirectory.empty()) {
        return 1;
    }
    if (writeToNewFile) {
        PostprocessPaths::ensureOutputDirectory(resultsDirectory, PostprocessPaths::outputSubdir());
    }
    Postprocess process{resultsDirectory};

    std::vector<std::string> rootFiles = PostprocessPaths::rootFiles(resultsDirectory);
    if (rootFiles.empty()) {
        std::cerr << "Warning: no Zll ROOT files found in "
                  << PostprocessPaths::inputDirectory(resultsDirectory) << std::endl;
        return 0;
    }

    using VecFloat = std::vector<float>;

    // Existing non-configurable Zll pT split workflow. Keep these edge sets as-is.
    const std::vector<VecFloat> ptEdgeSets = {
        {20, 40, 60, 140, 400},
        {20, 50, 100, 150, 300, 500}
    };

    const std::vector<PtOnlySplitSpec> ptOnlySpecs = {
        {"jet1_SV_mass_vs_jet1_pt_"},
    };

    // Zll GN2/mZJ production uses TH3 parent histograms and postprocessing
    // split templates. The filters below restrict each split to its intended WP.
    const std::vector<ProjectionSpec> splitSpecs = {
        {
            "jet1_SV_mass_vs_jet1_pt_vs_jet1_GN2v01_score",
            "jet1_SV_mass",
            {},
            {
                {-99, 6, "lt6", false},
                {6, 0, "ge6", true},
            },
            "GN2",
            "GN2v01_passPCBTWP65"
        },
        {
            "jet1_SV_mass_vs_jet1_pt_vs_jet1_GN2Flip_score",
            "jet1_SV_mass",
            {},
            {
                {-99, 6, "lt6", false},
                {6, 0, "ge6", true},
            },
            "GN2Flip",
            "GN2Flip_passPCBTWP65"
        },
        {
            "jet1_SV_mass_vs_jet1_pt_vs_mZjet1",
            "jet1_SV_mass",
            {},
            {
                {0, 150, "0to150", false},
                {150, 250, "150to250", false},
                {250, 400, "250to400", false},
                {400, 0, "400toinf", true},
            },
            "MZJ",
            "GN2v01_passPCBTWP100"
        },
        {
            "jet1_SV_mass_vs_jet1_pt_vs_mZjet1",
            "jet1_SV_mass",
            {},
            {
                {0, 150, "0to150", false},
                {150, 250, "150to250", false},
                {250, 400, "250to400", false},
                {400, 0, "400toinf", true},
            },
            "MZJ",
            "GN2Flip_passPCBTWP100"
        },
        {
            "jet1_SV_mass_vs_jet1_pt_vs_jet1_GN2v01_score",
            "jet1_SV_mass",
            {},
            {
                {-99, -3, "ltm3", false},
                {-3, -1.34, "m3tom1p34", false},
            },
            "GN2",
            "GN2v01_passPCBTWP100"
        },
        {
            "jet1_SV_mass_vs_jet1_pt_vs_jet1_GN2Flip_score",
            "jet1_SV_mass",
            {},
            {
                {-99, -3, "ltm3", false},
                {-3, -1.34, "m3tom1p34", false},
            },
            "GN2Flip",
            "GN2Flip_passPCBTWP100"
        },
    };

    for (const auto& ptEdges : ptEdgeSets) {
        for (const auto& rootFile : rootFiles) {
            for (const PtOnlySplitSpec& spec : ptOnlySpecs) {
                process.splitByPtZll(rootFile, spec.inputHistBase, ptEdges, writeToNewFile);
            }

            for (ProjectionSpec spec : splitSpecs) {
                spec.ptEdges = ptEdges;
                process.splitByPtAndVariable(
                    rootFile,
                    spec.inputHistBase,
                    spec.ptEdges,
                    spec.splitBins,
                    spec.splitName,
                    spec.observableName,
                    writeToNewFile,
                    spec.regionNameFilter
                );
            }
        }
    }

    std::cout << "Finished Zll jet1 pT splitting!" << std::endl;
    return 0;
}
