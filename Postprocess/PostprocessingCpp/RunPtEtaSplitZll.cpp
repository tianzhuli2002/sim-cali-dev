#include "Postprocessing.h"
#include "PostprocessingPaths.h"
#include <string>
#include <vector>
#include <iostream>

// ROOT macro entry point
// Usage (from PostprocessingCpp/):
//   root -l -b -q 'Postprocessing.cpp+' 'RunPtEtaSplitZll.cpp(true)'
//
// Notes:
// - `resultsDirectory` must contain:
//     resultsDirectory/all/<your merged .root files>
//     resultsDirectory/splitByPtEta/ (will be created/filled)
// - This macro slices the Zll 3D hist:
//     `jet1_SV_mass_vs_jet1_pt_vs_jet1_abs_eta_`
// - Edit `ptEdgeSets` and `etaEdges` below as needed.
int RunPtEtaSplitZll(bool writeToNewFile = true, const char* ptEdgesCsv = "", const char* resultsDir = "") {
    std::string resultsDirectory = PostprocessPaths::resolveResultsDirectory(resultsDir);
    if (resultsDirectory.empty()) {
        return 1;
    }
    if (writeToNewFile) {
        PostprocessPaths::ensureOutputDirectory(resultsDirectory, "splitByPtEta");
    }
    Postprocess process{resultsDirectory};

    std::vector<std::string> fallbackRootFiles = {
        "Zll_Z_jets_MadGraph_run2.root",
        "Zll_Z_jets_run2.root",
        "Zll_data_run2.root",
        "Zll_VBS_run2.root",
        "Zll_WZ_run2.root",
        "Zll_ZZ_run2.root",
        "Zll_ttbar_run2.root",
        "Zll_Wjets_Sh_run2.root",
        "Zll_stop_run2.root"
    };
    std::vector<std::string> rootFiles = PostprocessPaths::rootFiles(resultsDirectory, fallbackRootFiles, false);
    if (rootFiles.empty()) {
        std::cerr << "Warning: no Zll ROOT files found in " << resultsDirectory << "/all" << std::endl;
        return 0;
    }

    using VecFloat = std::vector<float>;

    std::vector<VecFloat> ptEdgeSets = {
        {20, 400},
        {20, 60, 400},
        {20, 60, 140, 400},
        {20, 40, 60, 140, 400},
        {20, 300},
        {20, 50, 100, 150, 300, 400}
    };
    if (ptEdgesCsv && std::string(ptEdgesCsv).size() > 0) {
        VecFloat requestedEdges = PostprocessPaths::parseFloatCsv(ptEdgesCsv);
        if (requestedEdges.size() < 2) {
            std::cerr << "ERROR: need at least two pT edges; got " << ptEdgesCsv << std::endl;
            return 1;
        }
        ptEdgeSets = {requestedEdges};
    }

    const VecFloat etaEdges = {0.0, 0.8, 1.6, 2.5};

    for (const auto& ptEdges : ptEdgeSets) {
        for (const auto& rootFile : rootFiles) {
            process.splitByPtEtaZll(
                rootFile,
                "jet1_SV_mass_vs_jet1_pt_vs_jet1_eta_",
                ptEdges,
                etaEdges,
                writeToNewFile
            );
        }
    }

    std::cout << "Finished Zll jet1 pT x eta splitting!" << std::endl;
    return 0;
}
