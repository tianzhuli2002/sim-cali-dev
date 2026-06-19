#include "Postprocessing.h"
#include "PostprocessingPaths.h"
#include <string>
#include <vector>
#include <iostream>

// ROOT macro entry point
// Usage (from PostprocessingCpp/):
//   root -l -b -q 'Postprocessing.cpp+' 'RunPtSplitZll_new.cpp(true,"20,40,60,140,400")'
//
// Notes:
// - `resultsDirectory` must contain:
//     resultsDirectory/all/<your merged .root files>
//     resultsDirectory/splitByPt/ (will be created/filled)
// - This macro only slices pT from `jet1_SV_mass_vs_jet1_pt_` (2D).
// - For pT x eta splits use `RunPtEtaSplitZll.cpp`.
static std::vector<float> ParseEdgesCsv(const char* csv) {
    std::vector<float> edges;
    std::string s = csv ? std::string(csv) : std::string();
    std::size_t start = 0;
    while (start < s.size()) {
        std::size_t end = s.find(',', start);
        if (end == std::string::npos) end = s.size();
        std::string tok = s.substr(start, end - start);
        // trim spaces
        while (!tok.empty() && (tok.front() == ' ' || tok.front() == '\t')) tok.erase(tok.begin());
        while (!tok.empty() && (tok.back() == ' ' || tok.back() == '\t')) tok.pop_back();
        if (!tok.empty()) {
            edges.push_back(std::stof(tok));
        }
        start = end + 1;
    }
    return edges;
}

int RunPtSplitZll_new(bool writeToNewFile = true, const char* ptEdgesCsv = "20,40,60,140,400", const char* resultsDir = "") {
    std::string resultsDirectory = PostprocessPaths::resolveResultsDirectory(resultsDir);
    if (resultsDirectory.empty()) {
        return 1;
    }
    if (writeToNewFile) {
        PostprocessPaths::ensureOutputDirectory(resultsDirectory, "splitByPt");
    }
    Postprocess process{resultsDirectory};

    std::vector<std::string> fallbackRootFiles = {
        "Zll_Z_jets_run2.root",
        "Zll_Wjets_Sh_run2.root",
        "Zll_data_run2.root",
        "Zll_VBS_run2.root",
        "Zll_WZ_run2.root",
        "Zll_ZZ_run2.root",
        "Zll_ttbar_run2.root",
        "Zll_Z_jets_MadGraph_run2.root",
        "Zll_stop_run2.root"
    };
    std::vector<std::string> rootFiles = PostprocessPaths::rootFiles(resultsDirectory, fallbackRootFiles, false);
    if (rootFiles.empty()) {
        std::cerr << "Warning: no Zll ROOT files found in " << resultsDirectory << "/all" << std::endl;
        return 0;
    }

    // pT bin edges (GeV) — should match the units used in `jet1_pt`.
    // Default is the CDI-style binning used by the b/c CDI files.
    std::vector<float> ptEdges = ParseEdgesCsv(ptEdgesCsv);
    if (ptEdges.size() < 2) {
        std::cerr << "ERROR: Need at least two pt edges; got '" << (ptEdgesCsv ? ptEdgesCsv : "") << "'" << std::endl;
        return 1;
    }
    for (std::size_t i = 1; i < ptEdges.size(); ++i) {
        if (!(ptEdges[i] > ptEdges[i - 1])) {
            std::cerr << "ERROR: pt edges must be strictly increasing; got '" << ptEdgesCsv << "'" << std::endl;
            return 1;
        }
    }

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
                {-99, 6, "lt6", false},
                {6, 0, "ge6", true},
                {-99, -3, "ltm3", false},
                {-3, -1.34, "m3tom1p34", false},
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
    }

    std::cout << "Finished Zll jet1 pT splitting!" << std::endl;
    return 0;
}
