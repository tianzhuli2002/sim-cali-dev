#include "Postprocessing.h"
#include <string>
#include <vector>
#include <iostream>
#include <cstdlib>

// ROOT macro entry point
// Usage (from PostprocessingCpp/):
//   root -l -b -q '.L Postprocessing.cpp+' -q 'RunPtSplit_ZllJet1.cpp(true)'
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

static std::vector<std::string> ParseFilesCsv(const char* csv) {
    std::vector<std::string> files;
    std::string s = csv ? std::string(csv) : std::string();
    std::size_t start = 0;
    while (start < s.size()) {
        std::size_t end = s.find(',', start);
        if (end == std::string::npos) end = s.size();
        std::string tok = s.substr(start, end - start);
        while (!tok.empty() && (tok.front() == ' ' || tok.front() == '\t')) tok.erase(tok.begin());
        while (!tok.empty() && (tok.back() == ' ' || tok.back() == '\t')) tok.pop_back();
        if (!tok.empty()) {
            files.push_back(tok);
        }
        start = end + 1;
    }
    return files;
}

int RunPtSplitZll_new(bool writeToNewFile = true, const char* ptEdgesCsv = "20,40,60,140,400") {
    // Point this at your postprocessing directory (the one that has `all/` and `splitByPt/`).
    // You can override with: export POSTPROCESS_RESULTS_DIR=/path/to/postFastFrames/<something>
    const char* envDir = std::getenv("POSTPROCESS_RESULTS_DIR");
    std::string resultsDirectory = envDir ? std::string(envDir) : std::string("/data/leet/FFTutorial/Simons_hists/postFastFrames/all_scaled_bc_cdi");
    Postprocess process{resultsDirectory};

    // Files to postprocess. Override with:
    //   export POSTPROCESS_ROOTFILES_CSV='Zll_Z_jets_run2.root,Zll_W_jets_run2.root,...'
    std::vector<std::string> rootFiles;
    const char* envFiles = std::getenv("POSTPROCESS_ROOTFILES_CSV");
    if (envFiles && std::string(envFiles).size() > 0) {
        rootFiles = ParseFilesCsv(envFiles);
    }
    if (rootFiles.empty()) {
        rootFiles = {
            "Zll_Z_jets_run2.root",
            "Zll_W_jets_run2.root",
            "Zll_data_run2.root",
            "Zll_diboson_run2.root",
            "Zll_single_top_run2.root",
            "Zll_ttbar_dilep_run2.root",
            "Zll_ttbar_singlelep_run2.root"
        };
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
    }

    std::cout << "Finished Zll jet1 pT splitting!" << std::endl;
    return 0;
}
