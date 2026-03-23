#include "Postprocessing.h"
#include <string>
#include <vector>
#include <iostream>

// ROOT macro entry point
// Usage (from PostprocessingCpp/):
//   root -l -b -q '.L Postprocessing.cpp+' -q 'RunPtEtaSplitZll.cpp(true)'
//
// Notes:
// - `resultsDirectory` must contain:
//     resultsDirectory/all/<your merged .root files>
//     resultsDirectory/splitByPtEta/ (will be created/filled)
// - This macro slices the Zll 3D hist:
//     `jet1_SV_mass_vs_jet1_pt_vs_jet1_abs_eta_`
// - Edit `ptEdgeSets` and `etaEdges` below as needed.
int RunPtEtaSplitZll(bool writeToNewFile = true) {
    std::string resultsDirectory = "/data/leet/FFTutorial/Simons_hists/postFastFrames";
    Postprocess process{resultsDirectory};

    std::vector<std::string> rootFiles = {
        "Zll_Z_jets_MadGraph_run2.root",
        "Zll_Z_jets_MadGraph.root",
        "Zll_W_jets.root","Zll_W_jets_2022.root","Zll_W_jets_2023.root","Zll_W_jets_run2.root","Zll_Z_jets.root",
        "Zll_Z_jets_2022.root","Zll_Z_jets_2023.root","Zll_Z_jets_run2.root","Zll_data.root","Zll_data_2022.root",
        "Zll_data_2023.root","Zll_data_run2.root","Zll_diboson.root","Zll_diboson_2022.root","Zll_diboson_2023.root",
        "Zll_diboson_run2.root","Zll_single_top.root","Zll_single_top_2022.root","Zll_single_top_2023.root","Zll_single_top_run2.root",
        "Zll_ttbar_dilep.root","Zll_ttbar_singlelep.root",
        "Zll_ttbar_singlelep_2022.root","Zll_ttbar_singlelep_2023.root","Zll_ttbar_singlelep_run2.root",
        "Zll_ttbar_dilep_2022.root","Zll_ttbar_dilep_2023.root","Zll_ttbar_dilep_run2.root"
    };

    using VecFloat = std::vector<float>;

    const std::vector<VecFloat> ptEdgeSets = {
        {20, 400},
        {20, 60, 400},
        {20, 60, 140, 400},
        {20, 40, 60, 140, 400},
        {20, 300},
        {20, 50, 100, 150, 300, 400}
    };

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
