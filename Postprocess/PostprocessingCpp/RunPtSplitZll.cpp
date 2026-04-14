#include "Postprocessing.h"
#include <string>
#include <vector>
#include <iostream>

// ROOT macro entry point
// Usage (from PostprocessingCpp/):
//   root -l -b -q '.L Postprocessing.cpp+' -q 'RunPtSplit_ZllJet1.cpp(true)'
//
// Notes:
// - `resultsDirectory` must contain:
//     resultsDirectory/all/<your merged .root files>
//     resultsDirectory/splitByPt/ (will be created/filled)
// - This macro only slices the Zll 2D hist `jet1_SV_mass_vs_jet1_pt`.
int RunPtSplitZll(bool writeToNewFile = true) {
    // TODO: point this at your postprocessing directory (the one that has `all/` and `splitByPt/`).
    std::string resultsDirectory = "/data/leet/FFTutorial/Simons_hists/postFastFramesGN2Flip/"; // new_CDI_inputs";//"/data/leet/FFTutorial/Simons_hists/postFastFrames"; //"/data/leet/FFTutorial/Simons_hists/postFastFrames";
    Postprocess process{resultsDirectory};

    // TODO: replace with the merged ROOT file(s) you want to postprocess.
    // If you haven’t merged yet, you can just test on a single file.
    std::vector<std::string> rootFiles = {
        //"Zmumu_1_jets_2023_run2.root"
        //"Zll_data_run2_new.root"
        "Zll_data_run2.root",
        "Zll_VBS_run2.root", "Zll_WZ_run2.root", "Zll_ZZ_run2.root", "Zll_Z_jets_run2.root", "Zll_ttbar_run2.root",
        "Zll_WW_run2.root", "Zll_Wjets_Sh_run2.root", "Zll_Z_jets_MadGraph_run2.root", "Zll_stop_run2.root"
    //     "Zll_Z_jets_MadGraph_run2.root",
    //     "Zll_Z_jets_MadGraph.root",
    //     "Zll_W_jets.root","Zll_W_jets_2022.root","Zll_W_jets_2023.root","Zll_W_jets_run2.root","Zll_Z_jets.root",
    // "Zll_Z_jets_2022.root","Zll_Z_jets_2023.root","Zll_Z_jets_run2.root","Zll_data.root","Zll_data_2022.root",
    // "Zll_data_2023.root","Zll_data_run2.root","Zll_diboson.root","Zll_diboson_2022.root","Zll_diboson_2023.root",
    // "Zll_diboson_run2.root","Zll_single_top.root","Zll_single_top_2022.root","Zll_single_top_2023.root","Zll_single_top_run2.root",
    // "Zll_ttbar_dilep.root","Zll_ttbar_singlelep.root", //"Zll_ttbar_dilep_2022.root","Zll_ttbar_dilep_2023.root","Zll_ttbar_dilep_run2.root",
    // "Zll_ttbar_singlelep_2022.root","Zll_ttbar_singlelep_2023.root","Zll_ttbar_singlelep_run2.root",
    // "Zll_ttbar_dilep_2022.root","Zll_ttbar_dilep_2023.root","Zll_ttbar_dilep_run2.root"
    };

    

    // pT bin edges (GeV) — must match the units/bins of `jet1_pt` in FastFrames.
    // With your YAML binning (20..300 in 5 GeV bins), these are sensible.
    //VecFloat ptEdges = {20,400};//{20,60,400};//{20, 40, 60, 140, 400}; //{20,60,400}; //{20,400};//;//{20, 40, 60, 140, 400};
    using VecFloat = std::vector<float>;

    const std::vector<VecFloat> ptEdgeSets = {
        {20, 400},
        {20, 60, 400},
        {20, 60, 140, 400},
        {20, 40, 60, 140, 400},
        {20, 300},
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
