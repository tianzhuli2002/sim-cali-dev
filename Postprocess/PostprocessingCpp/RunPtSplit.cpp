#include "Postprocessing.h"
#include <string>
#include <vector>
#include <iostream>

int RunPtSplit(bool writeToNewFile){
    std::string resultsDirectory = "../../../results/";
    Postprocess process{resultsDirectory}; 
    
    VecStr rootFilesNames = {"data.root","ttbar.root","ttbar_nonallhad.root","ttbar_allhad.root","ttbar_cb.root","W_jets.root","Z_jets.root","single_top.root","diboson.root",
    "data_run2.root","ttbar_nonallhad_run2.root","ttbar_allhad_run2.root","ttbar_dilep_run2.root","ttbar_singlelep_filtered_run2.root","ttbar_cb_run2.root","W_jets_run2.root","Z_jets_run2.root","single_top_run2.root","diboson_run2.root",
    "data_run3.root","ttbar_nonallhad_run3.root","ttbar_allhad_run3.root","ttbar_dilep_run3.root","ttbar_singlelep_run3.root","ttbar_cb_run3.root","W_jets_run3.root","Z_jets_run3.root","single_top_run3.root","diboson_run3.root",};

    for (const auto& rootFileName : rootFilesNames){
        process.splitByPt(rootFileName, "jet_topLep_SV_mass_vs_jet_topLep_pt", {20, 30, 40, 50, 60, 80, 100,1000}, writeToNewFile);
        process.splitByPt(rootFileName, "average_SV_mass_Wjets_vs_jet_W1_pt_vs_jet_W2_pt", {20, 30, 40, 50, 60, 80, 100,1000}, writeToNewFile);
    }
    
    std::cout<< "Finished!" << std::endl; 
    return 0;



}