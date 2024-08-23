#include "Postprocessing.h"
#include <string>
#include <vector>
#include <iostream>

int RunPtSplit(bool writeToNewFile){
    std::string resultsDirectory = "../../../results/";
    Postprocess process{resultsDirectory}; 
    
    VecStr rootFilesNames = {"data.root","ttbar.root","ttbar_other.root","W_jets.root","Z_jets.root","single_top.root","diboson.root"};

    for (const auto& rootFileName : rootFilesNames){
        process.splitByPt(rootFileName, "jet_topLep_SV_mass_vs_jet_topLep_pt", {20, 30, 40, 50, 60, 80, 100,1000}, writeToNewFile);
        process.splitByPt(rootFileName, "average_SV_mass_Wjets_vs_jet_W1_pt_vs_jet_W2_pt", {20, 30, 40, 50, 60, 80, 100,1000}, writeToNewFile);
    }
    
    std::cout<< "Finished!" << std::endl; 
    return 0;



}