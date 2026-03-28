#include "Postprocessing.h"
#include <string>
#include <vector>
#include <iostream>

int RunFlavourFractionsZll(){
    std::string resultsDirectory = "/data/leet/FFTutorial/Simons_hists/postFastFrames"; //"/data/leet/FFTutorial/Simons_hists/postFastFrames";
    Postprocess process{resultsDirectory};
    VecStr jetNames = {"jet1"}; //,"jet2","jet3","jet4"};
    // VecStr channels = {"Electron_basic_final_KLF_A","Electron_basic_final_KLF_B","Muon_basic_final_KLF_A","Muon_basic_final_KLF_B","Muon_basic_final_KLF_C","Muon_basic_final_KLF_D","Muon_basic_final_KLF_E",
    //                     "Muon_basic_final_KLF_F","Muon_basic_final_KLF_G","Muon_basic_final_KLF_H",
    // VecStr channels = {"Electron_basic_final_HyPER_A","Electron_basic_final_HyPER_B","Muon_basic_final_HyPER_A","Muon_basic_final_HyPER_B","Muon_basic_final_HyPER_C","Muon_basic_final_HyPER_D","Muon_basic_final_HyPER_E",
    //                     "Muon_basic_final_HyPER_F","Muon_basic_final_HyPER_G","Muon_basic_final_HyPER_H"};    
    VecStr channels = {"Zll_basic_final"};

    for (const std::string& channelName : channels) process.calculateFlavourFractionsZll("Zll_Z_jets_MadGraph_run2.root",channelName,jetNames);
    //process.flavourFractionNominalComparison(jetNames);
    std::cout<< "Finished!" << std::endl; 
    return 0;
}