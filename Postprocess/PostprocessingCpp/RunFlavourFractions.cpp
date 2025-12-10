#include "Postprocessing.h"
#include <string>
#include <vector>
#include <iostream>

int RunFlavourFractions(){
    std::string resultsDirectory = "/data/sdellasa/QT_SimCalib/ntuples/postFastFrames";
    Postprocess process{resultsDirectory};
    VecStr jetNames = {"jet_bLep","jet_bHad","jet_W1","jet_W2"};
    // VecStr channels = {"Electron_basic_final_KLF_A","Electron_basic_final_KLF_B","Muon_basic_final_KLF_A","Muon_basic_final_KLF_B","Muon_basic_final_KLF_C","Muon_basic_final_KLF_D","Muon_basic_final_KLF_E",
    //                     "Muon_basic_final_KLF_F","Muon_basic_final_KLF_G","Muon_basic_final_KLF_H",
    VecStr channels = {"Electron_basic_final_HyPER_A","Electron_basic_final_HyPER_B","Muon_basic_final_HyPER_A","Muon_basic_final_HyPER_B","Muon_basic_final_HyPER_C","Muon_basic_final_HyPER_D","Muon_basic_final_HyPER_E",
                        "Muon_basic_final_HyPER_F","Muon_basic_final_HyPER_G","Muon_basic_final_HyPER_H"};    


    for (const std::string& channelName : channels) process.calculateFlavourFractions("ttbar_nonallhad_run2.root",channelName,jetNames);
    process.flavourFractionNominalComparison(jetNames);
    std::cout<< "Finished!" << std::endl; 
    return 0;
}