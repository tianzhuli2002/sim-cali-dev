#include "Postprocessing.h"
#include <string>
#include <vector>
#include <iostream>

int RunFlavourFractions(){
    std::string resultsDirectory = "../../../results/";
    Postprocess process{resultsDirectory};
    VecStr jetNames = {"jet_topLep","jet_topHad","jet_W1","jet_W2"};
    VecStr channels = {"Electron_basic_final_A","Electron_basic_final_B","Muon_basic_final_A","Muon_basic_final_B","Muon_basic_final_C","Muon_basic_final_D","Muon_basic_final_E",
                        "Muon_basic_final_F","Muon_basic_final_G","Muon_basic_final_H"};    


    for (const std::string& channelName : channels) process.calculateFlavourFractions("ttbar_nonallhad_run2.root",channelName,jetNames);
    
    std::cout<< "Finished!" << std::endl; 
    return 0;
}