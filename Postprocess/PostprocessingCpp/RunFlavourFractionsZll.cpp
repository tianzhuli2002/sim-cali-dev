#include "Postprocessing.h"
#include <string>
#include <vector>
#include <iostream>

// int RunFlavourFractionsZll(){
//     std::string resultsDirectory = "/data/leet/FFTutorial/Simons_hists/postFastFramesGN2Flip"; //"/data/leet/FFTutorial/Simons_hists/postFastFrames";
//     Postprocess process{resultsDirectory};
//     VecStr jetNames = {"jet1"}; //,"jet2","jet3","jet4"};
//     // VecStr channels = {"Electron_basic_final_KLF_A","Electron_basic_final_KLF_B","Muon_basic_final_KLF_A","Muon_basic_final_KLF_B","Muon_basic_final_KLF_C","Muon_basic_final_KLF_D","Muon_basic_final_KLF_E",
//     //                     "Muon_basic_final_KLF_F","Muon_basic_final_KLF_G","Muon_basic_final_KLF_H",
//     // VecStr channels = {"Electron_basic_final_HyPER_A","Electron_basic_final_HyPER_B","Muon_basic_final_HyPER_A","Muon_basic_final_HyPER_B","Muon_basic_final_HyPER_C","Muon_basic_final_HyPER_D","Muon_basic_final_HyPER_E",
//     //                     "Muon_basic_final_HyPER_F","Muon_basic_final_HyPER_G","Muon_basic_final_HyPER_H"};    
//     VecStr channels = {"Zll_basic_final"};

//     for (const std::string& channelName : channels) process.calculateFlavourFractionsZll("Zll_Z_jets_run2.root",channelName,jetNames);
//     //process.flavourFractionNominalComparison(jetNames);
//     std::cout<< "Finished!" << std::endl; 
//     return 0;
// }

int RunFlavourFractionsZll(){
    // Base directory (used if inputDir is empty)
    std::string baseResultsDir = "/data/leet/FFTutorial/Simons_hists/postFastFramesGN2Flip/all";
    Postprocess process{baseResultsDir};
    
    VecStr jetNames = {"jet1"};
    VecStr channels = {"Zll_basic_final"};
    
    // === Compare direct vs flip tagger (different directories) ===
    process.compareFlavourFractions(
        "Zll_Z_jets_run2.root",                    // inputFile1
        "/data/leet/FFTutorial/Simons_hists/postFastFrames/all",  // inputDir1
        "Zll_Z_jets_run2.root",                    // inputFile2  
        "/data/leet/FFTutorial/Simons_hists/postFastFramesGN2Flip/all",    // inputDir2
        "Zll_basic_final",                          // channel
        "plots/flavComp_direct_vs_flip.png",        // output
        jetNames,
        "Direct", "Flip"                            // labels
    );
    
    // === Compare Sherpa vs MG+Py8 (same directory, use empty string) ===
    process.compareFlavourFractions(
        "Zll_Z_jets_run2.root", "",              // file1 + empty dir → uses base
        "Zll_Z_jets_MadGraph_run2.root",  "",              // file2 + empty dir → uses base
        "Zll_basic_final",
        "plots/flavComp_Sherpa_vs_MGPy8.png",
        jetNames,
        "Sherpa", "MG+Py8"
    );
    
    
    // === Compare direct vs flip (Sherpa) ===
    process.produceMSVRatioPlots(
        "Zll_Z_jets_run2.root", "/data/leet/FFTutorial/Simons_hists/postFastFrames/all",
        "Zll_Z_jets_run2.root", "/data/leet/FFTutorial/Simons_hists/postFastFramesGN2Flip/all",
        "Zll_basic_final", "jet1", "plots/mSV_ratio_direct_vs_flip",
        "all", true, true,
        "Direct", "Flip", true  // ← Explicit labels since filenames are identical
    );

    // === Compare direct vs flip (MadGraph) ===
    process.produceMSVRatioPlots(
        "Zll_Z_jets_MadGraph_run2.root", "/data/leet/FFTutorial/Simons_hists/postFastFrames/all",
        "Zll_Z_jets_MadGraph_run2.root", "/data/leet/FFTutorial/Simons_hists/postFastFramesGN2Flip/all",
        "Zll_basic_final", "jet1", "plots/mSV_ratio_direct_vs_flip_MadGraph",
        "all", true, true,
        "Direct", "Flip"
    );
    
    // === Compare Sherpa vs MG+Py8 (auto-labels from filenames) ===
    process.produceMSVRatioPlots(
        "Zll_Z_jets_run2.root", "",
        "Zll_Z_jets_MadGraph_run2.root", "",
        "Zll_basic_final", "jet1", "plots/mSV_ratio_Sherpa_vs_MGPy8",
        "all", true, true
        // ← No labels: will auto-extract "Z_jets" vs "Z_jets_MadGraph"
    );
    
    std::cout << "Finished!" << std::endl;
    return 0;
}