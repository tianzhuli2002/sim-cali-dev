#include "Postprocessing.h"
#include "PostprocessingPaths.h"

#include <iostream>
#include <string>
#include <vector>

int RunFlavourFractions(const char* resultsDir = ""){

    TH1::AddDirectory(kFALSE);

    std::string resultsDirectory = PostprocessPaths::resolveResultsDirectory(resultsDir);
    if (resultsDirectory.empty()) {
        return 1;
    }
    Postprocess process{resultsDirectory};

    VecStr rootFiles = PostprocessPaths::rootFiles(resultsDirectory, {"ttbar_nonallhad_run2.root"}, false);
    if (rootFiles.empty()) {
        std::cerr << "Warning: ttbar_nonallhad_run2.root is not present in " << resultsDirectory << "/all" << std::endl;
        return 0;
    }

    VecStr jetNames = {
        "jet_bLep",
        "jet_bHad",
        "jet_W1",
        "jet_W2"
    };

    VecStr channels = {
        // "Electron_basic_final_KLF_A",
        // "Electron_basic_final_KLF_B",

        // "Muon_basic_final_KLF_A",
        // "Muon_basic_final_KLF_B",
        // "Muon_basic_final_KLF_C",
        // "Muon_basic_final_KLF_D",
        // "Muon_basic_final_KLF_E",
        // "Muon_basic_final_KLF_F",
        // "Muon_basic_final_KLF_G",
        // "Muon_basic_final_KLF_H",

        // "Electron_basic_final_HyPER_A",
        "Electron_basic_final_HyPER_B",

        // "Muon_basic_final_HyPER_A",
        "Muon_basic_final_HyPER_B",
        // "Muon_basic_final_HyPER_C",
        // "Muon_basic_final_HyPER_D",
        // "Muon_basic_final_HyPER_E",
        // "Muon_basic_final_HyPER_F",
        // "Muon_basic_final_HyPER_G",
        // "Muon_basic_final_HyPER_H"
    };

    for (const std::string& channelName : channels) {
        for (const std::string& rootFile : rootFiles) {
            process.calculateFlavourFractions(
                rootFile,
                channelName,
                jetNames
            );
        }
    }

    std::cout << "Finished!" << std::endl;

    return 0;
}
