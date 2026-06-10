#include "Postprocessing.h"

#include <fstream>
#include <iostream>
#include <string>
#include <vector>

int RunFlavourFractions(){

    TH1::AddDirectory(kFALSE);

    // Read histograms directory from ../../Fit/settings.ini
    std::ifstream settings("../../Fit/settings.ini");

    if (!settings.is_open()) {
        std::cerr << "Could not open ../../Fit/settings.ini" << std::endl;
        return 1;
    }

    std::string line;
    std::string resultsDirectory;

    while (std::getline(settings, line) && resultsDirectory.empty()) {

        if (line.find("input_dir") != std::string::npos) {

            std::size_t pos = line.find("=");

            resultsDirectory = line.substr(pos + 1);

            // Remove leading spaces
            resultsDirectory.erase(
                0,
                resultsDirectory.find_first_not_of(" \t")
            );

            // Remove trailing "/all"
            if (resultsDirectory.ends_with("/all")) {
                resultsDirectory.erase(resultsDirectory.size() - 4);
            }
        }
    }

    if (resultsDirectory.empty()) {
        std::cerr << "Could not find input_dir in settings.ini" << std::endl;
        return 1;
    }

    std::cout << "Using resultsDirectory = "
              << resultsDirectory << std::endl;

    Postprocess process{resultsDirectory};

    VecStr jetNames = {
        "jet_bLep",
        "jet_bHad",
        "jet_W1",
        "jet_W2"
    };

    VecStr channels = {
        "Electron_basic_final_KLF_A",
        "Electron_basic_final_KLF_B",

        "Muon_basic_final_KLF_A",
        "Muon_basic_final_KLF_B",
        "Muon_basic_final_KLF_C",
        "Muon_basic_final_KLF_D",
        "Muon_basic_final_KLF_E",
        "Muon_basic_final_KLF_F",
        "Muon_basic_final_KLF_G",
        "Muon_basic_final_KLF_H",

        "Electron_basic_final_HyPER_A",
        "Electron_basic_final_HyPER_B",

        "Muon_basic_final_HyPER_A",
        "Muon_basic_final_HyPER_B",
        "Muon_basic_final_HyPER_C",
        "Muon_basic_final_HyPER_D",
        "Muon_basic_final_HyPER_E",
        "Muon_basic_final_HyPER_F",
        "Muon_basic_final_HyPER_G",
        "Muon_basic_final_HyPER_H"
    };

    for (const std::string& channelName : channels) {

        process.calculateFlavourFractions(
            "ttbar_nonallhad_run2.root",
            channelName,
            jetNames
        );
    }

    std::cout << "Finished!" << std::endl;

    return 0;
}