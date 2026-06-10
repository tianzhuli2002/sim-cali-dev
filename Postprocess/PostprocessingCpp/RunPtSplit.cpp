#include "Postprocessing.h"

#include <fstream>
#include <iostream>
#include <string>
#include <vector>

int RunPtSplit(bool writeToNewFile) {
    // Read histograms directory from ../../Fit/settings.ini
    std::ifstream settings("../../Fit/settings.ini");

    if (!settings.is_open()) {
        std::cerr << "Could not open ../../Fit/settings.ini" << std::endl;
        return 1;
    }

    std::string line;
    std::string resultsDirectory;

    while (std::getline(settings, line) && resultsDirectory.empty()) {
        if (line.find("input_dir") == std::string::npos) {
            continue;
        }

        std::size_t pos = line.find("=");
        if (pos == std::string::npos) {
            continue;
        }

        resultsDirectory = line.substr(pos + 1);

        // Remove leading spaces
        resultsDirectory.erase(
            0,
            resultsDirectory.find_first_not_of(" \t")
        );

        // Remove trailing spaces
        resultsDirectory.erase(
            resultsDirectory.find_last_not_of(" \t\r\n") + 1
        );

        // Remove optional quotes
        if (
            resultsDirectory.size() >= 2 &&
            (
                (resultsDirectory.front() == '"' && resultsDirectory.back() == '"') ||
                (resultsDirectory.front() == '\'' && resultsDirectory.back() == '\'')
            )
        ) {
            resultsDirectory = resultsDirectory.substr(1, resultsDirectory.size() - 2);
        }

        // Remove trailing "/all"
        if (
            resultsDirectory.size() >= 4 &&
            resultsDirectory.compare(resultsDirectory.size() - 4, 4, "/all") == 0
        ) {
            resultsDirectory.erase(resultsDirectory.size() - 4);
        }
    }

    if (resultsDirectory.empty()) {
        std::cerr << "Could not find input_dir in ../../Fit/settings.ini" << std::endl;
        return 1;
    }

    std::cout << "Using resultsDirectory = " << resultsDirectory << std::endl;

    Postprocess process{resultsDirectory};

    VecStr rootFilesNames = {
        "W_jets_run2.root",
        "single_top_run2.root",
        "ttbar_nonallhad_run2.root",
        "Z_jets_run2.root",
        "ttbar_cb_run2.root",
        "ttbar_singlelep_herwig_run2.root",
        "ttbar_dilep_herwig_run2.root",
        "data_run2.root",
        "ttbar_nonallhad_herwig_run2.root",

        "W_jets_run3.root",
        "Z_jets_run3.root",
        "data_run3.root",
        "single_top_run3.root",
        "ttbar_cb_run3.root",
        "ttbar_dilep_herwig_run3.root",
        "ttbar_dilep_run3.root",
        "ttbar_nonallhad_herwig_run3.root",
        "ttbar_nonallhad_run3.root",
        "ttbar_singlelep_herwig_run3.root",
        "ttbar_singlelep_run3.root"
    };

    using VecFloat = std::vector<float>;

    const std::vector<VecFloat> ptEdgeSets = {
        {20, 40, 60, 140, 400},
        {20, 50, 100, 150, 300, 500}
    };

    for (const auto& ptEdges : ptEdgeSets) {
        for (const auto& rootFileName : rootFilesNames) {
            process.splitByPt(
                rootFileName,
                "average_SV_mass_Wjets_HyPER_vs_jet_W1_HyPER_pt_vs_jet_W2_HyPER_pt",
                ptEdges,
                writeToNewFile
            );

            process.splitByPt(
                rootFileName,
                "jet_bLep_HyPER_SV_mass_vs_jet_bLep_HyPER_pt",
                ptEdges,
                writeToNewFile
            );

            // Optional extra bLep splits from fork/master. Keep commented unless
            // these extra eta/score/mass_bl split histograms are explicitly needed.
            /*
            process.splitByPtSmth(
                rootFileName,
                "jet_bLep_HyPER_SV_mass_vs_jet_bLep_HyPER_pt_vs_jet_bLep_HyPER_eta",
                ptEdges,
                {0., 0.8, 1.6, 2.5},
                "eta",
                writeToNewFile
            );

            process.splitByPtSmth(
                rootFileName,
                "jet_bLep_HyPER_SV_mass_vs_jet_bLep_HyPER_pt_vs_hyper_TtbarLJets_mult3_Score",
                ptEdges,
                {0., 0.2, 0.4, 0.6, 0.8, 1.0},
                "HyPERScore",
                writeToNewFile
            );

            process.splitByPtSmth(
                rootFileName,
                "jet_bLep_HyPER_SV_mass_vs_jet_bLep_HyPER_pt_vs_mass_bl_HyPER",
                ptEdges,
                {0, 60, 100, 150, 200},
                "mass_bl",
                writeToNewFile
            );
            */
        }
    }

    std::cout << "Finished!" << std::endl;
    return 0;
}
