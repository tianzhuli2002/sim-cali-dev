#include "Postprocessing.h"
#include "PostprocessingPaths.h"

#include <iostream>
#include <string>
#include <vector>

int RunPtSplit(bool writeToNewFile, const char* resultsDir = "") {
    std::string resultsDirectory = PostprocessPaths::resolveResultsDirectory(resultsDir);
    if (resultsDirectory.empty()) {
        return 1;
    }
    if (writeToNewFile) {
        PostprocessPaths::ensureOutputDirectory(resultsDirectory, "splitByPt");
    }

    Postprocess process{resultsDirectory};

    VecStr fallbackRootFiles = {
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
    VecStr rootFilesNames = PostprocessPaths::rootFiles(resultsDirectory, fallbackRootFiles, false);
    if (rootFilesNames.empty()) {
        std::cerr << "Warning: no ttbar ROOT files found in " << resultsDirectory << "/all" << std::endl;
        return 0;
    }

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

            process.splitByPtAndVariable(
                rootFileName,
                "jet_bLep_HyPER_SV_mass_vs_jet_bLep_HyPER_pt_vs_probe_HyPER_m_lb",
                ptEdges,
                {
                    {0, 60, "0to60", false},
                    {60, 100, "60to100", false},
                    {100, 150, "100to150", false},
                    {150, 0, "150toinf", true},
                },
                "mLB",
                "jet_bLep_SV_mass",
                writeToNewFile
            );
            process.splitByPtAndVariable(
                rootFileName,
                "jet_bLep_HyPER_SV_mass_vs_jet_bLep_HyPER_pt_vs_mass_bl_HyPER",
                ptEdges,
                {
                    {0, 60, "0to60", false},
                    {60, 100, "60to100", false},
                    {100, 150, "100to150", false},
                    {150, 0, "150toinf", true},
                },
                "mLB",
                "jet_bLep_SV_mass",
                writeToNewFile
            );

            process.splitByPtAndVariable(
                rootFileName,
                "jet_bLep_HyPER_SV_mass_vs_jet_bLep_HyPER_pt_vs_probe_HyPER_GN2_b_discriminant",
                ptEdges,
                {
                    {-99, -3, "ltm3", false},
                    {-3, -1.34, "m3tom1p34", false},
                },
                "GN2",
                "jet_bLep_SV_mass",
                writeToNewFile
            );
        }
    }

    std::cout << "Finished!" << std::endl;
    return 0;
}
