#include "Postprocessing.h"
#include "PostprocessingPaths.h"

#include <iostream>
#include <string>
#include <vector>

namespace {

struct PtOnlySplitSpec {
    std::string inputHistBase;
};

struct NDProjectionSpec {
    std::string inputHistBase;
    std::string observableName;
    std::vector<SplitBin> splitBins;
    std::string splitName;
    std::string regionNameFilter;
};

} // namespace

int RunPtSplit(bool writeToNewFile, const char* resultsDir = "") {
    std::string resultsDirectory = PostprocessPaths::resolveResultsDirectory(resultsDir);
    if (resultsDirectory.empty()) {
        return 1;
    }
    if (writeToNewFile) {
        PostprocessPaths::ensureOutputDirectory(resultsDirectory, PostprocessPaths::outputSubdir());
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
        std::cerr << "Warning: no ttbar ROOT files found in "
                  << PostprocessPaths::inputDirectory(resultsDirectory) << std::endl;
        return 0;
    }

    using VecFloat = std::vector<float>;

    const std::vector<VecFloat> ptEdgeSets = {
        {20, 40, 60, 140, 400},
        {20, 50, 100, 150, 300, 500}
    };

    const std::vector<PtOnlySplitSpec> ptOnlySpecs = {
        {"average_SV_mass_Wjets_HyPER_vs_jet_W1_HyPER_pt_vs_jet_W2_HyPER_pt"},
        {"jet_bLep_HyPER_SV_mass_vs_jet_bLep_HyPER_pt"},
    };

    // Additional electron split-template projections from TH3 parent histograms.
    // Raw-GN2 is intentionally scoped to the electron PCBT100 parent region.
    const std::vector<ProjectionSpec> splitSpecs = {
        {
            "jet_bLep_HyPER_SV_mass_vs_jet_bLep_HyPER_pt_vs_probe_HyPER_m_lb",
            "jet_bLep_SV_mass",
            {},
            {
                {0, 60, "0to60", false},
                {60, 100, "60to100", false},
                {100, 150, "100to150", false},
                {150, 0, "150toinf", true},
            },
            "mLB",
            ""
        },
        {
            "jet_bLep_HyPER_SV_mass_vs_jet_bLep_HyPER_pt_vs_mass_bl_HyPER",
            "jet_bLep_SV_mass",
            {},
            {
                {0, 60, "0to60", false},
                {60, 100, "60to100", false},
                {100, 150, "100to150", false},
                {150, 0, "150toinf", true},
            },
            "mLB",
            ""
        },
        {
            "jet_bLep_HyPER_SV_mass_vs_jet_bLep_HyPER_pt_vs_probe_HyPER_GN2_b_discriminant",
            "jet_bLep_SV_mass",
            {},
            {
                {-99, -3, "ltm3", false},
                {-3, -1.34, "m3tom1p34", false},
            },
            "GN2",
            "Electron_basic_final_HyPER_B_passPCBTWP100"
        },
    };

    // Canonical ttbarSL muon W-probe GN2 path:
    // THnSparseD parent histogram -> pT(W1) x pT(W2) x GN2 split templates.
    const std::vector<NDProjectionSpec> ndSplitSpecs = {
        {
            "average_SV_mass_Wjets_HyPER_vs_jet_W1_HyPER_pt_vs_jet_W2_HyPER_pt_vs_probe_W1_HyPER_GN2",
            "average_SV_mass_Wjets_HyPER",
            {
                {-99, 6, "lt6", false},
                {6, 0, "ge6", true},
            },
            "GN2",
            "PCBTWP65_PCBTWP"
        },
        {
            "average_SV_mass_Wjets_HyPER_vs_jet_W1_HyPER_pt_vs_jet_W2_HyPER_pt_vs_probe_W2_HyPER_GN2",
            "average_SV_mass_Wjets_HyPER",
            {
                {-99, 6, "lt6", false},
                {6, 0, "ge6", true},
            },
            "GN2",
            "_PCBTWP65"
        },
    };

    for (const auto& ptEdges : ptEdgeSets) {
        for (const auto& rootFileName : rootFilesNames) {
            for (const PtOnlySplitSpec& spec : ptOnlySpecs) {
                process.splitByPt(rootFileName, spec.inputHistBase, ptEdges, writeToNewFile);
            }

            for (ProjectionSpec spec : splitSpecs) {
                spec.ptEdges = ptEdges;
                process.splitByPtAndVariable(
                    rootFileName,
                    spec.inputHistBase,
                    spec.ptEdges,
                    spec.splitBins,
                    spec.splitName,
                    spec.observableName,
                    writeToNewFile,
                    spec.regionNameFilter
                );
            }

            for (const NDProjectionSpec& spec : ndSplitSpecs) {
                process.splitByTwoJetPtAndVariableND(
                    rootFileName,
                    spec.inputHistBase,
                    ptEdges,
                    spec.splitBins,
                    spec.splitName,
                    spec.observableName,
                    writeToNewFile,
                    spec.regionNameFilter
                );
            }
        }
    }

    std::cout << "Finished!" << std::endl;
    return 0;
}
