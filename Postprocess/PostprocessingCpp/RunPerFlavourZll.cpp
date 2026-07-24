#include "Postprocessing.h"
#include "PostprocessingPaths.h"
#include "TFile.h"

#include <memory>

int RunPerFlavourZll(const char* resultsDir = "", const char* inputFile = ""){
    std::string resultsDirectory = PostprocessPaths::resolveResultsDirectory(resultsDir);
    if (resultsDirectory.empty()) {
        return 1;
    }
    Postprocess process{resultsDirectory};
    if (!inputFile || std::string(inputFile).empty()) {
        std::cerr << "Error: a configured Zll input filename is required" << std::endl;
        return 1;
    }
    const std::string absoluteInput = PostprocessPaths::inputFilePath(resultsDirectory, inputFile);
    if (!PostprocessPaths::pathExists(absoluteInput)) {
        std::cerr << "Error: configured Zll input does not exist: " << absoluteInput << std::endl;
        return 1;
    }

    const VecStr variables{
        "jet1_pt", "jet1_eta", "pTZ", "deltaR_Z_jet1", "mZjet1",
        "jet1_SV_mass", "jet1_GN2Score", "nJets"
    };
    const VecStr flavours{"l", "c", "b"};
    std::unique_ptr<TFile> source(TFile::Open(absoluteInput.c_str(), "READ"));
    if (!source || source->IsZombie()) {
        std::cerr << "Error: could not open configured Zll input " << absoluteInput << std::endl;
        return 1;
    }
    bool missing = false;
    for (const auto& variable : variables) {
        for (const auto& flavour : flavours) {
            const std::string region = "Zll_basic_final_" + flavour;
            const std::string path = "NOSYS/" + region + "/" + variable + "_" + region;
            if (!source->Get(path.c_str())) {
                std::cerr << "Error: required Zll per-flavour histogram is missing: "
                          << absoluteInput << ":" << path << std::endl;
                missing = true;
            }
        }
    }
    source->Close();
    if (missing) return 1;

    const std::string input = inputFile;
        // Continuous variables: fine binning OK (rebinFactor = 1, default)
        process.producePerFlavourPlotsZll(input,
            "jet1_pt_Zll_basic_final_", "Jet1 p_{T} [GeV]", "Zll_jet1_pt.png",2);

        process.producePerFlavourPlotsZll(input,
            "jet1_eta_Zll_basic_final_", "Jet1 #eta", "Zll_jet1_eta.png",2);

        process.producePerFlavourPlotsZll(input,
            "pTZ_Zll_basic_final_", "p_{T}^{Z} [GeV]", "Zll_pTZ.png",2);

        process.producePerFlavourPlotsZll(input,
            "deltaR_Z_jet1_Zll_basic_final_", "deltaR Z jet1", "Zll_deltaR_Z_jet1.png",2);

        process.producePerFlavourPlotsZll(input,
            "mZjet1_Zll_basic_final_", "mass Zjet1", "Zll_mZjet1.png",2);

        // Noisy or fine-grained: apply coarser binning
        process.producePerFlavourPlotsZll(input,
            "jet1_SV_mass_Zll_basic_final_", "SV mass jet1 [MeV]", "Zll_SVmass.png",
            1,0.0,5.0);

        process.producePerFlavourPlotsZll(input,
            "jet1_GN2Score_Zll_basic_final_", "GN2Score jet1", "Zll_GN2Score.png",
            1,0.0,5.0);

        // Discrete variable: keep original binning (or rebin=1)
        process.producePerFlavourPlotsZll(input,
            "nJets_Zll_basic_final_", "N_{jets}", "Zll_nJets.png");
    return 0;
}
