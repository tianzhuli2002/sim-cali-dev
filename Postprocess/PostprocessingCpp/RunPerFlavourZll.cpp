#include "Postprocessing.h"
int RunPerFlavourZll(){
    std::string resultsDirectory = "/data/leet/FFTutorial/Simons_hists/postFastFramesGN2Flip/";
    Postprocess process{resultsDirectory};
    std::string input = "Zll_Z_jets_run2.root";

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
        1,0.0,5.0);  // ← Rebin by factor 2 for smoother SV mass

    process.producePerFlavourPlotsZll(input,
        "jet1_GN2Score_Zll_basic_final_", "GN2Score jet1", "Zll_GN2Score.png",
        1,0.0,5.0);  // ← GN2Score often has fine binning; rebin by 4

    // Discrete variable: keep original binning (or rebin=1)
    process.producePerFlavourPlotsZll(input,
        "nJets_Zll_basic_final_", "N_{jets}", "Zll_nJets.png");
        // ← nJets is integer-valued; rebinning would merge distinct jet counts

    return 0;
}
