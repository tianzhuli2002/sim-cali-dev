#include "Postprocessing.h"
#include <string>
#include <vector>
#include <iostream>

int RunPtSplit(bool writeToNewFile){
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
    
    VecStr allRootFilesNames = {"ttbar_allhad_run2.root", "Ztautau_1_jets_2017.root", "ttbar_dilep_herwig_run3.root", "diboson_hadZ_2023.root", "ttbar_dilep_herwig_2018.root", "diboson_hadW_2022.root", "ttbar_singlelep_2022.root", "Wmunu_2_jets_2022.root", "ttbar_singlelep_run3.root", "Wenu_1_jets_2023.root", "ttbar_nonallhad_2018.root", "Zee_3_jets_2022.root", "Zmumu_3_jets_2022.root", "Ztautau_1_jets_2022.root", "ttbar_dilep_2022.root", "Z_nunu_2018.root", "diboson_hadW_2017.root", "diboson_hadZ_2016.root", "Wenu_1_jets_2016.root", "Wmunu_2_jets_2017.root", "Zmumu_3_jets_2017.root",
     "Zee_3_jets_2017.root", "Wtaunu_jets_2022.root", "single_top_1_2016.root", "W_jets_run2.root", "Z_jets_2016.root", "single_top_3_2023.root", "Ztautau_3_jets_2023.root", "single_top_2022.root", "single_top_2_2023.root", "ttbar_cb_2023.root", "Wenu_3_jets_2017.root", "Zee_1_jets_2016.root", "ttbar_singlelep_herwig_2023.root", "Zmumu_1_jets_2016.root", "Ztautau_2_jets_2018.root", "Ztautau_3_jets_2016.root", "diboson_run2.root", "Wtaunu_jets_2017.root", "single_top_1_2023.root", "single_top_3_2016.root", "Z_jets_2023.root", "single_top_2017.root", "ttbar_dilep_filtered_2018.root",
      "data_2018.root", "Wmunu_1_jets_2018.root", "data_run3.root", "diboson_EWK_2022.root", "Wenu_3_jets_2022.root", "single_top_2_2016.root", "W_jets.root", "ttbar_cb_2016.root", "Zmumu_1_jets_2023.root", "ttbar_allhad_herwig_run2.root", "ttbar_singlelep_herwig_2016.root", "Zee_1_jets_2023.root", "Z_jets_2017.root", "W_jets_2018.root", "single_top_3_2022.root", "single_top_1_2017.root", "W_jets_run3.root", "Wtaunu_jets_2023.root", "Ztautau_3_jets_2022.root", "single_top_2023.root", "ttbar_cb_2022.root", "single_top_2_2022.root", "Wenu_3_jets_2016.root", "Zee_1_jets_2017.root",
       "ttbar_singlelep_herwig_2022.root", "Zmumu_1_jets_2017.root", "diboson_run3.root", "Ztautau_3_jets_2017.root", "diboson_2018.root", "single_top_3_2017.root", "Z_jets_2022.root", "single_top_1_2022.root", "Wtaunu_jets_2016.root", "single_top_2016.root", "Wenu_2_jets_2018.root", "ttbar_dilep_filtered_run2.root", "diboson_EWK_2023.root", "data_run2.root", "Z_jets.root", "Wenu_3_jets_2023.root", "ttbar_cb_2017.root", "single_top_2_2017.root", "Zmumu_1_jets_2022.root", "ttbar_allhad_herwig_2018.root", "ttbar_singlelep_herwig_2017.root", "Zee_1_jets_2022.root", "ttbar_allhad_run3.root", "ttbar_allhad_2018.root", 
       "Zee_2_jets_2018.root", "Zmumu_2_jets_2018.root", "Ztautau_1_jets_2016.root", "diboson_hadZ_2022.root", "Wmunu_3_jets_2018.root", "ttbar_dilep_herwig_run2.root", "diboson_hadW_2023.root", "Wmunu_2_jets_2023.root", "ttbar_singlelep_2023.root", "Wenu_1_jets_2022.root", "data_2015.root", "ttbar_nonallhad_run2.root", "Zee_3_jets_2023.root", "Zmumu_3_jets_2023.root", "Ztautau_1_jets_2023.root", "ttbar_dilep_2023.root", "ttbar_herwig_run2.root", "diboson_hadW_2016.root", "diboson_hadZ_2017.root", "Wenu_1_jets_2017.root", "Wmunu_2_jets_2016.root", "diboson_lep_2018.root", "Zmumu_3_jets_2016.root", "data.root", "Zee_3_jets_2016.root", 
       "Zee_3_jets_2018.root", "Zmumu_3_jets_2018.root", "ttbar_singlelep_run3.root", "Wmunu_2_jets_2018.root", "diboson_lep_2016.root", "ttbar_dilep_herwig_2022.root", "Wmunu_3_jets_2023.root", "diboson_hadW_2018.root", "diboson.root", "Z_nunu_2017.root", "ttbar_allhad_2023.root", "Zee_2_jets_2023.root", "Zmumu_2_jets_2023.root", "ttbar_nonallhad_2017.root", "diboson_lep_2023.root", "ttbar_dilep_herwig_2017.root", "Wmunu_3_jets_2016.root", "Zmumu_2_jets_2016.root", "Ztautau_1_jets_2018.root", "Z_nunu_2022.root", "ttbar_dilep_run3.root", "ttbar_allhad_2016.root", "Zee_2_jets_2016.root", "mc_test.root", "ttbar_allhad_herwig_2016.root", 
       "ttbar_singlelep_herwig_run2.root", "Ztautau_2_jets_2022.root", "ttbar_cb_run2.root", "single_top.root", "Wmunu_1_jets_2017.root", "data_2017.root", "single_top_run3.root", "ttbar_dilep_filtered_2017.root", "single_top_2018.root", "Wenu_2_jets_2016.root", "W_jets_2023.root", "ttbar_cb.root", "Wtaunu_jets_2018.root", "diboson_2016.root", "Ztautau_2_jets_2017.root", "Wenu_3_jets_2018.root", "Wenu_2_jets_2023.root", "Wmunu_1_jets_2022.root", "data_2022.root", "diboson_2023.root", "W_jets_2016.root", "Z_jets_run2.root", "ttbar_singlelep_herwig_run3.root", "ttbar_singlelep_herwig_2018.root", "ttbar_allhad_herwig_2017.root", "Ztautau_2_jets_2023.root", 
       "single_top_2_2018.root", "ttbar_cb_2018.root", "ttbar_cb_run3.root", "data_2016.root", "Wmunu_1_jets_2016.root", "Wenu_2_jets_2017.root", "ttbar_dilep_filtered_2016.root", "single_top_run2.root", "W_jets_2022.root", "single_top_3_2018.root", "diboson_2017.root", "Ztautau_3_jets_2018.root", "Zmumu_1_jets_2018.root", "Ztautau_2_jets_2016.root", "Zee_1_jets_2018.root", "Wenu_2_jets_2022.root", "ttbar_nonallhad.root", "data_2023.root", "Wmunu_1_jets_2023.root", "diboson_2022.root", "single_top_1_2018.root", "Z_jets_run3.root", "W_jets_2017.root", "Z_jets_2018.root", "diboson_lep_2017.root", "Wenu_1_jets_2018.root", "Wmunu_3_jets_2022.root", 
       "ttbar_allhad.root", "ttbar_dilep_herwig_2023.root", "diboson_hadZ_2018.root", "Zee_2_jets_2022.root", "ttbar_allhad_2022.root", "Z_nunu_2016.root", "Zmumu_2_jets_2022.root", "ttbar_nonallhad_2016.root", "diboson_lep_2022.root", "Wmunu_3_jets_2017.root", "ttbar_dilep_herwig_2016.root", "Zmumu_2_jets_2017.root", "Zee_2_jets_2017.root", "ttbar_allhad_2017.root", "Z_nunu_2023.root", "ttbar_nonallhad_herwig_run2.root", "ttbar_nonallhad_herwig_run3.root"};

    VecStr rootFilesNames = {"ttbar_dilep_herwig_run3.root", "ttbar_singlelep_run3.root", "W_jets_run2.root", 
       "data_run3.root", "W_jets.root", "W_jets_run3.root",
       "ttbar_dilep_filtered_run2.root", "data_run2.root", "Z_jets.root", "ttbar_dilep_herwig_run2.root", "ttbar_nonallhad_run2.root", 
       "ttbar_herwig_run2.root", "data.root", "ttbar_singlelep_run3.root",
       "ttbar_dilep_run3.root", "ttbar_nonallhad_run3.root", 
       "ttbar_singlelep_herwig_run2.root", "single_top.root", "single_top_run3.root", 
       "Z_jets_run2.root", "ttbar_singlelep_herwig_run3.root",
       "single_top_run2.root", "ttbar_nonallhad.root",
       "Z_jets_run3.root", 
       "ttbar_nonallhad_herwig_run2.root", "ttbar_nonallhad_herwig_run3.root"};

    for (const auto& rootFileName : rootFilesNames){
        // process.splitByPt(rootFileName, "jet_bLep_KLF_SV_mass_vs_jet_bLep_KLF_pt", {20, 40, 60, 400}, writeToNewFile);
        // process.splitByPt(rootFileName, "average_SV_mass_Wjets_KLF_vs_jet_W1_KLF_pt_vs_jet_W2_KLF_pt", {20, 40, 60, 400}, writeToNewFile);
        process.splitByPt(rootFileName, "jet_bLep_HyPER_SV_mass_vs_jet_bLep_HyPER_pt", {20, 40, 60, 140, 400}, writeToNewFile);
        process.splitByPt(rootFileName, "average_SV_mass_Wjets_HyPER_vs_jet_W1_HyPER_pt_vs_jet_W2_HyPER_pt", {20, 40, 60, 140, 400}, writeToNewFile);
        process.splitByPtSmth(rootFileName, "jet_bLep_HyPER_SV_mass_vs_jet_bLep_HyPER_pt_vs_jet_bLep_HyPER_eta", {20, 40, 60, 140, 400}, {0., 0.8, 1.6, 2.5}, "eta", writeToNewFile);   
        process.splitByPtSmth(rootFileName, "jet_bLep_HyPER_SV_mass_vs_jet_bLep_HyPER_pt_vs_hyper_TtbarLJets_mult3_Score", {20, 40, 60, 140, 400}, {0., 0.2, 0.4, 0.6, 0.8, 1.0}, "HyPERScore", writeToNewFile);   
        process.splitByPtSmth(rootFileName, "jet_bLep_HyPER_SV_mass_vs_jet_bLep_HyPER_pt_vs_mass_bl_HyPER", {20, 40, 60, 140, 400}, {0, 60, 100, 150, 200}, "mass_bl", writeToNewFile);   
    }
    
    std::cout<< "Finished!" << std::endl; 
    return 0;
}