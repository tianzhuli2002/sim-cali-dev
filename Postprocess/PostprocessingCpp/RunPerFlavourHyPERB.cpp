#include "Postprocessing.h"
#include "PostprocessingPaths.h"
#include <iostream>
#include "TDirectory.h"
#include "TFile.h"
#include "TKey.h"
#include "TList.h"
#include "TSystem.h"

#include <string>
#include <vector>

int RunPerFlavourHyPERB(const char* resultsDir = ""){
    std::string resultsDirectory = PostprocessPaths::resolveResultsDirectory(resultsDir);
    if (resultsDirectory.empty()) {
        return 1;
    }
    Postprocess process{resultsDirectory};
    VecStr rootFiles = PostprocessPaths::rootFiles(
        resultsDirectory,
        {"ttbar_nonallhad_run2.root", "ttbar_singlelep_run3.root", "ttbar_nonallhad_run3.root"},
        false
    );
    if (rootFiles.empty()) {
        std::cerr << "Warning: no ttbarSL ROOT file found for HyPER B per-flavour plotting in "
                  << PostprocessPaths::inputDirectory(resultsDirectory) << std::endl;
        return 0;
    }

    const std::string input = PostprocessPaths::inputFilePath(resultsDirectory, rootFiles.front());
    const std::string electronPrefix = "Electron_basic_final_HyPER_B";
    const std::string muonPrefix = "Muon_basic_final_HyPER_B";
    const bool plotOriginalRegions = true;
    const bool plotElectronSplits = true;
    const bool plotMuonSplits = true;
    const bool plotMuon65WPGN2Splits = true;
    const bool plotImprovedMuonOriginal = true;

    const bool configuredOutput = PostprocessPaths::envIsSet("POSTPROCESS_OUTPUT_SUBDIR");
    const std::string outputBase = configuredOutput
        ? PostprocessPaths::outputDirectory(resultsDirectory, "plots/ttbar_svmass")
        : "";
    auto outputDir = [&](const std::string& legacyDir) {
        return configuredOutput ? outputBase + "/" + legacyDir : legacyDir;
    };

    gSystem->mkdir(outputDir("plots_Electron/HyPERB_PerFlavour").c_str(), kTRUE);
    gSystem->mkdir(outputDir("plots_Muon/HyPERB_PerFlavour").c_str(), kTRUE);

    struct PlotConfig {
        std::string variable;
        std::string xAxisTitle;
        std::string outputStem;
        int nBins;
        double xMin;
        double xMax;
        double ratioYMin;
        double ratioYMax;
    };

    auto makeUniformBins = [](int nBins, double xMin, double xMax){
        std::vector<double> bins;
        if (nBins <= 0 || xMax <= xMin) return bins;
        bins.reserve(static_cast<size_t>(nBins) + 1);
        const double step = (xMax - xMin) / static_cast<double>(nBins);
        for (int i = 0; i <= nBins; ++i) {
            bins.push_back(xMin + step * i);
        }
        return bins;
    };

    auto makeMSVBins = [](){
        std::vector<double> bins{-1000.0, 0.0};
        bins.reserve(26);
        for (double edge = 250.0; edge <= 6000.0; edge += 250.0) {
            bins.push_back(edge);
        }
        return bins;
    };

    const std::vector<PlotConfig> electronPlots{
        {
            "jet_bLep_HyPER_SV_mass",
            "m_{SV}(b_{lep}) [MeV]",
            "HyPERB_bLep_mSV",
            24, 0.0, 6000.0,
            0.0, 5.0
        },
        {
            "jet1_pt",
            "p_{T}(probe) [GeV]",
            "HyPERB_probe_pt",
            28, 20.0, 300.0,
            0.0, 5.0
        },
        {
            "mSV",
            "m_{SV}(probe) [MeV]",
            "HyPERB_mSV",
            24, 0.0, 6000.0,
            0.0, 5.0
        },
        {
            "probe_eta",
            "#eta(probe)",
            "HyPERB_probe_eta",
            25, -2.5, 2.5,
            0.0, 5.0
        },
        {
            "m_lb",
            "m_{lb} [GeV]",
            "HyPERB_m_lb",
            25, 0.0, 250.0,
            0.0, 5.0
        },
        {
            "m_lb_MET",
            "m^{proxy}_{lb+MET} [GeV]",
            "HyPERB_m_lb_MET",
            40, 0.0, 600.0,
            0.0, 5.0
        },
        {
            "dR_lep_probe",
            "#DeltaR(lepton, probe)",
            "HyPERB_dR_lep_probe",
            25, 0.0, 5.0,
            0.0, 5.0
        }
        ,
        {
            "hyper_TtbarLJets_TopHad_Score",
            "TopHad score",
            "HyPERB_TopHad_Score",
            25, 0.0, 1.0,
            0.0, 5.0
        },
        {
            "hyper_TtbarLJets_TopLep_Score",
            "TopLep score",
            "HyPERB_TopLep_Score",
            25, 0.0, 1.0,
            0.0, 5.0
        },
        {
            "hyper_TtbarLJets_WHad_Score",
            "WHad score",
            "HyPERB_WHad_Score",
            25, 0.0, 1.0,
            0.0, 5.0
        },
        {
            "hyper_TtbarLJets_sumMult2_Score",
            "sumMult2 score",
            "HyPERB_sumMult2_Score",
            25, 0.0, 1.0,
            0.0, 5.0
        },
        {
            "hyper_TtbarLJets_mult3_Score",
            "mult3 score",
            "HyPERB_mult3_Score",
            25, 0.0, 1.0,
            0.0, 5.0
        },
        {
            "probe_HyPER_score",
            "Probe HyPER mult3 score",
            "HyPERB_probe_HyPER_score",
            25, 0.0, 1.0,
            0.0, 5.0
        },
        {
            "probe_HyPER_m_lb",
            "m_{lb} [GeV]",
            "HyPERB_probe_m_lb",
            25, 0.0, 500.0,
            0.0, 5.0
        },
        {
            "probe_HyPER_GN2",
            "Probe GN2 quantile",
            "HyPERB_probe_GN2",
            7, 0.0, 7.0,
            0.0, 5.0
        },
        {
            "probe_HyPER_eta",
            "#eta(probe)",
            "HyPERB_probe_eta_new",
            30, -3.0, 3.0,
            0.0, 5.0
        }
    };

    const std::vector<PlotConfig> muonPlots{
        {
            "jet_W1_HyPER_SV_mass",
            "m_{SV}(W1) [MeV]",
            "HyPERB_W1_mSV",
            24, 0.0, 6000.0,
            0.0, 10.0
        },
        {
            "jet_W2_HyPER_SV_mass",
            "m_{SV}(W2) [MeV]",
            "HyPERB_W2_mSV",
            24, 0.0, 6000.0,
            0.0, 10.0
        },
        {
            "average_SV_mass_Wjets_HyPER",
            "average m_{SV}(W jets) [MeV]",
            "HyPERB_W_average_mSV",
            24, 0.0, 6000.0,
            0.0, 10.0
        },
        {
            "jet1_pt",
            "p_{T}(probe) [GeV]",
            "HyPERB_probe_pt",
            28, 20.0, 300.0,
            0.0, 5.0
        },
        {
            "mSV",
            "m_{SV}(probe) [MeV]",
            "HyPERB_mSV",
            24, 0.0, 6000.0,
            0.0, 10.0
        },
        {
            "probe_eta",
            "#eta(probe)",
            "HyPERB_probe_eta",
            25, -2.5, 2.5,
            0.0, 5.0
        },
        {
            "abs_mjj_minus_mW",
            "|m_{jj} - m_{W}| [GeV]",
            "HyPERB_abs_mjj_minus_mW",
            20, 0.0, 200.0,
            0.0, 5.0
        },
        {
            "m_jj",
            "m_{jj} [GeV]",
            "HyPERB_m_jj",
            25, 0.0, 250.0,
            0.0, 5.0
        },
        {
            "chi2_W",
            "#chi^{2}_{W}",
            "HyPERB_chi2_W",
            25, 0.0, 100.0,
            0.0, 5.0
        },
        {
            "dR_lep_probe",
            "#DeltaR(lepton, probe)",
            "HyPERB_dR_lep_probe",
            25, 0.0, 5.0,
            0.0, 5.0
        }
        ,
        {
            "hyper_TtbarLJets_TopHad_Score",
            "TopHad score",
            "HyPERB_TopHad_Score",
            25, 0.0, 1.0,
            0.0, 5.0
        },
        {
            "hyper_TtbarLJets_TopLep_Score",
            "TopLep score",
            "HyPERB_TopLep_Score",
            25, 0.0, 1.0,
            0.0, 5.0
        },
        {
            "hyper_TtbarLJets_WHad_Score",
            "WHad score",
            "HyPERB_WHad_Score",
            25, 0.0, 1.0,
            0.0, 5.0
        },
        {
            "hyper_TtbarLJets_sumMult2_Score",
            "sumMult2 score",
            "HyPERB_sumMult2_Score",
            25, 0.0, 1.0,
            0.0, 5.0
        },
        {
            "hyper_TtbarLJets_mult3_Score",
            "mult3 score",
            "HyPERB_mult3_Score",
            25, 0.0, 1.0,
            0.0, 5.0
        },
        {
            "HyPER_class_score",
            "HyPER class score",
            "HyPERB_class_score",
            25, 0.0, 1.0,
            0.0, 5.0
        },
        {
            "probe_W1_HyPER_score",
            "W1 probe HyPER class score",
            "HyPERB_W1_HyPER_score",
            25, 0.0, 1.0,
            0.0, 5.0
        },
        {
            "probe_W1_HyPER_mlj",
            "m_{lj}(W1) [GeV]",
            "HyPERB_W1_mlj",
            25, 0.0, 500.0,
            0.0, 5.0
        },
        {
            "probe_W1_HyPER_GN2",
            "W1 probe GN2 discriminant",
            "HyPERB_W1_GN2",
            60, -15.0, 15.0,
            0.0, 5.0
        },
        {
            "probe_W1_HyPER_eta",
            "#eta(W1 probe)",
            "HyPERB_W1_eta",
            30, -3.0, 3.0,
            0.0, 5.0
        },
        {
            "probe_W2_HyPER_score",
            "W2 probe HyPER class score",
            "HyPERB_W2_HyPER_score",
            25, 0.0, 1.0,
            0.0, 5.0
        },
        {
            "probe_W2_HyPER_mlj",
            "m_{lj}(W2) [GeV]",
            "HyPERB_W2_mlj",
            25, 0.0, 500.0,
            0.0, 5.0
        },
        {
            "probe_W2_HyPER_GN2",
            "W2 probe GN2 discriminant",
            "HyPERB_W2_GN2",
            60, -15.0, 15.0,
            0.0, 5.0
        },
        {
            "probe_W2_HyPER_eta",
            "#eta(W2 probe)",
            "HyPERB_W2_eta",
            30, -3.0, 3.0,
            0.0, 5.0
        },
        {
            "probe_W_min_GN2",
            "min(W1,W2) GN2 discriminant",
            "HyPERB_W_min_GN2",
            60, -15.0, 15.0,
            0.0, 5.0
        },
        {
            "probe_W_max_GN2",
            "max(W1,W2) GN2 discriminant",
            "HyPERB_W_max_GN2",
            60, -15.0, 15.0,
            0.0, 5.0
        },
        {
            "probe_W_mean_GN2",
            "mean(W1,W2) GN2 discriminant",
            "HyPERB_W_mean_GN2",
            60, -15.0, 15.0,
            0.0, 5.0
        },
        {
            "probe_W_min_HyPER_score",
            "min W-probe HyPER class score",
            "HyPERB_W_min_HyPER_score",
            25, 0.0, 1.0,
            0.0, 5.0
        },
        {
            "probe_W_max_HyPER_score",
            "max W-probe HyPER class score",
            "HyPERB_W_max_HyPER_score",
            25, 0.0, 1.0,
            0.0, 5.0
        },
        {
            "probe_W_mean_HyPER_score",
            "mean W-probe HyPER class score",
            "HyPERB_W_mean_HyPER_score",
            25, 0.0, 1.0,
            0.0, 5.0
        }
    };

    auto hasAnySuffix = [](const std::string& value, const std::vector<std::string>& suffixes){
        for (const auto& suffix : suffixes) {
            if (value.size() >= suffix.size() &&
                value.compare(value.size() - suffix.size(), suffix.size(), suffix) == 0) {
                return true;
            }
        }
        return false;
    };

    auto collectRegions = [&](const std::string& prefix, const std::vector<std::string>& leafSuffixes){
        std::vector<std::string> regionNames;
        TFile* file = TFile::Open(input.c_str(), "READ");
        if (!file) return regionNames;
        TDirectory* nosysDir = file->GetDirectory("NOSYS");
        if (!nosysDir) { file->Close(); delete file; return regionNames; }

        TList* list = nosysDir->GetListOfKeys();
        if (!list) { file->Close(); delete file; return regionNames; }

        for (TObject* obj : *list) {
            TKey* key = dynamic_cast<TKey*>(obj);
            if (!key) continue;

            std::string name = key->GetName();
            if (name.rfind(prefix, 0) != 0) continue;
            if (hasAnySuffix(name, leafSuffixes)) continue;
            regionNames.push_back(name);
        }

        file->Close();
        delete file;
        return regionNames;
    };

    std::vector<std::string> electronRegions;
    std::vector<std::string> muonRegions;
    if (plotOriginalRegions) {
        electronRegions.push_back(electronPrefix);
        muonRegions.push_back(muonPrefix);
    }

    const std::vector<std::string> electronSplitBases{
        "Electron_basic_final_HyPER_B_passPCBTWP100_mLB_low",
        "Electron_basic_final_HyPER_B_passPCBTWP100_mLB_high",
        // Historical region name; the booked variable is probe_HyPER_score,
        // an alias of hyper_TtbarLJets_mult3_Score_NOSYS.
        "Electron_basic_final_HyPER_B_passPCBTWP100_HyPERScore_low",
        "Electron_basic_final_HyPER_B_passPCBTWP100_HyPERScore_high",
        "Electron_basic_final_HyPER_B_passPCBTWP100_mLB_0_60",
        "Electron_basic_final_HyPER_B_passPCBTWP100_mLB_60_100",
        "Electron_basic_final_HyPER_B_passPCBTWP100_mLB_100_150",
        "Electron_basic_final_HyPER_B_passPCBTWP100_mLB_150_inf",
        "Electron_basic_final_HyPER_B_passPCBTWP100_mult3Score_0_025",
        "Electron_basic_final_HyPER_B_passPCBTWP100_mult3Score_025_05",
        "Electron_basic_final_HyPER_B_passPCBTWP100_mult3Score_05_075",
        "Electron_basic_final_HyPER_B_passPCBTWP100_mult3Score_075_1"
    };
    if (plotElectronSplits) {
        electronRegions.insert(electronRegions.end(),
                               electronSplitBases.begin(),
                               electronSplitBases.end());
    }

    const std::vector<std::string> muon65WPGN2Bases{
        "Muon_basic_final_HyPER_B_PCBTWP65_PCBTWP70_GN2lt6",
        "Muon_basic_final_HyPER_B_PCBTWP65_PCBTWP70_GN2ge6",
        "Muon_basic_final_HyPER_B_PCBTWP70_PCBTWP65_GN2lt6",
        "Muon_basic_final_HyPER_B_PCBTWP70_PCBTWP65_GN2ge6",
        "Muon_basic_final_HyPER_B_PCBTWP65_PCBTWP77_GN2lt6",
        "Muon_basic_final_HyPER_B_PCBTWP65_PCBTWP77_GN2ge6",
        "Muon_basic_final_HyPER_B_PCBTWP77_PCBTWP65_GN2lt6",
        "Muon_basic_final_HyPER_B_PCBTWP77_PCBTWP65_GN2ge6",
        "Muon_basic_final_HyPER_B_PCBTWP65_PCBTWP85_GN2lt6",
        "Muon_basic_final_HyPER_B_PCBTWP65_PCBTWP85_GN2ge6",
        "Muon_basic_final_HyPER_B_PCBTWP85_PCBTWP65_GN2lt6",
        "Muon_basic_final_HyPER_B_PCBTWP85_PCBTWP65_GN2ge6",
        "Muon_basic_final_HyPER_B_PCBTWP65_PCBTWP90_GN2lt6",
        "Muon_basic_final_HyPER_B_PCBTWP65_PCBTWP90_GN2ge6",
        "Muon_basic_final_HyPER_B_PCBTWP90_PCBTWP65_GN2lt6",
        "Muon_basic_final_HyPER_B_PCBTWP90_PCBTWP65_GN2ge6",
        "Muon_basic_final_HyPER_B_PCBTWP65_PCBTWP100_GN2lt6",
        "Muon_basic_final_HyPER_B_PCBTWP65_PCBTWP100_GN2ge6",
        "Muon_basic_final_HyPER_B_PCBTWP100_PCBTWP65_GN2lt6",
        "Muon_basic_final_HyPER_B_PCBTWP100_PCBTWP65_GN2ge6"
    };

    if (electronRegions.empty() && !plotElectronSplits) electronRegions.push_back(electronPrefix);
    if (muonRegions.empty() && !plotMuonSplits) muonRegions.push_back(muonPrefix);

    auto runPlots = [&](const std::vector<std::string>& regions,
                        const std::vector<PlotConfig>& plots,
                        const std::string& outDir,
                        const std::string& referenceFlavour,
                        const std::vector<std::string>& customFlavours = {},
                        const std::string& customReferenceFlavour = "",
                        const std::string& outputSuffix = ""){
        TFile* file = TFile::Open(input.c_str(), "READ");
        if (!file) return;
        const bool hasCustomFlavours = !customFlavours.empty();
        const std::string resolvedReference = hasCustomFlavours
            ? (customReferenceFlavour.empty() ? customFlavours.front() : customReferenceFlavour)
            : referenceFlavour;

        for (const auto& region : regions) {
            const std::string flavourRegion = region + "_" + resolvedReference;
            for (const auto& plot : plots) {
                const std::string histPath = "NOSYS/" + flavourRegion + "/" +
                    plot.variable + "_" + flavourRegion;
                if (!file->Get(histPath.c_str())) continue;

                const std::vector<double> bins = (plot.variable == "mSV")
                    ? makeMSVBins()
                    : makeUniformBins(plot.nBins, plot.xMin, plot.xMax);
                std::string outputName = outDir + "/" + region + "_" + plot.outputStem + outputSuffix + ".png";
                if (hasCustomFlavours) {
                    process.producePerFlavourPlots(input, region,
                        plot.variable, plot.xAxisTitle, outputName,
                        1, plot.ratioYMin, plot.ratioYMax, bins,
                        customFlavours, resolvedReference);
                } else {
                    process.producePerFlavourPlots(input, region,
                        plot.variable, plot.xAxisTitle, outputName,
                        1, plot.ratioYMin, plot.ratioYMax, bins);
                }
            }
        }

        file->Close();
        delete file;
    };

    runPlots(electronRegions, electronPlots, outputDir("plots_Electron/HyPERB_PerFlavour"), "l");
    runPlots(muonRegions, muonPlots, outputDir("plots_Muon/HyPERB_PerFlavour"), "ll");
    if (plotMuonSplits && plotMuon65WPGN2Splits) {
        runPlots(muon65WPGN2Bases, muonPlots, outputDir("plots_Muon/HyPERB_PerFlavour"), "ll");
    }

    // === Enhanced muon-region diagnostics with improved overlay, 3x3 grid, and KS metrics ===
    const std::string diagnosticsDir = outputDir("plots_Muon/HyPERB_ImprovedDiagnostics");
    gSystem->mkdir(diagnosticsDir.c_str(), kTRUE);
    
    // Generate improved diagnostics for muon variables (including HyPER scores)
    struct MuonVariable {
        std::string name;
        std::string xAxisTitle;
        double ratioMin;
        double ratioMax;
    };
    
    const std::vector<MuonVariable> muonVars{
        {"jet1_pt",              "p_{T}(jet1) [MeV]",      0.4, 1.6},
        {"mSV",                  "m_{SV} [MeV]",           0.4, 1.6},
        {"probe_eta",            "#eta(probe)",            0.4, 1.6},
        {"abs_mjj_minus_mW",     "|m_{jj} - m_W| [MeV]",   0.4, 1.6},
        {"m_jj",                 "m_{jj} [MeV]",           0.4, 1.6},
        {"chi2_W",               "#chi^{2}(W)",            0.4, 1.6},
        {"dR_lep_probe",         "#DeltaR(lep, probe)",    0.4, 1.6},
        {"hyper_TtbarLJets_TopHad_Score", "TopHad score", 0.4, 1.6},
        {"hyper_TtbarLJets_TopLep_Score", "TopLep score", 0.4, 1.6},
        {"hyper_TtbarLJets_WHad_Score",   "WHad score",   0.4, 1.6},
        {"hyper_TtbarLJets_sumMult2_Score","sumMult2 score",0.4,1.6},
        {"hyper_TtbarLJets_mult3_Score",  "mult3 score",  0.4, 1.6},
        {"HyPER_class_score",             "HyPER class score", 0.4, 1.6},
        {"probe_W1_HyPER_score",          "W1 probe HyPER class score", 0.4, 1.6},
        {"probe_W1_HyPER_mlj",            "m_{lj}(W1) [GeV]", 0.4, 1.6},
        {"probe_W1_HyPER_GN2",            "W1 probe GN2 discriminant", 0.4, 1.6},
        {"probe_W1_HyPER_eta",            "#eta(W1 probe)", 0.4, 1.6},
        {"probe_W2_HyPER_score",          "W2 probe HyPER class score", 0.4, 1.6},
        {"probe_W2_HyPER_mlj",            "m_{lj}(W2) [GeV]", 0.4, 1.6},
        {"probe_W2_HyPER_GN2",            "W2 probe GN2 discriminant", 0.4, 1.6},
        {"probe_W2_HyPER_eta",            "#eta(W2 probe)", 0.4, 1.6},
        {"probe_W_min_GN2",               "min(W1,W2) GN2 discriminant", 0.4, 1.6},
        {"probe_W_max_GN2",               "max(W1,W2) GN2 discriminant", 0.4, 1.6},
        {"probe_W_mean_GN2",              "mean(W1,W2) GN2 discriminant", 0.4, 1.6},
        {"probe_W_min_HyPER_score",       "min W-probe HyPER class score", 0.4, 1.6},
        {"probe_W_max_HyPER_score",       "max W-probe HyPER class score", 0.4, 1.6},
        {"probe_W_mean_HyPER_score",      "mean W-probe HyPER class score", 0.4, 1.6}
    };
    
    if (!plotImprovedMuonOriginal) {
        std::cout << "\n=== MUON DIAGNOSTICS DISABLED ===" << std::endl;
        return 0;
    }

    std::vector<std::string> improvedMuonBases{muonPrefix};
    if (plotMuon65WPGN2Splits) {
        improvedMuonBases.insert(improvedMuonBases.end(),
                                 muon65WPGN2Bases.begin(),
                                 muon65WPGN2Bases.end());
    }

    for (int idx = 0; idx < (int)muonVars.size(); ++idx) {
        const auto& var = muonVars[idx];
        const std::string idxStr = Form("%02d", idx + 1);
        
        std::cout << "\n=== GENERATING MUON DIAGNOSTICS: " << var.name << " ===" << std::endl;

        for (const auto& muonBase : improvedMuonBases) {
            // A. Improved all-9 overlay with better layout and styling
            std::cout << "  A. Improved overlay: " << muonBase << std::endl;
            process.producePerFlavourPlotsImprovedMuon(
                input,
                muonBase,
                var.name,
                var.xAxisTitle,
                diagnosticsDir + Form("/%s_%s_%s_improved_overlay.pdf",
                                      idxStr.c_str(), var.name.c_str(), muonBase.c_str()),
                1,                    // rebinFactor
                var.ratioMin,
                var.ratioMax);        // ratio y-range

            // B. 3x3 small-multiple grid for direct comparison of all 9 flavours
            std::cout << "  B. 3x3 grid: " << muonBase << std::endl;
            process.producePerFlavourPlots3x3Grid(
                input,
                muonBase,
                var.name,
                var.xAxisTitle,
                diagnosticsDir + Form("/%s_%s_%s_3x3_grid.pdf",
                                      idxStr.c_str(), var.name.c_str(), muonBase.c_str()),
                1);                   // rebinFactor

            // C. Calculate KS separation metrics between ll and all other flavours
            std::cout << "  C. KS metrics: " << muonBase << std::endl;
            process.calculatePerFlavourSeparationMetrics(
                input,
                muonBase,
                var.name,
                1,                                                                          // rebinFactor
                {},                                                                         // customBins
                diagnosticsDir + Form("/%s_%s_%s_KS_metrics.csv",
                                      idxStr.c_str(), var.name.c_str(), muonBase.c_str()));
        }
    }
    
    std::cout << "\n=== MUON DIAGNOSTICS COMPLETE ===" << std::endl;
    std::cout << "Generated " << (3 * (int)muonVars.size()) << " plots (3 per variable × " << (int)muonVars.size() << " variables) in plots_Muon/HyPERB_ImprovedDiagnostics/" << std::endl;

    return 0;
}
