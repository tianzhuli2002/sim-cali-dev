#include "Postprocessing.h"
#include <iostream>
#include "TDirectory.h"
#include "TFile.h"
#include "TKey.h"
#include "TList.h"
#include "TSystem.h"

#include <string>
#include <vector>

int RunPerFlavourHyPERB(){
    std::string resultsDirectory = "/data/leet/FFTutorial/output_histograms_simon_cali_ttbarSL_30_4";
    Postprocess process{resultsDirectory};

    const std::string input = "/data/leet/FFTutorial/output_histograms_simon_cali_ttbarSL_30_4/ttbar_singlelep_2023.root";
    const std::string electronPrefix = "Electron_basic_final_HyPER_B";
    const std::string muonPrefix = "Muon_basic_final_HyPER_B";

    gSystem->mkdir("plots_Electron/HyPERB_PerFlavour", kTRUE);
    gSystem->mkdir("plots_Muon/HyPERB_PerFlavour", kTRUE);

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
        std::vector<double> bins{-10.0, 0.0};
        bins.reserve(26);
        for (double edge = 250.0; edge <= 6000.0; edge += 250.0) {
            bins.push_back(edge);
        }
        return bins;
    };

    const std::vector<PlotConfig> electronPlots{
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
            "HyPER_class_score",
            "HyPER class score",
            "HyPERB_class_score",
            25, 0.0, 1.0,
            0.0, 5.0
        }
    };

    const std::vector<PlotConfig> muonPlots{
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

    std::vector<std::string> electronRegions = collectRegions(
        electronPrefix, {"_l", "_c", "_b"});
    std::vector<std::string> muonRegions = collectRegions(
        muonPrefix, {"_ll", "_lc", "_cl", "_cc", "_lb", "_bl", "_cb", "_bc", "_bb"});

    if (electronRegions.empty()) electronRegions.push_back(electronPrefix);
    if (muonRegions.empty()) muonRegions.push_back(muonPrefix);

    auto runPlots = [&](const std::vector<std::string>& regions,
                        const std::vector<PlotConfig>& plots,
                        const std::string& outDir,
                        const std::string& referenceFlavour){
        TFile* file = TFile::Open(input.c_str(), "READ");
        if (!file) return;

        for (const auto& region : regions) {
            const std::string flavourRegion = region + "_" + referenceFlavour;
            for (const auto& plot : plots) {
                const std::string histPath = "NOSYS/" + flavourRegion + "/" +
                    plot.variable + "_" + flavourRegion;
                if (!file->Get(histPath.c_str())) continue;

                const std::vector<double> bins = (plot.variable == "mSV")
                    ? makeMSVBins()
                    : makeUniformBins(plot.nBins, plot.xMin, plot.xMax);
                std::string outputName = outDir + "/" + region + "_" + plot.outputStem + ".png";
                process.producePerFlavourPlots(input, region,
                    plot.variable, plot.xAxisTitle, outputName,
                    1, plot.ratioYMin, plot.ratioYMax, bins);
            }
        }

        file->Close();
        delete file;
    };

    runPlots(electronRegions, electronPlots, "plots_Electron/HyPERB_PerFlavour", "l");
    runPlots(muonRegions, muonPlots, "plots_Muon/HyPERB_PerFlavour", "ll");

    // === Enhanced muon-region diagnostics with improved overlay, 3x3 grid, and KS metrics ===
    gSystem->mkdir("plots_Muon/HyPERB_ImprovedDiagnostics", kTRUE);
    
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
        {"HyPER_class_score",             "HyPER class score", 0.4, 1.6}
    };
    
    for (int idx = 0; idx < (int)muonVars.size(); ++idx) {
        const auto& var = muonVars[idx];
        const std::string idxStr = Form("%02d", idx + 1);
        
        std::cout << "\n=== GENERATING MUON DIAGNOSTICS: " << var.name << " ===" << std::endl;
        
        // A. Improved all-9 overlay with better layout and styling
        std::cout << "  A. Improved overlay..." << std::endl;
        process.producePerFlavourPlotsImprovedMuon(
            input, 
            muonPrefix, 
            var.name, 
            var.xAxisTitle,
            Form("plots_Muon/HyPERB_ImprovedDiagnostics/%s_%s_improved_overlay.pdf", idxStr.c_str(), var.name.c_str()),
            1,                    // rebinFactor
            var.ratioMin, 
            var.ratioMax);        // ratio y-range
        
        // B. 3x3 small-multiple grid for direct comparison of all 9 flavours
        std::cout << "  B. 3x3 grid..." << std::endl;
        process.producePerFlavourPlots3x3Grid(
            input,
            muonPrefix,
            var.name,
            var.xAxisTitle,
            Form("plots_Muon/HyPERB_ImprovedDiagnostics/%s_%s_3x3_grid.pdf", idxStr.c_str(), var.name.c_str()),
            1);                   // rebinFactor
        
        // C. Calculate KS separation metrics between ll and all other flavours
        std::cout << "  C. KS metrics..." << std::endl;
        process.calculatePerFlavourSeparationMetrics(
            input,
            muonPrefix,
            var.name,
            1,                                                                          // rebinFactor
            {},                                                                         // customBins
            Form("plots_Muon/HyPERB_ImprovedDiagnostics/%s_%s_KS_metrics.csv", idxStr.c_str(), var.name.c_str()));
    }
    
    std::cout << "\n=== MUON DIAGNOSTICS COMPLETE ===" << std::endl;
    std::cout << "Generated " << (3 * (int)muonVars.size()) << " plots (3 per variable × " << (int)muonVars.size() << " variables) in plots_Muon/HyPERB_ImprovedDiagnostics/" << std::endl;

    return 0;
}
