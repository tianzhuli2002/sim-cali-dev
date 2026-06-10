// This file contains the class that serves as the main entry point for the postprocessing of the analysis results.
#include<string>
#include<vector>
#include<iostream>
#include<map>
#include<utility>
#include<cmath>
#include<algorithm>
#include<fstream>
#include<iomanip>
#include <TKey.h>
#include <memory>
#include <array>

#include "TFile.h"
#include "TH1.h"
#include "TH2.h"
#include "TH3.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TColor.h"
#include "TLegend.h"
#include "TString.h"
#include "TPad.h"
#include "TLine.h"
#include "TLatex.h"
#include "TSystem.h"
#include "TGraphAsymmErrors.h"  

#include"Postprocessing.h"

void Postprocess::Draw(const std::string& inputFile, const std::string& histogramName){
    std::string absolutePath = Form("%s/all/%s",m_inputFilesPath.c_str(),inputFile.c_str());
    // Open the input file
    TFile* file = TFile::Open(absolutePath.c_str());
    if(!file){
        std::cerr << "Error: could not open the file " << inputFile << std::endl;
        return;
    }

    // Get the histogram
    std::string internalPath = m_systematicName + histogramName;
    TH1D* histogram = dynamic_cast<TH1D*>(file->Get(internalPath.c_str()));
    if(!histogram){
        std::cerr << "Error: could not retrieve the histogram " << histogramName << " from the file " << absolutePath << std::endl;
        return;
    }

    // Draw the histogram
    TCanvas* canvas = new TCanvas("canvas", "canvas", 800, 600);
    histogram->Draw();
    histogram->SetDirectory(nullptr);
    file->Close();
    delete file;
}
    
void Postprocess::calculateFlavourFractions(const std::string& inputFile,const std::string& channelName,std::vector<std::string>& jetNames){
    if (DEBUG_MODE) std::cout << "Processing channel: " << channelName << std::endl;
    std::string absolutePath = Form("%s/all/%s",m_inputFilesPath.c_str(),inputFile.c_str());
    // STEP 1: Open the input file
    TFile* file = TFile::Open(absolutePath.c_str(),"READ");
    if(!file){
        std::cerr << "Error: could not open the file " << inputFile << std::endl;
        return;
    }

    // STEP 2: Calculate the number of bins needed for the histogram
    bool isHyperChannel = (channelName.find("HyPER") != std::string::npos);
    std::string recoAlgorithm = isHyperChannel ? "HyPER" : "KLF";

    //Check that the channel name and jet name are both about the same event reconstructor
    int nFlavours = 3;
    int nJets = jetNames.size();
    // Create the histogram
    std::string histogramName = "flavourFractions_" + channelName;
    cout << "Creating histogram: " << histogramName.c_str() << endl;
    TH1D* histogram = new TH1D(histogramName.c_str(), "Flavour Fractions", nJets*nFlavours, 0, nJets*nFlavours);
    // Set the labels for the x-axis
    for(int i{0}; i < nJets; i++){
        std::string label = jetNames[i] + "_" + recoAlgorithm;
        histogram->GetXaxis()->SetBinLabel(i*nFlavours+1, (label+"_light").c_str());
        histogram->GetXaxis()->SetBinLabel(i*nFlavours+2, (label+"_charm").c_str());
        histogram->GetXaxis()->SetBinLabel(i*nFlavours+3, (label+"_bottom").c_str());
    }

    // STEP 3: Fill the histogram
    int index = 1;
    for(const auto& jetName : jetNames){
        if (DEBUG_MODE) std::cout << "Processing jet " << jetName + "_" + recoAlgorithm << std::endl;
        // First calculate the total number of events for each jet
        std::string histogramName = jetName + "_" + recoAlgorithm + "_SV_mass_" + channelName;
        std::string internalPath = m_systematicName + channelName + "/" + histogramName;
        TH1D* svMassHistogram = dynamic_cast<TH1D*>(file->Get(internalPath.c_str()));
        if (!svMassHistogram){
            std::cerr << "Error: could not retrieve the histogram " << internalPath << " from the file " << absolutePath << std::endl;
            return;
        }
        double integral = svMassHistogram->Integral(1,-1);
        if (DEBUG_MODE) std::cout << "SV mass histogram integral: " << integral << std::endl;
        if (DEBUG_MODE) std::cout << "SV mass bin (-1000,0): " << svMassHistogram->GetBinContent(1) << std::endl;
        std::string title = "Flavour Fractions Njets = " + std::to_string(integral);
        histogram->SetTitle(title.c_str());

        // Now calculate the number of events for each flavour
        std::string histogramFlavoursName = m_systematicName + channelName + "/" + jetName + "_" + recoAlgorithm +"_Flavour_" + channelName;
        TH1D* histogramFlavour = dynamic_cast<TH1D*>(file->Get(histogramFlavoursName.c_str()));
        if(!histogramFlavour){
            std::cerr << "Error: could not retrieve the histogram " << histogramFlavoursName << " from the file " << absolutePath << std::endl;
            return;
        }
        if (DEBUG_MODE) std::cout << "Flavour histogram integral: " << histogramFlavour->Integral(1,-1) << std::endl;
        // Light jets
        double lightIntegral = histogramFlavour->GetBinContent(1);
        if (DEBUG_MODE) std::cout << "Light integral: " << lightIntegral << std::endl;
        histogram->SetBinContent(index,100.0*lightIntegral/integral);
        index++;  
        // Charm jets
        double charmIntegral = histogramFlavour->GetBinContent(5);
        if (DEBUG_MODE) std::cout << "Charm integral: " << charmIntegral << std::endl;
        histogram->SetBinContent(index,100.0*charmIntegral/integral);
        index++;  
        // Bottom jets
        double bottomIntegral = histogramFlavour->GetBinContent(6);
        if (DEBUG_MODE) std::cout << "Bottom integral: " << bottomIntegral << std::endl;
        histogram->SetBinContent(index,100.0*bottomIntegral/integral);
        index++;     
        if (DEBUG_MODE) std::cout << std::endl;
    }
  
    TFile* outputFile = TFile::Open("FlavourFractions.root", "UPDATE");
    if (!outputFile || outputFile->IsZombie()) {
        std::cerr << "Error: could not open FlavourFractions.root\n";
        delete histogram;
        file->Close();
        delete file;
        return;
    }

    outputFile->cd();

    // write only this histogram, overwrite old cycle
    histogram->Write(histogram->GetName(), TObject::kOverwrite);

    // dsmthch before closing file so ROOT doesn't delete it behind your back
    histogram->SetDirectory(nullptr);

    std::cout << "Saved at " << outputFile->GetName() << "!" << std::endl;

    outputFile->Close();
    delete outputFile;

    file->Close();
    delete file;

    delete histogram;

}
   
void Postprocess::calculateFlavourFractionsZll(const std::string& inputFile,const std::string& channelName,std::vector<std::string>& jetNames){
    if (DEBUG_MODE) std::cout << "Processing channel: " << channelName << std::endl;
    std::string absolutePath = Form("%s/all/%s",m_inputFilesPath.c_str(),inputFile.c_str());
    // STEP 1: Open the input file
    TFile* file = TFile::Open(absolutePath.c_str(),"READ");
    if(!file){
        std::cerr << "Error: could not open the file " << inputFile << std::endl;
        return;
    }

    // STEP 2: Calculate the number of bins needed for the histogram
    // bool isHyperChannel = (channelName.find("HyPER") != std::string::npos);
    // std::string recoAlgorithm = isHyperChannel ? "HyPER" : "KLF";

    //Check that the channel name and jet name are both about the same event reconstructor
    int nFlavours = 3;
    int nJets = jetNames.size();
    // Create the histogram
    std::string histogramName = "flavourFractions_" + channelName;
    TH1D* histogram = new TH1D(histogramName.c_str(), "Flavour Fractions", nJets*nFlavours, 0, nJets*nFlavours);
    // Set the labels for the x-axis
    for(int i{0}; i < nJets; i++){
        std::string label = jetNames[i];
        histogram->GetXaxis()->SetBinLabel(i*nFlavours+1, (label+"_light").c_str());
        histogram->GetXaxis()->SetBinLabel(i*nFlavours+2, (label+"_charm").c_str());
        histogram->GetXaxis()->SetBinLabel(i*nFlavours+3, (label+"_bottom").c_str());
    }

    // STEP 3: Fill the histogram
    int index = 1;
    for(const auto& jetName : jetNames){
        if (DEBUG_MODE) std::cout << "Processing jet " << jetName << std::endl;
        // First calculate the total number of events for each jet
        std::string histogramName = jetName + "_SV_mass_" + channelName;
        std::string internalPath = m_systematicName + channelName + "/" + histogramName;
        TH1D* svMassHistogram = dynamic_cast<TH1D*>(file->Get(internalPath.c_str()));
        if (!svMassHistogram){
            std::cerr << "Error: could not retrieve the histogram " << internalPath << " from the file " << absolutePath << std::endl;
            return;
        }
        double integral = svMassHistogram->Integral(1,-1);
        if (DEBUG_MODE) std::cout << "SV mass histogram integral: " << integral << std::endl;
        if (DEBUG_MODE) std::cout << "SV mass bin (-1000,0): " << svMassHistogram->GetBinContent(1) << std::endl;
        std::string title = "Flavour Fractions Njets = " + std::to_string(integral);
        histogram->SetTitle(title.c_str());

        // Now calculate the number of events for each flavour
        std::string histogramFlavoursName = m_systematicName + channelName + "/" + jetName + "_Flavour_" + channelName;
        TH1D* histogramFlavour = dynamic_cast<TH1D*>(file->Get(histogramFlavoursName.c_str()));
        if(!histogramFlavour){
            std::cerr << "Error: could not retrieve the histogram " << histogramFlavoursName << " from the file " << absolutePath << std::endl;
            return;
        }
        if (DEBUG_MODE) std::cout << "Flavour histogram integral: " << histogramFlavour->Integral(1,-1) << std::endl;
        // Light jets
        double lightIntegral = histogramFlavour->GetBinContent(1);
        if (DEBUG_MODE) std::cout << "Light integral: " << lightIntegral << std::endl;
        histogram->SetBinContent(index,100.0*lightIntegral/integral);
        index++;  
        // Charm jets
        double charmIntegral = histogramFlavour->GetBinContent(5);
        if (DEBUG_MODE) std::cout << "Charm integral: " << charmIntegral << std::endl;
        histogram->SetBinContent(index,100.0*charmIntegral/integral);
        index++;  
        // Bottom jets
        double bottomIntegral = histogramFlavour->GetBinContent(6);
        if (DEBUG_MODE) std::cout << "Bottom integral: " << bottomIntegral << std::endl;
        histogram->SetBinContent(index,100.0*bottomIntegral/integral);
        index++;     
        if (DEBUG_MODE) std::cout << std::endl;
    }
  
    TFile* outputFile = new TFile("FlavourFractions.root", "UPDATE");
    gDirectory = outputFile;
    histogram->SetDirectory(outputFile);
    outputFile->Write();
    outputFile->Close(); // THIS DELETES ALL OBJECTS IN MEMORY!
    file->Close();

    std::cout << "Saved at " << outputFile->GetName() << "!" << std::endl;

    outputFile->Close();
    delete outputFile;

    file->Close();
    delete file;

    delete histogram;

}

  

void Postprocess::flavourFractionNominalComparison(VecStr& jetNames){
    std::string flavourPath = "FlavourFractions.root";

    TFile* file = TFile::Open(flavourPath.c_str(), "READ");
    if (!file || file->IsZombie()) {
        std::cerr << "Error: could not open the file " << flavourPath << std::endl;
        return;
    }

    std::vector<std::string> histNames = {
        "flavourFractions_Electron_basic_final_KLF_B",
        "flavourFractions_Electron_basic_final_HyPER_B",
        "flavourFractions_Muon_basic_final_KLF_B",
        "flavourFractions_Muon_basic_final_HyPER_B"
    };

    std::vector<TH1D*> histograms(histNames.size(), nullptr);

    for (size_t i = 0; i < histNames.size(); i++) {
        TH1D* h = dynamic_cast<TH1D*>(file->Get(histNames[i].c_str()));
        if (!h) {
            std::cerr << "Error: could not retrieve the histogram "
                      << histNames[i] << " from the file "
                      << flavourPath << std::endl;

            for (auto* hist : histograms) delete hist;
            file->Close();
            delete file;
            return;
        }

        histograms[i] = dynamic_cast<TH1D*>(
            h->Clone((histNames[i] + "_clone").c_str())
        );
        histograms[i]->SetDirectory(nullptr);
    }

    file->Close();
    delete file;

    Double_t legX1 = 0.70;
    Double_t legY1 = 0.78;
    Double_t legX2 = 0.90;
    Double_t legY2 = 0.90;

    gStyle->SetOptStat(0);

    // Electron b-enhanced channel
    TCanvas* c_b = new TCanvas("c_b", "b-enhanced", 800, 600);
    TLegend* legend_b = new TLegend(legX1, legY1, legX2, legY2);

    histograms[0]->SetLineColor(kRed);
    histograms[0]->SetMarkerColor(kRed);
    histograms[0]->SetTitle("Flavour Fractions");

    histograms[1]->SetLineColor(kBlue);
    histograms[1]->SetMarkerColor(kBlue);

    for (int i = 0; i < 4; i++) {
        histograms[0]->GetXaxis()->SetBinLabel(i*3 + 1, (jetNames[i] + "_light").c_str());
        histograms[0]->GetXaxis()->SetBinLabel(i*3 + 2, (jetNames[i] + "_charm").c_str());
        histograms[0]->GetXaxis()->SetBinLabel(i*3 + 3, (jetNames[i] + "_bottom").c_str());
    }

    legend_b->AddEntry(histograms[0], "KLF", "l");
    legend_b->AddEntry(histograms[1], "HyPER", "l");

    histograms[0]->Draw();
    histograms[1]->Draw("SAME");
    legend_b->Draw();

    c_b->SaveAs("flavourFractions_KLF_HyPER_Electron.png");

    // Muon lc-enhanced channel
    TCanvas* c_lc = new TCanvas("c_lc", "lc-enhanced", 800, 600);
    TLegend* legend_lc = new TLegend(legX1, legY1, legX2, legY2);

    histograms[2]->SetLineColor(kRed);
    histograms[2]->SetMarkerColor(kRed);
    histograms[2]->SetTitle("Flavour Fractions");

    histograms[3]->SetLineColor(kBlue);
    histograms[3]->SetMarkerColor(kBlue);

    for (int i = 0; i < 4; i++) {
        histograms[2]->GetXaxis()->SetBinLabel(i*3 + 1, (jetNames[i] + "_light").c_str());
        histograms[2]->GetXaxis()->SetBinLabel(i*3 + 2, (jetNames[i] + "_charm").c_str());
        histograms[2]->GetXaxis()->SetBinLabel(i*3 + 3, (jetNames[i] + "_bottom").c_str());
    }

    legend_lc->AddEntry(histograms[2], "KLF", "l");
    legend_lc->AddEntry(histograms[3], "HyPER", "l");

    histograms[2]->Draw();
    histograms[3]->Draw("SAME");
    legend_lc->Draw();

    c_lc->SaveAs("flavourFractions_KLF_HyPER_Muon.png");

    delete c_b;
    delete c_lc;
    delete legend_b;
    delete legend_lc;

    for (auto* hist : histograms) {
        delete hist;
    }
}
void Postprocess::splitByPt(
    const std::string& inputFileName,
    const std::string& baseNameMultiDHistogram,
    const VecFloat& ptValues,
    bool writeToNewFile
){
    // Use centre-based, non-overlapping binning logic.
    std::cout << "Processing file " << inputFileName << std::endl;

    std::string absolutePath = Form("%s/all/%s", m_inputFilesPath.c_str(), inputFileName.c_str());
    std::string inputFileOpenMode = writeToNewFile ? "READ" : "UPDATE";

    // STEP 1: Open the input file
    TFile* file = TFile::Open(absolutePath.c_str(), inputFileOpenMode.c_str());
    if (!file) {
        std::cerr << "Error: could not open the file " << inputFileName << std::endl;
        return;
    }

    using StrStrMap = std::map<std::string, std::string>;

    // STEP 2: Get the relevant histograms and extract the region names
    file->cd(m_systematicName.c_str());
    TList* list = gDirectory->GetListOfKeys();
    StrStrMap histogramNameRegionNameMap{};

    for (TObject* obj : *list) {
        TKey* key = dynamic_cast<TKey*>(obj);
        if (!key) continue;

        std::string regionName = key->GetName();

        TObject* regPtr = key->ReadObj();
        TDirectory* regDir = dynamic_cast<TDirectory*>(regPtr);
        if (!regDir) continue;

        TList* listH = regDir->GetListOfKeys();
        for (TObject* hist : *listH) {
            std::string histName = hist->GetName();
            if ((histName.find(baseNameMultiDHistogram) != std::string::npos) && ((baseNameMultiDHistogram.find("pt_vs") != std::string::npos) || (histName.find("pt_vs") == std::string::npos))) {
                histogramNameRegionNameMap[histName] = regionName;
            }
        }
    }

    // STEP 3: Create the histograms split by pT
    std::vector<std::pair<std::string, TH1D*>> resultHistograms;

    const char* splitDbgEnv = gSystem->Getenv("POSTPROCESS_SPLIT_DEBUG");
    const bool splitDebug = (splitDbgEnv && std::string(splitDbgEnv) == "1");

    for (const auto& [histogramName, regionName] : histogramNameRegionNameMap) {
        TH2D* twoDHistogram = nullptr;
        TH3D* threeDHistogram = nullptr;

        gDirectory->GetObject(
            Form("%s/%s", regionName.c_str(), histogramName.c_str()),
            twoDHistogram
        );

        gDirectory->GetObject(
            Form("%s/%s", regionName.c_str(), histogramName.c_str()),
            threeDHistogram
        );

        if (!twoDHistogram && !threeDHistogram) {
            std::cerr << "Error: histogram " << histogramName
                      << " is not a 2D or 3D histogram." << std::endl;
            return;
        }

        if (twoDHistogram && threeDHistogram) {
            std::cerr << "Error: histogram " << histogramName
                      << " is both a 2D and 3D histogram." << std::endl;
            return;
        }

        // ------------------------------------------------------------------
        // 2D histograms: electron channel only
        // Output name/path logic from the second version.
        // Non-overlapping pT binning from the first version.
        // ------------------------------------------------------------------
        if (twoDHistogram) {
            if (regionName.find("Muon") != std::string::npos) continue;

            if (DEBUG_MODE) {
                std::cout << "Processing 2D histogram " << histogramName << std::endl;
            }

            int nBinsY = twoDHistogram->GetNbinsY();
            float rangeY =
                twoDHistogram->GetYaxis()->GetXmax()
                - twoDHistogram->GetYaxis()->GetXmin();

            if (5 * nBinsY != int(rangeY)) {
                std::cerr << "Error: the y-axis of the histogram "
                          << histogramName
                          << " is not sliced in 5 GeV bins." << std::endl;
                return;
            }

            VecInt ptBinMin{};
            VecInt ptBinMax{};

            for (std::size_t i = 0; i < ptValues.size() - 1; ++i) {
                int bmin = -1;
                int bmax = -1;

                const float lo = ptValues[i];
                const float hi = ptValues[i + 1];

                for (int b = 1; b <= twoDHistogram->GetNbinsY(); ++b) {
                    const float c = twoDHistogram->GetYaxis()->GetBinCenter(b);

                    if (c >= lo && c < hi) {
                        if (bmin < 0) bmin = b;
                        bmax = b;
                    }
                }

                ptBinMin.push_back(bmin);
                ptBinMax.push_back(bmax);

                if (splitDebug) {
                    std::cout
                        << "[splitByPt debug] file=" << inputFileName
                        << " region=" << regionName
                        << " hist=" << histogramName
                        << " pt=" << lo << "-" << hi
                        << " bmin=" << bmin
                        << " bmax=" << bmax
                        << std::endl;
                }
            }

            for (std::size_t i = 0; i < ptBinMin.size(); ++i) {
                if (ptBinMin[i] < 0 || ptBinMax[i] < ptBinMin[i]) continue;

                std::string resultHistogramName =
                    "jet_bLep_SV_mass_pt"
                    + std::to_string(int(ptValues[i]))
                    + "to"
                    + std::to_string(int(ptValues[i + 1]))
                    + "_"
                    + regionName;

                TH1D* histogram = twoDHistogram->ProjectionX(
                    resultHistogramName.c_str(),
                    ptBinMin[i],
                    ptBinMax[i]
                );

                resultHistograms.push_back({regionName, histogram});
                
            }
        }

        // ------------------------------------------------------------------
        // 3D histograms: muon channel only
        // Output name/path logic from the second version.
        // Non-overlapping pT binning applied independently to Y and Z axes.
        // ------------------------------------------------------------------
        if (threeDHistogram) {
            if (regionName.find("Electron") != std::string::npos) continue;

            if (DEBUG_MODE) {
                std::cout << "Processing 3D histogram " << histogramName << std::endl;
            }

            int nBinsY = threeDHistogram->GetNbinsY();
            float rangeY =
                threeDHistogram->GetYaxis()->GetXmax()
                - threeDHistogram->GetYaxis()->GetXmin();

            if (5 * nBinsY != int(rangeY)) {
                std::cerr << "Error: the y-axis of the histogram "
                          << histogramName
                          << " is not sliced in 5 GeV bins." << std::endl;
                return;
            }

            int nBinsZ = threeDHistogram->GetNbinsZ();
            float rangeZ =
                threeDHistogram->GetZaxis()->GetXmax()
                - threeDHistogram->GetZaxis()->GetXmin();

            if (5 * nBinsZ != int(rangeZ)) {
                std::cerr << "Error: the z-axis of the histogram "
                          << histogramName
                          << " is not sliced in 5 GeV bins." << std::endl;
                return;
            }

            VecInt ptBinMinY{};
            VecInt ptBinMaxY{};
            VecInt ptBinMinZ{};
            VecInt ptBinMaxZ{};

            for (std::size_t i = 0; i < ptValues.size() - 1; ++i) {
                int bminY = -1;
                int bmaxY = -1;
                int bminZ = -1;
                int bmaxZ = -1;

                const float lo = ptValues[i];
                const float hi = ptValues[i + 1];

                for (int b = 1; b <= threeDHistogram->GetNbinsY(); ++b) {
                    const float c = threeDHistogram->GetYaxis()->GetBinCenter(b);

                    if (c >= lo && c < hi) {
                        if (bminY < 0) bminY = b;
                        bmaxY = b;
                    }
                }

                for (int b = 1; b <= threeDHistogram->GetNbinsZ(); ++b) {
                    const float c = threeDHistogram->GetZaxis()->GetBinCenter(b);

                    if (c >= lo && c < hi) {
                        if (bminZ < 0) bminZ = b;
                        bmaxZ = b;
                    }
                }

                ptBinMinY.push_back(bminY);
                ptBinMaxY.push_back(bmaxY);
                ptBinMinZ.push_back(bminZ);
                ptBinMaxZ.push_back(bmaxZ);

                if (splitDebug) {
                    std::cout
                        << "[splitByPt debug] file=" << inputFileName
                        << " region=" << regionName
                        << " hist=" << histogramName
                        << " pt=" << lo << "-" << hi
                        << " y_bmin=" << bminY
                        << " y_bmax=" << bmaxY
                        << " z_bmin=" << bminZ
                        << " z_bmax=" << bmaxZ
                        << std::endl;
                }
            }

            for (std::size_t y = 0; y < ptBinMinY.size(); ++y) {
                if (ptBinMinY[y] < 0 || ptBinMaxY[y] < ptBinMinY[y]) continue;

                for (std::size_t z = 0; z < ptBinMinZ.size(); ++z) {
                    if (ptBinMinZ[z] < 0 || ptBinMaxZ[z] < ptBinMinZ[z]) continue;

                    std::string yLabel =
                        std::to_string(int(ptValues[y]))
                        + "to"
                        + std::to_string(int(ptValues[y + 1]));

                    std::string zLabel =
                        std::to_string(int(ptValues[z]))
                        + "to"
                        + std::to_string(int(ptValues[z + 1]));

                    std::string resultHistogramName =
                        "jet_bLep_SV_mass_ptW1_"
                        + yLabel
                        + "_ptW2_"
                        + zLabel
                        + "_"
                        + regionName;

                    TH1D* histogram = threeDHistogram->ProjectionX(
                        resultHistogramName.c_str(),
                        ptBinMinY[y],
                        ptBinMaxY[y],
                        ptBinMinZ[z],
                        ptBinMaxZ[z]
                    );

                    resultHistograms.push_back({regionName, histogram});
                }
            }
        }
    }

    // STEP 4: Write the histograms to the respective file
    if (writeToNewFile) {
        gSystem->mkdir(Form("%s/splitByPt", m_inputFilesPath.c_str()), kTRUE);

        std::string outputFileName =
            Form("%s/splitByPt/%s", m_inputFilesPath.c_str(), inputFileName.c_str());

        TFile* outputFile = new TFile(outputFileName.c_str(), "UPDATE");

        if (!outputFile->GetDirectory("pTSplits")) {
            outputFile->cd();
            outputFile->mkdir("pTSplits");
        }

        std::cout << "Number of split histograms "
                  << resultHistograms.size() << std::endl;

        for (auto regHistpair : resultHistograms) {
            std::string regionName = regHistpair.first;
            TH1D* histogram = regHistpair.second;

            std::string regionDir = "pTSplits/" + regionName;

            if (!outputFile->GetDirectory(regionDir.c_str())) {
                outputFile->cd();
                outputFile->mkdir(regionDir.c_str());
            }

            outputFile->cd(regionDir.c_str());
            histogram->Write();
        }

        outputFile->Close();
        file->Close();

    } else {
        if (!file->GetDirectory("pTSplits")) {
            file->cd();
            file->mkdir("pTSplits");
        }

        std::cout << "Number of split histograms "
                  << resultHistograms.size() << std::endl;

        file->cd("pTSplits");

        for (auto regHistpair : resultHistograms) {
            std::string regionName = regHistpair.first;
            TH1D* histogram = regHistpair.second;

            std::string regionDir = "pTSplits/" + regionName;

            if (!file->GetDirectory(regionDir.c_str())) {
                file->cd();
                file->mkdir(regionDir.c_str());
            }

            file->cd(regionDir.c_str());
            histogram->Write();
        }

        file->Close();
    }
}

void Postprocess::splitByPtZll(const std::string& inputFileName,
                              const std::string& baseNameMultiDHistogram,
                              const VecFloat& ptValues,
                              bool writeToNewFile)
{
    std::cout << "Processing file " << inputFileName << std::endl;

    std::string absolutePath = Form("%s/all/%s", m_inputFilesPath.c_str(), inputFileName.c_str());
    std::string inputFileOpenMode = writeToNewFile ? "READ" : "UPDATE";

    TFile* file = TFile::Open(absolutePath.c_str(), inputFileOpenMode.c_str());
    if (!file || file->IsZombie()) {
        std::cerr << "Error: could not open the file " << inputFileName << std::endl;
        return;
    }

    using StrStrMap = std::map<std::string, std::string>;
    StrStrMap histogramNameRegionNameMap{};

    // === Navigate to systematic directory (original logic) ===
    file->cd(m_systematicName.c_str());
    TList* list = gDirectory->GetListOfKeys();

    // === Collect histograms (original logic, with nullptr safety) ===
    for (TObject* obj : *list) {
        TKey* key = dynamic_cast<TKey*>(obj);
        if (!key) continue;
        
        std::string regionName = key->GetName();
        TObject* regPtr = key->ReadObj();
        TDirectory* regDir = dynamic_cast<TDirectory*>(regPtr);
        
        if (!regDir) {
            if (regPtr) delete regPtr;
            continue;  // Skip non-directory entries safely
        }

        TList* listH = regDir->GetListOfKeys();
        for (TObject* hist : *listH) {
            std::string histName = hist->GetName();
            if (histName.find(baseNameMultiDHistogram) != std::string::npos) {
                histogramNameRegionNameMap[histName] = regionName;
            }
        }
        delete regPtr;  // Clean up after reading
    }

    // Store {regionName, histogram*} pairs - we'll delete histograms after writing
    std::vector<std::pair<std::string, TH1D*>> resultHistograms;

    const double eps = 1e-6;

    // === Loop histograms (original logic) ===
    for (const auto& [histogramName, regionName] : histogramNameRegionNameMap) {

        TH2D* twoDHistogram = nullptr;
        gDirectory->GetObject(Form("%s/%s", regionName.c_str(), histogramName.c_str()), twoDHistogram);

        if (!twoDHistogram) {
            std::cerr << "Warning: histogram " << histogramName << " not found or not 2D, skipping" << std::endl;
            continue;  // Continue instead of return
        }

        if (DEBUG_MODE)
            std::cout << "Processing 2D histogram " << histogramName << std::endl;

        // === Loop over pT bins (edges) ===
        for (std::size_t i = 0; i < ptValues.size() - 1; i++) {

            double ptLow  = ptValues[i];
            double ptHigh = ptValues[i + 1];

            int binLow  = twoDHistogram->GetYaxis()->FindBin(ptLow + eps);
            int binHigh = twoDHistogram->GetYaxis()->FindBin(ptHigh - eps);

            // Clamp to valid bin range
            int nBinsY = twoDHistogram->GetNbinsY();
            binLow  = std::max(1, std::min(binLow, nBinsY));
            binHigh = std::max(1, std::min(binHigh, nBinsY));

            if (binHigh < binLow) continue;

            // ✅ FIX: Use Form() for entire string to avoid C++ string concatenation error
            std::string resultHistogramName = Form("jet1_SV_mass_pt%.0fto%.0f_%s", 
                                                   ptLow, ptHigh, regionName.c_str());

            TH1D* histogram = twoDHistogram->ProjectionX(resultHistogramName.c_str(), binLow, binHigh);
            
            if (histogram) {
                resultHistograms.push_back({regionName, histogram});
            }
        }
    }

    // === Write output ===
    TFile* targetFile = file;
    std::unique_ptr<TFile> outputFile;
    
    if (writeToNewFile) {
        std::string outputFileName = Form("%s/splitByPt/%s", m_inputFilesPath.c_str(), inputFileName.c_str());
        outputFile.reset(TFile::Open(outputFileName.c_str(), "UPDATE"));
        if (!outputFile || outputFile->IsZombie()) {
            std::cerr << "Error: could not create output file " << outputFileName << std::endl;
            // Clean up projected histograms before returning
            for (auto& [reg, hist] : resultHistograms) delete hist;
            file->Close();
            delete file;
            return;
        }
        targetFile = outputFile.get();
    }

    // Create pTSplits directory if needed
    targetFile->cd();
    if (!targetFile->GetDirectory("pTSplits")) {
        targetFile->mkdir("pTSplits");
    }

    for (auto& [regionName, histogram] : resultHistograms) {
        if (!histogram) continue;
        
        std::string regionDir = "pTSplits/" + regionName;
        targetFile->cd();
        
        if (!targetFile->GetDirectory(regionDir.c_str())) {
            targetFile->mkdir(regionDir.c_str());
        }

        targetFile->cd(regionDir.c_str());
        histogram->Write("", TObject::kOverwrite);
        delete histogram;  // ✅ FIX: Clean up ProjectionX output after writing
    }

    file->Close();
    delete file;
    if (outputFile) {
        outputFile->Close();
        // outputFile auto-deleted by unique_ptr
    }

    std::cout << "Done processing " << resultHistograms.size() << " histograms" << std::endl;
}

void Postprocess::splitByTwoJetPt(const std::string& inputFileName,
                                  const std::string& baseNameMultiDHistogram,
                                  const std::string& outputHistogramBaseName,
                                  const VecFloat& ptValues,
                                  bool writeToNewFile)
{
    std::cout << "Processing file (W1/W2 pT split) " << inputFileName << std::endl;
    if (ptValues.size() < 2) {
        std::cerr << "Error: need at least two pT edges." << std::endl;
        return;
    }

    std::string absolutePath = Form("%s/all/%s", m_inputFilesPath.c_str(), inputFileName.c_str());
    std::string inputFileOpenMode = writeToNewFile ? "READ" : "UPDATE";
    TFile* file = TFile::Open(absolutePath.c_str(), inputFileOpenMode.c_str());
    if (!file || file->IsZombie()) {
        std::cerr << "Error: could not open the file " << inputFileName << std::endl;
        return;
    }

    using StrStrMap = std::map<std::string, std::string>;
    StrStrMap histogramNameRegionNameMap{};

    file->cd(m_systematicName.c_str());
    TList* list = gDirectory->GetListOfKeys();
    if (!list) {
        std::cerr << "Error: could not read systematic directory " << m_systematicName
                  << " from " << inputFileName << std::endl;
        file->Close();
        delete file;
        return;
    }

    for (TObject* obj : *list) {
        TKey* key = dynamic_cast<TKey*>(obj);
        if (!key) continue;

        std::string regionName = key->GetName();
        TObject* regPtr = key->ReadObj();
        TDirectory* regDir = dynamic_cast<TDirectory*>(regPtr);
        if (!regDir) {
            if (regPtr) delete regPtr;
            continue;
        }

        TList* listH = regDir->GetListOfKeys();
        if (!listH) {
            delete regPtr;
            continue;
        }

        for (TObject* hist : *listH) {
            std::string histName = hist->GetName();
            if (histName.find(baseNameMultiDHistogram) != std::string::npos) {
                histogramNameRegionNameMap[histName] = regionName;
            }
        }
        delete regPtr;
    }

    if (histogramNameRegionNameMap.empty()) {
        std::cerr << "Warning: no histograms matched base name '" << baseNameMultiDHistogram
                  << "'. Did you produce the FastFrames 3D histogram used for W1/W2 pT splitting?"
                  << std::endl;
    }

    std::vector<std::pair<std::string, TH1D*>> resultHistograms;

    auto findBins = [](TAxis* axis, const VecFloat& edges) {
        std::vector<std::pair<int, int>> bins;
        for (std::size_t i = 0; i < edges.size() - 1; ++i) {
            int bmin = -1;
            int bmax = -1;
            const float lo = edges[i];
            const float hi = edges[i + 1];
            for (int b = 1; b <= axis->GetNbins(); ++b) {
                const float c = axis->GetBinCenter(b);
                if (c >= lo && c < hi) {
                    if (bmin < 0) bmin = b;
                    bmax = b;
                }
            }
            bins.push_back({bmin, bmax});
        }
        return bins;
    };

    for (const auto& [histogramName, regionName] : histogramNameRegionNameMap) {
        TH3D* threeDHistogram = nullptr;
        gDirectory->GetObject(Form("%s/%s", regionName.c_str(), histogramName.c_str()), threeDHistogram);
        if (!threeDHistogram) {
            std::cerr << "Error: histogram " << histogramName
                      << " is not a TH3D. W1/W2 pT splitting needs a 3D histogram "
                      << "(SV mass vs W1 pT vs W2 pT)." << std::endl;
            continue;
        }

        const auto w1Bins = findBins(threeDHistogram->GetYaxis(), ptValues);
        const auto w2Bins = findBins(threeDHistogram->GetZaxis(), ptValues);

        for (std::size_t iw1 = 0; iw1 < w1Bins.size(); ++iw1) {
            if (w1Bins[iw1].first < 0 || w1Bins[iw1].second < w1Bins[iw1].first) continue;
            for (std::size_t iw2 = 0; iw2 < w2Bins.size(); ++iw2) {
                if (w2Bins[iw2].first < 0 || w2Bins[iw2].second < w2Bins[iw2].first) continue;

                std::string resultHistogramName =
                    outputHistogramBaseName +
                    "_ptW1_" + std::to_string(int(ptValues[iw1])) + "to" + std::to_string(int(ptValues[iw1 + 1])) +
                    "_ptW2_" + std::to_string(int(ptValues[iw2])) + "to" + std::to_string(int(ptValues[iw2 + 1])) +
                    "_" + regionName;

                TH1D* histogram = threeDHistogram->ProjectionX(
                    resultHistogramName.c_str(),
                    w1Bins[iw1].first, w1Bins[iw1].second,
                    w2Bins[iw2].first, w2Bins[iw2].second
                );
                if (histogram) {
                    resultHistograms.push_back({regionName, histogram});
                }
            }
        }
    }

    TFile* targetFile = file;
    TFile* outputFile = nullptr;
    if (writeToNewFile) {
        gSystem->mkdir(Form("%s/splitByPt", m_inputFilesPath.c_str()), kTRUE);
        std::string outputFileName = Form("%s/splitByPt/%s", m_inputFilesPath.c_str(), inputFileName.c_str());
        outputFile = TFile::Open(outputFileName.c_str(), "UPDATE");
        if (!outputFile || outputFile->IsZombie()) {
            std::cerr << "Error: could not create output file " << outputFileName << std::endl;
            for (auto& regHistPair : resultHistograms) delete regHistPair.second;
            file->Close();
            delete file;
            return;
        }
        targetFile = outputFile;
    }

    targetFile->cd();
    if (!targetFile->GetDirectory("pTSplits")) {
        targetFile->mkdir("pTSplits");
    }
    std::cout << "Number of W1/W2 pT-split histograms " << resultHistograms.size() << std::endl;

    for (auto& regHistPair : resultHistograms) {
        std::string regionName = regHistPair.first;
        TH1D* histogram = regHistPair.second;
        if (!histogram) continue;

        std::string regionDir = "pTSplits/" + regionName;
        targetFile->cd();
        if (!targetFile->GetDirectory(regionDir.c_str())) {
            targetFile->mkdir(regionDir.c_str());
        }
        targetFile->cd(regionDir.c_str());
        histogram->Write("", TObject::kOverwrite);
        delete histogram;
    }

    if (outputFile) {
        outputFile->Close();
        delete outputFile;
    }
    file->Close();
    delete file;
}
// void Postprocess::splitByPtZll(const std::string& inputFileName, const std::string& baseNameMultiDHistogram ,const VecFloat& ptValues, bool writeToNewFile){
//     std::cout<< "Processing file " << inputFileName << std::endl;
//     std::string absolutePath = Form("%s/all/%s",m_inputFilesPath.c_str(),inputFileName.c_str());
//     std::string inputFileOpenMode = writeToNewFile ? "READ" : "UPDATE";
//     // STEP 1: Open the input file
//     TFile* file = TFile::Open(absolutePath.c_str(),inputFileOpenMode.c_str());
//     if(!file){
//         std::cerr << "Error: could not open the file " << inputFileName << std::endl;
//         return;
//     }

//     using StrStrMap = std::map<std::string, std::string>;

//     // STEP 2: Get the relevant histograms and extract the name of the regions
//     file->cd(m_systematicName.c_str());
//     TList* list = gDirectory->GetListOfKeys();
//     StrStrMap histogramNameRegionNameMap{};

//     for (TObject* obj : *list) {
//         TKey* key = dynamic_cast<TKey*>(obj);
        
//         std::string regionName = key->GetName();

//         TObject* regPtr = key->ReadObj();
//         TDirectory* regDir = dynamic_cast<TDirectory*>(regPtr);

    
//         TList* listH = regDir->GetListOfKeys();
//         for (TObject* hist : *listH) {
//             std::string histName = hist->GetName();
//             if (histName.find(baseNameMultiDHistogram) != std::string::npos) {
//                 histogramNameRegionNameMap[histName] = regionName;
//             }
//         }
//     }

//     // Step3: Create the histogram split by pT. 
//     // Define the result histograms
//     std::vector<std::pair<std::string, TH1D*>> resultHistograms;
//     const char* splitDbgEnv = gSystem->Getenv("POSTPROCESS_SPLIT_DEBUG");
//     const bool splitDebug = (splitDbgEnv && std::string(splitDbgEnv) == "1");

//     for (const auto& [histogramName,regionName] : histogramNameRegionNameMap){
//         TH2D* twoDHistogram = nullptr;
//         //TH3D* threeDHistogram = nullptr;
//         // Try to get either a 2d or 3d histogram
//         gDirectory->GetObject(Form("%s/%s",regionName.c_str(),histogramName.c_str()),twoDHistogram);
//         //Directory->GetObject(Form("%s/%s",regionName.c_str(),histogramName.c_str()),threeDHistogram);

//         // Check for weird behaviour
//         if(!twoDHistogram) continue;
//         // if(!twoDHistogram){
//         //     std::cerr << "Error: histogram " << histogramName << " is not a 2D or 3D double histogram." << std::endl;
//         //     return;
//         // }

//         // if(twoDHistogram && threeDHistogram){
//         //     std::cerr << "Error: histogram " << histogramName << " is both a 2D and 3D double histogram." << std::endl;
//         //     return;
//         // }

//         // Processing 2D histograms
//         // We assume that the variable that is going to be split by pT is the x-axis
//         //if (regionName.find("Electron") != std::string::npos) continue;
//             // 2D for the electron channel only
//             //if (regionName.find("Muon") != std::string::npos) continue;
//         if (DEBUG_MODE) std::cout << "Processing 2D histogram " << histogramName << std::endl;
//         // Check that the y-axis is sliced in 5 GeV bins originally.
//         int nBinsY = twoDHistogram->GetNbinsY();
//         float rangeY = twoDHistogram->GetYaxis()->GetXmax() - twoDHistogram->GetYaxis()->GetXmin();
//         if (5*nBinsY != int(rangeY)) {
//             std::cerr << "Error: the y-axis of the histogram " << histogramName << " is not sliced in 5 GeV bins." << std::endl;
//             return;
//         }
//         // Build non-overlapping pT bin ranges by bin-center assignment: center in [pt_i, pt_{i+1}).
//         VecInt ptBinMin{};
//         VecInt ptBinMax{};
//         for (std::size_t i = 0; i < ptValues.size()-1; ++i){
//             int bmin = -1;
//             int bmax = -1;
//             const float lo = ptValues[i];
//             const float hi = ptValues[i+1];
//             for (int b = 1; b <= twoDHistogram->GetNbinsY(); ++b){
//                 const float c = twoDHistogram->GetYaxis()->GetBinCenter(b);
//                 if (c >= lo && c < hi){
//                     if (bmin < 0) bmin = b;
//                     bmax = b;
//                 }
//             }
//             ptBinMin.push_back(bmin);
//             ptBinMax.push_back(bmax);
//             if (splitDebug) {
//                 std::cout
//                     << "[splitByPtZll debug] file=" << inputFileName
//                     << " region=" << regionName
//                     << " hist=" << histogramName
//                     << " pt=" << lo << "-" << hi
//                     << " bmin=" << bmin << " bmax=" << bmax
//                     << std::endl;
//             }
//         }

//         // Store the histograms by projecting the 2D histogram
//         for(std::size_t i{0}; i < ptBinMin.size(); i++){
//             if (ptBinMin[i] < 0 || ptBinMax[i] < ptBinMin[i]) continue;
//             std::string resultHistogramName = "jet1_SV_mass_pt"+std::to_string(int(ptValues[i]))+"to"+std::to_string(int(ptValues[i+1]))+"_"+regionName;
//             TH1D* histogram = twoDHistogram->ProjectionX(resultHistogramName.c_str(),ptBinMin[i],ptBinMax[i]);
//             resultHistograms.push_back({regionName, histogram});
//         }
//     }


//     // Finally, write the histograms to the respective file
//     if (writeToNewFile){
//         gSystem->mkdir(Form("%s/splitByPt", m_inputFilesPath.c_str()), kTRUE);
//         std::string outputFileName = Form("%s/splitByPt/%s",m_inputFilesPath.c_str(),inputFileName.c_str());
//         TFile* outputFile = new TFile(outputFileName.c_str(), "UPDATE");
//         if(!outputFile->GetDirectory("pTSplits")){ // Create directory if it's the first time we open the file
//             outputFile->cd();
//             outputFile->mkdir("pTSplits");
//         }
//         std::cout << "Number of 2D histograms " << resultHistograms.size() << std::endl;

//         for (auto regHistpair : resultHistograms){
//             std::string regionName = regHistpair.first;
//             TH1D* histogram = regHistpair.second;
//             std::string regionDir = "pTSplits/" + regionName;
//             if(!outputFile->GetDirectory(regionDir.c_str())){ // Create directory if it's the first time we open the file
//                 outputFile->cd();
//                 outputFile->mkdir(regionDir.c_str());
//             }
//             outputFile->cd(regionDir.c_str());
//             histogram->Write();
//         }
//         outputFile->Close(); // THIS DELETES ALL OBJECTS IN MEMORY!
//         file->Close();
//      } else {
//         if(!file->GetDirectory("pTSplits")){ // Create directory if it's the first time we open the file
//             file->cd();
//             file->mkdir("pTSplits");
//         }
//         std::cout << "Number of 3D histograms " << resultHistograms.size() << std::endl;
//         file->cd("pTSplits");

//         for (auto regHistpair : resultHistograms){
//             std::string regionName = regHistpair.first;
//             TH1D* histogram = regHistpair.second;
//             std::string regionDir = "pTSplits/" + regionName;
//             if(!file->GetDirectory(regionDir.c_str())){ // Create directory if it's the first time we open the file
//                 file->cd();
//                 file->mkdir(regionDir.c_str());
//             }
//             file->cd(regionDir.c_str());
//             histogram->Write();
//         }
//         file->Close(); // THIS DELETES ALL OBJECTS IN MEMORY!
//     }
// }

void Postprocess::splitByPtEtaZll(const std::string& inputFileName, const std::string& baseNameMultiDHistogram, const VecFloat& ptValues, const VecFloat& etaValues, bool writeToNewFile){
    std::cout << "Processing file (pT x eta) " << inputFileName << std::endl;
    if (ptValues.size() < 2 || etaValues.size() < 2){
        std::cerr << "Error: need at least two edges for both pT and eta." << std::endl;
        return;
    }

    std::string absolutePath = Form("%s/all/%s",m_inputFilesPath.c_str(),inputFileName.c_str());
    std::string inputFileOpenMode = writeToNewFile ? "READ" : "UPDATE";
    TFile* file = TFile::Open(absolutePath.c_str(),inputFileOpenMode.c_str());
    if(!file){
        std::cerr << "Error: could not open the file " << inputFileName << std::endl;
        return;
    }

    using StrStrMap = std::map<std::string, std::string>;

    file->cd(m_systematicName.c_str());
    TList* list = gDirectory->GetListOfKeys();
    StrStrMap histogramNameRegionNameMap{};

    for (TObject* obj : *list) {
        TKey* key = dynamic_cast<TKey*>(obj);
        if (!key) continue;

        std::string regionName = key->GetName();

        TObject* regPtr = key->ReadObj();
        TDirectory* regDir = dynamic_cast<TDirectory*>(regPtr);
        if (!regDir) continue;

        TList* listH = regDir->GetListOfKeys();
        if (!listH) continue;

        for (TObject* hist : *listH) {
            std::string histName = hist->GetName();
            if (histName.find(baseNameMultiDHistogram) != std::string::npos) {
                histogramNameRegionNameMap[histName] = regionName;
            }
        }
    }

    if (histogramNameRegionNameMap.empty()){
        std::cerr << "Warning: no histograms matched base name '" << baseNameMultiDHistogram
                  << "'. Did you produce a 3D histogram (SV mass vs pT vs abs(eta)) in FastFrames?" << std::endl;
    }

    std::vector<std::pair<std::string, TH1D*>> resultHistograms;

    auto edgeToLabel = [](float x){
        std::string s = std::to_string(x);
        s.erase(s.find_last_not_of('0') + 1, std::string::npos);
        if (!s.empty() && s.back() == '.') s.pop_back();
        for (char& c : s){
            if (c == '.') c = 'p';
        }
        return s;
    };

    for (const auto& [histogramName, regionName] : histogramNameRegionNameMap){
        TH3D* threeDHistogram = nullptr;
        gDirectory->GetObject(Form("%s/%s",regionName.c_str(),histogramName.c_str()), threeDHistogram);
        if(!threeDHistogram){
            std::cerr << "Error: histogram " << histogramName << " is not a TH3D. pT x eta splitting needs a 3D histogram (SV mass vs pT vs eta)." << std::endl;
            continue;
        }

        VecInt ptBinMin{};
        VecInt ptBinMax{};
        for (std::size_t i = 0; i < ptValues.size()-1; ++i){
            int bmin = -1;
            int bmax = -1;
            const float lo = ptValues[i];
            const float hi = ptValues[i+1];
            for (int b = 1; b <= threeDHistogram->GetNbinsY(); ++b){
                const float c = threeDHistogram->GetYaxis()->GetBinCenter(b);
                if (c >= lo && c < hi){
                    if (bmin < 0) bmin = b;
                    bmax = b;
                }
            }
            ptBinMin.push_back(bmin);
            ptBinMax.push_back(bmax);
        }

        VecInt etaBinMin{};
        VecInt etaBinMax{};
        for (std::size_t i = 0; i < etaValues.size()-1; ++i){
            int bmin = -1;
            int bmax = -1;
            const float lo = etaValues[i];
            const float hi = etaValues[i+1];
            for (int b = 1; b <= threeDHistogram->GetNbinsZ(); ++b){
                const float c = threeDHistogram->GetZaxis()->GetBinCenter(b);
                if (c >= lo && c < hi){
                    if (bmin < 0) bmin = b;
                    bmax = b;
                }
            }
            etaBinMin.push_back(bmin);
            etaBinMax.push_back(bmax);
        }

        for (std::size_t ipt = 0; ipt < ptBinMin.size(); ++ipt){
            for (std::size_t ieta = 0; ieta < etaBinMin.size(); ++ieta){
                std::string resultHistogramName =
                    "jet1_SV_mass_pt" + edgeToLabel(ptValues[ipt]) + "to" + edgeToLabel(ptValues[ipt+1]) +
                    "_eta" + edgeToLabel(etaValues[ieta]) + "to" + edgeToLabel(etaValues[ieta+1]) +
                    "_" + regionName;

                if (ptBinMin[ipt] < 0 || ptBinMax[ipt] < ptBinMin[ipt] || etaBinMin[ieta] < 0 || etaBinMax[ieta] < etaBinMin[ieta]) {
                    continue;
                }
                TH1D* histogram = threeDHistogram->ProjectionX(
                    resultHistogramName.c_str(),
                    ptBinMin[ipt], ptBinMax[ipt],
                    etaBinMin[ieta], etaBinMax[ieta]
                );
                resultHistograms.push_back({regionName, histogram});
            }
        }
    }

    if (writeToNewFile){
        std::string outputFileName = Form("%s/splitByPtEta/%s",m_inputFilesPath.c_str(),inputFileName.c_str());
        TFile* outputFile = new TFile(outputFileName.c_str(), "UPDATE");
        if(!outputFile->GetDirectory("pTEtaSplits")){
            outputFile->cd();
            outputFile->mkdir("pTEtaSplits");
        }
        std::cout << "Number of pT x eta histograms " << resultHistograms.size() << std::endl;

        for (auto regHistPair : resultHistograms){
            std::string regionName = regHistPair.first;
            TH1D* histogram = regHistPair.second;
            std::string regionDir = "pTEtaSplits/" + regionName;
            if(!outputFile->GetDirectory(regionDir.c_str())){
                outputFile->cd();
                outputFile->mkdir(regionDir.c_str());
            }
            outputFile->cd(regionDir.c_str());
            histogram->Write();
        }
        outputFile->Close();
        file->Close();
    } else {
        if(!file->GetDirectory("pTEtaSplits")){
            file->cd();
            file->mkdir("pTEtaSplits");
        }
        std::cout << "Number of pT x eta histograms " << resultHistograms.size() << std::endl;

        for (auto regHistPair : resultHistograms){
            std::string regionName = regHistPair.first;
            TH1D* histogram = regHistPair.second;
            std::string regionDir = "pTEtaSplits/" + regionName;
            if(!file->GetDirectory(regionDir.c_str())){
                file->cd();
                file->mkdir(regionDir.c_str());
            }
            file->cd(regionDir.c_str());
            histogram->Write();
        }
        file->Close();
    }
}

void Postprocess::splitByPtSmth(const std::string& inputFileName, const std::string& baseNameMultiDHistogram ,const VecFloat& ptValues, const VecFloat& smthValues, const std::string& smthName, bool writeToNewFile){
    // This fct extracts slices from 3D SV/pT/smth histo in b-enhanced region
    std::cout<< "Processing file " << inputFileName << std::endl;
    std::string absolutePath = Form("%s/all/%s",m_inputFilesPath.c_str(),inputFileName.c_str());
    std::string inputFileOpenMode = writeToNewFile ? "READ" : "UPDATE";
    // STEP 1: Open the input file
    TFile* file = TFile::Open(absolutePath.c_str(),inputFileOpenMode.c_str());
    if(!file){
        std::cerr << "Error: could not open the file " << inputFileName << std::endl;
        return;
    }

    using StrStrMap = std::map<std::string, std::string>;

    // STEP 2: Get the relevant histograms and extract the name of the regions
    file->cd(m_systematicName.c_str());
    TList* list = gDirectory->GetListOfKeys();
    StrStrMap histogramNameRegionNameMap{};

    for (TObject* obj : *list) {
        TKey* key = dynamic_cast<TKey*>(obj);
        
        std::string regionName = key->GetName();

        TObject* regPtr = key->ReadObj();
        TDirectory* regDir = dynamic_cast<TDirectory*>(regPtr);

    
        TList* listH = regDir->GetListOfKeys();
        for (TObject* hist : *listH) {
            std::string histName = hist->GetName();
            if ((histName.find(baseNameMultiDHistogram) != std::string::npos) && ((baseNameMultiDHistogram.find("pt_vs") != std::string::npos) || (histName.find("pt_vs") == std::string::npos))) {
                histogramNameRegionNameMap[histName] = regionName;
            }
        }
    }

    // Step3: Create the histogram split by pT. 
    // Define the result histograms
    std::vector<std::pair<std::string, TH1D*>> resultHistograms;

    for (const auto& [histogramName,regionName] : histogramNameRegionNameMap){
        
        TH3D* threeDHistogram = nullptr;
        gDirectory->GetObject(Form("%s/%s",regionName.c_str(),histogramName.c_str()),threeDHistogram);

        // Processing 3D histograms
        // We assume that the variable that is going to be split by pT and smth is the x-axis
        // pT/smth split for the electron channel only
        if (regionName.find("Muon") != std::string::npos) continue;
        if (DEBUG_MODE) std::cout << "Processing 3D histogram " << histogramName << std::endl;
        
        int nBinsY = threeDHistogram->GetNbinsY();
        float rangeY = threeDHistogram->GetYaxis()->GetXmax() - threeDHistogram->GetYaxis()->GetXmin();
        int nBinsZ = threeDHistogram->GetNbinsZ();
        float rangeZ = threeDHistogram->GetZaxis()->GetXmax() - threeDHistogram->GetZaxis()->GetXmin();


        // Get the Y bin numbers for each pT value, this is expected by the projection function applied in the next step.
        VecInt binNumbersY{};
        for (const auto& ptValue : ptValues){
            int binNumber = threeDHistogram->GetYaxis()->FindBin(ptValue);
            binNumbersY.push_back(binNumber);
        }

        // Store the histograms by projecting the 3D histogram
        for(std::size_t y{0}; y < binNumbersY.size()-1; y++){
            int firstBinY = binNumbersY[y];
            int lastBinY  = binNumbersY[y + 1] - 1;

            for(std::size_t z{0}; z < smthValues.size()-1; z++){
                double smthMin = smthValues[z];
                double smthMax = smthValues[z + 1];

                // Positive smth range: [smthMin, smthMax]
                int posFirstBinZ = threeDHistogram->GetZaxis()->FindBin(smthMin);
                int posLastBinZ  = threeDHistogram->GetZaxis()->FindBin(smthMax) - 1;
                
                std::string yLabel = std::to_string(int(ptValues[y])) + "to" + std::to_string(int(ptValues[y+1]));
                std::string zLabel;
                if (smthName == "eta" || smthName == "HyPERScore"){
                    zLabel = std::to_string(smthValues[z]).substr(0,3) + "to" + std::to_string(smthValues[z+1]).substr(0,3);
                    std::replace(zLabel.begin(), zLabel.end(), '.', 'p');
                }else{
                    zLabel = std::to_string(int(smthValues[z])) + "to" + std::to_string(int(smthValues[z+1]));
                }
                
                std::string baseName = "jet_bLep_SV_mass_pt" + yLabel + "_" + smthName + "_" + zLabel + "_" + regionName;
                
                TH1D* hPos = threeDHistogram->ProjectionX(
                    (baseName + "_pos").c_str(),
                    firstBinY, lastBinY,
                    posFirstBinZ, posLastBinZ
                );

                TH1D* histogram = (TH1D*)hPos->Clone(baseName.c_str());

                if (smthName == "eta"){
                    // Negative smth range: [-smthMax, -smthMin]
                    int negFirstBinZ = threeDHistogram->GetZaxis()->FindBin(-smthMax);
                    int negLastBinZ  = threeDHistogram->GetZaxis()->FindBin(-smthMin) - 1;
                    TH1D* hNeg = threeDHistogram->ProjectionX(
                    (baseName + "_neg").c_str(),
                    firstBinY, lastBinY,
                    negFirstBinZ, negLastBinZ);

                    histogram->Add(hNeg);
                    delete hNeg;
                }

                delete hPos;

            // Store the histograms by projecting the 2D histogram
            for(std::size_t i{0}; i < binNumbers.size()-1; i++){

                //Lets not count the boundary bins twice
                int firstBinY = binNumbers[i];
                int lastBinY  = binNumbers[i + 1] - 1;

                // Highest pT bin has to be included
                if (i == binNumbers.size() - 2) {
                    lastBinY = binNumbers[i + 1];
                }

                std::string resultHistogramName = "jet_bLep_SV_mass_pt"+std::to_string(int(ptValues[i]))+"to"+std::to_string(int(ptValues[i+1]))+"_"+regionName;
                TH1D* histogram = twoDHistogram->ProjectionX(resultHistogramName.c_str(),firstBinY,lastBinY);
                resultHistograms.push_back({regionName, histogram});
                
            }
        }

        // Processing 3D histograms
        // We assume that the variable that is going to be split by pT is the x-axis
        if(!twoDHistogram) {
            // 3D for the muon channel only
            if (regionName.find("Electron") != std::string::npos) continue;
            if (DEBUG_MODE) std::cout << "Processing 3D histogram " << histogramName << std::endl;
            // Check that the y-axis and z-axis is sliced in 5 GeV bins originally.
            int nBinsY = threeDHistogram->GetNbinsY();
            float rangeY = threeDHistogram->GetYaxis()->GetXmax() - threeDHistogram->GetYaxis()->GetXmin();
            if (5*nBinsY != int(rangeY)) {
                std::cerr << "Error: the y-axis of the histogram " << histogramName << " is not sliced in 5 GeV bins." << std::endl;
                return;
            }
            int nBinsZ = threeDHistogram->GetNbinsZ();
            float rangeZ = threeDHistogram->GetZaxis()->GetXmax() - threeDHistogram->GetZaxis()->GetXmin();
            if (5*nBinsZ != int(rangeZ)) {
                std::cerr << "Error: the z-axis of the histogram " << histogramName << " is not sliced in 5 GeV bins." << std::endl;
                return;
            }

            // Get the Y,Z bin numbers for each pT value, this is expected by the projection function applied in the next step.
            VecInt binNumbersY{};
            for (const auto& ptValue : ptValues){
                int binNumber = threeDHistogram->GetYaxis()->FindBin(ptValue);
                binNumbersY.push_back(binNumber);
            }
            VecInt binNumbersZ{};
            for (const auto& ptValue : ptValues){
                int binNumber = threeDHistogram->GetZaxis()->FindBin(ptValue);
                binNumbersZ.push_back(binNumber);
            }

            // Store the histograms by projecting the 3D histogram
            for(std::size_t y{0}; y < binNumbersY.size()-1; y++){
                int firstBinY = binNumbersY[y];
                int lastBinY  = binNumbersY[y + 1] - 1;
                if (y == binNumbersY.size() - 2) {
                    lastBinY = binNumbersY[y + 1];
                }

                for(std::size_t z{0}; z < binNumbersZ.size()-1; z++){
                    int firstBinZ = binNumbersZ[z];
                    int lastBinZ  = binNumbersZ[z + 1] - 1;
                    if (z == binNumbersZ.size() - 2) {
                        lastBinZ = binNumbersZ[z + 1];
                    }


                    std::string yLabel = std::to_string(int(ptValues[y]))+"to"+std::to_string(int(ptValues[y+1]));
                    std::string zLabel = std::to_string(int(ptValues[z]))+"to"+std::to_string(int(ptValues[z+1]));
                    // TO DO: change name here and in the fit config making to average SV mass, ofc its not the bLep
                    std::string resultHistogramName = "jet_bLep_SV_mass_ptW1_"+yLabel+"_ptW2_"+zLabel+"_"+regionName;
                    TH1D* histogram = threeDHistogram->ProjectionX(resultHistogramName.c_str(),firstBinY,lastBinY,firstBinZ,lastBinZ);
                    resultHistograms.push_back({regionName, histogram});
                }
            }
            
        }

    }

    // Finally, write the histograms to the respective file
    if (writeToNewFile){
        std::string outputFileName = Form("%s/splitByPt/%s",m_inputFilesPath.c_str(),inputFileName.c_str());
        TFile* outputFile = new TFile(outputFileName.c_str(), "UPDATE");
        if(!outputFile->GetDirectory("pTSplits")){ // Create directory if it's the first time we open the file
            outputFile->cd();
            outputFile->mkdir("pTSplits");
        }
        std::cout << "Number of 2D histograms " << resultHistograms.size() << std::endl;

        for (auto regHistpair : resultHistograms){
            std::string regionName = regHistpair.first;
            TH1D* histogram = regHistpair.second;
            std::string regionDir = "pTSplits/" + regionName;
            if(!outputFile->GetDirectory(regionDir.c_str())){ // Create directory if it's the first time we open the file
                outputFile->cd();
                outputFile->mkdir(regionDir.c_str());
            }
            outputFile->cd(regionDir.c_str());
            histogram->Write();
        }
        outputFile->Close(); // THIS DELETES ALL OBJECTS IN MEMORY!
        file->Close();
     } else {
        if(!file->GetDirectory("pTSplits")){ // Create directory if it's the first time we open the file
            file->cd();
            file->mkdir("pTSplits");
        }
        std::cout << "Number of 3D histograms " << resultHistograms.size() << std::endl;
        file->cd("pTSplits");

        for (auto regHistpair : resultHistograms){
            std::string regionName = regHistpair.first;
            TH1D* histogram = regHistpair.second;
            std::string regionDir = "pTSplits/" + regionName;
            if(!file->GetDirectory(regionDir.c_str())){ // Create directory if it's the first time we open the file
                file->cd();
                file->mkdir(regionDir.c_str());
            }
            file->cd(regionDir.c_str());
            histogram->Write();
        }
        file->Close(); // THIS DELETES ALL OBJECTS IN MEMORY!
    }
}

void Postprocess::splitByPtSmth(const std::string& inputFileName, const std::string& baseNameMultiDHistogram ,const VecFloat& ptValues, const VecFloat& smthValues, const std::string& smthName, bool writeToNewFile){
    // This fct extracts slices from 3D SV/pT/smth histo in b-enhanced region
    std::cout<< "Processing file " << inputFileName << std::endl;
    std::string absolutePath = Form("%s/all/%s",m_inputFilesPath.c_str(),inputFileName.c_str());
    std::string inputFileOpenMode = writeToNewFile ? "READ" : "UPDATE";
    // STEP 1: Open the input file
    TFile* file = TFile::Open(absolutePath.c_str(),inputFileOpenMode.c_str());
    if(!file){
        std::cerr << "Error: could not open the file " << inputFileName << std::endl;
        return;
    }

    using StrStrMap = std::map<std::string, std::string>;

    // STEP 2: Get the relevant histograms and extract the name of the regions
    file->cd(m_systematicName.c_str());
    TList* list = gDirectory->GetListOfKeys();
    StrStrMap histogramNameRegionNameMap{};

    for (TObject* obj : *list) {
        TKey* key = dynamic_cast<TKey*>(obj);
        
        std::string regionName = key->GetName();

        TObject* regPtr = key->ReadObj();
        TDirectory* regDir = dynamic_cast<TDirectory*>(regPtr);

    
        TList* listH = regDir->GetListOfKeys();
        for (TObject* hist : *listH) {
            std::string histName = hist->GetName();
            if (histName.find(baseNameMultiDHistogram) != std::string::npos) {
                histogramNameRegionNameMap[histName] = regionName;
            }
        }
    }

    // Step3: Create the histogram split by pT. 
    // Define the result histograms
    std::vector<std::pair<std::string, TH1D*>> resultHistograms;

    for (const auto& [histogramName,regionName] : histogramNameRegionNameMap){
        
        TH3D* threeDHistogram = nullptr;
        gDirectory->GetObject(Form("%s/%s",regionName.c_str(),histogramName.c_str()),threeDHistogram);

        // Processing 3D histograms
        // We assume that the variable that is going to be split by pT and smth is the x-axis
        // pT/smth split for the electron channel only
        if (regionName.find("Muon") != std::string::npos) continue;
        if (DEBUG_MODE) std::cout << "Processing 3D histogram " << histogramName << std::endl;
        
        int nBinsY = threeDHistogram->GetNbinsY();
        float rangeY = threeDHistogram->GetYaxis()->GetXmax() - threeDHistogram->GetYaxis()->GetXmin();
        int nBinsZ = threeDHistogram->GetNbinsZ();
        float rangeZ = threeDHistogram->GetZaxis()->GetXmax() - threeDHistogram->GetZaxis()->GetXmin();


        // Get the Y bin numbers for each pT value, this is expected by the projection function applied in the next step.
        VecInt binNumbersY{};
        for (const auto& ptValue : ptValues){
            int binNumber = threeDHistogram->GetYaxis()->FindBin(ptValue);
            binNumbersY.push_back(binNumber);
        }

        // Store the histograms by projecting the 3D histogram
        for(std::size_t y{0}; y < binNumbersY.size()-1; y++){
            int firstBinY = binNumbersY[y];
            int lastBinY  = binNumbersY[y + 1] - 1;

            for(std::size_t z{0}; z < smthValues.size()-1; z++){
                double smthMin = smthValues[z];
                double smthMax = smthValues[z + 1];

                // Positive smth range: [smthMin, smthMax]
                int posFirstBinZ = threeDHistogram->GetZaxis()->FindBin(smthMin);
                int posLastBinZ  = threeDHistogram->GetZaxis()->FindBin(smthMax) - 1;
                
                std::string yLabel = std::to_string(int(ptValues[y])) + "to" + std::to_string(int(ptValues[y+1]));
                std::string zLabel;
                if (smthName == "eta" || smthName == "HyPERScore"){
                    zLabel = std::to_string(smthValues[z]).substr(0,3) + "to" + std::to_string(smthValues[z+1]).substr(0,3);
                    std::replace(zLabel.begin(), zLabel.end(), '.', 'p');
                }else{
                    zLabel = std::to_string(int(smthValues[z])) + "to" + std::to_string(int(smthValues[z+1]));
                }
                
                std::string baseName = "jet_bLep_SV_mass_pt" + yLabel + "_" + smthName + "_" + zLabel + "_" + regionName;
                
                TH1D* hPos = threeDHistogram->ProjectionX(
                    (baseName + "_pos").c_str(),
                    firstBinY, lastBinY,
                    posFirstBinZ, posLastBinZ
                );

                TH1D* histogram = (TH1D*)hPos->Clone(baseName.c_str());

                if (smthName == "eta"){
                    // Negative smth range: [-smthMax, -smthMin]
                    int negFirstBinZ = threeDHistogram->GetZaxis()->FindBin(-smthMax);
                    int negLastBinZ  = threeDHistogram->GetZaxis()->FindBin(-smthMin) - 1;
                    TH1D* hNeg = threeDHistogram->ProjectionX(
                    (baseName + "_neg").c_str(),
                    firstBinY, lastBinY,
                    negFirstBinZ, negLastBinZ);

                    histogram->Add(hNeg);
                    delete hNeg;
                }

                delete hPos;

                resultHistograms.push_back({regionName, histogram});
            }
        }    
    }

    // Finally, write the histograms to the respective file
    if (writeToNewFile){
        std::string outputFileName = Form("%s/splitByPt/%s",m_inputFilesPath.c_str(),inputFileName.c_str());
        TFile* outputFile = new TFile(outputFileName.c_str(), "UPDATE");
        if(!outputFile->GetDirectory("pTSplits")){ // Create directory if it's the first time we open the file
            outputFile->cd();
            outputFile->mkdir("pTSplits");
        }
        std::cout << "Number of 2D histograms " << resultHistograms.size() << std::endl;

        for (auto regHistpair : resultHistograms){
            std::string regionName = regHistpair.first;
            TH1D* histogram = regHistpair.second;
            std::string regionDir = "pTSplits/" + regionName;
            if(!outputFile->GetDirectory(regionDir.c_str())){ // Create directory if it's the first time we open the file
                outputFile->cd();
                outputFile->mkdir(regionDir.c_str());
            }
            outputFile->cd(regionDir.c_str());
            histogram->Write();
        }
        outputFile->Close(); // THIS DELETES ALL OBJECTS IN MEMORY!
        file->Close();
     } else {
        if(!file->GetDirectory("pTSplits")){ // Create directory if it's the first time we open the file
            file->cd();
            file->mkdir("pTSplits");
        }
        std::cout << "Number of 3D histograms " << resultHistograms.size() << std::endl;
        file->cd("pTSplits");

        for (auto regHistpair : resultHistograms){
            std::string regionName = regHistpair.first;
            TH1D* histogram = regHistpair.second;
            std::string regionDir = "pTSplits/" + regionName;
            if(!file->GetDirectory(regionDir.c_str())){ // Create directory if it's the first time we open the file
                file->cd();
                file->mkdir(regionDir.c_str());
            }
            file->cd(regionDir.c_str());
            histogram->Write();
        }
        file->Close(); // THIS DELETES ALL OBJECTS IN MEMORY!
    }
}


void Postprocess::produceSVMassPerFlavourPlots(const std::string& inputFileName){
    std::string absolutePath = Form("%s/all/%s",m_inputFilesPath.c_str(),inputFileName.c_str());
    // STEP 1: Open the input file
    TFile* file = TFile::Open(absolutePath.c_str(),"READ");
    if(!file){
        std::cerr << "Error: could not open the file " << inputFileName << std::endl;
        return;
    }

    for (auto recoAlgo : {"KLF","HyPER"}){
        std::string recoAlgorithm = recoAlgo;
        // STEP 2: Define the relevant histograms to extract.
        std::string bottomRegion1 = Form("NOSYS/Electron_basic_final_%s_B_", recoAlgorithm.c_str());
        std::string charmLightRegion1 = Form("NOSYS/Muon_basic_final_%s_B_", recoAlgorithm.c_str());
        std::string bottomRegion2 = Form("jet_bLep_%s_SV_mass_Electron_basic_final_%s_B_", recoAlgorithm.c_str(), recoAlgorithm.c_str());
        std::string charmLightRegion2 = Form("average_SV_mass_Wjets_%s_Muon_basic_final_%s_B_", recoAlgorithm.c_str(), recoAlgorithm.c_str());
        std::string bottomRegion2Eta = Form("jet_bLep_%s_eta_Electron_basic_final_%s_B_", recoAlgorithm.c_str(), recoAlgorithm.c_str());
        std::vector<std::string> bRegFlavours{"l","c","b"};
        std::vector<std::string> clRegFlavours{"ll","lc","cl","cc","lb","bl","cb","bc","bb"};

        std::map<std::string, int> colourMap = {
            {"l", 46},
            {"c", 38},
            {"b", 41},
        };

        std::map<std::string, int> styleMap = {
            {"ll", kSolid},
            {"lc", kDashed},
            {"cl", kDotted},
            {"cc", kSolid},
            {"lb", 5},
            {"bl", 4},
            {"cb", kDotted},
            {"bc", kDashed},
            {"bb", kSolid},
        };



        // STEP 3a: Do b-enhanced region
        TCanvas* canvas = new TCanvas("canvas", "canvas", 800, 600);
        auto legendZero = new TLegend(0.73,0.65,0.90,0.90,"Flavours");
        for (const auto& flavour : bRegFlavours){
            std::string histogramName = bottomRegion1 + flavour + "/" + bottomRegion2 + flavour;
            TH1D* histogram = dynamic_cast<TH1D*>(file->Get(histogramName.c_str()));
            if(!histogram){
                std::cerr << "Error: could not retrieve the histogram " << histogramName << " from the file " << absolutePath << std::endl;
                return;
            }
            // Normalise the histogram
            {
                const double integral = histogram->Integral(0, -1);
                if (std::isfinite(integral) && integral != 0.0)
                    histogram->Scale(1.0 / integral);
            }
            histogram->Draw("hist same");
            histogram->SetDirectory(nullptr);
            histogram->SetName(flavour.c_str());

            //Set style
            gPad->SetLogy();
            histogram->SetLineWidth(3);
            if(flavour == "l"){
                legendZero->AddEntry(histogram,"light");
            } else {
                legendZero->AddEntry(histogram,flavour.c_str());
            }
            
            histogram->GetXaxis()->SetTitle("SV mass bLep jet [MeV]");
            histogram->GetYaxis()->SetTitle("Density");
            // Set colour
            if (flavour.find("b")!=std::string::npos) histogram->SetLineColor(colourMap["b"]);
            else if(flavour.find("c")!=std::string::npos) histogram->SetLineColor(colourMap["c"]);
            else histogram->SetLineColor(colourMap["l"]);
            gStyle->SetOptStat(0);
        }
        legendZero->SetTextSize(0.06);
        legendZero->Draw();
        canvas->SaveAs(Form("bEnhancedRegion_%s.png", recoAlgorithm.c_str()));
        delete legendZero;

        // STEP 3a secret plot: Draw eta for different flavours
        TCanvas* canvas2 = new TCanvas("canvas2", "canvas2", 800, 600);
        auto legendZero2 = new TLegend(0.73,0.65,0.90,0.90,"Flavours");
        for (const auto& flavour : bRegFlavours){
            std::string histogramName = bottomRegion1 + flavour + "/" + bottomRegion2Eta + flavour;
            TH1D* histogram = dynamic_cast<TH1D*>(file->Get(histogramName.c_str()));
            if(!histogram){
                std::cerr << "Error: could not retrieve the histogram " << histogramName << " from the file " << absolutePath << std::endl;
                return;
            }
            // Normalise the histogram
            histogram->Scale(1.0/histogram->Integral(0,-1));
            histogram->Draw("hist same");
            histogram->SetDirectory(nullptr);
            histogram->SetName(flavour.c_str());

            //Set style
            gPad->SetLogy();
            histogram->SetLineWidth(3);
            if(flavour == "l"){
                legendZero2->AddEntry(histogram,"light");
            } else {
                legendZero2->AddEntry(histogram,flavour.c_str());
            }
            
            histogram->GetXaxis()->SetTitle("SV mass bLep jet [MeV]");
            histogram->GetYaxis()->SetTitle("Density");
            // Set colour
            if (flavour.find("b")!=std::string::npos) histogram->SetLineColor(colourMap["b"]);
            else if(flavour.find("c")!=std::string::npos) histogram->SetLineColor(colourMap["c"]);
            else histogram->SetLineColor(colourMap["l"]);
            gStyle->SetOptStat(0);
        }
        legendZero2->SetTextSize(0.06);
        legendZero2->Draw();
        canvas2->SaveAs(Form("bEnhancedRegionEta_%s.png", recoAlgorithm.c_str()));
        delete legendZero2;

        // STEP 3b: Do blc-enhanced region
        delete canvas;
        canvas = new TCanvas("canvas", "canvas", 800, 600);
        std::vector<double> rebining{-1000, 0, 500, 1000, 1500, 2000, 3000, 4000, 10000, 10500, 11000, 11500, 12000, 13000, 14000, 20000, 20500, 21000, 21500, 22000, 23000, 24000, 30000};
        for (const auto& flavour : clRegFlavours){
            std::string histogramName = charmLightRegion1 + flavour + "/" + charmLightRegion2 + flavour;
            TH1D* histogram = dynamic_cast<TH1D*>(file->Get(histogramName.c_str()));
            if(!histogram){
                std::cerr << "Error: could not retrieve the histogram " << histogramName << " from the file " << absolutePath << std::endl;
                return;
            }
            // Normalise the histogram
            histogram = static_cast<TH1D*>(histogram->Rebin(rebining.size()-1,"",rebining.data()));
            histogram->Scale(1.0, "width");
            {
                const double integral = histogram->Integral(0, -1);
                if (std::isfinite(integral) && integral != 0.0)
                    histogram->Scale(1.0 / integral);
            }
            histogram->Draw("hist same");
            histogram->SetDirectory(nullptr);

            //Set style
            gPad->SetLogy();
            histogram->SetTitle(flavour.c_str());
            histogram->SetName(flavour.c_str());
            histogram->SetLineWidth(3);
            // Set colour
            if (flavour.find("b")!=std::string::npos) histogram->SetLineColor(colourMap["b"]);
            else if(flavour.find("c")!=std::string::npos) histogram->SetLineColor(colourMap["c"]);
            else histogram->SetLineColor(colourMap["l"]);
            // Set style
            histogram->SetLineStyle(styleMap[flavour]);
            gStyle->SetOptStat(0);
        }
        canvas->BuildLegend();
        TH1* refHistogram = static_cast<TH1*>(gPad->FindObject("ll"));
        refHistogram->GetYaxis()->SetRangeUser(1e-7,1);
        refHistogram->GetXaxis()->SetRangeUser(refHistogram->GetXaxis()->GetXmin(),6000);
        canvas->SaveAs(Form("lcEnhancedRegion_%s.png", recoAlgorithm.c_str()));

        refHistogram->GetYaxis()->SetRangeUser(1e-5,1);
        refHistogram->GetXaxis()->SetRangeUser(10000,16000);
        canvas->SaveAs(Form("lcEnhancedRegion1_%s.png", recoAlgorithm.c_str()));

        refHistogram->GetYaxis()->SetRangeUser(1e-5,1);
        refHistogram->GetXaxis()->SetRangeUser(20000,26000);
        canvas->SaveAs(Form("lcEnhancedRegion2_%s.png", recoAlgorithm.c_str()));

        // Step 4: Produce histograms for the lc enhanced region with the flavours combined
        delete canvas;
        canvas = new TCanvas("canvas", "canvas", 800, 600);
        TH1D* bFlavourHistogram = new TH1D("bFlavourHistograms", "bFlavourHistograms", rebining.size()-1, rebining.data());
        TH1D* cFlavourHistogram = new TH1D("cFlavourHistograms", "cFlavourHistograms", rebining.size()-1, rebining.data());
        TH1D* lFlavourHistogram = new TH1D("lFlavourHistograms", "lFlavourHistograms", rebining.size()-1, rebining.data());

        std::vector<TH1D*> flavourHistograms{bFlavourHistogram,cFlavourHistogram,lFlavourHistogram};

        for (const auto& flavour : clRegFlavours){
            std::string histogramName = charmLightRegion1 + flavour + "/" + charmLightRegion2 + flavour;
            TH1D* histogram = dynamic_cast<TH1D*>(file->Get(histogramName.c_str()));
            if(!histogram){
                std::cerr << "Error: could not retrieve the histogram " << histogramName << " from the file " << absolutePath << std::endl;
                return;
            }
            // Normalise the histogram
            histogram = static_cast<TH1D*>(histogram->Rebin(rebining.size()-1,"",rebining.data()));
            histogram->Scale(1.0, "width");
            {
                const double integral = histogram->Integral(0, -1);
                if (std::isfinite(integral) && integral != 0.0)
                    histogram->Scale(1.0 / integral);
            }
            histogram->SetDirectory(nullptr);

            if (flavour.find("b")!=std::string::npos) bFlavourHistogram->Add(histogram);
            else if(flavour.find("c")!=std::string::npos) cFlavourHistogram->Add(histogram);
            else lFlavourHistogram->Add(histogram);
        }

        bFlavourHistogram->SetLineColor(colourMap["b"]);
        cFlavourHistogram->SetLineColor(colourMap["c"]);
        lFlavourHistogram->SetLineColor(colourMap["l"]);
        for (const auto& histogram : flavourHistograms){
            const double integral = histogram->Integral(0, -1);
            if (std::isfinite(integral) && integral != 0.0)
                histogram->Scale(1.0 / integral);
            histogram->Draw("hist same");
            //Set style
            gPad->SetLogy();
            histogram->SetLineWidth(3);
            gStyle->SetOptStat(0);
        }
        canvas->BuildLegend();
        refHistogram = static_cast<TH1*>(gPad->FindObject("bFlavourHistograms"));
        refHistogram->GetYaxis()->SetRangeUser(1e-7,1);
        refHistogram->GetXaxis()->SetRangeUser(refHistogram->GetXaxis()->GetXmin(),6000);
        canvas->SaveAs(Form("lcEnhancedRegionCombined_%s.png", recoAlgorithm.c_str()));

        refHistogram->GetYaxis()->SetRangeUser(1e-5,1);
        refHistogram->GetXaxis()->SetRangeUser(10000,16000);
        canvas->SaveAs(Form("lcEnhancedRegionCombined1_%s.png", recoAlgorithm.c_str()));

        refHistogram->GetYaxis()->SetRangeUser(1e-5,1);
        refHistogram->GetXaxis()->SetRangeUser(20000,26000);
        canvas->SaveAs(Form("lcEnhancedRegionCombined2_%s.png", recoAlgorithm.c_str()));
    }
    file->Close();
}

// void Postprocess::produceSVMassPerFlavourPlotsZll(const std::string& inputFileName){
//     std::string absolutePath =
//         Form("%s/all/%s", m_inputFilesPath.c_str(), inputFileName.c_str());

//     TFile* file = TFile::Open(absolutePath.c_str(), "READ");
//     if (!file) {
//         std::cerr << "Error: could not open the file " << inputFileName << std::endl;
//         return;
//     }

//     const std::string regionBase = "NOSYS/Zll_basic_final_";
//     const std::string histBase   = "jet1_SV_mass_Zll_basic_final_";
//     const std::vector<std::string> flavours{"l","c","b"};

//     std::map<std::string, int> colourMap{
//         {"l", 46},
//         {"c", 38},
//         {"b", 41}
//     };

//     TCanvas* canvas = new TCanvas("canvas", "canvas", 800, 600);
//     TLegend* legend = new TLegend(0.73, 0.65, 0.90, 0.90, "Flavours");

//     for (const auto& flavour : flavours) {

//         std::string fullPath =
//             regionBase + flavour + "/" + histBase + flavour;

//         TH1D* histogram =
//             dynamic_cast<TH1D*>(file->Get(fullPath.c_str()));

//         if (!histogram) {
//             std::cerr << "Warning: missing histogram "
//                       << fullPath << std::endl;
//             continue;
//         }

//         double integral = histogram->Integral(0, -1);
//         if (integral > 0)
//             histogram->Scale(1.0 / integral);

//         histogram->SetDirectory(nullptr);
//         histogram->SetLineWidth(3);
//         histogram->SetLineColor(colourMap[flavour]);
//         histogram->SetName(flavour.c_str());

//         histogram->GetXaxis()->SetTitle("SV mass jet1 [MeV]");
//         histogram->GetYaxis()->SetTitle("Density");

//         histogram->Draw("hist same");

//         legend->AddEntry(
//             histogram,
//             (flavour == "l" ? "light" : flavour.c_str()),
//             "l"
//         );
//     }

//     gPad->SetLogy();
//     gStyle->SetOptStat(0);

//     legend->SetTextSize(0.06);
//     legend->Draw();

//     canvas->SaveAs("ZllEnhancedRegion.png");

//     delete legend;
//     delete canvas;
//     file->Close();
// }
void Postprocess::producePerFlavourPlotsZll(
    const std::string& inputFileName,
    const std::string& histBase,
    const std::string& xAxisTitle,
    const std::string& outputName,
    int rebinFactor,
    double ratioYMin,
    double ratioYMax)
{
    std::string absolutePath =
        Form("%s/all/%s", m_inputFilesPath.c_str(), inputFileName.c_str());

    TFile* file = TFile::Open(absolutePath.c_str(), "READ");
    if (!file) {
        std::cerr << "Error: could not open the file " << inputFileName << std::endl;
        return;
    }

    const std::string regionBase = "NOSYS/Zll_basic_final_";
    const std::vector<std::string> flavours{"l","c","b"};

    std::map<std::string, int> colourMap{
        {"l", 46},  // light
        {"c", 38},  // charm
        {"b", 41}   // bottom
    };

    // Create canvas with two pads (main + ratio)
    TCanvas* canvas = new TCanvas("canvas", "canvas", 800, 800);
    
    // Main pad (top ~68%)
    TPad* pad1 = new TPad("pad1", "pad1", 0, 0.32, 1, 1.0);
    pad1->SetBottomMargin(0.01);
    pad1->SetLeftMargin(0.12);
    pad1->SetLogy();
    pad1->Draw();
    
    // Ratio pad (bottom ~32%)
    TPad* pad2 = new TPad("pad2", "pad2", 0, 0.0, 1, 0.32);
    pad2->SetTopMargin(0.01);
    pad2->SetBottomMargin(0.30);
    pad2->SetLeftMargin(0.12);
    pad2->Draw();
    
    TLegend* legend = new TLegend(0.73, 0.65, 0.90, 0.90, "Flavours");

    std::map<std::string, TH1D*> histMap;
    TH1D* lightHist = nullptr;

    auto normaliseShape = [&](TH1D* histogram){
        if (!histogram) return;
        if (rebinFactor > 1) {
            histogram->Scale(1.0, "width");
        }
        const double integral = histogram->Integral(0, -1);
        if (std::isfinite(integral) && integral != 0.0) {
            histogram->Scale(1.0 / integral);
        }
    };

    // First pass: load, optionally rebin, and normalize all histograms
    for (const auto& flavour : flavours) {
        std::string fullPath = regionBase + flavour + "/" + histBase + flavour;
        TH1D* histogram = dynamic_cast<TH1D*>(file->Get(fullPath.c_str()));

        if (!histogram) {
            std::cerr << "Warning: missing histogram " << fullPath << std::endl;
            continue;
        }

        // === Optional rebinning ===
        if (rebinFactor > 1) {
            histogram = (TH1D*)histogram->Rebin(rebinFactor, 
                                                Form("%s_rebin", histogram->GetName()), 
                                                nullptr);
        }

        normaliseShape(histogram);

        histogram->SetDirectory(nullptr);
        histogram->SetLineWidth(3);
        histogram->SetLineColor(colourMap[flavour]);
        
        histMap[flavour] = histogram;
        
        if (flavour == "l")
            lightHist = (TH1D*)histogram->Clone("light_reference");
    }

    if (!lightHist) {
        std::cerr << "Error: light flavour histogram not found, cannot compute ratios" << std::endl;
        delete canvas;
        file->Close();
        delete file;
        return;
    }

    // === Draw main distributions ===
    pad1->cd();
    bool first = true;
    for (const auto& flavour : flavours) {
        if (!histMap.count(flavour)) continue;
        
        TH1D* h = histMap[flavour];
        
        // Hide x-axis labels on top plot (only show on ratio panel)
        h->GetXaxis()->SetLabelSize(0);
        h->GetXaxis()->SetTitle("");
        
        h->GetYaxis()->SetTitle("Density");
        h->GetYaxis()->SetTitleSize(0.05);
        h->GetYaxis()->SetTitleOffset(1.0);
        h->GetYaxis()->SetLabelSize(0.04);
        
        if (first) {
            h->Draw("hist");
            first = false;
        } else {
            h->Draw("hist same");
        }

        legend->AddEntry(h, (flavour == "l" ? "light" : flavour.c_str()), "l");
    }

    gStyle->SetOptStat(0);
    legend->SetTextSize(0.06);
    legend->Draw();

    // === Draw ratio panel (c/light and b/light only) ===
    pad2->cd();
    first = true;
    for (const auto& flavour : flavours) {
        if (flavour == "l") continue;
        if (!histMap.count(flavour)) continue;
        
        TH1D* h = histMap[flavour];
        TH1D* ratio = (TH1D*)h->Clone(Form("ratio_%s", flavour.c_str()));
        ratio->Divide(lightHist);
        
        // Remove any inherited histogram title from ratio panel
        ratio->SetTitle("");
        
        ratio->SetLineColor(colourMap[flavour]);
        ratio->SetLineWidth(3);
        ratio->SetMarkerStyle(20);
        ratio->SetMarkerSize(1.0);
        ratio->SetMarkerColor(colourMap[flavour]);
        
        // X-axis: labeled only on bottom panel
        ratio->GetXaxis()->SetTitle(xAxisTitle.c_str());
        ratio->GetXaxis()->SetTitleSize(0.12);
        ratio->GetXaxis()->SetTitleOffset(1.0);
        ratio->GetXaxis()->SetLabelSize(0.10);
        
        // Y-axis: proper label and range
        ratio->GetYaxis()->SetTitle("Ratio to light");
        ratio->GetYaxis()->SetTitleSize(0.10);
        ratio->GetYaxis()->SetTitleOffset(1.3);
        ratio->GetYaxis()->SetLabelSize(0.08);
        ratio->GetYaxis()->SetNdivisions(505);
        ratio->GetYaxis()->SetRangeUser(ratioYMin, ratioYMax);
        
        if (first) {
            ratio->Draw("E1");
            first = false;
        } else {
            ratio->Draw("E1 same");
        }
    }

    // Reference line at y=1
    TLine* line = new TLine(lightHist->GetXaxis()->GetXmin(), 1.0, 
                            lightHist->GetXaxis()->GetXmax(), 1.0);
    line->SetLineStyle(2);
    line->SetLineColor(kBlack);
    line->SetLineWidth(1);
    line->Draw();

    // Save output
    canvas->cd();
    canvas->SaveAs(outputName.c_str());

    // Cleanup
    delete legend;
    delete line;
    delete lightHist;
    for (auto& [flav, hist] : histMap) delete hist;
    delete canvas;
    file->Close();
    delete file;
}

void Postprocess::producePerFlavourPlots(
    const std::string& inputFileName,
    const std::string& regionName,
    const std::string& variableName,
    const std::string& xAxisTitle,
    const std::string& outputName,
    int rebinFactor,
    double ratioYMin,
    double ratioYMax,
    const std::vector<double>& customBins,
    const std::vector<std::string>& customFlavours,
    const std::string& customReferenceFlavour)
{
    std::string absolutePath = inputFileName;
    if (inputFileName.empty() || inputFileName[0] != '/') {
        absolutePath = Form("%s/all/%s", m_inputFilesPath.c_str(), inputFileName.c_str());
    }

    TFile* file = TFile::Open(absolutePath.c_str(), "READ");
    if (!file) {
        std::cerr << "Error: could not open the file " << absolutePath << std::endl;
        return;
    }

    const bool isMuonRegion = (regionName.find("Muon") != std::string::npos);
    const bool hasCustomFlavours = !customFlavours.empty();
    std::vector<std::string> flavours;
    std::string referenceFlavour;
    if (hasCustomFlavours) {
        flavours = customFlavours;
        referenceFlavour = customReferenceFlavour.empty() ? customFlavours.front() : customReferenceFlavour;
    } else {
        flavours = isMuonRegion
            ? std::vector<std::string>{"ll","lc","cl","cc","lb","bl","cb","bc","bb"}
            : std::vector<std::string>{"l","c","b"};
        referenceFlavour = isMuonRegion ? "ll" : "l";
    }
    std::map<std::string, int> colourMap{
        {"l", 46},
        {"c", 38},
        {"b", 41}
    };
    std::map<std::string, int> muonColourMap{
        {"ll", kAzure+2},
        {"lc", kOrange+7},
        {"cl", kMagenta+1},
        {"cc", kTeal+3},
        {"lb", kRed+1},
        {"bl", kBlue+1},
        {"cb", kViolet+1},
        {"bc", kGreen+2},
        {"bb", kGray+2},
        {"W1l", 46},
        {"W1c", 38},
        {"W1b", 41},
        {"W2l", 46},
        {"W2c", 38},
        {"W2b", 41}
    };
    std::map<std::string, int> muonStyleMap{
        {"ll", kSolid},
        {"lc", kDashed},
        {"cl", kDotted},
        {"cc", 7},
        {"lb", 5},
        {"bl", 6},
        {"cb", 3},
        {"bc", 4},
        {"bb", kSolid},
        {"W1l", kSolid},
        {"W1c", kDashed},
        {"W1b", kDotted},
        {"W2l", kSolid},
        {"W2c", kDashed},
        {"W2b", kDotted}
    };

    TCanvas* canvas = new TCanvas("canvas", "canvas", 800, 800);

    TPad* pad1 = new TPad("pad1", "pad1", 0, 0.32, 1, 1.0);
    pad1->SetBottomMargin(0.01);
    pad1->SetLeftMargin(0.12);
    pad1->SetLogy();
    pad1->Draw();

    TPad* pad2 = new TPad("pad2", "pad2", 0, 0.0, 1, 0.32);
    pad2->SetTopMargin(0.01);
    pad2->SetBottomMargin(0.30);
    pad2->SetLeftMargin(0.12);
    pad2->SetGridy();
    pad2->Draw();

    TLegend* legend = new TLegend(0.73, 0.65, 0.90, 0.90, "Flavours");
    if (isMuonRegion) {
        legend->SetNColumns(3);
        legend->SetBorderSize(0);
        legend->SetFillStyle(0);
    }

    std::map<std::string, TH1D*> histMap;
    TH1D* lightHist = nullptr;
    const bool hasCustomBins = customBins.size() > 1;
    const bool isMSVVariable = (variableName.find("mSV") != std::string::npos ||
                                variableName.find("SV_mass") != std::string::npos);
    const double msvDisplayXMin = -250.0;

    auto normaliseShape = [&](TH1D* histogram){
        if (!histogram) return;
        if (hasCustomBins || rebinFactor > 1) {
            histogram->Scale(1.0, "width");
        }
        const double integral = histogram->Integral(0, -1);
        if (std::isfinite(integral) && integral != 0.0) {
            histogram->Scale(1.0 / integral);
        }
    };

    if (hasCustomBins) {
        for (std::size_t i = 1; i < customBins.size(); ++i) {
            if (customBins[i] <= customBins[i - 1]) {
                std::cerr << "Error: custom bins must be strictly increasing for "
                          << variableName << " in region " << regionName << std::endl;
                delete legend;
                delete canvas;
                file->Close();
                delete file;
                return;
            }
        }
    }

    auto rebinToCustomBins = [&](const TH1D* source, const std::string& name) -> TH1D* {
        TH1D* rebinned = new TH1D(name.c_str(), source->GetTitle(),
                                  customBins.size() - 1, customBins.data());
        rebinned->Sumw2();
        rebinned->GetXaxis()->SetTitle(source->GetXaxis()->GetTitle());
        rebinned->GetYaxis()->SetTitle(source->GetYaxis()->GetTitle());

        rebinned->SetBinContent(0, source->GetBinContent(0));
        rebinned->SetBinError(0, source->GetBinError(0));
        rebinned->SetBinContent(rebinned->GetNbinsX() + 1,
                                source->GetBinContent(source->GetNbinsX() + 1));
        rebinned->SetBinError(rebinned->GetNbinsX() + 1,
                              source->GetBinError(source->GetNbinsX() + 1));

        for (int bin = 1; bin <= source->GetNbinsX(); ++bin) {
            const int targetBin = rebinned->FindBin(source->GetBinCenter(bin));
            if (targetBin < 1 || targetBin > rebinned->GetNbinsX()) continue;

            const double content = rebinned->GetBinContent(targetBin) + source->GetBinContent(bin);
            const double error2 = std::pow(rebinned->GetBinError(targetBin), 2) +
                                  std::pow(source->GetBinError(bin), 2);
            rebinned->SetBinContent(targetBin, content);
            rebinned->SetBinError(targetBin, std::sqrt(error2));
        }

        return rebinned;
    };

    auto resolveColour = [&](const std::string& flavour) -> int {
        if (isMuonRegion) {
            auto it = muonColourMap.find(flavour);
            if (it != muonColourMap.end()) return it->second;
        } else {
            auto it = colourMap.find(flavour);
            if (it != colourMap.end()) return it->second;
        }
        if (!flavour.empty()) {
            const char suffix = flavour.back();
            std::string key(1, suffix);
            auto it = colourMap.find(key);
            if (it != colourMap.end()) return it->second;
        }
        return static_cast<int>(kBlack);
    };

    auto resolveStyle = [&](const std::string& flavour) -> int {
        if (isMuonRegion) {
            auto it = muonStyleMap.find(flavour);
            if (it != muonStyleMap.end()) return it->second;
        }
        return static_cast<int>(kSolid);
    };

    for (const auto& flavour : flavours) {
        const std::string flavourRegion = regionName + "_" + flavour;
        const std::string fullPath = m_systematicName + flavourRegion + "/" + variableName + "_" + flavourRegion;
        TH1D* histogram = dynamic_cast<TH1D*>(file->Get(fullPath.c_str()));

        if (!histogram) {
            std::cerr << "Warning: missing histogram " << fullPath << std::endl;
            continue;
        }

        if (hasCustomBins) {
            histogram = rebinToCustomBins(histogram, Form("%s_rebin", histogram->GetName()));
        } else if (rebinFactor > 1) {
            histogram = dynamic_cast<TH1D*>(histogram->Rebin(rebinFactor,
                                                             Form("%s_rebin", histogram->GetName()),
                                                             nullptr));
        } else {
            histogram = dynamic_cast<TH1D*>(histogram->Clone(Form("%s_clone", histogram->GetName())));
        }

        if (!histogram) continue;

        normaliseShape(histogram);

        histogram->SetDirectory(nullptr);
        histogram->SetLineWidth(3);
        histogram->SetLineColor(resolveColour(flavour));
        histogram->SetLineStyle(resolveStyle(flavour));
        histMap[flavour] = histogram;

        if (flavour == referenceFlavour) {
            lightHist = dynamic_cast<TH1D*>(histogram->Clone("light_reference"));
        }
    }

    if (!lightHist) {
        std::cerr << "Error: reference flavour histogram not found for region "
                  << regionName << " (" << referenceFlavour << ")" << std::endl;
        delete legend;
        delete canvas;
        file->Close();
        delete file;
        return;
    }

    pad1->cd();
    bool first = true;
    for (const auto& flavour : flavours) {
        if (!histMap.count(flavour)) continue;

        TH1D* h = histMap[flavour];
        if (isMSVVariable) {
            h->GetXaxis()->SetRangeUser(msvDisplayXMin, h->GetXaxis()->GetXmax());
        }
        h->GetXaxis()->SetLabelSize(0);
        h->GetXaxis()->SetTitle("");
        h->GetYaxis()->SetTitle("Density");
        h->GetYaxis()->SetTitleSize(0.05);
        h->GetYaxis()->SetTitleOffset(1.0);
        h->GetYaxis()->SetLabelSize(0.04);

        if (first) {
            h->Draw("hist");
            first = false;
        } else {
            h->Draw("hist same");
        }

        const char* legendLabel = (isMuonRegion || flavour != "l") ? flavour.c_str() : "light";
        legend->AddEntry(h, legendLabel, "l");
    }

    gStyle->SetOptStat(0);
    legend->SetTextSize(0.06);
    legend->Draw();

    pad2->cd();
    first = true;
    for (const auto& flavour : flavours) {
        if (flavour == referenceFlavour) continue;
        if (!histMap.count(flavour)) continue;

        TH1D* h = histMap[flavour];
        TH1D* ratio = dynamic_cast<TH1D*>(h->Clone(Form("ratio_%s", flavour.c_str())));
        if (!ratio) continue;
        ratio->Divide(lightHist);
        ratio->SetTitle("");
        ratio->SetLineColor(resolveColour(flavour));
        ratio->SetLineStyle(resolveStyle(flavour));
        ratio->SetLineWidth(4);
        ratio->SetMarkerSize(0.0);
        ratio->SetFillStyle(0);
        if (isMSVVariable) {
            ratio->GetXaxis()->SetRangeUser(msvDisplayXMin, ratio->GetXaxis()->GetXmax());
        }

        ratio->GetXaxis()->SetTitle(xAxisTitle.c_str());
        ratio->GetXaxis()->SetTitleSize(0.12);
        ratio->GetXaxis()->SetTitleOffset(1.0);
        ratio->GetXaxis()->SetLabelSize(0.10);
        std::string ratioLabel = "Ratio to light";
        if (isMuonRegion) {
            ratioLabel = hasCustomFlavours ? ("Ratio to " + referenceFlavour) : "Ratio to ll";
        }
        ratio->GetYaxis()->SetTitle(ratioLabel.c_str());
        ratio->GetYaxis()->SetTitleSize(0.10);
        ratio->GetYaxis()->SetTitleOffset(1.3);
        ratio->GetYaxis()->SetLabelSize(0.08);
        ratio->GetYaxis()->SetNdivisions(505);
        ratio->GetYaxis()->SetRangeUser(ratioYMin, ratioYMax);

        if (first) {
            ratio->Draw("hist");
            first = false;
        } else {
            ratio->Draw("hist same");
        }
    }

    const double ratioLineXMin = isMSVVariable ? msvDisplayXMin : lightHist->GetXaxis()->GetXmin();
    TLine* line = new TLine(ratioLineXMin, 1.0,
                            lightHist->GetXaxis()->GetXmax(), 1.0);
    line->SetLineStyle(2);
    line->SetLineColor(kBlack);
    line->SetLineWidth(1);
    line->Draw();

    canvas->cd();
    canvas->SaveAs(outputName.c_str());

    delete legend;
    delete line;
    delete lightHist;
    for (auto& [flav, hist] : histMap) delete hist;
    delete canvas;
    file->Close();
    delete file;
}

// Improved muon-region all-9 overlay with better layout and styling
void Postprocess::producePerFlavourPlotsImprovedMuon(
    const std::string& inputFileName,
    const std::string& regionName,
    const std::string& variableName,
    const std::string& xAxisTitle,
    const std::string& outputName,
    int rebinFactor,
    double ratioYMin,
    double ratioYMax,
    const std::vector<double>& customBins)
{
    const bool isMuonRegion = (regionName.find("Muon") != std::string::npos);
    if (!isMuonRegion) {
        std::cerr << "Warning: producePerFlavourPlotsImprovedMuon called for non-muon region "
                  << regionName << ", skipping" << std::endl;
        return;
    }

    std::string absolutePath = inputFileName;
    if (inputFileName.empty() || inputFileName[0] != '/') {
        absolutePath = Form("%s/all/%s", m_inputFilesPath.c_str(), inputFileName.c_str());
    }

    TFile* file = TFile::Open(absolutePath.c_str(), "READ");
    if (!file) {
        std::cerr << "Error: could not open the file " << absolutePath << std::endl;
        return;
    }

    const std::vector<std::string> flavours{"ll","lc","cl","cc","lb","bl","cb","bc","bb"};
    const std::string referenceFlavour = "ll";
    const bool isMSVVariable = (variableName.find("mSV") != std::string::npos || 
                                variableName.find("SV_mass") != std::string::npos);
    const double msvDisplayXMin = -250.0;

    std::map<std::string, int> muonColourMap{
        {"ll", kBlack},        // Reference: black
        {"lc", kOrange},       // light-charm: orange
        {"cl", kOrange-3},     // charm-light: orange darker
        {"cc", kAzure+2},      // charm-charm: azure
        {"lb", kRed},          // light-bottom: red
        {"bl", kRed-3},        // bottom-light: red darker
        {"cb", kMagenta},      // charm-bottom: magenta
        {"bc", kGreen+2},      // bottom-charm: green
        {"bb", kGray+1}        // bottom-bottom: grey
    };
    std::map<std::string, int> muonStyleMap{
        {"ll", kSolid},        // Reference: solid (thicker later)
        {"lc", kDashed},
        {"cl", kDotted},
        {"cc", 7},
        {"lb", 5},
        {"bl", 6},
        {"cb", 3},
        {"bc", 4},
        {"bb", 10}
    };

    auto makeVariantOutputName = [](const std::string& name, const std::string& suffix){
        const std::size_t slashPos = name.find_last_of("/\\");
        const std::size_t dotPos = name.find_last_of('.');
        if (dotPos == std::string::npos ||
            (slashPos != std::string::npos && dotPos < slashPos)) {
            return name + suffix + ".pdf";
        }
        return name.substr(0, dotPos) + suffix + name.substr(dotPos);
    };

    // Leave a right-side margin for the legend so it does not cover the data.
    TCanvas* canvas = new TCanvas("canvas_improved", "Improved Muon Overlay", 1300, 900);

    TPad* pad1 = new TPad("pad1", "pad1", 0, 0.32, 1, 1.0);
    pad1->SetBottomMargin(0.02);
    pad1->SetLeftMargin(0.12);
    pad1->SetRightMargin(0.25);
    if (isMSVVariable) pad1->SetLogy();  // Log scale only for mSV
    pad1->Draw();

    TPad* pad2 = new TPad("pad2", "pad2", 0, 0.0, 1, 0.32);
    pad2->SetTopMargin(0.02);
    pad2->SetBottomMargin(0.25);
    pad2->SetLeftMargin(0.12);
    pad2->SetRightMargin(0.25);
    pad2->SetGridy();
    pad2->Draw();

    TLegend* legend = new TLegend(0.77, 0.62, 0.99, 0.94, "Flavours");
    legend->SetNColumns(3);
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);

    std::map<std::string, TH1D*> histMap;
    TH1D* llHist = nullptr;
    const bool hasCustomBins = customBins.size() > 1;

    auto normaliseShape = [&](TH1D* histogram){
        if (!histogram) return;
        if (hasCustomBins || rebinFactor > 1) {
            histogram->Scale(1.0, "width");
        }
        const double integral = histogram->Integral(0, -1);
        if (std::isfinite(integral) && integral != 0.0) {
            histogram->Scale(1.0 / integral);
        }
    };

    if (hasCustomBins) {
        for (std::size_t i = 1; i < customBins.size(); ++i) {
            if (customBins[i] <= customBins[i - 1]) {
                std::cerr << "Error: custom bins must be strictly increasing for "
                          << variableName << " in region " << regionName << std::endl;
                delete legend;
                delete canvas;
                file->Close();
                delete file;
                return;
            }
        }
    }

    auto rebinToCustomBins = [&](const TH1D* source, const std::string& name) -> TH1D* {
        TH1D* rebinned = new TH1D(name.c_str(), source->GetTitle(),
                                  customBins.size() - 1, customBins.data());
        rebinned->Sumw2();
        rebinned->GetXaxis()->SetTitle(source->GetXaxis()->GetTitle());
        rebinned->GetYaxis()->SetTitle(source->GetYaxis()->GetTitle());

        rebinned->SetBinContent(0, source->GetBinContent(0));
        rebinned->SetBinError(0, source->GetBinError(0));
        rebinned->SetBinContent(rebinned->GetNbinsX() + 1,
                                source->GetBinContent(source->GetNbinsX() + 1));
        rebinned->SetBinError(rebinned->GetNbinsX() + 1,
                              source->GetBinError(source->GetNbinsX() + 1));

        for (int bin = 1; bin <= source->GetNbinsX(); ++bin) {
            const int targetBin = rebinned->FindBin(source->GetBinCenter(bin));
            if (targetBin < 1 || targetBin > rebinned->GetNbinsX()) continue;

            const double content = rebinned->GetBinContent(targetBin) + source->GetBinContent(bin);
            const double error2 = std::pow(rebinned->GetBinError(targetBin), 2) +
                                  std::pow(source->GetBinError(bin), 2);
            rebinned->SetBinContent(targetBin, content);
            rebinned->SetBinError(targetBin, std::sqrt(error2));
        }

        return rebinned;
    };

    // Load all 9 histograms with diagnostics
    std::cout << "\n[Improved Overlay] Loading histograms for " << variableName << " in " << regionName << std::endl;
    
    for (const auto& flavour : flavours) {
        const std::string flavourRegion = regionName + "_" + flavour;
        const std::string fullPath = m_systematicName + flavourRegion + "/" + variableName + "_" + flavourRegion;
        TH1D* histogram = dynamic_cast<TH1D*>(file->Get(fullPath.c_str()));

        if (!histogram) {
            std::cerr << "  [MISSING] " << flavour << " at " << fullPath << std::endl;
            continue;
        }

        std::cout << "  [FOUND] " << flavour << ": entries=" << histogram->GetEntries() 
                  << " integral=" << histogram->Integral(0, -1) << std::endl;

        if (hasCustomBins) {
            histogram = rebinToCustomBins(histogram, Form("%s_rebin", histogram->GetName()));
        } else if (rebinFactor > 1) {
            histogram = dynamic_cast<TH1D*>(histogram->Rebin(rebinFactor,
                                                             Form("%s_rebin", histogram->GetName()),
                                                             nullptr));
        } else {
            histogram = dynamic_cast<TH1D*>(histogram->Clone(Form("%s_clone", histogram->GetName())));
        }

        if (!histogram) continue;

        double integralBefore = histogram->Integral(0, -1);
        normaliseShape(histogram);
        double integralAfter = histogram->Integral(0, -1);

        std::cout << "    Normalized: before=" << integralBefore << " after=" << integralAfter << std::endl;

        histogram->SetDirectory(nullptr);
        // Reference is thicker, others thinner
        histogram->SetLineWidth(flavour == referenceFlavour ? 3 : 2);
        histogram->SetLineColor(muonColourMap[flavour]);
        histogram->SetLineStyle(muonStyleMap[flavour]);
        histogram->SetMarkerStyle(0);  // No markers
        
        histMap[flavour] = histogram;

        if (flavour == referenceFlavour) {
            llHist = dynamic_cast<TH1D*>(histogram->Clone("ll_reference"));
        }
    }

    if (!llHist) {
        std::cerr << "Error: ll flavour histogram not found" << std::endl;
        delete legend;
        delete canvas;
        file->Close();
        delete file;
        return;
    }

    // Draw main distributions
    pad1->cd();
    bool first = true;
    for (const auto& flavour : flavours) {
        if (!histMap.count(flavour)) continue;

        TH1D* h = histMap[flavour];
        if (isMSVVariable) {
            h->GetXaxis()->SetRangeUser(msvDisplayXMin, h->GetXaxis()->GetXmax());
        }
        h->GetXaxis()->SetLabelSize(0);
        h->GetXaxis()->SetTitle("");
        h->GetYaxis()->SetTitle(isMSVVariable ? "Shape-normalised density" : "Shape-normalised events");
        h->GetYaxis()->SetTitleSize(0.052);
        h->GetYaxis()->SetTitleOffset(1.05);
        h->GetYaxis()->SetLabelSize(0.05);

        if (first) {
            h->Draw("hist");
            first = false;
        } else {
            h->Draw("hist same");
        }

        legend->AddEntry(h, flavour.c_str(), "l");
    }

    gStyle->SetOptStat(0);
    legend->SetTextSize(0.033);
    legend->Draw();

    // Ratio panel showing each flavour vs ll
    pad2->cd();
    first = true;
    std::vector<std::string> ratioFlavours{"lc","cl","cc","lb","bl","cb","bc","bb"};
    const std::vector<int> ratioMarkerStyles{20, 21, 22, 23, 24, 25, 26, 32};
    int ratioIndex = 0;
    
    for (const auto& flavour : ratioFlavours) {
        if (!histMap.count(flavour)) continue;

        TH1D* h = histMap[flavour];
        TH1D* ratio = dynamic_cast<TH1D*>(h->Clone(Form("ratio_%s", flavour.c_str())));
        if (!ratio) continue;
        ratio->Divide(llHist);
        for (int bin = 0; bin <= ratio->GetNbinsX() + 1; ++bin) {
            ratio->SetBinError(bin, 0.0);
        }
        ratio->SetTitle("");
        ratio->SetLineColor(muonColourMap[flavour]);
        ratio->SetLineStyle(muonStyleMap[flavour]);
        ratio->SetLineWidth(1);
        ratio->SetMarkerColor(muonColourMap[flavour]);
        ratio->SetMarkerStyle(ratioMarkerStyles[ratioIndex % ratioMarkerStyles.size()]);
        ratio->SetMarkerSize(0.55);
        ratio->SetFillStyle(0);
        if (isMSVVariable) {
            ratio->GetXaxis()->SetRangeUser(msvDisplayXMin, ratio->GetXaxis()->GetXmax());
        }

        ratio->GetXaxis()->SetTitle(xAxisTitle.c_str());
        ratio->GetXaxis()->SetTitleSize(0.12);
        ratio->GetXaxis()->SetTitleOffset(1.0);
        ratio->GetXaxis()->SetLabelSize(0.10);
        ratio->GetYaxis()->SetTitle("Shape / ll");
        ratio->GetYaxis()->SetTitleSize(0.10);
        ratio->GetYaxis()->SetTitleOffset(0.95);
        ratio->GetYaxis()->SetLabelSize(0.10);
        ratio->GetYaxis()->SetNdivisions(505);
        ratio->GetYaxis()->SetRangeUser(ratioYMin, ratioYMax);

        if (first) {
            ratio->Draw("P");
            first = false;
        } else {
            ratio->Draw("P same");
        }
        ++ratioIndex;
    }

    const double ratioLineXMin = isMSVVariable ? msvDisplayXMin : llHist->GetXaxis()->GetXmin();
    TLine* line = new TLine(ratioLineXMin, 1.0,
                            llHist->GetXaxis()->GetXmax(), 1.0);
    line->SetLineStyle(2);
    line->SetLineColor(kBlack);
    line->SetLineWidth(1);
    line->Draw();

    canvas->cd();
    canvas->Update();
    canvas->SaveAs(outputName.c_str());

    const std::string groupedOutputName = makeVariantOutputName(outputName, "_grouped");
    TCanvas* groupedCanvas = new TCanvas("canvas_improved_grouped", "Grouped Muon Overlay", 1500, 650);
    groupedCanvas->Divide(3, 1, 0.01, 0.01);

    const std::vector<std::pair<std::string, std::vector<std::string>>> groups{
        {"no b: ll/lc/cl/cc", {"ll","lc","cl","cc"}},
        {"one b: lb/bl/cb/bc", {"lb","bl","cb","bc"}},
        {"bb vs ll", {"bb"}}
    };
    std::vector<TH1D*> groupedDrawn;
    std::vector<TLegend*> groupedLegends;
    std::vector<TLatex*> groupedLabels;

    for (std::size_t groupIndex = 0; groupIndex < groups.size(); ++groupIndex) {
        groupedCanvas->cd(static_cast<int>(groupIndex) + 1);
        gPad->SetLeftMargin(groupIndex == 0 ? 0.14 : 0.10);
        gPad->SetRightMargin(0.04);
        gPad->SetTopMargin(0.08);
        gPad->SetBottomMargin(0.15);
        gPad->SetGridy();
        if (isMSVVariable) gPad->SetLogy();

        std::vector<std::string> drawFlavours;
        if (std::find(groups[groupIndex].second.begin(),
                      groups[groupIndex].second.end(),
                      referenceFlavour) == groups[groupIndex].second.end()) {
            drawFlavours.push_back(referenceFlavour);
        }
        drawFlavours.insert(drawFlavours.end(),
                            groups[groupIndex].second.begin(),
                            groups[groupIndex].second.end());

        double yMin = 1e9;
        double yMax = -1e9;
        for (const auto& flavour : drawFlavours) {
            if (!histMap.count(flavour)) continue;
            TH1D* h = histMap[flavour];
            for (int bin = 1; bin <= h->GetNbinsX(); ++bin) {
                const double y = h->GetBinContent(bin);
                if (std::isfinite(y) && y > 0.0) {
                    yMin = std::min(yMin, y);
                    yMax = std::max(yMax, y);
                }
            }
        }
        if (yMin >= yMax || yMin == 1e9) {
            yMin = isMSVVariable ? 1e-8 : 0.0;
            yMax = 1.0;
        } else if (isMSVVariable) {
            yMin = std::max(1e-8, 0.5 * yMin);
            yMax *= 2.0;
        } else {
            yMin = 0.0;
            yMax *= 1.25;
        }

        TLegend* groupLegend = new TLegend(0.50, 0.68, 0.94, 0.91);
        groupLegend->SetNColumns(2);
        groupLegend->SetBorderSize(0);
        groupLegend->SetFillStyle(0);
        groupLegend->SetTextSize(0.045);
        groupedLegends.push_back(groupLegend);

        bool groupFirst = true;
        for (const auto& flavour : drawFlavours) {
            if (!histMap.count(flavour)) continue;

            TH1D* drawHist = dynamic_cast<TH1D*>(
                histMap[flavour]->Clone(Form("group_%zu_%s", groupIndex, flavour.c_str())));
            if (!drawHist) continue;
            groupedDrawn.push_back(drawHist);

            if (isMSVVariable) {
                drawHist->GetXaxis()->SetRangeUser(msvDisplayXMin, drawHist->GetXaxis()->GetXmax());
            }
            drawHist->SetLineColor(flavour == referenceFlavour && groupIndex != 0
                                   ? kGray+2 : muonColourMap[flavour]);
            drawHist->SetLineStyle(flavour == referenceFlavour && groupIndex != 0
                                   ? kDashed : muonStyleMap[flavour]);
            drawHist->SetLineWidth(flavour == referenceFlavour ? 3 : 2);
            drawHist->SetFillStyle(0);
            drawHist->SetTitle("");
            drawHist->GetXaxis()->SetTitle(xAxisTitle.c_str());
            drawHist->GetXaxis()->SetTitleSize(0.055);
            drawHist->GetXaxis()->SetLabelSize(0.045);
            drawHist->GetYaxis()->SetTitle(groupIndex == 0 ? "Shape-normalised" : "");
            drawHist->GetYaxis()->SetTitleSize(0.055);
            drawHist->GetYaxis()->SetTitleOffset(1.15);
            drawHist->GetYaxis()->SetLabelSize(0.045);
            drawHist->GetYaxis()->SetRangeUser(yMin, yMax);

            drawHist->Draw(groupFirst ? "hist" : "hist same");
            groupLegend->AddEntry(drawHist,
                                  (flavour == referenceFlavour && groupIndex != 0) ? "ll ref" : flavour.c_str(),
                                  "l");
            groupFirst = false;
        }

        TLatex* groupLabel = new TLatex(0.15, 0.93, groups[groupIndex].first.c_str());
        groupLabel->SetNDC();
        groupLabel->SetTextFont(62);
        groupLabel->SetTextSize(0.055);
        groupLabel->Draw();
        groupedLabels.push_back(groupLabel);
        groupLegend->Draw();
    }

    groupedCanvas->SaveAs(groupedOutputName.c_str());

    delete legend;
    delete line;
    delete llHist;
    for (auto& [flav, hist] : histMap) delete hist;
    for (auto hist : groupedDrawn) delete hist;
    for (auto leg : groupedLegends) delete leg;
    for (auto label : groupedLabels) delete label;
    delete groupedCanvas;
    delete canvas;
    file->Close();
    delete file;

    std::cout << "[Improved Overlay] Saved: " << outputName << std::endl;
    std::cout << "[Improved Overlay] Saved grouped view: " << groupedOutputName << std::endl;
}

// 3x3 small-multiple grid comparison plot for muon region
void Postprocess::producePerFlavourPlots3x3Grid(
    const std::string& inputFileName,
    const std::string& regionName,
    const std::string& variableName,
    const std::string& xAxisTitle,
    const std::string& outputName,
    int rebinFactor,
    const std::vector<double>& customBins)
{
    const bool isMuonRegion = (regionName.find("Muon") != std::string::npos);
    if (!isMuonRegion) {
        std::cerr << "Warning: producePerFlavourPlots3x3Grid called for non-muon region "
                  << regionName << ", skipping" << std::endl;
        return;
    }

    std::string absolutePath = inputFileName;
    if (inputFileName.empty() || inputFileName[0] != '/') {
        absolutePath = Form("%s/all/%s", m_inputFilesPath.c_str(), inputFileName.c_str());
    }

    TFile* file = TFile::Open(absolutePath.c_str(), "READ");
    if (!file) {
        std::cerr << "Error: could not open the file " << absolutePath << std::endl;
        return;
    }

    // Flavour order for 3x3 grid: row-major
    // ll   lc   lb
    // cl   cc   cb
    // bl   bc   bb
    const std::vector<std::string> gridFlavours{"ll","lc","lb", "cl","cc","cb", "bl","bc","bb"};
    const std::string referenceFlavour = "ll";

    std::map<std::string, int> muonColourMap{
        {"ll", kGray+1},      // Grey for baseline
        {"lc", kOrange+7},
        {"cl", kMagenta+1},
        {"cc", kTeal+3},
        {"lb", kRed+1},
        {"bl", kBlue+1},
        {"cb", kViolet+1},
        {"bc", kGreen+2},
        {"bb", kGray+2}
    };
    std::map<std::string, int> muonStyleMap{
        {"ll", kSolid},
        {"lc", kDashed},
        {"cl", kDotted},
        {"cc", 7},
        {"lb", 5},
        {"bl", 6},
        {"cb", 3},
        {"bc", 4},
        {"bb", kSolid}
    };

    // Create 3x3 canvas
    TCanvas* canvas = new TCanvas("canvas_grid", "3x3 Muon Comparison", 1600, 1300);
    canvas->Divide(3, 3, 0.02, 0.02);

    const bool hasCustomBins = customBins.size() > 1;
    const bool isMSVVariable = (variableName.find("mSV") != std::string::npos ||
                                variableName.find("SV_mass") != std::string::npos);
    const double msvDisplayXMin = -250.0;
    
    // Store drawn objects to keep them alive until after SaveAs
    std::vector<TH1D*> displayHistograms;
    std::vector<TLatex*> panelLabels;

    auto normaliseShape = [&](TH1D* histogram){
        if (!histogram) return;
        if (hasCustomBins || rebinFactor > 1) {
            histogram->Scale(1.0, "width");
        }
        const double integral = histogram->Integral(0, -1);
        if (std::isfinite(integral) && integral != 0.0) {
            histogram->Scale(1.0 / integral);
        }
    };

    auto rebinToCustomBins = [&](const TH1D* source, const std::string& name) -> TH1D* {
        TH1D* rebinned = new TH1D(name.c_str(), source->GetTitle(),
                                  customBins.size() - 1, customBins.data());
        rebinned->Sumw2();
        rebinned->GetXaxis()->SetTitle(source->GetXaxis()->GetTitle());
        rebinned->GetYaxis()->SetTitle(source->GetYaxis()->GetTitle());

        rebinned->SetBinContent(0, source->GetBinContent(0));
        rebinned->SetBinError(0, source->GetBinError(0));
        rebinned->SetBinContent(rebinned->GetNbinsX() + 1,
                                source->GetBinContent(source->GetNbinsX() + 1));
        rebinned->SetBinError(rebinned->GetNbinsX() + 1,
                              source->GetBinError(source->GetNbinsX() + 1));

        for (int bin = 1; bin <= source->GetNbinsX(); ++bin) {
            const int targetBin = rebinned->FindBin(source->GetBinCenter(bin));
            if (targetBin < 1 || targetBin > rebinned->GetNbinsX()) continue;

            const double content = rebinned->GetBinContent(targetBin) + source->GetBinContent(bin);
            const double error2 = std::pow(rebinned->GetBinError(targetBin), 2) +
                                  std::pow(source->GetBinError(bin), 2);
            rebinned->SetBinContent(targetBin, content);
            rebinned->SetBinError(targetBin, std::sqrt(error2));
        }

        return rebinned;
    };

    // Load reference (ll) histogram once
    const std::string llRegion = regionName + "_" + referenceFlavour;
    const std::string llPath = m_systematicName + llRegion + "/" + variableName + "_" + llRegion;
    TH1D* llSource = dynamic_cast<TH1D*>(file->Get(llPath.c_str()));
    
    if (!llSource) {
        std::cerr << "Error: reference ll histogram not found at " << llPath << std::endl;
        delete canvas;
        file->Close();
        delete file;
        return;
    }

    if (hasCustomBins) {
        llSource = rebinToCustomBins(llSource, "ll_rebin");
    } else if (rebinFactor > 1) {
        llSource = dynamic_cast<TH1D*>(llSource->Rebin(rebinFactor, "ll_rebin", nullptr));
    } else {
        llSource = dynamic_cast<TH1D*>(llSource->Clone("ll_clone"));
    }

    normaliseShape(llSource);
    llSource->SetDirectory(nullptr);

    double yMin = 1e9, yMax = -1e9;
    
    // First pass: determine y-axis range
    for (const auto& flavour : gridFlavours) {
        const std::string flavourRegion = regionName + "_" + flavour;
        const std::string fullPath = m_systematicName + flavourRegion + "/" + variableName + "_" + flavourRegion;
        TH1D* histogram = dynamic_cast<TH1D*>(file->Get(fullPath.c_str()));

        if (!histogram) continue;

        if (hasCustomBins) {
            histogram = rebinToCustomBins(histogram, Form("%s_rebin", histogram->GetName()));
        } else if (rebinFactor > 1) {
            histogram = dynamic_cast<TH1D*>(histogram->Rebin(rebinFactor, Form("%s_rebin", histogram->GetName()), nullptr));
        } else {
            histogram = dynamic_cast<TH1D*>(histogram->Clone(Form("%s_clone", histogram->GetName())));
        }

        if (!histogram) continue;

        normaliseShape(histogram);

        for (int bin = 1; bin <= histogram->GetNbinsX(); ++bin) {
            double y = histogram->GetBinContent(bin);
            if (std::isfinite(y) && y > 0) {
                yMin = std::min(yMin, y);
                yMax = std::max(yMax, y);
            }
        }

        // Also check ll
        for (int bin = 1; bin <= llSource->GetNbinsX(); ++bin) {
            double y = llSource->GetBinContent(bin);
            if (std::isfinite(y) && y > 0) {
                yMin = std::min(yMin, y);
                yMax = std::max(yMax, y);
            }
        }

        delete histogram;
    }

    if (yMin >= yMax || yMin == 1e9) {
        yMin = 0.0;
        yMax = 1.0;
    }
    
    if (isMSVVariable) {
        yMin = std::max(1e-8, 0.5 * yMin);
        yMax *= 2.0;
    } else {
        double yPadding = 0.15 * (yMax - yMin);
        yMin = std::max(0.0, yMin - yPadding);
        yMax = yMax + yPadding;
    }

    // Second pass: draw all panels
    int padIdx = 1;
    for (const auto& flavour : gridFlavours) {
        canvas->cd(padIdx);
        gPad->SetLeftMargin((padIdx - 1) % 3 == 0 ? 0.20 : 0.11);
        gPad->SetRightMargin(0.05);
        gPad->SetTopMargin(0.08);
        gPad->SetBottomMargin(0.12);
        gPad->SetGridy();
        if (isMSVVariable) gPad->SetLogy();

        const std::string flavourRegion = regionName + "_" + flavour;
        const std::string fullPath = m_systematicName + flavourRegion + "/" + variableName + "_" + flavourRegion;
        TH1D* histogram = dynamic_cast<TH1D*>(file->Get(fullPath.c_str()));

        if (!histogram) {
            std::cout << "[3x3] Warning: missing " << flavour << " at " << fullPath << std::endl;
            padIdx++;
            continue;
        }

        if (hasCustomBins) {
            histogram = rebinToCustomBins(histogram, Form("%s_rebin", histogram->GetName()));
        } else if (rebinFactor > 1) {
            histogram = dynamic_cast<TH1D*>(histogram->Rebin(rebinFactor, Form("%s_rebin", histogram->GetName()), nullptr));
        } else {
            histogram = dynamic_cast<TH1D*>(histogram->Clone(Form("%s_clone", histogram->GetName())));
        }

        if (!histogram) {
            padIdx++;
            continue;
        }

        normaliseShape(histogram);
        histogram->SetDirectory(nullptr);

        // Draw ll as baseline (grey, thin)
        TH1D* llDisplay = dynamic_cast<TH1D*>(llSource->Clone(Form("ll_display_%d", padIdx)));
        llDisplay->SetLineColor(kGray+1);
        llDisplay->SetLineWidth(2);
        llDisplay->SetLineStyle(kSolid);
        llDisplay->SetFillStyle(0);
        if (isMSVVariable) {
            llDisplay->GetXaxis()->SetRangeUser(msvDisplayXMin, llDisplay->GetXaxis()->GetXmax());
        }
        llDisplay->GetXaxis()->SetTitle(padIdx >= 7 ? xAxisTitle.c_str() : "");
        llDisplay->GetXaxis()->SetTitleSize(0.11);
        llDisplay->GetXaxis()->SetLabelSize(padIdx >= 7 ? 0.08 : 0.0);
        llDisplay->GetYaxis()->SetTitle((padIdx - 1) % 3 == 0 ? "Shape-normalised" : "");
        llDisplay->GetYaxis()->SetTitleSize(0.075);
        llDisplay->GetYaxis()->SetTitleOffset(1.25);
        llDisplay->GetYaxis()->SetLabelSize((padIdx - 1) % 3 == 0 ? 0.065 : 0.0);
        llDisplay->GetYaxis()->SetRangeUser(yMin, yMax);
        llDisplay->Draw("hist");
        displayHistograms.push_back(llDisplay);  // KEEP ALIVE

        // Draw target flavour as overlay (coloured, thick)
        histogram->SetLineColor(muonColourMap[flavour]);
        histogram->SetLineWidth(3);
        histogram->SetLineStyle(muonStyleMap[flavour]);
        histogram->SetFillStyle(0);
        if (isMSVVariable) {
            histogram->GetXaxis()->SetRangeUser(msvDisplayXMin, histogram->GetXaxis()->GetXmax());
        }
        histogram->Draw("hist same");
        displayHistograms.push_back(histogram);  // KEEP ALIVE

        // Add panel label
        TLatex* label = new TLatex(0.10, 0.84,
                                   flavour == referenceFlavour ? "ll (reference)" : flavour.c_str());
        label->SetNDC();
        label->SetTextSize(flavour == referenceFlavour ? 0.070 : 0.095);
        label->SetTextFont(62);
        label->Draw();
        panelLabels.push_back(label);  // KEEP ALIVE

        padIdx++;
    }

    canvas->cd();
    canvas->Update();  // Make sure all drawing is flushed
    canvas->SaveAs(outputName.c_str());
    
    // NOW delete objects after SaveAs
    for (auto h : displayHistograms) delete h;
    for (auto l : panelLabels) delete l;
    delete canvas;
    delete llSource;
    file->Close();
    delete file;
}

// Calculate KS separation metrics for muon region
void Postprocess::calculatePerFlavourSeparationMetrics(
    const std::string& inputFileName,
    const std::string& regionName,
    const std::string& variableName,
    int rebinFactor,
    const std::vector<double>& customBins,
    const std::string& metricsOutputFile)
{
    const bool isMuonRegion = (regionName.find("Muon") != std::string::npos);
    if (!isMuonRegion) {
        std::cerr << "Warning: calculatePerFlavourSeparationMetrics called for non-muon region "
                  << regionName << ", skipping" << std::endl;
        return;
    }

    std::string absolutePath = inputFileName;
    if (inputFileName.empty() || inputFileName[0] != '/') {
        absolutePath = Form("%s/all/%s", m_inputFilesPath.c_str(), inputFileName.c_str());
    }

    TFile* file = TFile::Open(absolutePath.c_str(), "READ");
    if (!file) {
        std::cerr << "Error: could not open the file " << absolutePath << std::endl;
        return;
    }

    const std::vector<std::string> flavours{"ll","lc","cl","cc","lb","bl","cb","bc","bb"};
    const std::string referenceFlavour = "ll";
    const bool hasCustomBins = customBins.size() > 1;

    auto normaliseShape = [&](TH1D* histogram){
        if (!histogram) return;
        if (hasCustomBins || rebinFactor > 1) {
            histogram->Scale(1.0, "width");
        }
        const double integral = histogram->Integral(0, -1);
        if (std::isfinite(integral) && integral != 0.0) {
            histogram->Scale(1.0 / integral);
        }
    };

    auto rebinToCustomBins = [&](const TH1D* source, const std::string& name) -> TH1D* {
        TH1D* rebinned = new TH1D(name.c_str(), source->GetTitle(),
                                  customBins.size() - 1, customBins.data());
        rebinned->Sumw2();
        rebinned->GetXaxis()->SetTitle(source->GetXaxis()->GetTitle());
        rebinned->GetYaxis()->SetTitle(source->GetYaxis()->GetTitle());

        rebinned->SetBinContent(0, source->GetBinContent(0));
        rebinned->SetBinError(0, source->GetBinError(0));
        rebinned->SetBinContent(rebinned->GetNbinsX() + 1,
                                source->GetBinContent(source->GetNbinsX() + 1));
        rebinned->SetBinError(rebinned->GetNbinsX() + 1,
                              source->GetBinError(source->GetNbinsX() + 1));

        for (int bin = 1; bin <= source->GetNbinsX(); ++bin) {
            const int targetBin = rebinned->FindBin(source->GetBinCenter(bin));
            if (targetBin < 1 || targetBin > rebinned->GetNbinsX()) continue;

            const double content = rebinned->GetBinContent(targetBin) + source->GetBinContent(bin);
            const double error2 = std::pow(rebinned->GetBinError(targetBin), 2) +
                                  std::pow(source->GetBinError(bin), 2);
            rebinned->SetBinContent(targetBin, content);
            rebinned->SetBinError(targetBin, std::sqrt(error2));
        }

        return rebinned;
    };

    // Load and normalize reference histogram
    const std::string llRegion = regionName + "_" + referenceFlavour;
    const std::string llPath = m_systematicName + llRegion + "/" + variableName + "_" + llRegion;
    TH1D* llHist = dynamic_cast<TH1D*>(file->Get(llPath.c_str()));

    if (!llHist) {
        std::cerr << "Error: reference ll histogram not found at " << llPath << std::endl;
        file->Close();
        delete file;
        return;
    }

    if (hasCustomBins) {
        llHist = rebinToCustomBins(llHist, "ll_rebin");
    } else if (rebinFactor > 1) {
        llHist = dynamic_cast<TH1D*>(llHist->Rebin(rebinFactor, "ll_rebin", nullptr));
    } else {
        llHist = dynamic_cast<TH1D*>(llHist->Clone("ll_clone"));
    }

    normaliseShape(llHist);
    llHist->SetDirectory(nullptr);

    // Calculate KS distances and collect results
    std::vector<std::pair<double, std::string>> ksResults;

    std::cout << "\n=== Separation Metrics for " << regionName << " / " << variableName << " ===" << std::endl;

    for (const auto& flavour : flavours) {
        if (flavour == referenceFlavour) continue;

        const std::string flavourRegion = regionName + "_" + flavour;
        const std::string fullPath = m_systematicName + flavourRegion + "/" + variableName + "_" + flavourRegion;
        TH1D* histogram = dynamic_cast<TH1D*>(file->Get(fullPath.c_str()));

        if (!histogram) {
            std::cerr << "  Warning: missing " << flavour << std::endl;
            continue;
        }

        if (hasCustomBins) {
            histogram = rebinToCustomBins(histogram, Form("%s_rebin", histogram->GetName()));
        } else if (rebinFactor > 1) {
            histogram = dynamic_cast<TH1D*>(histogram->Rebin(rebinFactor, Form("%s_rebin", histogram->GetName()), nullptr));
        } else {
            histogram = dynamic_cast<TH1D*>(histogram->Clone(Form("%s_clone", histogram->GetName())));
        }

        if (!histogram) continue;

        normaliseShape(histogram);
        histogram->SetDirectory(nullptr);

        // Calculate KS distance
        double ksDistance = llHist->KolmogorovTest(histogram);
        ksResults.push_back({ksDistance, flavour});

        std::cout << "  " << flavour << " vs " << referenceFlavour << ": KS = " 
                  << std::fixed << std::setprecision(6) << ksDistance << std::endl;

        delete histogram;
    }

    // Sort by KS distance (descending)
    std::sort(ksResults.begin(), ksResults.end(), 
              [](const auto& a, const auto& b) { return a.first > b.first; });

    std::cout << "\nRanked by separation (highest KS first):" << std::endl;
    for (size_t i = 0; i < ksResults.size(); ++i) {
        std::cout << "  " << (i+1) << ". " << ksResults[i].second << ": KS = "
                  << std::fixed << std::setprecision(6) << ksResults[i].first << std::endl;
    }
    std::cout << std::endl;

    // Optionally write to file
    if (!metricsOutputFile.empty()) {
        std::ofstream outf(metricsOutputFile, std::ios::app);
        if (outf.is_open()) {
            outf << regionName << "," << variableName;
            for (const auto& [ks, flav] : ksResults) {
                outf << "," << flav << "=" << std::fixed << std::setprecision(6) << ks;
            }
            outf << "\n";
            outf.close();
        }
    }

    delete llHist;
    file->Close();
    delete file;
}

void Postprocess::produceSVMassPerFlavourPlotsZll(
    const std::string& inputFileName,
    bool drawRatio,
    int rebinFactor,
    double ratioYMin,
    double ratioYMax)
{
    TH1::AddDirectory(kFALSE);

    std::string absolutePath = Form("%s/all/%s", 
                                    m_inputFilesPath.c_str(), 
                                    inputFileName.c_str());
    TFile* file = TFile::Open(absolutePath.c_str(), "READ");
    if (!file) {
        std::cerr << "Error: could not open the file " 
                  << inputFileName << std::endl;
        return;
    }

    const std::vector<std::string> wps{"90","85","77","70","65"};
    const std::vector<std::string> tagStates{"pass","fail"};
    const std::vector<std::pair<int,int>> ptBins{
        {-1,-1},
        {20,400},{20,50},{50,100},{100,150},{150,300}
    };

    std::map<std::string,int> colourMap{
        {"l",46},{"c",38},{"b",41}
    };

    int uniqueCounter = 0;
    const std::string outDir = "plots/Zll_SVmassPerFlavour";
    gSystem->mkdir(outDir.c_str(), true);

    auto normaliseShape = [&](TH1D* h){
        const double integral = h->Integral(0, -1);
        if (!std::isfinite(integral) || integral <= 0.0) return;
        h->Scale(1.0 / integral);
    };

    const std::string splitByPtPath =
        Form("%s/splitByPt/%s", m_inputFilesPath.c_str(), inputFileName.c_str());
    TFile* fileSplit = TFile::Open(splitByPtPath.c_str(), "READ");
    if (!fileSplit || fileSplit->IsZombie()) {
        fileSplit = nullptr;
    }

    auto setupCanvas = [&](TCanvas*& canvas,
                           TPad*& padTop,
                           TPad*& padBot){

        canvas = new TCanvas(
            Form("c_%d", uniqueCounter++),
            "canvas", 800, 800);
        canvas->SetFillColor(kWhite);

        padTop = nullptr;
        padBot = nullptr;

        if (drawRatio) {
            padTop = new TPad(Form("padTop_%d", uniqueCounter++),
                        "padTop", 0.0, 0.32, 1.0, 1.0);
            padBot = new TPad(Form("padBot_%d", uniqueCounter++),
                        "padBot", 0.0, 0.0, 1.0, 0.32);

            padTop->SetBottomMargin(0.01);
            padTop->SetLeftMargin(0.12);
            padTop->SetRightMargin(0.04);
            
            padBot->SetTopMargin(0.01);
            padBot->SetBottomMargin(0.30);
            padBot->SetLeftMargin(0.12);
            padBot->SetRightMargin(0.04);
            padBot->SetGridy();
            padBot->Draw();
        }
        else {
            padTop = new TPad(Form("padTop_%d", uniqueCounter++),
                        "padTop", 0.0, 0.0, 1.0, 1.0);
            padTop->SetBottomMargin(0.12);
            padTop->SetLeftMargin(0.12);
            padTop->SetRightMargin(0.04);
        }

        padTop->Draw();
    };
    auto drawRatioBlock = [&](TH1D* hB, TH1D* hC, TH1D* hL, TPad* padBot)
{
    if (!drawRatio || !hL || !padBot) return;

    padBot->cd();

    // --- clone numerator histograms ---
    TH1D* ratioC = (TH1D*)hC->Clone(Form("ratioC_%d",uniqueCounter++));
    TH1D* ratioB = (TH1D*)hB->Clone(Form("ratioB_%d",uniqueCounter++));

    ratioC->SetDirectory(nullptr);
    ratioB->SetDirectory(nullptr);

    // --- compute ratios ---
    ratioC->Divide(hL);
    ratioB->Divide(hL);

    // --- determine adaptive range ---
    double minVal = 1e9;
    double maxVal = -1e9;

    for(int i=1;i<=ratioC->GetNbinsX();++i){
        double v = ratioC->GetBinContent(i);
        if(std::isfinite(v) && v>0){
            minVal = std::min(minVal,v);
            maxVal = std::max(maxVal,v);
        }
    }

    for(int i=1;i<=ratioB->GetNbinsX();++i){
        double v = ratioB->GetBinContent(i);
        if(std::isfinite(v) && v>0){
            minVal = std::min(minVal,v);
            maxVal = std::max(maxVal,v);
        }
    }

    if(minVal==1e9){minVal=0.8;}
    if(maxVal==-1e9){maxVal=1.2;}

    double padding = 0.2*(maxVal-minVal);
    double yMin = std::max(0.0,minVal-padding);
    double yMax = maxVal+padding;

    ratioC->GetYaxis()->SetRangeUser(yMin,yMax);

    // --- styling ---
    ratioC->SetLineColor(colourMap["c"]);
    ratioC->SetMarkerColor(colourMap["c"]);
    ratioC->SetMarkerStyle(20);
    ratioC->SetMarkerSize(0.9);
    ratioC->SetLineWidth(2);

    ratioB->SetLineColor(colourMap["b"]);
    ratioB->SetMarkerColor(colourMap["b"]);
    ratioB->SetMarkerStyle(20);
    ratioB->SetMarkerSize(0.9);
    ratioB->SetLineWidth(2);

    // --- axis formatting ---
    ratioC->GetXaxis()->SetTitle("SV mass jet1 [MeV]");
    ratioC->GetXaxis()->SetTitleSize(0.14);
    ratioC->GetXaxis()->SetLabelSize(0.12);
    ratioC->GetXaxis()->SetTitleOffset(0.9);

    ratioC->GetYaxis()->SetTitle("Ratio to light");
    ratioC->GetYaxis()->SetTitleSize(0.12);
    ratioC->GetYaxis()->SetLabelSize(0.10);
    ratioC->GetYaxis()->SetTitleOffset(0.45);
    ratioC->GetYaxis()->SetNdivisions(505);

    // --- draw ---
    ratioC->Draw("E1");
    ratioB->Draw("E1 same");

    // --- unity reference line ---
    TLine* unityLine = new TLine(
        hL->GetXaxis()->GetXmin(),
        1.0,
        hL->GetXaxis()->GetXmax(),
        1.0
    );

    unityLine->SetLineStyle(2);
    unityLine->SetLineWidth(2);
    unityLine->SetLineColor(kGray+2);
    unityLine->Draw("same");
};
    gStyle->SetOptStat(0);

    for (const auto& tagState : tagStates){
        for (const auto& ptBin : ptBins){

            const int ptLow = ptBin.first;
            const int ptHigh = ptBin.second;
            const bool isInclusivePt = (ptLow < 0 && ptHigh < 0);

            auto getHist = [&](const std::string& flavour,
                               const std::string& wpTag,
                               bool doNormalize){

                TH1D* src = nullptr;
                if (isInclusivePt) {
                    const std::string regionDir = Form(
                        "NOSYS/Zll_basic_final_%sPCBTWP%s_%s",
                        tagState.c_str(), wpTag.c_str(), flavour.c_str());
                    const std::string histName = Form(
                        "jet1_SV_mass_Zll_basic_final_%sPCBTWP%s_%s",
                        tagState.c_str(), wpTag.c_str(), flavour.c_str());
                    src = dynamic_cast<TH1D*>(file->Get(
                        Form("%s/%s", regionDir.c_str(), histName.c_str())));
                }
                else {
                    if (!fileSplit) return (TH1D*)nullptr;
                    const std::string regionName = Form(
                        "Zll_basic_final_%sPCBTWP%s_%s",
                        tagState.c_str(), wpTag.c_str(), flavour.c_str());
                    const std::string histName = Form(
                        "jet1_SV_mass_pt%dto%d_%s",
                        ptLow, ptHigh, regionName.c_str());
                    src = dynamic_cast<TH1D*>(fileSplit->Get(
                        Form("pTSplits/%s/%s", regionName.c_str(), histName.c_str())));
                }

                if(!src) return (TH1D*)nullptr;
                TH1D* h1 = dynamic_cast<TH1D*>(src->Clone(Form("h_%d", uniqueCounter++)));
                if(!h1) return (TH1D*)nullptr;

                h1->SetDirectory(nullptr);
                if (!h1->GetSumw2N()) h1->Sumw2();  // Avoid duplicate Sumw2 warning
                
                if (rebinFactor > 1) {
                    h1 = (TH1D*)h1->Rebin(rebinFactor, 
                                          Form("%s_rebin", h1->GetName()), 
                                          nullptr);
                }
                
                if (doNormalize) normaliseShape(h1);
                h1->SetLineWidth(3);
                h1->SetLineColor(colourMap[flavour]);
                return h1;
            };

            for (const auto& wp : wps){
                TH1D* hL = getHist("l", wp, true);
                TH1D* hC = getHist("c", wp, true);
                TH1D* hB = getHist("b", wp, true);

                if(!hL||!hC||!hB){
                    delete hL; delete hC; delete hB;
                    continue;
                }

                TCanvas* canvas;
                TPad* padTop;
                TPad* padBot;
                setupCanvas(canvas, padTop, padBot);

                padTop->cd();
                padTop->SetLogy();

                if(drawRatio){
                    hB->GetXaxis()->SetLabelSize(0);
                    hB->GetXaxis()->SetTitle("");
                }
                else{
                    hB->GetXaxis()->SetTitle("SV mass jet1 [MeV]");
                }

                hB->GetYaxis()->SetTitle("Density");
                hB->GetYaxis()->SetRangeUser(1e-6, 2.0);

                hB->Draw("hist");
                hC->Draw("hist same");
                hL->Draw("hist same");

                TLegend* leg = new TLegend(0.73, 0.65, 0.90, 0.90, "Flavours");
                leg->AddEntry(hB, "b", "l");
                leg->AddEntry(hC, "c", "l");
                leg->AddEntry(hL, "light", "l");
                leg->SetTextSize(0.05);
                leg->Draw();
                padTop->cd();

                std::string title;

                if(isInclusivePt)
                {
                    title = Form(
                        "Z #rightarrow ll | %s WP%s | inclusive p_{T}",
                        tagState.c_str(),
                        wp.c_str()
                    );
                }
                else
                {
                    title = Form(
                        "Z #rightarrow ll | %s WP%s | %d < p_{T} < %d GeV",
                        tagState.c_str(),
                        wp.c_str(),
                        ptLow,
                        ptHigh
                    );
                }

                TLatex latex;
                latex.SetNDC();
                latex.SetTextFont(42);
                latex.SetTextSize(0.045);

                latex.DrawLatex(0.14,0.93,title.c_str());

                drawRatioBlock(hB, hC, hL, padBot);

                std::string outName;
                if (isInclusivePt) {
                    outName = Form(
                        "%s/Zll_SVmassPerFlavour_%sPCBTWP%s_inclusive_pt.png",
                        outDir.c_str(), tagState.c_str(), wp.c_str());
                }
                else {
                    outName = Form(
                        "%s/Zll_SVmassPerFlavour_%sPCBTWP%s_pt%dto%d.png",
                        outDir.c_str(), tagState.c_str(), wp.c_str(), ptLow, ptHigh);
                }

                canvas->cd();  // ← CRITICAL: Ensure canvas is current before saving
                canvas->SaveAs(outName.c_str());

                delete leg;
                delete padBot;
                delete padTop;
                delete canvas;
                delete hL;
                delete hC;
                delete hB;
            }

            // === WP-summed histograms ===
            auto addHist = [&](TH1D*& sum, TH1D* h){
                if (!h) return;
                if (!sum) { sum = h; }
                else { sum->Add(h); delete h; }
            };

            TH1D* hLsum = nullptr;
            TH1D* hCsum = nullptr;
            TH1D* hBsum = nullptr;

            for (const auto& wp : wps){
                addHist(hLsum, getHist("l", wp, false));
                addHist(hCsum, getHist("c", wp, false));
                addHist(hBsum, getHist("b", wp, false));
            }

            if(!hLsum||!hCsum||!hBsum){
                delete hLsum; delete hCsum; delete hBsum;
                continue;
            }

            normaliseShape(hLsum);
            normaliseShape(hCsum);
            normaliseShape(hBsum);

            hLsum->SetLineWidth(3); hCsum->SetLineWidth(3); hBsum->SetLineWidth(3);
            hLsum->SetLineColor(colourMap["l"]);
            hCsum->SetLineColor(colourMap["c"]);
            hBsum->SetLineColor(colourMap["b"]);

            TCanvas* canvas;
            TPad* padTop;
            TPad* padBot;
            setupCanvas(canvas, padTop, padBot);

            padTop->cd();
            padTop->SetLogy();

            if(drawRatio){
                hBsum->GetXaxis()->SetLabelSize(0);
                hBsum->GetXaxis()->SetTitle("");
            }
            else{
                hBsum->GetXaxis()->SetTitle("SV mass jet1 [MeV]");
            }

            hBsum->GetYaxis()->SetTitle("Density");
            hBsum->GetYaxis()->SetRangeUser(1e-6, 2.0);

            hBsum->Draw("hist");
            hCsum->Draw("hist same");
            hLsum->Draw("hist same");

            TLegend* leg = new TLegend(0.73, 0.65, 0.90, 0.90, "Flavours");
            leg->AddEntry(hBsum, "b", "l");
            leg->AddEntry(hCsum, "c", "l");
            leg->AddEntry(hLsum, "light", "l");
            leg->SetTextSize(0.05);
            leg->Draw();

            drawRatioBlock(hBsum, hCsum, hLsum, padBot);

            std::string outName;
            if (isInclusivePt) {
                outName = Form(
                    "%s/Zll_SVmassPerFlavour_%sPCBTWPall_inclusive_pt.png",
                    outDir.c_str(), tagState.c_str());
            }
            else {
                outName = Form(
                    "%s/Zll_SVmassPerFlavour_%sPCBTWPall_pt%dto%d.png",
                    outDir.c_str(), tagState.c_str(), ptLow, ptHigh);
            }

            canvas->cd();  // ← CRITICAL
            canvas->SaveAs(outName.c_str());

            delete leg;
            delete padBot;
            delete padTop;
            delete canvas;
            delete hLsum;
            delete hCsum;
            delete hBsum;
        }
    }

    // === No WP / no pass-fail split plots ===
    for (const auto& ptBin : ptBins){

        const int ptLow = ptBin.first;
        const int ptHigh = ptBin.second;
        const bool isInclusivePt = (ptLow < 0 && ptHigh < 0);

        auto getHistNoWP = [&](const std::string& flavour){
            TH1D* src = nullptr;
            if (isInclusivePt) {
                const std::string regionDir = Form("NOSYS/Zll_basic_final_%s", flavour.c_str());
                const std::string histName = Form("jet1_SV_mass_Zll_basic_final_%s", flavour.c_str());
                src = dynamic_cast<TH1D*>(file->Get(Form("%s/%s", regionDir.c_str(), histName.c_str())));
            }
            else {
                if (!fileSplit) return (TH1D*)nullptr;
                const std::string regionName = Form("Zll_basic_final_%s", flavour.c_str());
                const std::string histName = Form("jet1_SV_mass_pt%dto%d_%s", ptLow, ptHigh, regionName.c_str());
                src = dynamic_cast<TH1D*>(fileSplit->Get(Form("pTSplits/%s/%s", regionName.c_str(), histName.c_str())));
            }

            if(!src) return (TH1D*)nullptr;
            TH1D* h1 = dynamic_cast<TH1D*>(src->Clone(Form("h_%d", uniqueCounter++)));
            if(!h1) return (TH1D*)nullptr;

            h1->SetDirectory(nullptr);
            if (!h1->GetSumw2N()) h1->Sumw2();
            
            if (rebinFactor > 1) {
                h1 = (TH1D*)h1->Rebin(rebinFactor, Form("%s_rebin", h1->GetName()), nullptr);
            }
            
            normaliseShape(h1);
            h1->SetLineWidth(3);
            h1->SetLineColor(colourMap[flavour]);
            return h1;
        };

        TH1D* hL = getHistNoWP("l");
        TH1D* hC = getHistNoWP("c");
        TH1D* hB = getHistNoWP("b");

        if(!hL||!hC||!hB){
            delete hL; delete hC; delete hB;
            continue;
        }

        TCanvas* canvas;
        TPad* padTop;
        TPad* padBot;
        setupCanvas(canvas, padTop, padBot);

        padTop->cd();
        padTop->SetLogy();

        if(drawRatio){
            hB->GetXaxis()->SetLabelSize(0);
            hB->GetXaxis()->SetTitle("");
        }
        else{
            hB->GetXaxis()->SetTitle("SV mass jet1 [MeV]");
        }

        hB->GetYaxis()->SetTitle("Density");
        hB->GetYaxis()->SetRangeUser(1e-6, 2.0);

        hB->Draw("hist");
        hC->Draw("hist same");
        hL->Draw("hist same");

        TLegend* leg = new TLegend(0.73, 0.65, 0.90, 0.90, "Flavours");
        leg->AddEntry(hB, "b", "l");
        leg->AddEntry(hC, "c", "l");
        leg->AddEntry(hL, "light", "l");
        leg->SetTextSize(0.05);
        leg->Draw();

        drawRatioBlock(hB, hC, hL, padBot);

        std::string outName;
        if (isInclusivePt) {
            outName = Form("%s/Zll_SVmassPerFlavour_noWP_inclusive_pt.png", outDir.c_str());
        }
        else {
            outName = Form("%s/Zll_SVmassPerFlavour_noWP_pt%dto%d.png", outDir.c_str(), ptLow, ptHigh);
        }

        canvas->cd();  // ← CRITICAL
        canvas->SaveAs(outName.c_str());

        delete leg;
        delete padBot;
        delete padTop;
        delete canvas;
        delete hL;
        delete hC;
        delete hB;
    }

    file->Close();
    if (fileSplit) fileSplit->Close();
    delete file;
    if (fileSplit) delete fileSplit;
}


void Postprocess::produceSVMassPerFlavourSuperPlot(const std::string& inputFileName){
    TH1::AddDirectory(kFALSE);
    std::string absolutePath = Form("%s/all/%s",m_inputFilesPath.c_str(),inputFileName.c_str());
    // STEP 1a: Open the input file
    TFile* file = TFile::Open(absolutePath.c_str(),"READ");
    if(!file){
        std::cerr << "Error: could not open the file " << inputFileName << std::endl;
        return;
    }

    for (auto recoAlgo : {"KLF","HyPER"}){
        std::string recoAlgorithm = recoAlgo;
        // Step 1b: Create the different pads
        TCanvas canvas("canvas","SV mass average jetW1 + jetW2 - flavour split",1920,1080);
        canvas.cd();
        canvas.SetFillColor(kWhite);

        canvas.Divide(3,2,0,0);
        for (int i{1};i<=6;i++) {
            canvas.GetPad(i)->SetFillColor(kWhite);
            canvas.GetPad(i)->SetLogy();
        };

        // STEP 2: Define the relevant histograms to extract.
        std::string charmLightRegion1 = Form("NOSYS/Muon_basic_final_%s_B_", recoAlgorithm.c_str());
        std::string charmLightRegion2 = Form("average_SV_mass_Wjets_%s_Muon_basic_final_%s_B_", recoAlgorithm.c_str(), recoAlgorithm.c_str());
        std::vector<std::string> clRegFlavours{"ll","lc","cl","cc","lb","bl","cb","bc","bb"};

        std::map<std::string, int> colourMap = {
            {"ll", 46},
            {"lc", 40},
            {"cl", 40},
            {"cc", 38},
            {"lb", 28},
            {"bl", 28},
            {"cb", 30},
            {"bc", 30},
            {"bb", 41},
        };

        std::map<std::string, int> styleMap = {
            {"ll", kSolid},
            {"lc", kSolid},
            {"cl", kDashed},
            {"cc", kSolid},
            {"lb", kSolid},
            {"bl", kDashed},
            {"cb", kSolid},
            {"bc", kDashed},
            {"bb", kSolid},
        };

        // STEP 3: Do the regions containing a b jet
        std::vector<TH1D> bHistogramsCol0;
        std::vector<TH1D> cHistogramsCol0;
        std::vector<TH1D> lHistogramsCol0;

        std::vector<double> rebining{-1000, 0, 500, 1000, 1500, 2000, 2500, 3000, 4000, 5000, 6000, 8000, 10000, 10500, 11000, 11500, 12000, 13000, 16000, 18000, 20000, 20500, 21000, 21500, 22000, 23000, 26000, 28000, 30000};
    
        int nbBins1 = 11;
        int nbBins2 = 8;
        int nbBins3 = 8;

        for (const auto& flavour : clRegFlavours){
            std::string histogramName = charmLightRegion1 + flavour + "/" + charmLightRegion2 + flavour;
            TH1D* histogram = dynamic_cast<TH1D*>(file->Get(histogramName.c_str()));
            if(!histogram){
                std::cerr << "Error: could not retrieve the histogram " << histogramName << " from the file " << absolutePath << std::endl;
                return;
            }
            // Normalise the histogram
            histogram = static_cast<TH1D*>(histogram->Rebin(rebining.size()-1,"",rebining.data()));
            histogram->Scale(1.0, "width");
            histogram->SetDirectory(nullptr);

            //Set style
            histogram->SetTitle(flavour.c_str());
            histogram->SetName(flavour.c_str());
            histogram->SetLineWidth(3);
            // Assing to correct list
            if (flavour.find("b")!=std::string::npos) bHistogramsCol0.push_back(*histogram);
            else if(flavour.find("c")!=std::string::npos) cHistogramsCol0.push_back(*histogram);
            else lHistogramsCol0.push_back(*histogram);
        }
        // Make copies for the other two columns
        std::vector<TH1D> bHistogramsCol1(bHistogramsCol0);
        std::vector<TH1D> cHistogramsCol1(cHistogramsCol0);
        std::vector<TH1D> lHistogramsCol1(lHistogramsCol0);
        std::vector<TH1D> bHistogramsCol2(bHistogramsCol0);
        std::vector<TH1D> cHistogramsCol2(cHistogramsCol0);
        std::vector<TH1D> lHistogramsCol2(lHistogramsCol0);

        // Go to first pad and so on...
        canvas.GetPad(1)->cd();
        auto legendOne = new TLegend(0.78,0.50,0.98,0.90,"Flavours");
        gStyle->SetTitleSize(0.06,"t");
        gStyle->SetTitleAlign(33);
        for (auto& histogram : bHistogramsCol0){
            histogram.Scale(1.0/histogram.Integral(1,nbBins1+1));
            if (DEBUG_MODE) std::cout << " Pad 1:" << std::endl;
            if (DEBUG_MODE) std::cout << "Integral from " << histogram.GetXaxis()->GetBinLowEdge(1) << " to " << histogram.GetXaxis()->GetBinUpEdge(nbBins1+1) << std::endl;
            histogram.Draw("hist same");
            //Set style
            histogram.SetLineColor(colourMap[histogram.GetName()]);
            histogram.SetLineStyle(styleMap[histogram.GetName()]);
            histogram.SetLineWidth(5);
            gStyle->SetOptStat(0);
            histogram.GetYaxis()->SetRangeUser(1e-3,1.1);
            histogram.GetXaxis()->SetRangeUser(histogram.GetXaxis()->GetXmin(),6000);   
            legendOne->AddEntry(&histogram,histogram.GetName());
            histogram.SetTitle("SV mass average jW1 + jW2");
            histogram.GetYaxis()->SetLabelSize(0.06);
            histogram.GetYaxis()->SetTitleSize(0.06);
        }
        legendOne->SetTextSize(0.06);
        legendOne->Draw();

        canvas.GetPad(2)->cd();
        for (auto& histogram : bHistogramsCol1){
            histogram.Scale(1.0/histogram.Integral(nbBins1+2,nbBins1+nbBins2+1));
            if (DEBUG_MODE) std::cout << " Pad 2:" << std::endl;
            if (DEBUG_MODE) std::cout << "Integral from " << histogram.GetXaxis()->GetBinLowEdge(nbBins1+2) << " to " << histogram.GetXaxis()->GetBinUpEdge(nbBins1+nbBins2+1) << std::endl;
            histogram.Draw("hist same");
            //Set style
            histogram.SetLineColor(colourMap[histogram.GetName()]);
            histogram.SetLineStyle(styleMap[histogram.GetName()]);
            histogram.SetLineWidth(5);
            gStyle->SetOptStat(0);
            histogram.GetYaxis()->SetRangeUser(1e-3,1.1);
            histogram.GetXaxis()->SetRangeUser(10000,16000);
            histogram.SetTitle("SV mass jW1 (jW2 = 0)");
        }

        canvas.GetPad(3)->cd();
        for (auto& histogram : bHistogramsCol2){
            histogram.Scale(1.0/histogram.Integral(nbBins1+nbBins2+2,nbBins1+nbBins2+nbBins3+1));
            if (DEBUG_MODE) std::cout << " Pad 3:" << std::endl;
            if (DEBUG_MODE) std::cout << "Integral from " << histogram.GetXaxis()->GetBinLowEdge(nbBins1+nbBins2+2) << " to " << histogram.GetXaxis()->GetBinUpEdge(nbBins1+nbBins2+nbBins3+1) << std::endl;
            histogram.Draw("hist same");
            //Set style
            histogram.SetLineColor(colourMap[histogram.GetName()]);
            histogram.SetLineStyle(styleMap[histogram.GetName()]);
            histogram.SetLineWidth(5);
            gStyle->SetOptStat(0);
            histogram.GetYaxis()->SetRangeUser(1e-3,1.1);
            histogram.GetXaxis()->SetRangeUser(20000,26000);
            histogram.SetTitle("SV mass jW2 (jW1 = 0)");
        }

        canvas.GetPad(4)->cd();
        auto legendTwo = new TLegend(0.78,0.50,0.98,0.90,"Flavours");
        for (auto& histogram : cHistogramsCol0){
            histogram.Scale(1.0/histogram.Integral(1,nbBins1+1));
            if (DEBUG_MODE) std::cout << " Pad 4:" << std::endl;
            if (DEBUG_MODE) std::cout << "Integral from " << histogram.GetXaxis()->GetBinLowEdge(1) << " to " << histogram.GetXaxis()->GetBinUpEdge(nbBins1+1) << std::endl;
            histogram.Draw("hist same");
            //Set style
            histogram.SetLineColor(colourMap[histogram.GetName()]);
            histogram.SetLineStyle(styleMap[histogram.GetName()]);
            histogram.SetLineWidth(5);
            gStyle->SetOptStat(0);
            histogram.GetYaxis()->SetRangeUser(1e-3,1.1);
            histogram.GetXaxis()->SetRangeUser(histogram.GetXaxis()->GetXmin(),6000);
            legendTwo->AddEntry(&histogram,histogram.GetName());
            histogram.SetTitle("");
            histogram.GetYaxis()->SetTitleSize(0.06);
            histogram.GetYaxis()->SetLabelSize(0.06);
            histogram.GetXaxis()->SetLabelSize(0.04);
            histogram.GetXaxis()->SetTitle("");
            histogram.GetXaxis()->ChangeLabelByValue(6000,-1,-1,-1,-1,-1,"10000");
        }
        for (auto& histogram : lHistogramsCol0){
            histogram.Scale(1.0/histogram.Integral(2,nbBins1+1));
            if (DEBUG_MODE) std::cout << " Pad 4:" << std::endl;
            if (DEBUG_MODE) std::cout << "Integral from " << histogram.GetXaxis()->GetBinLowEdge(2) << " to " << histogram.GetXaxis()->GetBinUpEdge(nbBins1+1) << std::endl;
            histogram.Draw("hist same");
            //Set style
            histogram.SetLineColor(colourMap[histogram.GetName()]);
            histogram.SetLineStyle(styleMap[histogram.GetName()]);
            histogram.SetLineWidth(5);
            gStyle->SetOptStat(0);
            histogram.GetYaxis()->SetRangeUser(1e-3,1.1);
            histogram.GetXaxis()->SetRangeUser(0,6000);
            legendTwo->AddEntry(&histogram,histogram.GetName());
        }
        legendTwo->SetTextSize(0.06);
        legendTwo->Draw();

        canvas.GetPad(5)->cd();
        for (auto& histogram : cHistogramsCol1){
            histogram.Scale(1.0/histogram.Integral(nbBins1+2,nbBins1+nbBins2+1));
            if (DEBUG_MODE) std::cout << " Pad 5:" << std::endl;
            if (DEBUG_MODE) std::cout << "Integral from " << histogram.GetXaxis()->GetBinLowEdge(nbBins1+2) << " to " << histogram.GetXaxis()->GetBinUpEdge(nbBins1+nbBins2+1) << std::endl;
            histogram.Draw("hist same");
            //Set style
            histogram.SetLineColor(colourMap[histogram.GetName()]);
            histogram.SetLineStyle(styleMap[histogram.GetName()]);
            histogram.SetLineWidth(5);
            gStyle->SetOptStat(0);
            histogram.GetYaxis()->SetRangeUser(1e-3,1.1);
            histogram.GetXaxis()->SetRangeUser(10000,16000);
            histogram.SetTitle("");
            histogram.GetXaxis()->SetLabelSize(0.04);
            histogram.GetXaxis()->SetTitle("");
            histogram.GetXaxis()->ChangeLabelByValue(10000,-1,-1,-1,-1,-1,"20000");
            histogram.GetXaxis()->ChangeLabelByValue(16000,-1,-1,-1,-1,-1,"20000");
        }
        for (auto& histogram : lHistogramsCol1){
            histogram.Scale(1.0/histogram.Integral(nbBins1+2,nbBins1+nbBins2+1));
            if (DEBUG_MODE) std::cout << " Pad 5:" << std::endl;
            if (DEBUG_MODE) std::cout << "Integral from " << histogram.GetXaxis()->GetBinLowEdge(nbBins1+2) << " to " << histogram.GetXaxis()->GetBinUpEdge(nbBins1+nbBins2+1) << std::endl;
            histogram.Draw("hist same");
            //Set style
            histogram.SetLineColor(colourMap[histogram.GetName()]);
            histogram.SetLineStyle(styleMap[histogram.GetName()]);
            histogram.SetLineWidth(5);
            gStyle->SetOptStat(0);
            histogram.GetYaxis()->SetRangeUser(1e-3,1.1);
            histogram.GetXaxis()->SetRangeUser(10000,16000);
        }

        canvas.GetPad(6)->cd();
        for (auto& histogram : cHistogramsCol2){
            histogram.Scale(1.0/histogram.Integral(nbBins1+nbBins2+2,nbBins1+nbBins2+nbBins3+1));
            if (DEBUG_MODE) std::cout << " Pad 6:" << std::endl;
            if (DEBUG_MODE) std::cout << "Integral from " << histogram.GetXaxis()->GetBinLowEdge(nbBins1+nbBins2+2) << " to " << histogram.GetXaxis()->GetBinUpEdge(nbBins1+nbBins2+nbBins3+1) << std::endl;
            histogram.Draw("hist same");
            //Set style
            histogram.SetLineColor(colourMap[histogram.GetName()]);
            histogram.SetLineStyle(styleMap[histogram.GetName()]);
            histogram.SetLineWidth(5);
            gStyle->SetOptStat(0);
            histogram.GetYaxis()->SetRangeUser(1e-3,1.1);
            histogram.GetXaxis()->SetRangeUser(20000,26000);
            histogram.SetTitle("");
            histogram.GetXaxis()->SetLabelSize(0.04);
            histogram.GetXaxis()->SetTitleSize(0.04);
            histogram.GetXaxis()->ChangeLabelByValue(26000,-1,0,-1,-1,-1,"");
        }
        for (auto& histogram : lHistogramsCol2){
            histogram.Scale(1.0/histogram.Integral(nbBins1+nbBins2+2,nbBins1+nbBins2+nbBins3+1));
            if (DEBUG_MODE) std::cout << " Pad 6:" << std::endl;
            if (DEBUG_MODE) std::cout << "Integral from " << histogram.GetXaxis()->GetBinLowEdge(nbBins1+nbBins2+2) << " to " << histogram.GetXaxis()->GetBinUpEdge(nbBins1+nbBins2+nbBins3+1) << std::endl;
            histogram.Draw("hist same");
            //Set style
            histogram.SetLineColor(colourMap[histogram.GetName()]);
            histogram.SetLineStyle(styleMap[histogram.GetName()]);
            histogram.SetLineWidth(5);
            gStyle->SetOptStat(0);
            histogram.GetYaxis()->SetRangeUser(1e-3,1.1);
            histogram.GetXaxis()->SetRangeUser(20000,26000);
        }
        

        canvas.Print(Form("superPlot_%s.png", recoAlgorithm.c_str()));
    }

    file->Close();
}
void Postprocess::compareFlavourFractions(const std::string& inputFile1, 
                                          const std::string& inputDir1,
                                          const std::string& inputFile2,
                                          const std::string& inputDir2,
                                          const std::string& channelName,
                                          const std::string& outputName,
                                          std::vector<std::string>& jetNames,
                                          const std::string& label1,
                                          const std::string& label2)
{
    if (DEBUG_MODE) std::cout << "Comparing flavor fractions: " << inputFile1 << " vs " << inputFile2 << std::endl;
    
    // === Helper: extract flavor fractions from a file ===
    auto getFlavorFractions = [&](const std::string& baseDir, 
                                   const std::string& inputFile,
                                   const std::string& channel,
                                   std::vector<std::string>& jets) 
    -> std::map<std::string, std::array<double,3>> 
    {
        std::map<std::string, std::array<double,3>> result;
        std::string dirToUse = baseDir.empty() ? m_inputFilesPath : baseDir;
        std::string absolutePath = Form("%s/%s", dirToUse.c_str(), inputFile.c_str());
        
        TFile* file = TFile::Open(absolutePath.c_str(), "READ");
        if(!file){ std::cerr << "Error: could not open " << absolutePath << std::endl; return result; }

        for(const auto& jetName : jets){
            std::string svMassPath = m_systematicName + channel + "/" + jetName + "_SV_mass_" + channel;
            TH1D* hSV = dynamic_cast<TH1D*>(file->Get(svMassPath.c_str()));
            if(!hSV) continue;
            double total = hSV->Integral(1, -1);
            if(total <= 0) continue;

            std::string flavPath = m_systematicName + channel + "/" + jetName + "_Flavour_" + channel;
            TH1D* hFlav = dynamic_cast<TH1D*>(file->Get(flavPath.c_str()));
            if(!hFlav) continue;

            double light  = 100.0 * hFlav->GetBinContent(1) / total;
            double charm  = 100.0 * hFlav->GetBinContent(5) / total;
            double bottom = 100.0 * hFlav->GetBinContent(6) / total;
            result[jetName] = {light, charm, bottom};
        }
        file->Close(); delete file;
        return result;
    };

    auto fractions1 = getFlavorFractions(inputDir1, inputFile1, channelName, jetNames);
    auto fractions2 = getFlavorFractions(inputDir2, inputFile2, channelName, jetNames);
    
    if(fractions1.empty() || fractions2.empty()){
        std::cerr << "Error: could not extract flavor fractions" << std::endl;
        return;
    }

    // === Canvas setup - matching working function style ===
    static int uniqueCounter = 0;
    TCanvas* canvas = new TCanvas(Form("c_flavComp_%d", uniqueCounter++), 
                                   "Flavor Fraction Comparison", 1000, 800);
    canvas->SetFillColor(kWhite);
    
    TPad* padMain = new TPad(Form("padMain_%d", uniqueCounter++), "Main", 0, 0.32, 1, 1.0);
    TPad* padRatio = new TPad(Form("padRatio_%d", uniqueCounter++), "Ratio", 0, 0.0, 1, 0.32);
    
    padMain->SetBottomMargin(0.01); padMain->SetLeftMargin(0.12); padMain->SetRightMargin(0.04);
    padRatio->SetTopMargin(0.01); padRatio->SetBottomMargin(0.30); padRatio->SetLeftMargin(0.12); padRatio->SetRightMargin(0.04);
    padRatio->SetGridy();
    padMain->Draw(); 
    padRatio->Draw();
    
    gStyle->SetOptStat(0);
    
    // === Create histograms: 3 bins for flavors ===
    const int nFlavors = 3;
    std::vector<std::string> flavorLabels = {"Light", "Charm", "Bottom"};
    
    const auto& jet = jetNames[0];
    
    TH1D* hConfig1 = new TH1D(Form("hConfig1_%d", uniqueCounter++), "", nFlavors, 0, nFlavors);
    TH1D* hConfig2 = new TH1D(Form("hConfig2_%d", uniqueCounter++), "", nFlavors, 0, nFlavors);
    
    for(int f = 0; f < nFlavors; f++){
        if(fractions1.count(jet)) hConfig1->SetBinContent(f+1, fractions1[jet][f]);
        if(fractions2.count(jet)) hConfig2->SetBinContent(f+1, fractions2[jet][f]);
        
        hConfig1->GetXaxis()->SetBinLabel(f+1, flavorLabels[f].c_str());
        hConfig2->GetXaxis()->SetBinLabel(f+1, flavorLabels[f].c_str());
    }
    
    // === MAIN pad ===
    padMain->cd();
    
    hConfig1->SetTitle("");
    hConfig1->GetYaxis()->SetTitle("Fraction [%]");
    hConfig1->GetYaxis()->SetRangeUser(0, 110);
    hConfig1->GetYaxis()->SetTitleSize(0.05); 
    hConfig1->GetYaxis()->SetLabelSize(0.045);
    hConfig1->GetYaxis()->SetTitleOffset(1.1);
    hConfig1->GetXaxis()->SetLabelSize(0);  // Hide on main
    hConfig1->GetXaxis()->SetTitle("");
    
    // Style for bar drawing
    hConfig1->SetFillColorAlpha(kBlue, 0.6);
    hConfig1->SetLineColor(kBlack); 
    hConfig1->SetLineWidth(2);
    hConfig1->SetBarWidth(0.3); 
    hConfig1->SetBarOffset(0.0);
    
    hConfig2->SetFillColorAlpha(kRed, 0.4);
    hConfig2->SetLineColor(kBlack); 
    hConfig2->SetLineWidth(2);
    hConfig2->SetBarWidth(0.3); 
    hConfig2->SetBarOffset(0.3);
    
    hConfig1->Draw("B");
    hConfig2->Draw("B SAME");
    
    // Legend
    TLegend* leg = new TLegend(0.70, 0.75, 0.95, 0.90);
    leg->SetTextSize(0.04);
    TBox* box1 = new TBox(); box1->SetFillColorAlpha(kBlue, 0.6); box1->SetLineColor(kBlack);
    TBox* box2 = new TBox(); box2->SetFillColorAlpha(kRed, 0.4); box2->SetLineColor(kBlack);
    leg->AddEntry(box1, label1.c_str(), "f");
    leg->AddEntry(box2, label2.c_str(), "f");
    leg->SetBorderSize(0); leg->SetFillColor(kWhite);
    leg->Draw();
    
    // === RATIO pad ===
    padRatio->cd();
    
    TH1D* hRatio = static_cast<TH1D*>(hConfig2->Clone(Form("hRatio_%d", uniqueCounter++)));
    hRatio->SetDirectory(nullptr);
    hRatio->Divide(hConfig1);
    
    // Adaptive y-range
    double minR = 1e9, maxR = -1e9;
    for(int i = 1; i <= hRatio->GetNbinsX(); i++){
        double v = hRatio->GetBinContent(i);
        if(std::isfinite(v) && v > 0){
            minR = std::min(minR, v);
            maxR = std::max(maxR, v);
        }
    }
    if(minR == 1e9) minR = 0.8;
    if(maxR == -1e9) maxR = 1.2;
    double padding = 0.2 * (maxR - minR);
    double yMin = std::max(0.0, minR - padding);
    double yMax = maxR + padding;
    
    hRatio->SetTitle("");
    hRatio->GetYaxis()->SetTitle("Ratio");
    hRatio->GetYaxis()->SetTitleSize(0.12); 
    hRatio->GetYaxis()->SetLabelSize(0.10);
    hRatio->GetYaxis()->SetTitleOffset(0.45);
    hRatio->GetYaxis()->SetNdivisions(505);
    hRatio->GetYaxis()->SetRangeUser(yMin, yMax);
    
    hRatio->GetXaxis()->SetTitle("");
    hRatio->GetXaxis()->SetTitleSize(0.14); 
    hRatio->GetXaxis()->SetLabelSize(0.12);
    hRatio->GetXaxis()->SetTitleOffset(0.9);
    
    hRatio->SetLineColor(kBlack); 
    hRatio->SetMarkerColor(kBlack);
    hRatio->SetMarkerStyle(20); 
    hRatio->SetMarkerSize(0.9); 
    hRatio->SetLineWidth(2);
    
    hRatio->Draw("E1");
    
    TLine* unity = new TLine(0, 1.0, nFlavors, 1.0);
    unity->SetLineStyle(2); 
    unity->SetLineColor(kGray+2); 
    unity->SetLineWidth(2);
    unity->Draw("same");
    
    // === Title ===
    padMain->cd();
    TLatex latex; latex.SetNDC(); latex.SetTextSize(0.045); latex.SetTextFont(42);
    latex.DrawLatex(0.14, 0.93, Form("%s vs %s | Channel: %s", 
                                     label1.c_str(), label2.c_str(), channelName.c_str()));
    
    // === Save - CRITICAL: canvas->cd() before SaveAs() ===
    canvas->cd();
    canvas->SaveAs(outputName.c_str());
    
    // Cleanup
    delete leg; delete unity; delete box1; delete box2;
    delete padMain; delete padRatio;
    delete hConfig1; delete hConfig2; delete hRatio;
    delete canvas;
    
    std::cout << "Saved flavor fraction comparison to " << outputName << std::endl;
}
void Postprocess::produceMSVRatioPlots(const std::string& inputFile1,
                                       const std::string& inputDir1,
                                       const std::string& inputFile2,
                                       const std::string& inputDir2,
                                       const std::string& channelName,
                                       const std::string& jetName,
                                       const std::string& outputBaseName,
                                       const std::string& flavor,
                                       bool drawLogY,
                                       bool drawRatioPanel,
                                       const std::string& label1,
                                       const std::string& label2,
                                       bool loopOverRegions)
{
    TH1::AddDirectory(kFALSE);
    
    if (DEBUG_MODE) std::cout << "Producing mSV ratio plots: " << inputFile1 << " vs " << inputFile2 << std::endl;
    
    static int uniqueCounter = 0;  // For unique object names
    
    // === Helper: extract clean label ===
    auto getLabel = [](const std::string& path) -> std::string {
        std::string name = path;
        size_t lastSlash = name.find_last_of('/');
        if(lastSlash != std::string::npos) name = name.substr(lastSlash+1);
        size_t dot = name.find_last_of('.');
        if(dot != std::string::npos) name = name.substr(0, dot);
        if(name.find("_run2") != std::string::npos) name = name.substr(0, name.find("_run2"));
        if(name.find("Zll_Z_jets_") == 0) name = name.substr(std::string("Zll_Z_jets_").length());
        return name;
    };
    
    std::string legLabel1 = label1.empty() ? getLabel(inputFile1) : label1;
    std::string legLabel2 = label2.empty() ? getLabel(inputFile2) : label2;
    
    // === Helper: get normalized mSV histogram ===
    auto getMSVHist = [&](const std::string& baseDir, const std::string& inputFile, 
                          const std::string& channel, const std::string& jet,
                          const std::string& flav, const std::string& regionSuffix = "") -> TH1D*
    {
        std::string dirToUse = baseDir.empty() ? m_inputFilesPath : baseDir;
        std::string absolutePath = Form("%s/%s", dirToUse.c_str(), inputFile.c_str());
        
        TFile* file = TFile::Open(absolutePath.c_str(), "READ");
        if(!file) return nullptr;
        
        std::string fullChannel = regionSuffix.empty() ? channel : regionSuffix;
        std::string histPath = m_systematicName + fullChannel + "/" + jet + "_SV_mass_" + fullChannel;
        
        TH1D* h = dynamic_cast<TH1D*>(file->Get(histPath.c_str()));
        if(!h) { file->Close(); delete file; return nullptr; }
        
        TH1D* hNorm = static_cast<TH1D*>(h->Clone(Form("hNorm_%s_%d", flav.c_str(), uniqueCounter++)));
        hNorm->SetDirectory(nullptr);
        double integral = hNorm->Integral(0, hNorm->GetNbinsX() + 1);
        if(integral > 0) hNorm->Scale(1.0 / integral);
        
        file->Close(); delete file;
        return hNorm;
    };
    
    // === Helper: discover sub-regions ===
    auto getRegions = [&](const std::string& baseDir, const std::string& inputFile, 
                          const std::string& baseChannel) -> std::vector<std::string>
    {
        std::vector<std::string> regions;
        std::string dirToUse = baseDir.empty() ? m_inputFilesPath : baseDir;
        std::string absolutePath = Form("%s/%s", dirToUse.c_str(), inputFile.c_str());
        
        TFile* file = TFile::Open(absolutePath.c_str(), "READ");
        if(!file) return regions;
        
        if(!file->GetDirectory(m_systematicName.c_str())){ file->Close(); delete file; return regions; }
        file->cd(m_systematicName.c_str());
        
        TList* keys = gDirectory->GetListOfKeys();
        for(TObject* obj : *keys){
            TKey* key = dynamic_cast<TKey*>(obj);
            if(!key) continue;
            std::string region = key->GetName();
            if(region.find(baseChannel) == 0 || region.find("_" + baseChannel) != std::string::npos){
                if(region != baseChannel) regions.push_back(region);
            }
        }
        file->Close(); delete file;
        return regions;
    };
    
    // === Core plotting function for one region ===
    auto plotOneRegion = [&](const std::string& regionSuffix, const std::string& outputSuffix) -> bool
    {
        TH1D* h1 = getMSVHist(inputDir1, inputFile1, channelName, jetName, flavor, regionSuffix);
        TH1D* h2 = getMSVHist(inputDir2, inputFile2, channelName, jetName, flavor, regionSuffix);
        
        if(!h1 || !h2){
            if(DEBUG_MODE) std::cout << "Skipping region " << regionSuffix << ": histograms not found" << std::endl;
            delete h1; delete h2;
            return false;
        }
        
        if(DEBUG_MODE){
            std::cout << "DEBUG: h1 entries=" << h1->GetEntries() << " integral=" << h1->Integral() << std::endl;
            std::cout << "DEBUG: h2 entries=" << h2->GetEntries() << " integral=" << h2->Integral() << std::endl;
        }
        
        // === Canvas setup ===
        TCanvas* canvas = new TCanvas(Form("c_msvRatio_%d", uniqueCounter++), "mSV Shape Ratio", 800, drawRatioPanel ? 1000 : 600);
        canvas->SetFillColor(kWhite);
        
        TPad *pad1 = nullptr, *pad2 = nullptr;
        if(drawRatioPanel){
            pad1 = new TPad(Form("pad1_%d", uniqueCounter++), "Main", 0, 0.32, 1, 1.0);
            pad2 = new TPad(Form("pad2_%d", uniqueCounter++), "Ratio", 0, 0.0, 1, 0.32);
            pad1->SetBottomMargin(0.01); pad1->SetLeftMargin(0.12); pad1->SetRightMargin(0.04);
            if(drawLogY) pad1->SetLogy();
            pad2->SetTopMargin(0.01); pad2->SetBottomMargin(0.30); pad2->SetLeftMargin(0.12); pad2->SetRightMargin(0.04);
            pad2->SetGridy();
            pad1->Draw(); pad2->Draw();
        } else {
            pad1 = new TPad(Form("pad1_%d", uniqueCounter++), "Main", 0, 0, 1, 1);
            pad1->SetLeftMargin(0.12); pad1->SetRightMargin(0.04); pad1->SetBottomMargin(0.12);
            if(drawLogY) pad1->SetLogy();
            pad1->Draw();
        }
        
        // === Draw main distributions on pad1 ===
        pad1->cd();
        
        h1->SetLineColor(kBlue); h1->SetLineWidth(2); h1->SetMarkerColor(kBlue); h1->SetMarkerStyle(20);
        h2->SetLineColor(kRed); h2->SetLineWidth(2); h2->SetMarkerColor(kRed); h2->SetMarkerStyle(20);
        h1->SetTitle(""); 
        h1->GetXaxis()->SetTitle("Secondary Vertex Mass [MeV]");
        h1->GetYaxis()->SetTitle("Normalized Density"); 
        h1->GetYaxis()->SetTitleOffset(1.2);
        if(drawRatioPanel) h1->GetXaxis()->SetLabelSize(0);
        
        h1->Draw("E1");
        h2->Draw("E1 SAME");
        
        TLegend* leg = new TLegend(0.65, 0.75, 0.90, 0.90);
        leg->AddEntry(h1, legLabel1.c_str(), "pl");
        leg->AddEntry(h2, legLabel2.c_str(), "pl");
        leg->SetBorderSize(0); leg->Draw();
        
        // === Draw ratio panel on pad2 ===
        if(drawRatioPanel && pad2){
            pad2->cd();
            
            // Clone with unique name + SetDirectory(nullptr) - CRITICAL
            TH1D* ratio = static_cast<TH1D*>(h2->Clone(Form("ratio_%d", uniqueCounter++)));
            ratio->SetDirectory(nullptr);
            
            // Simple Divide() like working function
            ratio->Divide(h1);
            
            // Adaptive y-range - scan bins
            double minR = 1e9, maxR = -1e9;
            for(int i = 1; i <= ratio->GetNbinsX(); i++){
                double v = ratio->GetBinContent(i);
                if(std::isfinite(v) && v > 0){
                    minR = std::min(minR, v);
                    maxR = std::max(maxR, v);
                }
            }
            if(minR == 1e9) minR = 0.8;
            if(maxR == -1e9) maxR = 1.2;
            double padding = 0.2 * (maxR - minR);
            double yMin = std::max(0.0, minR - padding);
            double yMax = maxR + padding;
            
            // Style BEFORE drawing
            ratio->SetTitle("");
            ratio->GetXaxis()->SetTitle("Secondary Vertex Mass [MeV]");
            ratio->GetXaxis()->SetTitleSize(0.14); 
            ratio->GetXaxis()->SetLabelSize(0.12);
            ratio->GetXaxis()->SetTitleOffset(0.9);
            
            ratio->GetYaxis()->SetTitle("Ratio");
            ratio->GetYaxis()->SetTitleSize(0.12); 
            ratio->GetYaxis()->SetLabelSize(0.10);
            ratio->GetYaxis()->SetTitleOffset(0.45);
            ratio->GetYaxis()->SetNdivisions(505);
            ratio->GetYaxis()->SetRangeUser(yMin, yMax);  // SET BEFORE Draw()
            
            ratio->SetLineColor(kBlack); 
            ratio->SetMarkerColor(kBlack);
            ratio->SetMarkerStyle(20); 
            ratio->SetMarkerSize(0.9); 
            ratio->SetLineWidth(2);
            
            // Draw with "E1" like working function
            ratio->Draw("E1");
            
            // Unity line AFTER drawing
            TLine* unity = new TLine(h1->GetXaxis()->GetXmin(), 1.0, h1->GetXaxis()->GetXmax(), 1.0);
            unity->SetLineStyle(2); 
            unity->SetLineColor(kGray+2); 
            unity->SetLineWidth(2);
            unity->Draw("same");
            
            delete ratio;
            delete unity;
        }
        
        // === Title on main pad ===
        pad1->cd();
        TLatex latex; latex.SetNDC(); latex.SetTextSize(0.045); latex.SetTextFont(42);
        std::string regionLabel = regionSuffix.empty() ? "" : Form(" | %s", regionSuffix.c_str());
        latex.DrawLatex(0.14, 0.93, Form("%s vs %s | %s | %s%s", 
                                         legLabel1.c_str(), legLabel2.c_str(), 
                                         channelName.c_str(), jetName.c_str(), regionLabel.c_str()));
        if(flavor != "all") latex.DrawLatex(0.14, 0.88, Form("Flavor: %s", flavor.c_str()));
        
        // === Save - CRITICAL: canvas->cd() before SaveAs() ===
        std::string finalOutput = outputBaseName + outputSuffix + ".png";
        canvas->cd();
        canvas->SaveAs(finalOutput.c_str());
        
        // Cleanup
        delete leg;
        delete pad1; if(pad2) delete pad2;
        delete canvas;
        delete h1; delete h2;
        
        std::cout << "Saved: " << finalOutput << std::endl;
        return true;
    };
    
    // === Execute: single region or loop ===
    if(!loopOverRegions){
        plotOneRegion("", "");
    } else {
        std::vector<std::string> regions = getRegions(inputDir1, inputFile1, channelName);
        if(regions.empty()){
            std::cout << "No sub-regions found for " << channelName << ", plotting inclusive" << std::endl;
            plotOneRegion("", "");
        } else {
            std::cout << "Found " << regions.size() << " sub-regions, plotting each..." << std::endl;
            for(const auto& region : regions){
                std::string suffix = "_" + region;
                for(char& c : suffix) if(c == '/') c = '_';
                plotOneRegion(region, suffix);
            }
        }
    }
}
