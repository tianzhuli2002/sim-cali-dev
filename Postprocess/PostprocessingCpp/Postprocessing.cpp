// This file contains the class that serves as the main entry point for the postprocessing of the analysis results.
#include<string>
#include<vector>
#include<iostream>
#include<map>
#include<utility>
#include<cmath>
#include <TKey.h>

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
        if (DEBUG_MODE) std::cout << "SV mass bin (-10,0): " << svMassHistogram->GetBinContent(1) << std::endl;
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
  
    TFile* outputFile = new TFile("FlavourFractions.root", "UPDATE");
    gDirectory = outputFile;
    histogram->SetDirectory(outputFile);
    outputFile->Write();
    outputFile->Close(); // THIS DELETES ALL OBJECTS IN MEMORY!
    file->Close();

    std::cout << "Saved at " << outputFile->GetName() << "!" << std::endl;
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
        if (DEBUG_MODE) std::cout << "SV mass bin (-10,0): " << svMassHistogram->GetBinContent(1) << std::endl;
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
}

  

void Postprocess::flavourFractionNominalComparison(VecStr& jetNames){ //Draw nominal flavour fractions on same canvas for HyPER and KLF
    std::string flavourPath = "FlavourFractions.root";
    // STEP 1: Open the input file
    TFile* file = TFile::Open(flavourPath.c_str(),"READ");
    if(!file){
        std::cerr << "Error: could not open the file " << flavourPath << std::endl;
        return;
    }

    // STEP 2: Get the wanted flavour fraction histograms
    std::vector<std::string> histNames = {"flavourFractions_Electron_basic_final_KLF_B", "flavourFractions_Electron_basic_final_HyPER_B","flavourFractions_Muon_basic_final_KLF_B","flavourFractions_Muon_basic_final_HyPER_B"};
    std::vector<TH1D*> histograms(histNames.size());
    for (size_t i=0; i < histNames.size(); i++){
        histograms[i] = dynamic_cast<TH1D*>(file->Get(histNames[i].c_str()));
        if(!histograms[i]){
            std::cerr << "Error: could not retrieve the histogram " << histNames[i] << " from the file " << flavourPath << std::endl;
            return;
        }
    }

    // Draw the KLF and HyPER histograms together
    Double_t legX1=0.70;
    Double_t legY1=0.78;
    Double_t legX2=0.90; 
    Double_t legY2=0.90;

    //First the electron (b-enhanced) channel
    auto legend_b = new TLegend(legX1,legY1,legX2,legY2);

    TCanvas* c_b = new TCanvas("c_b", "b-enhanced", 800, 600);
    gStyle->SetOptStat(0);

    histograms[0]->SetLineColor(kRed);
    histograms[0]->SetMarkerColor(kRed);
    histograms[0]->SetTitle("Flavour Fractions");

    for(int i{0}; i < 4; i++){
        histograms[0]->GetXaxis()->SetBinLabel(i*3+1, (jetNames[i]+"_light").c_str());
        histograms[0]->GetXaxis()->SetBinLabel(i*3+2, (jetNames[i]+"_charm").c_str());
        histograms[0]->GetXaxis()->SetBinLabel(i*3+3, (jetNames[i]+"_bottom").c_str());
    }

    legend_b->AddEntry(histograms[0],"KLF","l");
    legend_b->AddEntry(histograms[1],"HyPER","l");
    
    histograms[1]->SetLineColor(kBlue);
    histograms[1]->SetMarkerColor(kBlue);

    histograms[0]->Draw();
    histograms[1]->Draw("SAME");

    legend_b->Draw();

    c_b->SaveAs("flavourFractions_KLF_HyPER_Electron.png");

    //Then the muon (lc-enhanced) channel
    auto legend_lc = new TLegend(legX1,legY1,legX2,legY2);

    TCanvas* c_lc = new TCanvas("c_lc", "lc-enhanced", 800, 600);
    gStyle->SetOptStat(0);

    histograms[2]->SetLineColor(kRed);
    histograms[2]->SetMarkerColor(kRed);
    histograms[2]->SetTitle("Flavour Fractions");

    for(int i{0}; i < 4; i++){
        histograms[2]->GetXaxis()->SetBinLabel(i*3+1, (jetNames[i]+"_light").c_str());
        histograms[2]->GetXaxis()->SetBinLabel(i*3+2, (jetNames[i]+"_charm").c_str());
        histograms[2]->GetXaxis()->SetBinLabel(i*3+3, (jetNames[i]+"_bottom").c_str());
    }

    legend_lc->AddEntry(histograms[2],"KLF","l");
    legend_lc->AddEntry(histograms[3],"HyPER","l");
    
    histograms[3]->SetLineColor(kBlue);
    histograms[3]->SetMarkerColor(kBlue);

    histograms[2]->Draw();
    histograms[3]->Draw("SAME");

    legend_lc->Draw();

    c_lc->SaveAs("flavourFractions_KLF_HyPER_Muon.png");

    file->Close();
    delete file;
}



void Postprocess::splitByPt(const std::string& inputFileName, const std::string& baseNameMultiDHistogram ,const VecFloat& ptValues, bool writeToNewFile){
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
        TH2D* twoDHistogram = nullptr;
        TH3D* threeDHistogram = nullptr;
        // Try to get either a 2d or 3d histogram
        gDirectory->GetObject(Form("%s/%s",regionName.c_str(),histogramName.c_str()),twoDHistogram);
        gDirectory->GetObject(Form("%s/%s",regionName.c_str(),histogramName.c_str()),threeDHistogram);

        // Check for weird behaviour
        if(!twoDHistogram && !threeDHistogram){
            std::cerr << "Error: histogram " << histogramName << " is not a 2D or 3D double histogram." << std::endl;
            return;
        }

        if(twoDHistogram && threeDHistogram){
            std::cerr << "Error: histogram " << histogramName << " is both a 2D and 3D double histogram." << std::endl;
            return;
        }

        // Processing 2D histograms
        // We assume that the variable that is going to be split by pT is the x-axis
        if(!threeDHistogram) {
            // 2D for the electron channel only
            if (regionName.find("Muon") != std::string::npos) continue;
            if (DEBUG_MODE) std::cout << "Processing 2D histogram " << histogramName << std::endl;
            // Check that the y-axis is sliced in 5 GeV bins originally.
            int nBinsY = twoDHistogram->GetNbinsY();
            float rangeY = twoDHistogram->GetYaxis()->GetXmax() - twoDHistogram->GetYaxis()->GetXmin();
            if (5*nBinsY != int(rangeY)) {
                std::cerr << "Error: the y-axis of the histogram " << histogramName << " is not sliced in 5 GeV bins." << std::endl;
                return;
            }
            // Get the bin numbers for each pT value, this is expected by the projection function applied in the next step.
            VecInt binNumbers{};
            for (const auto& ptValue : ptValues){
                int binNumber = twoDHistogram->GetYaxis()->FindBin(ptValue);
                binNumbers.push_back(binNumber);
            }

            // Store the histograms by projecting the 2D histogram
            for(std::size_t i{0}; i < binNumbers.size()-1; i++){
                std::string resultHistogramName = "jet_bLep_SV_mass_pt"+std::to_string(int(ptValues[i]))+"to"+std::to_string(int(ptValues[i+1]))+"_"+regionName;
                TH1D* histogram = twoDHistogram->ProjectionX(resultHistogramName.c_str(),binNumbers[i],binNumbers[i+1]);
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
                int binNumber = threeDHistogram->GetYaxis()->FindBin(ptValue);
                binNumbersZ.push_back(binNumber);
            }

            // Store the histograms by projecting the 3D histogram
            for(std::size_t y{0}; y < binNumbersY.size()-1; y++){
                for(std::size_t z{0}; z < binNumbersZ.size()-1; z++){
                    std::string yLabel = std::to_string(int(ptValues[y]))+"to"+std::to_string(int(ptValues[y+1]));
                    std::string zLabel = std::to_string(int(ptValues[z]))+"to"+std::to_string(int(ptValues[z+1]));
                    std::string resultHistogramName = "jet_bLep_SV_mass_ptW1_"+yLabel+"_ptW2_"+zLabel+"_"+regionName;
                    TH1D* histogram = threeDHistogram->ProjectionX(resultHistogramName.c_str(),binNumbersY[y],binNumbersY[y+1],binNumbersZ[z],binNumbersZ[z+1]);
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


void Postprocess::splitByPtZll(const std::string& inputFileName, const std::string& baseNameMultiDHistogram ,const VecFloat& ptValues, bool writeToNewFile){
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
        TH2D* twoDHistogram = nullptr;
        //TH3D* threeDHistogram = nullptr;
        // Try to get either a 2d or 3d histogram
        gDirectory->GetObject(Form("%s/%s",regionName.c_str(),histogramName.c_str()),twoDHistogram);
        //Directory->GetObject(Form("%s/%s",regionName.c_str(),histogramName.c_str()),threeDHistogram);

        // Check for weird behaviour
        if(!twoDHistogram){
            std::cerr << "Error: histogram " << histogramName << " is not a 2D or 3D double histogram." << std::endl;
            return;
        }

        // if(twoDHistogram && threeDHistogram){
        //     std::cerr << "Error: histogram " << histogramName << " is both a 2D and 3D double histogram." << std::endl;
        //     return;
        // }

        // Processing 2D histograms
        // We assume that the variable that is going to be split by pT is the x-axis
        //if (regionName.find("Electron") != std::string::npos) continue;
            // 2D for the electron channel only
            //if (regionName.find("Muon") != std::string::npos) continue;
        if (DEBUG_MODE) std::cout << "Processing 2D histogram " << histogramName << std::endl;
        // Check that the y-axis is sliced in 5 GeV bins originally.
        int nBinsY = twoDHistogram->GetNbinsY();
        float rangeY = twoDHistogram->GetYaxis()->GetXmax() - twoDHistogram->GetYaxis()->GetXmin();
        if (5*nBinsY != int(rangeY)) {
            std::cerr << "Error: the y-axis of the histogram " << histogramName << " is not sliced in 5 GeV bins." << std::endl;
            return;
        }
        // Get the bin numbers for each pT value, this is expected by the projection function applied in the next step.
        VecInt binNumbers{};
        for (const auto& ptValue : ptValues){
            int binNumber = twoDHistogram->GetYaxis()->FindBin(ptValue);
            binNumbers.push_back(binNumber);
        }

        // Store the histograms by projecting the 2D histogram
        for(std::size_t i{0}; i < binNumbers.size()-1; i++){
            std::string resultHistogramName = "jet1_SV_mass_pt"+std::to_string(int(ptValues[i]))+"to"+std::to_string(int(ptValues[i+1]))+"_"+regionName;
            TH1D* histogram = twoDHistogram->ProjectionX(resultHistogramName.c_str(),binNumbers[i],binNumbers[i+1]);
            resultHistograms.push_back({regionName, histogram});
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
            histogram->Scale(1.0, "width");
            {
                const double integral = histogram->Integral(0, -1, "width");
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

        // STEP 3b: Do blc-enhanced region
        delete canvas;
        canvas = new TCanvas("canvas", "canvas", 800, 600);
        std::vector<double> rebining{-10, 0, 500, 1000, 1500, 2000, 3000, 4000, 10000, 10500, 11000, 11500, 12000, 13000, 14000, 20000, 20500, 21000, 21500, 22000, 23000, 24000, 30000};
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
                const double integral = histogram->Integral(0, -1, "width");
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
        refHistogram->GetXaxis()->SetRangeUser(0,6000);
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
                const double integral = histogram->Integral(0, -1, "width");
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
            const double integral = histogram->Integral(0, -1, "width");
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
        refHistogram->GetXaxis()->SetRangeUser(0,6000);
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


void Postprocess::produceSVMassPerFlavourPlotsZll(
    const std::string& inputFileName,
    bool drawRatio)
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

    const double svMassMax = 6000.0;
    const int targetSVMassBins = 30;

    std::map<std::string,int> colourMap{
        {"l",46},{"c",38},{"b",41}
    };

    int uniqueCounter = 0;
    const std::string outDir = "plots/Zll_SVmassPerFlavour";
    gSystem->mkdir(outDir.c_str(), true);

    auto normaliseShape = [&](TH1D* h){
        const double integral = h->Integral(0, -1);
        if (!std::isfinite(integral) || integral <= 0.0) {
            if (DEBUG_MODE) {
                std::cerr << "Warning: normaliseShape integral="
                          << integral
                          << " for hist \"" << h->GetName()
                          << "\"" << std::endl;
            }
            return;
        }
        h->Scale(1.0 / integral);
    };

    // Optional: open split-by-pt file to read already-projected 1D histograms.
    // This avoids doing TH2 projections here.
    const std::string splitByPtPath =
        Form("%s/splitByPt/%s", m_inputFilesPath.c_str(), inputFileName.c_str());
    TFile* fileSplit = TFile::Open(splitByPtPath.c_str(), "READ");
    if (!fileSplit || fileSplit->IsZombie()) {
        if (DEBUG_MODE) {
            std::cerr << "Info: could not open split-by-pt file "
                      << splitByPtPath
                      << " (pt-binned plots will be skipped)" << std::endl;
        }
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
            padTop = new TPad(Form("padTop_%d",
                        uniqueCounter++),
                        "padTop", 0.0,0.30,1.0,1.0);
            padBot = new TPad(Form("padBot_%d",
                        uniqueCounter++),
                        "padBot", 0.0,0.0,1.0,0.30);

            padTop->SetBottomMargin(0.02);
            padBot->SetTopMargin(0.06);
            padBot->SetBottomMargin(0.38);
            padBot->SetLeftMargin(0.12);
            padBot->SetRightMargin(0.04);
            padBot->Draw();
        }
        else {
            padTop = new TPad(Form("padTop_%d",
                        uniqueCounter++),
                        "padTop", 0.0,0.0,1.0,1.0);
            padTop->SetBottomMargin(0.12);
        }

        padTop->SetLeftMargin(0.12);
        padTop->SetRightMargin(0.04);
        padTop->Draw();
    };

    auto drawRatioBlock = [&](TH1D* hB,
                               TH1D* hC,
                               TH1D* hL,
                               TPad* padBot){

        if (!drawRatio) return;

        padBot->cd();
        padBot->SetGridy();

        TH1D* ratioBC =
            dynamic_cast<TH1D*>(hB->Clone(
                Form("ratioBC_%d",uniqueCounter++)));
        TH1D* ratioBL =
            dynamic_cast<TH1D*>(hB->Clone(
                Form("ratioBL_%d",uniqueCounter++)));

        ratioBC->SetDirectory(nullptr);
        ratioBL->SetDirectory(nullptr);

        for (int i=1;i<=ratioBC->GetNbinsX();++i){
            const double b=hB->GetBinContent(i);
            const double c=hC->GetBinContent(i);
            const double l=hL->GetBinContent(i);

            ratioBC->SetBinContent(i,
                (c>0.0? b/c:0.0));
            ratioBL->SetBinContent(i,
                (l>0.0? b/l:0.0));

            ratioBC->SetBinError(i,0.0);
            ratioBL->SetBinError(i,0.0);
        }

        ratioBC->SetLineColor(colourMap["c"]);
        ratioBL->SetLineColor(colourMap["l"]);
        ratioBC->SetLineWidth(3);
        ratioBL->SetLineWidth(3);

        ratioBC->GetXaxis()->SetTitle("SV mass jet1 [MeV]");
        ratioBC->GetYaxis()->SetTitle("b / x");
        ratioBC->GetYaxis()->SetRangeUser(0.0,4.0);

        ratioBC->GetXaxis()->SetLabelSize(0.10);
        ratioBC->GetXaxis()->SetTitleSize(0.11);
        ratioBC->GetXaxis()->SetTitleOffset(1.05);

        ratioBC->GetYaxis()->SetLabelSize(0.10);
        ratioBC->GetYaxis()->SetTitleSize(0.10);
        ratioBC->GetYaxis()->SetTitleOffset(0.55);

        ratioBC->Draw("hist");
        ratioBL->Draw("hist same");

        TLine unityLine(
            ratioBC->GetXaxis()->GetXmin(), 1.0,
            ratioBC->GetXaxis()->GetXmax(), 1.0);
        unityLine.SetLineColor(kBlack);
        unityLine.SetLineStyle(2);
        unityLine.Draw("same");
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

                TH1D* h1 = dynamic_cast<TH1D*>(
                    src->Clone(Form("h_%d", uniqueCounter++)));
                if(!h1) return (TH1D*)nullptr;

                h1->SetDirectory(nullptr);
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
                    hB->GetXaxis()->SetLabelSize(0.0);
                }
                else{
                    hB->GetXaxis()->SetTitle("SV mass jet1 [MeV]");
                }

                hB->GetYaxis()->SetTitle("Density");
                hB->GetYaxis()->SetRangeUser(1e-6, 2.0);

                hB->Draw("hist");
                hC->Draw("hist same");
                hL->Draw("hist same");

                drawRatioBlock(hB, hC, hL, padBot);

                std::string outName;
                if (isInclusivePt) {
                    outName = Form(
                        "%s/Zll_SVmassPerFlavour_%sPCBTWP%s_inclusive_pt.png",
                        outDir.c_str(),
                        tagState.c_str(),
                        wp.c_str());
                }
                else {
                    outName = Form(
                        "%s/Zll_SVmassPerFlavour_%sPCBTWP%s_pt%dto%d.png",
                        outDir.c_str(),
                        tagState.c_str(),
                        wp.c_str(),
                        ptLow, ptHigh);
                }

                canvas->SaveAs(outName.c_str());

                delete padBot;
                delete padTop;
                delete canvas;
                delete hL;
                delete hC;
                delete hB;
            }

            auto addHist = [&](TH1D*& sum, TH1D* h){
                if (!h) return;
                if (!sum) {
                    sum = h;
                }
                else {
                    sum->Add(h);
                    delete h;
                }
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

            hLsum->SetLineWidth(3);
            hCsum->SetLineWidth(3);
            hBsum->SetLineWidth(3);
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
                hBsum->GetXaxis()->SetLabelSize(0.0);
            }
            else{
                hBsum->GetXaxis()->SetTitle("SV mass jet1 [MeV]");
            }

            hBsum->GetYaxis()->SetTitle("Density");
            hBsum->GetYaxis()->SetRangeUser(1e-6, 2.0);

            hBsum->Draw("hist");
            hCsum->Draw("hist same");
            hLsum->Draw("hist same");

            drawRatioBlock(hBsum, hCsum, hLsum, padBot);

            std::string outName;
            if (isInclusivePt) {
                outName = Form(
                    "%s/Zll_SVmassPerFlavour_%sPCBTWPall_inclusive_pt.png",
                    outDir.c_str(),
                    tagState.c_str());
            }
            else {
                outName = Form(
                    "%s/Zll_SVmassPerFlavour_%sPCBTWPall_pt%dto%d.png",
                    outDir.c_str(),
                    tagState.c_str(),
                    ptLow, ptHigh);
            }

            canvas->SaveAs(outName.c_str());

            delete padBot;
            delete padTop;
            delete canvas;
            delete hLsum;
            delete hCsum;
            delete hBsum;
        }
    }

    // Additional plots: no working point / no pass-fail split.
    // Uses flavour-split directories: NOSYS/Zll_basic_final_{l,c,b}
    for (const auto& ptBin : ptBins){

        const int ptLow = ptBin.first;
        const int ptHigh = ptBin.second;
        const bool isInclusivePt = (ptLow < 0 && ptHigh < 0);

        auto getHistNoWP = [&](const std::string& flavour){
            TH1D* src = nullptr;
            if (isInclusivePt) {
                const std::string regionDir = Form(
                    "NOSYS/Zll_basic_final_%s",
                    flavour.c_str());
                const std::string histName = Form(
                    "jet1_SV_mass_Zll_basic_final_%s",
                    flavour.c_str());
                src = dynamic_cast<TH1D*>(file->Get(
                    Form("%s/%s", regionDir.c_str(), histName.c_str())));
            }
            else {
                if (!fileSplit) return (TH1D*)nullptr;
                const std::string regionName = Form(
                    "Zll_basic_final_%s",
                    flavour.c_str());
                const std::string histName = Form(
                    "jet1_SV_mass_pt%dto%d_%s",
                    ptLow, ptHigh, regionName.c_str());
                src = dynamic_cast<TH1D*>(fileSplit->Get(
                    Form("pTSplits/%s/%s", regionName.c_str(), histName.c_str())));
            }

            if(!src) return (TH1D*)nullptr;
            TH1D* h1 = dynamic_cast<TH1D*>(
                src->Clone(Form("h_%d", uniqueCounter++)));
            if(!h1) return (TH1D*)nullptr;

            h1->SetDirectory(nullptr);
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
            hB->GetXaxis()->SetLabelSize(0.0);
        }
        else{
            hB->GetXaxis()->SetTitle("SV mass jet1 [MeV]");
        }

        hB->GetYaxis()->SetTitle("Density");
        hB->GetYaxis()->SetRangeUser(1e-6, 2.0);

        hB->Draw("hist");
        hC->Draw("hist same");
        hL->Draw("hist same");

        drawRatioBlock(hB, hC, hL, padBot);

        std::string outName;
        if (isInclusivePt) {
            outName = Form(
                "%s/Zll_SVmassPerFlavour_noWP_inclusive_pt.png",
                outDir.c_str());
        }
        else {
            outName = Form(
                "%s/Zll_SVmassPerFlavour_noWP_pt%dto%d.png",
                outDir.c_str(),
                ptLow, ptHigh);
        }

        canvas->SaveAs(outName.c_str());

        delete padBot;
        delete padTop;
        delete canvas;
        delete hL;
        delete hC;
        delete hB;
    }

    file->Close();
    if (fileSplit) fileSplit->Close();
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

        std::vector<double> rebining{-10, 0, 500, 1000, 1500, 2000, 2500, 3000, 4000, 5000, 6000, 8000, 10000, 10500, 11000, 11500, 12000, 13000, 16000, 18000, 20000, 20500, 21000, 21500, 22000, 23000, 26000, 28000, 30000};
    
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
            histogram.Scale(1.0/histogram.Integral(2,nbBins1+1));
            if (DEBUG_MODE) std::cout << " Pad 1:" << std::endl;
            if (DEBUG_MODE) std::cout << "Integral from " << histogram.GetXaxis()->GetBinLowEdge(2) << " to " << histogram.GetXaxis()->GetBinUpEdge(nbBins1+1) << std::endl;
            histogram.Draw("hist same");
            //Set style
            histogram.SetLineColor(colourMap[histogram.GetName()]);
            histogram.SetLineStyle(styleMap[histogram.GetName()]);
            histogram.SetLineWidth(5);
            gStyle->SetOptStat(0);
            histogram.GetYaxis()->SetRangeUser(1e-3,1.1);
            histogram.GetXaxis()->SetRangeUser(0,6000);   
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