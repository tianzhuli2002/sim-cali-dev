// This file contains the class that serves as the main entry point for the postprocessing of the analysis results.
#include<string>
#include<vector>
#include<iostream>
#include<map>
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
            if ((histName.find(baseNameMultiDHistogram) != std::string::npos) && ((baseNameMultiDHistogram.find("pt_vs") != std::string::npos) || (histName.find("pt_vs") == std::string::npos))) {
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
            histogram->Scale(1.0/histogram->Integral(0,-1));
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
            histogram->Scale(1.0/histogram->Integral(0,-1));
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
            histogram->Scale(1.0/histogram->Integral(0,-1));
            histogram->SetDirectory(nullptr);

            if (flavour.find("b")!=std::string::npos) bFlavourHistogram->Add(histogram);
            else if(flavour.find("c")!=std::string::npos) cFlavourHistogram->Add(histogram);
            else lFlavourHistogram->Add(histogram);
        }

        bFlavourHistogram->SetLineColor(colourMap["b"]);
        cFlavourHistogram->SetLineColor(colourMap["c"]);
        lFlavourHistogram->SetLineColor(colourMap["l"]);
        for (const auto& histogram : flavourHistograms){
            histogram->Scale(1.0/histogram->Integral(0,-1));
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