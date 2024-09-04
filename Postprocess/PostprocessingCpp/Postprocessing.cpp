// This file contains the class that serves as the main entry point for the postprocessing of the analysis results.
#include<string>
#include<vector>
#include<iostream>
#include<map>

#include "TFile.h"
#include "TH1.h"
#include "TH2.h"
#include "TH3.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TColor.h"
#include "TLegend.h"

#include"Postprocessing.h"

void Postprocess::Draw(const std::string& inputFile, const std::string& histogramName){
    std::string absolutePath = m_inputFilesPath + inputFile;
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
    
void Postprocess::calculateFlavourFractions(const std::string& inputFile,const std::string& channelName,const std::vector<std::string>& jetNames){
    if (DEBUG_MODE) std::cout << "Processing channel: " << channelName << std::endl;
    std::string absolutePath = m_inputFilesPath + inputFile;
    // STEP 1: Open the input file
    TFile* file = TFile::Open(absolutePath.c_str(),"READ");
    if(!file){
        std::cerr << "Error: could not open the file " << inputFile << std::endl;
        return;
    }
    // STEP 2: Calculate the number of bins needed for the histogram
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
        std::string internalPath = m_systematicName + histogramName;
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
        std::string histogramFlavoursName = m_systematicName + jetName +"_Flavour_" + channelName;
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
}

void Postprocess::splitByPt(const std::string& inputFileName, const std::string& baseNameMultiDHistogram ,const VecFloat& ptValues, bool writeToNewFile){
    std::cout<< "Processing file " << inputFileName << std::endl;
    std::string absolutePath = m_inputFilesPath + inputFileName;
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
    for (TObject* hist : *list) {
        std::string histName = hist->GetName();
        if (histName.find(baseNameMultiDHistogram) != std::string::npos) {
            std::string regionName = histName.substr(baseNameMultiDHistogram.size(),histName.size());
            histogramNameRegionNameMap[histName] = regionName;
        }
    }

    // Step3: Create the histogram split by pT. 
    // Define the result histograms
    std::vector<TH1D*> resultHistograms;
    for (const auto& [histogramName,regionName] : histogramNameRegionNameMap){
        TH2D* twoDHistogram = nullptr;
        TH3D* threeDHistogram = nullptr;
        // Try to get either a 2d or 3d histogram
        gDirectory->GetObject(histogramName.c_str(),twoDHistogram);
        gDirectory->GetObject(histogramName.c_str(),threeDHistogram);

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
            if (histogramName.find("Muon") != std::string::npos) continue;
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
                std::string resultHistogramName = "jet_topLep_SV_mass"+regionName+"_pt"+std::to_string(int(ptValues[i]))+"to"+std::to_string(int(ptValues[i+1]));
                TH1D* histogram = twoDHistogram->ProjectionX(resultHistogramName.c_str(),binNumbers[i],binNumbers[i+1]);
                resultHistograms.push_back(histogram);
            }
        }

        // Processing 3D histograms
        // We assume that the variable that is going to be split by pT is the x-axis
        if(!twoDHistogram) {
            // 3D for the muon channel only
            if (histogramName.find("Electron") != std::string::npos) continue;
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
                    std::string resultHistogramName = "jet_topLep_SV_mass"+regionName+"_ptW1_"+yLabel+"_ptW2_"+zLabel;
                    TH1D* histogram = threeDHistogram->ProjectionX(resultHistogramName.c_str(),binNumbersY[y],binNumbersY[y+1],binNumbersZ[z],binNumbersZ[z+1]);
                    resultHistograms.push_back(histogram);
                }
            }
            
        }

    }

    // Finally, write the histograms to the respective file
    if (writeToNewFile){
        std::string outputFileName = inputFileName.substr(0,inputFileName.size()-5)+"_splitByPt.root";
        TFile* outputFile = new TFile(outputFileName.c_str(), "UPDATE");
        if(!outputFile->GetDirectory("pTSplits")){ // Create directory if it's the first time we open the file
            outputFile->cd();
            outputFile->mkdir("pTSplits");
        }
        std::cout << "Number of 2D histograms " << resultHistograms.size() << std::endl;
        outputFile->cd("pTSplits");
        for(auto histogram : resultHistograms) histogram->Write();
        outputFile->Close(); // THIS DELETES ALL OBJECTS IN MEMORY!
        file->Close();
    } else {
        if(!file->GetDirectory("pTSplits")){ // Create directory if it's the first time we open the file
            file->cd();
            file->mkdir("pTSplits");
        }
        std::cout << "Number of 3D histograms " << resultHistograms.size() << std::endl;
        file->cd("pTSplits");
        for(auto histogram : resultHistograms) histogram->Write();
        file->Close(); // THIS DELETES ALL OBJECTS IN MEMORY!
    }
}

void Postprocess::produceSVMassPerFlavourPlots(const std::string& inputFileName){
    std::string absolutePath = m_inputFilesPath + inputFileName;
    // STEP 1: Open the input file
    TFile* file = TFile::Open(absolutePath.c_str(),"READ");
    if(!file){
        std::cerr << "Error: could not open the file " << inputFileName << std::endl;
        return;
    }

    // STEP 2: Define the relevant histograms to extract.
    std::string bottomRegion = "NOSYS/jet_topLep_SV_mass_Electron_basic_final_B_";
    std::string charmLightRegion = "NOSYS/average_SV_mass_Wjets_Muon_basic_final_B_";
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
    auto legendZero = new TLegend(0.78,0.70,0.98,0.90,"Flavours");
    for (const auto& flavour : bRegFlavours){
        std::string histogramName = bottomRegion + flavour;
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
        legendZero->AddEntry(histogram,flavour.c_str());
        histogram->GetXaxis()->SetTitle("SV mass TopLep jet [GeV]");
        // Set colour
        if (flavour.find("b")!=std::string::npos) histogram->SetLineColor(colourMap["b"]);
        else if(flavour.find("c")!=std::string::npos) histogram->SetLineColor(colourMap["c"]);
        else histogram->SetLineColor(colourMap["l"]);
        gStyle->SetOptStat(0);
    }
    legendZero->SetTextSize(0.06);
    legendZero->Draw();
    canvas->SaveAs("bEnhancedRegion.png");
    delete legendZero;

    // STEP 3b: Do blc-enhanced region
    delete canvas;
    canvas = new TCanvas("canvas", "canvas", 800, 600);
    std::vector<double> rebining{-10, 0, 500, 1000, 1500, 2000, 2500, 3000, 3500, 4000, 4500, 5000, 5500, 6000, 8000, 10000, 10500, 11000, 11500, 12000, 12500, 13000, 14500, 16000, 18000, 20000, 20500, 21000, 21500, 22000, 22500, 23000, 24500, 26000, 28000, 30000};
    for (const auto& flavour : clRegFlavours){
        std::string histogramName = charmLightRegion + flavour;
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
    canvas->SaveAs("lcEnhancedRegion.png");

    refHistogram->GetYaxis()->SetRangeUser(1e-5,1);
    refHistogram->GetXaxis()->SetRangeUser(10000,16000);
    canvas->SaveAs("lcEnhancedRegion1.png");

    refHistogram->GetYaxis()->SetRangeUser(1e-5,1);
    refHistogram->GetXaxis()->SetRangeUser(20000,26000);
    canvas->SaveAs("lcEnhancedRegion2.png");

    // Step 4: Produce histograms for the lc enhanced region with the flavours combined
    delete canvas;
    canvas = new TCanvas("canvas", "canvas", 800, 600);
    TH1D* bFlavourHistogram = new TH1D("bFlavourHistograms", "bFlavourHistograms", rebining.size()-1, rebining.data());
    TH1D* cFlavourHistogram = new TH1D("cFlavourHistograms", "cFlavourHistograms", rebining.size()-1, rebining.data());
    TH1D* lFlavourHistogram = new TH1D("lFlavourHistograms", "lFlavourHistograms", rebining.size()-1, rebining.data());

    std::vector<TH1D*> flavourHistograms{bFlavourHistogram,cFlavourHistogram,lFlavourHistogram};

    for (const auto& flavour : clRegFlavours){
        std::string histogramName = charmLightRegion + flavour;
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
    canvas->SaveAs("lcEnhancedRegionCombined.png");

    refHistogram->GetYaxis()->SetRangeUser(1e-5,1);
    refHistogram->GetXaxis()->SetRangeUser(10000,16000);
    canvas->SaveAs("lcEnhancedRegionCombined1.png");

    refHistogram->GetYaxis()->SetRangeUser(1e-5,1);
    refHistogram->GetXaxis()->SetRangeUser(20000,26000);
    canvas->SaveAs("lcEnhancedRegionCombined2.png");
    file->Close();
}

void Postprocess::produceSVMassPerFlavourSuperPlot(const std::string& inputFileName){
    TH1::AddDirectory(kFALSE);
    std::string absolutePath = m_inputFilesPath + inputFileName;
    // STEP 1a: Open the input file
    TFile* file = TFile::Open(absolutePath.c_str(),"READ");
    if(!file){
        std::cerr << "Error: could not open the file " << inputFileName << std::endl;
        return;
    }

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
    std::string charmLightRegion = "NOSYS/average_SV_mass_Wjets_Muon_basic_final_B_";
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

    std::vector<double> rebining{-10, 0, 500, 1000, 1500, 2000, 2500, 3000, 3500, 4000, 4500, 5000, 5500, 6000, 8000, 10000, 10500, 11000, 11500, 12000, 12500, 13000, 14500, 16000, 18000, 20000, 20500, 21000, 21500, 22000, 22500, 23000, 24500, 26000, 28000, 30000};
    for (const auto& flavour : clRegFlavours){
        std::string histogramName = charmLightRegion + flavour;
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
        histogram.Scale(1.0/histogram.Integral(2,15));
        if (DEBUG_MODE) std::cout << " Pad 1:" << std::endl;
        if (DEBUG_MODE) std::cout << "Integral from " << histogram.GetXaxis()->GetBinLowEdge(2) << " to " << histogram.GetXaxis()->GetBinUpEdge(15) << std::endl;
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
        histogram.Scale(1.0/histogram.Integral(16,25));
        if (DEBUG_MODE) std::cout << " Pad 2:" << std::endl;
        if (DEBUG_MODE) std::cout << "Integral from " << histogram.GetXaxis()->GetBinLowEdge(16) << " to " << histogram.GetXaxis()->GetBinUpEdge(25) << std::endl;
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
        histogram.Scale(1.0/histogram.Integral(26,35));
        if (DEBUG_MODE) std::cout << " Pad 3:" << std::endl;
        if (DEBUG_MODE) std::cout << "Integral from " << histogram.GetXaxis()->GetBinLowEdge(26) << " to " << histogram.GetXaxis()->GetBinUpEdge(35) << std::endl;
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
        histogram.Scale(1.0/histogram.Integral(2,15));
        if (DEBUG_MODE) std::cout << " Pad 4:" << std::endl;
        if (DEBUG_MODE) std::cout << "Integral from " << histogram.GetXaxis()->GetBinLowEdge(2) << " to " << histogram.GetXaxis()->GetBinUpEdge(15) << std::endl;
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
        histogram.Scale(1.0/histogram.Integral(2,15));
        if (DEBUG_MODE) std::cout << " Pad 4:" << std::endl;
        if (DEBUG_MODE) std::cout << "Integral from " << histogram.GetXaxis()->GetBinLowEdge(2) << " to " << histogram.GetXaxis()->GetBinUpEdge(15) << std::endl;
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
        histogram.Scale(1.0/histogram.Integral(16,25));
        if (DEBUG_MODE) std::cout << " Pad 5:" << std::endl;
        if (DEBUG_MODE) std::cout << "Integral from " << histogram.GetXaxis()->GetBinLowEdge(16) << " to " << histogram.GetXaxis()->GetBinUpEdge(25) << std::endl;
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
        histogram.Scale(1.0/histogram.Integral(16,25));
        if (DEBUG_MODE) std::cout << " Pad 5:" << std::endl;
        if (DEBUG_MODE) std::cout << "Integral from " << histogram.GetXaxis()->GetBinLowEdge(16) << " to " << histogram.GetXaxis()->GetBinUpEdge(25) << std::endl;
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
        histogram.Scale(1.0/histogram.Integral(26,35));
        if (DEBUG_MODE) std::cout << " Pad 6:" << std::endl;
        if (DEBUG_MODE) std::cout << "Integral from " << histogram.GetXaxis()->GetBinLowEdge(26) << " to " << histogram.GetXaxis()->GetBinUpEdge(35) << std::endl;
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
        histogram.Scale(1.0/histogram.Integral(26,35));
        if (DEBUG_MODE) std::cout << " Pad 6:" << std::endl;
        if (DEBUG_MODE) std::cout << "Integral from " << histogram.GetXaxis()->GetBinLowEdge(26) << " to " << histogram.GetXaxis()->GetBinUpEdge(35) << std::endl;
        histogram.Draw("hist same");
        //Set style
        histogram.SetLineColor(colourMap[histogram.GetName()]);
        histogram.SetLineStyle(styleMap[histogram.GetName()]);
        histogram.SetLineWidth(5);
        gStyle->SetOptStat(0);
        histogram.GetYaxis()->SetRangeUser(1e-3,1.1);
        histogram.GetXaxis()->SetRangeUser(20000,26000);
    }
    

    canvas.Print("superPlot.png");
    file->Close();
}