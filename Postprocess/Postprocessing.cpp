// This file contains the class that serves as the main entry point for the postprocessing of the analysis results.
#include<string>
#include<vector>

#include"Postprocessing.h"

void Postprocess::Draw(const std::string& inputFile, const std::string& histogramName){
    std::string absolutePath = m_externalResultsDirectory + inputFile;
    // Open the input file
    TFile* file = TFile::Open(absolutePath.c_str());
    if(!file){
        std::cerr << "Error: could not open the file " << inputFile << std::endl;
        return;
    }

    // Get the histogram
    std::string internalPath = m_internalResultsDirectory + histogramName;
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
    std::string absolutePath = m_externalResultsDirectory + inputFile;
    // STEP 1: Open the input file
    TFile* file = TFile::Open(absolutePath.c_str());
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
        // First calculate the total number of events for each jet
        std::string histogramName = jetName + "_SV_mass_" + channelName;
        std::string internalPath = m_internalResultsDirectory + histogramName;
        TH1D* svMassHistogram = dynamic_cast<TH1D*>(file->Get(internalPath.c_str()));
        if (!svMassHistogram){
            std::cerr << "Error: could not retrieve the histogram " << internalPath << " from the file " << absolutePath << std::endl;
            return;
        }
        double integral = svMassHistogram->Integral(1,-1);
        std::string title = "Flavour Fractions Njets = " + std::to_string(integral);
        histogram->SetTitle(title.c_str());

        // Now calculate the number of events for each flavour
        std::string histogram2DName = m_internalResultsDirectory + jetName + "_SV_mass_" + "vs_" + jetName +"_Flavour_" + channelName;
        TH2D* svMass2D = dynamic_cast<TH2D*>(file->Get(histogram2DName.c_str()));
        if(!svMass2D){
            std::cerr << "Error: could not retrieve the histogram " << histogram2DName << " from the file " << absolutePath << std::endl;
            return;
        }
        TH1D* projectionHistogram = nullptr;
        // Light jets
        projectionHistogram = svMass2D->ProjectionX("light_flav",1,1);
        double lightIntegral = projectionHistogram->Integral(1,-1);
        histogram->SetBinContent(index,100.0*lightIntegral/integral);
        index++;  
        // Charm jets
        projectionHistogram = svMass2D->ProjectionX("charm_flav",5,5);
        double charmIntegral = projectionHistogram->Integral(1,-1);
        histogram->SetBinContent(index,100.0*charmIntegral/integral);
        index++;  
        // Bottom jets
        projectionHistogram = svMass2D->ProjectionX("bottom_flav",6,6);
        double bottomIntegral = projectionHistogram->Integral(1,-1);
        histogram->SetBinContent(index,100.0*bottomIntegral/integral);
        index++;     
    }
        gDirectory = m_outputFile;
        histogram->SetDirectory(m_outputFile);
        m_outputFile->Write();
        delete histogram;
}

int Postprocessing(){
    std::string resultsDirectory = "../../results/";
    Postprocess process{resultsDirectory};
    std::vector<std::string> jetNames = {"jet_topLep","jet_topHad","jet_W1","jet_W2"};
    std::vector<std::string> channels = {"Electron_basic_final_A","Electron_basic_final_B","Muon_basic_final_A","Muon_basic_final_B"};

    for (const std::string& channelName : channels) process.calculateFlavourFractions("ttbar_2023.root",channelName,jetNames);


    process.Draw("ttbar_2023.root", "jet_topLep_SV_mass_Electron_basic_final_A");
    return 0;
}