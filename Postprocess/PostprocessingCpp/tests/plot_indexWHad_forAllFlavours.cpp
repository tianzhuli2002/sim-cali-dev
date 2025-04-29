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


void plot_indexWHad_forAllFlavours(){ //Draw the index of jW1 for all flavours, HyPER and KLF, different pT bins,
    std::string filepath = "/data/sdellasa/QT_SimCalib/ntuples/postFastFrames/ttbar_nonallhad_2016.root ";
    // STEP 1: Open the input file
    TFile* file = TFile::Open(filepath.c_str(),"READ");
    if(!file){
        std::cerr << "Error: could not open the file " << filepath << std::endl;
        return;
    }

    // STEP 2: Get the wanted histograms
    std::vector<std::string> flavours = {"l","c","b"};
    std::vector<std::string> recoAlgo = {"KLF","HyPER"};
    std::vector<std::string> recoAlgo = {"KLF","HyPER"};

    for (std::string reco : recoAlgo){
        for (std::string flavour1 : flavours){
            for (std::string flavour2 : flavours){

            }

            sum compatible flavours (e.g ll and lc)
        }

        plot 3 flavours together

        //now the same but different pT bins
    }

    for (size_t i=0; i < histNames.size(); i++){
        histograms[i] = dynamic_cast<TH1D*>(file->Get(histNames[i].c_str()));
        if(!histograms[i]){
            std::cerr << "Error: could not retrieve the histogram " << histNames[i] << " from the file " << filepath << std::endl;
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