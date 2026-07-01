void Postprocess::produceSVMassPerFlavourPlots(const std::string& inputFileName){
    std::string absolutePath = PostprocessPaths::inputFilePath(m_inputFilesPath, inputFileName);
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
    std::string absolutePath = PostprocessPaths::inputFilePath(m_inputFilesPath, inputFileName);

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
    std::string outputPath = outputName;
    if (PostprocessPaths::envIsSet("POSTPROCESS_OUTPUT_SUBDIR")) {
        const std::string outDir = PostprocessPaths::outputDirectory(m_inputFilesPath, "plots");
        gSystem->mkdir(outDir.c_str(), kTRUE);
        outputPath = outDir + "/" + outputName;
    }
    canvas->SaveAs(outputPath.c_str());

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
        absolutePath = PostprocessPaths::inputFilePath(m_inputFilesPath, inputFileName);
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
        absolutePath = PostprocessPaths::inputFilePath(m_inputFilesPath, inputFileName);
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
        absolutePath = PostprocessPaths::inputFilePath(m_inputFilesPath, inputFileName);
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
        absolutePath = PostprocessPaths::inputFilePath(m_inputFilesPath, inputFileName);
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

    std::string absolutePath = PostprocessPaths::inputFilePath(m_inputFilesPath, inputFileName);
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
    const std::string outDir = PostprocessPaths::envIsSet("POSTPROCESS_OUTPUT_SUBDIR")
        ? PostprocessPaths::outputDirectory(m_inputFilesPath, "plots/Zll_SVmassPerFlavour")
        : "plots/Zll_SVmassPerFlavour";
    gSystem->mkdir(outDir.c_str(), true);

    auto normaliseShape = [&](TH1D* h){
        const double integral = h->Integral(0, -1);
        if (!std::isfinite(integral) || integral <= 0.0) return;
        h->Scale(1.0 / integral);
    };

    const std::string splitByPtPath =
        PostprocessPaths::joinPath(m_inputFilesPath, PostprocessPaths::splitSubdir()) + "/" + inputFileName;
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
    std::string absolutePath = PostprocessPaths::inputFilePath(m_inputFilesPath, inputFileName);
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
