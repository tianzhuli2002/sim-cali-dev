void Postprocess::Draw(const std::string& inputFile, const std::string& histogramName){
    std::string absolutePath = PostprocessPaths::inputFilePath(m_inputFilesPath, inputFile);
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
    std::string absolutePath = PostprocessPaths::inputFilePath(m_inputFilesPath, inputFile);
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

bool Postprocess::calculateTtbarCategoryFlavourFractions(
    const std::string& inputFile, const std::string& channelName
){
    const std::string absolutePath = PostprocessPaths::inputFilePath(m_inputFilesPath, inputFile);
    std::unique_ptr<TFile> file(TFile::Open(absolutePath.c_str(), "READ"));
    if (!file || file->IsZombie()) {
        std::cerr << "Error: could not open ttbar flavour-fraction input " << absolutePath << std::endl;
        return false;
    }

    const bool electron = channelName == "Electron_basic_final_HyPER_B";
    const bool muon = channelName == "Muon_basic_final_HyPER_B";
    if (!electron && !muon) {
        std::cerr << "Error: unsupported ttbar flavour-fraction channel " << channelName << std::endl;
        return false;
    }

    const std::vector<std::string> categories = electron
        ? std::vector<std::string>{"l", "c", "b"}
        : std::vector<std::string>{"ll", "lc", "cl", "cc", "lb", "bl", "cb", "bc", "bb"};
    const std::string observable = electron ? "jet_bLep_HyPER_SV_mass" : "average_SV_mass_Wjets_HyPER";

    std::map<std::string, std::pair<double, double>> yields;
    double categoryTotal = 0.0;
    for (const auto& category : categories) {
        const std::string region = channelName + "_" + category;
        const std::string path = m_systematicName + region + "/" + observable + "_" + region;
        TH1* histogram = dynamic_cast<TH1*>(file->Get(path.c_str()));
        if (!histogram) {
            std::cerr << "Error: required ttbar flavour category histogram is missing: "
                      << absolutePath << ":" << path << std::endl;
            return false;
        }
        double error = 0.0;
        const double yield = histogram->IntegralAndError(1, histogram->GetNbinsX() + 1, error);
        if (!std::isfinite(yield) || !std::isfinite(error) || yield < 0.0) {
            std::cerr << "Error: invalid ttbar flavour category yield at " << absolutePath << ":"
                      << path << " (yield=" << yield << ", error=" << error << ")" << std::endl;
            return false;
        }
        yields[category] = {yield, error * error};
        categoryTotal += yield;
    }

    const std::string inclusivePath = m_systematicName + channelName + "/" + observable + "_" + channelName;
    TH1* inclusive = dynamic_cast<TH1*>(file->Get(inclusivePath.c_str()));
    if (!inclusive) {
        std::cerr << "Error: required inclusive ttbar histogram is missing: " << absolutePath << ":"
                  << inclusivePath << std::endl;
        return false;
    }
    double inclusiveError = 0.0;
    const double inclusiveYield = inclusive->IntegralAndError(
        1, inclusive->GetNbinsX() + 1, inclusiveError
    );
    const double inclusiveVariance = inclusiveError * inclusiveError;
    const double closureTolerance = 1e-6 * std::max(1.0, std::abs(inclusiveYield));
    if (!std::isfinite(inclusiveYield) || !std::isfinite(inclusiveError) ||
        inclusiveYield <= 0.0 || categoryTotal > inclusiveYield + closureTolerance) {
        std::cerr << "Error: invalid ttbar flavour-category totals for " << channelName
                  << " (inclusive=" << inclusiveYield << ", categories=" << categoryTotal
                  << ", tolerance=" << closureTolerance << ")" << std::endl;
        return false;
    }
    const double unclassifiedYield = inclusiveYield - categoryTotal;
    std::cout << "ttbar flavour coverage " << channelName
              << ": classified=" << categoryTotal
              << ", unclassified=" << unclassifiedYield
              << ", inclusive=" << inclusiveYield << std::endl;

    struct Marginal { std::string label; std::vector<std::string> categories; };
    std::vector<Marginal> marginals;
    if (electron) {
        marginals = {
            {"jet_bLep_HyPER_light", {"l"}},
            {"jet_bLep_HyPER_charm", {"c"}},
            {"jet_bLep_HyPER_bottom", {"b"}},
        };
    } else {
        for (size_t jet = 0; jet < 2; ++jet) {
            for (const char flavour : std::string("lcb")) {
                Marginal marginal{"jet_W" + std::to_string(jet + 1) + "_HyPER_" +
                                      (flavour == 'l' ? "light" : flavour == 'c' ? "charm" : "bottom"), {}};
                for (const auto& category : categories) {
                    if (category.at(jet) == flavour) marginal.categories.push_back(category);
                }
                marginals.push_back(marginal);
            }
        }
    }

    const std::string outputName = "flavourFractions_" + channelName;
    TH1D output(outputName.c_str(),
                ("Flavour fractions (weighted inclusive yield = " + std::to_string(inclusiveYield) +
                 ", unclassified = " + std::to_string(unclassifiedYield) + ")").c_str(),
                marginals.size(), 0.0, static_cast<double>(marginals.size()));
    for (size_t index = 0; index < marginals.size(); ++index) {
        double numerator = 0.0;
        double numeratorVariance = 0.0;
        for (const auto& category : marginals[index].categories) {
            numerator += yields.at(category).first;
            numeratorVariance += yields.at(category).second;
        }
        const double fraction = numerator / inclusiveYield;
        const double complementVariance = std::max(0.0, inclusiveVariance - numeratorVariance);
        const double fractionVariance = (
            std::pow(1.0 - fraction, 2) * numeratorVariance +
            std::pow(fraction, 2) * complementVariance
        ) / std::pow(inclusiveYield, 2);
        output.GetXaxis()->SetBinLabel(index + 1, marginals[index].label.c_str());
        output.SetBinContent(index + 1, 100.0 * fraction);
        output.SetBinError(index + 1, 100.0 * std::sqrt(std::max(0.0, fractionVariance)));
    }

    std::unique_ptr<TFile> outputFile(TFile::Open("FlavourFractions.root", "UPDATE"));
    if (!outputFile || outputFile->IsZombie()) {
        std::cerr << "Error: could not open FlavourFractions.root for update" << std::endl;
        return false;
    }
    outputFile->cd();
    if (output.Write(output.GetName(), TObject::kOverwrite) <= 0) {
        std::cerr << "Error: failed to write " << outputName << " to FlavourFractions.root" << std::endl;
        return false;
    }
    outputFile->Write();
    return true;
}
   
void Postprocess::calculateFlavourFractionsZll(const std::string& inputFile,const std::string& channelName,std::vector<std::string>& jetNames){
    if (DEBUG_MODE) std::cout << "Processing channel: " << channelName << std::endl;
    std::string absolutePath = PostprocessPaths::inputFilePath(m_inputFilesPath, inputFile);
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
  
    TFile* outputFile = TFile::Open("FlavourFractions.root", "UPDATE");
    if (!outputFile || !outputFile->IsOpen() || outputFile->IsZombie()) {
        std::cerr << "Error: could not open FlavourFractions.root" << std::endl;
        delete histogram;
        file->Close();
        delete file;
        return;
    }

    outputFile->cd();
    histogram->Write(histogram->GetName(), TObject::kOverwrite);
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
