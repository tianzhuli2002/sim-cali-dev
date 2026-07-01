namespace {

using RegionHistogramMap = std::map<std::string, std::string>;
using RegionHistograms = std::vector<std::pair<std::string, TH1D*>>;

std::string edgeLabel(float value) {
    std::ostringstream stream;
    stream << std::setprecision(6) << std::fixed << value;
    std::string label = stream.str();
    label.erase(label.find_last_not_of('0') + 1, std::string::npos);
    if (!label.empty() && label.back() == '.') label.pop_back();
    for (char& c : label) {
        if (c == '.') c = 'p';
        if (c == '-') c = 'm';
    }
    return label;
}

std::string ptLabel(float low, float high) {
    return edgeLabel(low) + "to" + edgeLabel(high);
}

std::string defaultSplitLabel(float low, float high, bool includeOverflow) {
    return edgeLabel(low) + "to" + (includeOverflow ? "inf" : edgeLabel(high));
}

bool splitDebugEnabled() {
    const char* splitDbgEnv = gSystem->Getenv("POSTPROCESS_SPLIT_DEBUG");
    return splitDbgEnv && std::string(splitDbgEnv) == "1";
}

std::pair<int, int> axisBinsForRange(TAxis* axis, float low, float high, bool includeOverflow) {
    int first = -1;
    int last = -1;
    for (int bin = 1; bin <= axis->GetNbins(); ++bin) {
        const float center = axis->GetBinCenter(bin);
        if (center >= low && (includeOverflow || center < high)) {
            if (first < 0) first = bin;
            last = bin;
        }
    }
    if (includeOverflow && first > 0) {
        last = axis->GetNbins() + 1;
    }
    return {first, last};
}

std::vector<std::pair<int, int>> axisBinsForEdges(TAxis* axis, const VecFloat& edges) {
    std::vector<std::pair<int, int>> bins;
    for (std::size_t i = 0; i + 1 < edges.size(); ++i) {
        bins.push_back(axisBinsForRange(axis, edges[i], edges[i + 1], false));
    }
    return bins;
}

bool axisHasFiveGeVBins(TAxis* axis) {
    const int nBins = axis->GetNbins();
    const float range = axis->GetXmax() - axis->GetXmin();
    return 5 * nBins == int(range);
}

RegionHistogramMap collectHistogramsByRegion(
    TFile* file,
    const std::string& systematicName,
    const std::string& baseName,
    bool keepLegacyPtNameGuard,
    const std::string& regionNameFilter = ""
) {
    RegionHistogramMap histograms;
    if (!file->cd(systematicName.c_str())) {
        std::cerr << "Error: could not cd to " << systematicName << std::endl;
        return histograms;
    }

    TList* list = gDirectory->GetListOfKeys();
    if (!list) {
        std::cerr << "Error: could not list keys in " << systematicName << std::endl;
        return histograms;
    }

    for (TObject* obj : *list) {
        TKey* key = dynamic_cast<TKey*>(obj);
        if (!key) continue;

        std::string regionName = key->GetName();
        if (!regionNameFilter.empty() && regionName.find(regionNameFilter) == std::string::npos) {
            continue;
        }
        TObject* regPtr = key->ReadObj();
        TDirectory* regDir = dynamic_cast<TDirectory*>(regPtr);
        if (!regDir) {
            if (regPtr) delete regPtr;
            continue;
        }

        TList* listH = regDir->GetListOfKeys();
        if (listH) {
            for (TObject* hist : *listH) {
                std::string histName = hist->GetName();
                if (keepLegacyPtNameGuard && histName.rfind("hist_nd_", 0) == 0) {
                    continue;
                }
                const bool nameMatches = histName.find(baseName) != std::string::npos;
                const bool legacyGuardPasses =
                    !keepLegacyPtNameGuard ||
                    baseName.find("pt_vs") != std::string::npos ||
                    histName.find("pt_vs") == std::string::npos;
                if (nameMatches && legacyGuardPasses) {
                    histograms[histName] = regionName;
                }
            }
        }
        delete regPtr;
    }
    return histograms;
}

void deleteProjectedHistograms(RegionHistograms& histograms) {
    for (auto& regHistPair : histograms) {
        delete regHistPair.second;
        regHistPair.second = nullptr;
    }
}

bool writeSplitHistograms(
    const std::string& inputFilesPath,
    const std::string& inputFileName,
    TFile* sourceFile,
    bool writeToNewFile,
    RegionHistograms& resultHistograms,
    const std::string& summaryLabel,
    const std::string& outputSubdir,
    const std::string& rootDirectory
) {
    TFile* targetFile = sourceFile;
    std::unique_ptr<TFile> outputFile;

    if (writeToNewFile) {
        const std::string resolvedOutputSubdir = PostprocessPaths::outputSubdir(outputSubdir);
        gSystem->mkdir(PostprocessPaths::outputDirectory(inputFilesPath, resolvedOutputSubdir).c_str(), kTRUE);
        const std::string outputFileName =
            PostprocessPaths::outputFilePath(inputFilesPath, inputFileName, resolvedOutputSubdir);
        outputFile.reset(TFile::Open(outputFileName.c_str(), "UPDATE"));
        if (!outputFile || outputFile->IsZombie() || !outputFile->IsOpen()) {
            std::cerr << "Error: could not create writable output file " << outputFileName << std::endl;
            deleteProjectedHistograms(resultHistograms);
            return false;
        }
        targetFile = outputFile.get();
    }

    targetFile->cd();
    if (!targetFile->GetDirectory(rootDirectory.c_str())) {
        targetFile->mkdir(rootDirectory.c_str());
    }

    std::cout << summaryLabel << " " << resultHistograms.size() << std::endl;
    for (auto& [regionName, histogram] : resultHistograms) {
        if (!histogram) continue;
        const std::string regionDir = rootDirectory + "/" + regionName;
        targetFile->cd();
        if (!targetFile->GetDirectory(regionDir.c_str())) {
            targetFile->mkdir(regionDir.c_str());
        }
        targetFile->cd(regionDir.c_str());
        histogram->Write("", TObject::kOverwrite);
        delete histogram;
        histogram = nullptr;
    }

    if (outputFile) {
        outputFile->Close();
    }
    return true;
}

bool writePtSplitHistograms(
    const std::string& inputFilesPath,
    const std::string& inputFileName,
    TFile* sourceFile,
    bool writeToNewFile,
    RegionHistograms& resultHistograms,
    const std::string& summaryLabel
) {
    return writeSplitHistograms(
        inputFilesPath,
        inputFileName,
        sourceFile,
        writeToNewFile,
        resultHistograms,
        summaryLabel,
        PostprocessPaths::splitSubdir(),
        "pTSplits"
    );
}

void projectPt2D(
    TH2D* histogram,
    const std::string& inputFileName,
    const std::string& regionName,
    const std::string& histogramName,
    const std::string& outputHistogramBaseName,
    const VecFloat& ptValues,
    RegionHistograms& resultHistograms
) {
    const auto ptBins = axisBinsForEdges(histogram->GetYaxis(), ptValues);
    const bool splitDebug = splitDebugEnabled();
    for (std::size_t i = 0; i + 1 < ptValues.size(); ++i) {
        const auto [binLow, binHigh] = ptBins[i];
        if (splitDebug) {
            std::cout << "[splitByPt debug] file=" << inputFileName
                      << " region=" << regionName
                      << " hist=" << histogramName
                      << " pt=" << ptValues[i] << "-" << ptValues[i + 1]
                      << " bmin=" << binLow
                      << " bmax=" << binHigh
                      << std::endl;
        }
        if (binLow < 0 || binHigh < binLow) continue;

        const std::string resultHistogramName =
            outputHistogramBaseName + "_pt" + ptLabel(ptValues[i], ptValues[i + 1]) + "_" + regionName;
        TH1D* projected = histogram->ProjectionX(resultHistogramName.c_str(), binLow, binHigh);
        if (projected) resultHistograms.push_back({regionName, projected});
    }
}

void projectTwoPt3D(
    TH3D* histogram,
    const std::string& inputFileName,
    const std::string& regionName,
    const std::string& histogramName,
    const std::string& outputHistogramBaseName,
    const VecFloat& ptValues,
    RegionHistograms& resultHistograms
) {
    const auto yBins = axisBinsForEdges(histogram->GetYaxis(), ptValues);
    const auto zBins = axisBinsForEdges(histogram->GetZaxis(), ptValues);
    const bool splitDebug = splitDebugEnabled();

    for (std::size_t y = 0; y + 1 < ptValues.size(); ++y) {
        const auto [yFirst, yLast] = yBins[y];
        if (yFirst < 0 || yLast < yFirst) continue;
        for (std::size_t z = 0; z + 1 < ptValues.size(); ++z) {
            const auto [zFirst, zLast] = zBins[z];
            if (splitDebug) {
                std::cout << "[splitByPt debug] file=" << inputFileName
                          << " region=" << regionName
                          << " hist=" << histogramName
                          << " ptW1=" << ptValues[y] << "-" << ptValues[y + 1]
                          << " y_bmin=" << yFirst
                          << " y_bmax=" << yLast
                          << " ptW2=" << ptValues[z] << "-" << ptValues[z + 1]
                          << " z_bmin=" << zFirst
                          << " z_bmax=" << zLast
                          << std::endl;
            }
            if (zFirst < 0 || zLast < zFirst) continue;

            const std::string resultHistogramName =
                outputHistogramBaseName
                + "_ptW1_" + ptLabel(ptValues[y], ptValues[y + 1])
                + "_ptW2_" + ptLabel(ptValues[z], ptValues[z + 1])
                + "_" + regionName;

            TH1D* projected = histogram->ProjectionX(
                resultHistogramName.c_str(),
                yFirst,
                yLast,
                zFirst,
                zLast
            );
            if (projected) resultHistograms.push_back({regionName, projected});
        }
    }
}

void projectPtAndVariable3D(
    TH3D* histogram,
    const std::string& regionName,
    const VecFloat& ptValues,
    const std::vector<SplitBin>& splitBins,
    const std::string& splitName,
    const std::string& observableName,
    RegionHistograms& resultHistograms
) {
    const auto ptBins = axisBinsForEdges(histogram->GetYaxis(), ptValues);
    for (std::size_t ipt = 0; ipt + 1 < ptValues.size(); ++ipt) {
        const auto [ptFirst, ptLast] = ptBins[ipt];
        if (ptFirst < 0 || ptLast < ptFirst) continue;

        for (const SplitBin& splitBin : splitBins) {
            const auto [splitFirst, splitLast] = axisBinsForRange(
                histogram->GetZaxis(),
                splitBin.low,
                splitBin.high,
                splitBin.includeOverflow
            );
            if (splitFirst < 0 || splitLast < splitFirst) continue;

            const std::string label = splitBin.label.empty()
                ? defaultSplitLabel(splitBin.low, splitBin.high, splitBin.includeOverflow)
                : splitBin.label;
            const std::string resultHistogramName =
                observableName
                + "_pt" + ptLabel(ptValues[ipt], ptValues[ipt + 1])
                + "_" + splitName + "_" + label
                + "_" + regionName;

            TH1D* projected = histogram->ProjectionX(
                resultHistogramName.c_str(),
                ptFirst,
                ptLast,
                splitFirst,
                splitLast
            );
            if (projected) resultHistograms.push_back({regionName, projected});
        }
    }
}

void projectPtEta3D(
    TH3D* histogram,
    const std::string& regionName,
    const VecFloat& ptValues,
    const VecFloat& etaValues,
    RegionHistograms& resultHistograms
) {
    const auto ptBins = axisBinsForEdges(histogram->GetYaxis(), ptValues);
    const auto etaBins = axisBinsForEdges(histogram->GetZaxis(), etaValues);

    for (std::size_t ipt = 0; ipt + 1 < ptValues.size(); ++ipt) {
        const auto [ptFirst, ptLast] = ptBins[ipt];
        if (ptFirst < 0 || ptLast < ptFirst) continue;

        for (std::size_t ieta = 0; ieta + 1 < etaValues.size(); ++ieta) {
            const auto [etaFirst, etaLast] = etaBins[ieta];
            if (etaFirst < 0 || etaLast < etaFirst) continue;

            const std::string resultHistogramName =
                "jet1_SV_mass_pt" + ptLabel(ptValues[ipt], ptValues[ipt + 1])
                + "_eta" + ptLabel(etaValues[ieta], etaValues[ieta + 1])
                + "_" + regionName;

            TH1D* projected = histogram->ProjectionX(
                resultHistogramName.c_str(),
                ptFirst,
                ptLast,
                etaFirst,
                etaLast
            );
            if (projected) resultHistograms.push_back({regionName, projected});
        }
    }
}

void projectTwoPtAndVariableND(
    THnSparseD* histogram,
    const std::string& regionName,
    const VecFloat& ptValues,
    const std::vector<SplitBin>& splitBins,
    const std::string& splitName,
    const std::string& observableName,
    RegionHistograms& resultHistograms
) {
    if (!histogram || histogram->GetNdimensions() < 4) return;

    const auto w1Bins = axisBinsForEdges(histogram->GetAxis(1), ptValues);
    const auto w2Bins = axisBinsForEdges(histogram->GetAxis(2), ptValues);

    for (std::size_t iw1 = 0; iw1 + 1 < ptValues.size(); ++iw1) {
        const auto [w1First, w1Last] = w1Bins[iw1];
        if (w1First < 0 || w1Last < w1First) continue;

        for (std::size_t iw2 = 0; iw2 + 1 < ptValues.size(); ++iw2) {
            const auto [w2First, w2Last] = w2Bins[iw2];
            if (w2First < 0 || w2Last < w2First) continue;

            for (const SplitBin& splitBin : splitBins) {
                const auto [splitFirst, splitLast] = axisBinsForRange(
                    histogram->GetAxis(3),
                    splitBin.low,
                    splitBin.high,
                    splitBin.includeOverflow
                );
                if (splitFirst < 0 || splitLast < splitFirst) continue;

                histogram->GetAxis(1)->SetRange(w1First, w1Last);
                histogram->GetAxis(2)->SetRange(w2First, w2Last);
                histogram->GetAxis(3)->SetRange(splitFirst, splitLast);

                TH1D* projected = dynamic_cast<TH1D*>(histogram->Projection(0));
                if (projected) {
                    const std::string label = splitBin.label.empty()
                        ? defaultSplitLabel(splitBin.low, splitBin.high, splitBin.includeOverflow)
                        : splitBin.label;
                    const std::string resultHistogramName =
                        observableName
                        + "_ptW1_" + ptLabel(ptValues[iw1], ptValues[iw1 + 1])
                        + "_ptW2_" + ptLabel(ptValues[iw2], ptValues[iw2 + 1])
                        + "_" + splitName + "_" + label
                        + "_" + regionName;
                    projected->SetName(resultHistogramName.c_str());
                    projected->SetTitle(resultHistogramName.c_str());
                    resultHistograms.push_back({regionName, projected});
                }
            }
        }
    }

    for (int axis = 0; axis < histogram->GetNdimensions(); ++axis) {
        histogram->GetAxis(axis)->SetRange(0, 0);
    }
}

} // namespace
void Postprocess::splitByPt(
    const std::string& inputFileName,
    const std::string& baseNameMultiDHistogram,
    const VecFloat& ptValues,
    bool writeToNewFile
){
    std::cout << "Processing file " << inputFileName << std::endl;
    if (ptValues.size() < 2) {
        std::cerr << "Error: splitByPt needs at least two pT edges." << std::endl;
        return;
    }

    std::string absolutePath = PostprocessPaths::inputFilePath(m_inputFilesPath, inputFileName);
    std::string inputFileOpenMode = writeToNewFile ? "READ" : "UPDATE";
    TFile* file = TFile::Open(absolutePath.c_str(), inputFileOpenMode.c_str());
    if (!file || file->IsZombie()) {
        std::cerr << "Error: could not open the file " << inputFileName << std::endl;
        return;
    }

    RegionHistogramMap histogramNameRegionNameMap =
        collectHistogramsByRegion(file, m_systematicName, baseNameMultiDHistogram, true);
    RegionHistograms resultHistograms;

    for (const auto& [histogramName, regionName] : histogramNameRegionNameMap) {
        TH2D* twoDHistogram = nullptr;
        TH3D* threeDHistogram = nullptr;
        gDirectory->GetObject(Form("%s/%s", regionName.c_str(), histogramName.c_str()), twoDHistogram);
        gDirectory->GetObject(Form("%s/%s", regionName.c_str(), histogramName.c_str()), threeDHistogram);

        if (!twoDHistogram && !threeDHistogram) {
            std::cerr << "Warning: histogram " << histogramName
                      << " is not a 2D or 3D pT-split input; skipping." << std::endl;
            continue;
        }

        if (twoDHistogram && threeDHistogram) {
            std::cerr << "Error: histogram " << histogramName
                      << " is both a 2D and 3D histogram." << std::endl;
            return;
        }

        if (twoDHistogram) {
            if (regionName.find("Muon") != std::string::npos) continue;
            if (DEBUG_MODE) {
                std::cout << "Processing 2D histogram " << histogramName << std::endl;
            }
            if (!axisHasFiveGeVBins(twoDHistogram->GetYaxis())) {
                std::cerr << "Error: the y-axis of the histogram "
                          << histogramName
                          << " is not sliced in 5 GeV bins." << std::endl;
                return;
            }
            projectPt2D(
                twoDHistogram,
                inputFileName,
                regionName,
                histogramName,
                "jet_bLep_SV_mass",
                ptValues,
                resultHistograms
            );
        }

        if (threeDHistogram) {
            if (regionName.find("Electron") != std::string::npos) continue;
            if (DEBUG_MODE) {
                std::cout << "Processing 3D histogram " << histogramName << std::endl;
            }
            if (!axisHasFiveGeVBins(threeDHistogram->GetYaxis())) {
                std::cerr << "Error: the y-axis of the histogram "
                          << histogramName
                          << " is not sliced in 5 GeV bins." << std::endl;
                return;
            }
            if (!axisHasFiveGeVBins(threeDHistogram->GetZaxis())) {
                std::cerr << "Error: the z-axis of the histogram "
                          << histogramName
                          << " is not sliced in 5 GeV bins." << std::endl;
                return;
            }
            projectTwoPt3D(
                threeDHistogram,
                inputFileName,
                regionName,
                histogramName,
                "jet_bLep_SV_mass",
                ptValues,
                resultHistograms
            );
        }
    }

    writePtSplitHistograms(
        m_inputFilesPath,
        inputFileName,
        file,
        writeToNewFile,
        resultHistograms,
        "Number of split histograms"
    );
    file->Close();
    delete file;
}

void Postprocess::splitByPtZll(const std::string& inputFileName,
                              const std::string& baseNameMultiDHistogram,
                              const VecFloat& ptValues,
                              bool writeToNewFile)
{
    std::cout << "Processing file " << inputFileName << std::endl;
    if (ptValues.size() < 2) {
        std::cerr << "Error: splitByPtZll needs at least two pT edges." << std::endl;
        return;
    }

    std::string absolutePath = PostprocessPaths::inputFilePath(m_inputFilesPath, inputFileName);
    std::string inputFileOpenMode = writeToNewFile ? "READ" : "UPDATE";
    TFile* file = TFile::Open(absolutePath.c_str(), inputFileOpenMode.c_str());
    if (!file || file->IsZombie()) {
        std::cerr << "Error: could not open the file " << inputFileName << std::endl;
        return;
    }

    RegionHistogramMap histogramNameRegionNameMap =
        collectHistogramsByRegion(file, m_systematicName, baseNameMultiDHistogram, true);
    RegionHistograms resultHistograms;

    for (const auto& [histogramName, regionName] : histogramNameRegionNameMap) {
        TH2D* twoDHistogram = nullptr;
        gDirectory->GetObject(Form("%s/%s", regionName.c_str(), histogramName.c_str()), twoDHistogram);
        if (!twoDHistogram) {
            std::cerr << "Warning: histogram " << histogramName << " not found or not 2D, skipping" << std::endl;
            continue;
        }
        if (DEBUG_MODE) {
            std::cout << "Processing 2D histogram " << histogramName << std::endl;
        }
        projectPt2D(
            twoDHistogram,
            inputFileName,
            regionName,
            histogramName,
            "jet1_SV_mass",
            ptValues,
            resultHistograms
        );
    }

    writePtSplitHistograms(
        m_inputFilesPath,
        inputFileName,
        file,
        writeToNewFile,
        resultHistograms,
        "Number of Zll pT-split histograms"
    );
    file->Close();
    delete file;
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

    std::string absolutePath = PostprocessPaths::inputFilePath(m_inputFilesPath, inputFileName);
    std::string inputFileOpenMode = writeToNewFile ? "READ" : "UPDATE";
    TFile* file = TFile::Open(absolutePath.c_str(), inputFileOpenMode.c_str());
    if (!file || file->IsZombie()) {
        std::cerr << "Error: could not open the file " << inputFileName << std::endl;
        return;
    }

    RegionHistogramMap histogramNameRegionNameMap =
        collectHistogramsByRegion(file, m_systematicName, baseNameMultiDHistogram, false);

    if (histogramNameRegionNameMap.empty()) {
        std::cerr << "Warning: no histograms matched base name '" << baseNameMultiDHistogram
                  << "'. Did you produce the FastFrames 3D histogram used for W1/W2 pT splitting?"
                  << std::endl;
    }

    RegionHistograms resultHistograms;

    for (const auto& [histogramName, regionName] : histogramNameRegionNameMap) {
        TH3D* threeDHistogram = nullptr;
        gDirectory->GetObject(Form("%s/%s", regionName.c_str(), histogramName.c_str()), threeDHistogram);
        if (!threeDHistogram) {
            std::cerr << "Error: histogram " << histogramName
                      << " is not a TH3D. W1/W2 pT splitting needs a 3D histogram "
                      << "(SV mass vs W1 pT vs W2 pT)." << std::endl;
            continue;
        }
        projectTwoPt3D(
            threeDHistogram,
            inputFileName,
            regionName,
            histogramName,
            outputHistogramBaseName,
            ptValues,
            resultHistograms
        );
    }

    writePtSplitHistograms(
        m_inputFilesPath,
        inputFileName,
        file,
        writeToNewFile,
        resultHistograms,
        "Number of W1/W2 pT-split histograms"
    );
    file->Close();
    delete file;
}
void Postprocess::splitByPtEtaZll(const std::string& inputFileName, const std::string& baseNameMultiDHistogram, const VecFloat& ptValues, const VecFloat& etaValues, bool writeToNewFile){
    std::cout << "Processing file (pT x eta) " << inputFileName << std::endl;
    if (ptValues.size() < 2 || etaValues.size() < 2){
        std::cerr << "Error: need at least two edges for both pT and eta." << std::endl;
        return;
    }

    std::string absolutePath = PostprocessPaths::inputFilePath(m_inputFilesPath, inputFileName);
    std::string inputFileOpenMode = writeToNewFile ? "READ" : "UPDATE";
    TFile* file = TFile::Open(absolutePath.c_str(),inputFileOpenMode.c_str());
    if(!file){
        std::cerr << "Error: could not open the file " << inputFileName << std::endl;
        return;
    }

    RegionHistogramMap histogramNameRegionNameMap =
        collectHistogramsByRegion(file, m_systematicName, baseNameMultiDHistogram, false);

    if (histogramNameRegionNameMap.empty()){
        std::cerr << "Warning: no histograms matched base name '" << baseNameMultiDHistogram
                  << "'. Did you produce a 3D histogram (SV mass vs pT vs abs(eta)) in FastFrames?" << std::endl;
    }

    RegionHistograms resultHistograms;

    for (const auto& [histogramName, regionName] : histogramNameRegionNameMap){
        TH3D* threeDHistogram = nullptr;
        gDirectory->GetObject(Form("%s/%s",regionName.c_str(),histogramName.c_str()), threeDHistogram);
        if(!threeDHistogram){
            std::cerr << "Error: histogram " << histogramName << " is not a TH3D. pT x eta splitting needs a 3D histogram (SV mass vs pT vs eta)." << std::endl;
            continue;
        }

        projectPtEta3D(threeDHistogram, regionName, ptValues, etaValues, resultHistograms);
    }

    writeSplitHistograms(
        m_inputFilesPath,
        inputFileName,
        file,
        writeToNewFile,
        resultHistograms,
        "Number of pT x eta histograms",
        "splitByPtEta",
        "pTEtaSplits"
    );
    file->Close();
    delete file;
}

void Postprocess::splitByPtAndVariable(
    const std::string& inputFileName,
    const std::string& baseNameMultiDHistogram,
    const VecFloat& ptValues,
    const std::vector<SplitBin>& splitBins,
    const std::string& splitName,
    const std::string& observableName,
    bool writeToNewFile,
    const std::string& regionNameFilter
){
    std::cout << "Processing split templates in file " << inputFileName << std::endl;
    if (ptValues.size() < 2 || splitBins.empty()) {
        std::cerr << "Error: splitByPtAndVariable needs pT edges and split bins." << std::endl;
        return;
    }

    std::string absolutePath = PostprocessPaths::inputFilePath(m_inputFilesPath, inputFileName);
    std::string inputFileOpenMode = writeToNewFile ? "READ" : "UPDATE";
    TFile* file = TFile::Open(absolutePath.c_str(), inputFileOpenMode.c_str());
    if (!file || file->IsZombie()) {
        std::cerr << "Error: could not open the file " << inputFileName << std::endl;
        return;
    }

    RegionHistogramMap histogramNameRegionNameMap =
        collectHistogramsByRegion(file, m_systematicName, baseNameMultiDHistogram, false, regionNameFilter);

    if (histogramNameRegionNameMap.empty()) {
        std::cerr << "Warning: no TH3 histograms matched base name '"
                  << baseNameMultiDHistogram << "' in " << inputFileName << std::endl;
    }

    RegionHistograms resultHistograms;
    for (const auto& [histogramName, regionName] : histogramNameRegionNameMap) {
        TH3D* threeDHistogram = nullptr;
        gDirectory->GetObject(Form("%s/%s", regionName.c_str(), histogramName.c_str()), threeDHistogram);
        if (!threeDHistogram) {
            std::cerr << "Warning: histogram " << histogramName
                      << " is not a TH3D; skipping split-template projection." << std::endl;
            continue;
        }

        projectPtAndVariable3D(
            threeDHistogram,
            regionName,
            ptValues,
            splitBins,
            splitName,
            observableName,
            resultHistograms
        );
    }

    writePtSplitHistograms(
        m_inputFilesPath,
        inputFileName,
        file,
        writeToNewFile,
        resultHistograms,
        "Number of split-template histograms"
    );
    file->Close();
    delete file;
}

void Postprocess::splitByTwoJetPtAndVariableND(
    const std::string& inputFileName,
    const std::string& baseNameMultiDHistogram,
    const VecFloat& ptValues,
    const std::vector<SplitBin>& splitBins,
    const std::string& splitName,
    const std::string& observableName,
    bool writeToNewFile,
    const std::string& regionNameFilter
){
    std::cout << "Processing ND split templates in file " << inputFileName << std::endl;
    if (ptValues.size() < 2 || splitBins.empty()) {
        std::cerr << "Error: splitByTwoJetPtAndVariableND needs pT edges and split bins." << std::endl;
        return;
    }

    std::string absolutePath = PostprocessPaths::inputFilePath(m_inputFilesPath, inputFileName);
    std::string inputFileOpenMode = writeToNewFile ? "READ" : "UPDATE";
    TFile* file = TFile::Open(absolutePath.c_str(), inputFileOpenMode.c_str());
    if (!file || file->IsZombie()) {
        std::cerr << "Error: could not open the file " << inputFileName << std::endl;
        return;
    }

    RegionHistogramMap histogramNameRegionNameMap =
        collectHistogramsByRegion(file, m_systematicName, baseNameMultiDHistogram, false, regionNameFilter);
    if (histogramNameRegionNameMap.empty()) {
        std::cerr << "Warning: no THnSparseD histograms matched base name '"
                  << baseNameMultiDHistogram << "' in " << inputFileName << std::endl;
    }

    RegionHistograms resultHistograms;
    for (const auto& [histogramName, regionName] : histogramNameRegionNameMap) {
        THnSparseD* sparseHistogram = nullptr;
        gDirectory->GetObject(Form("%s/%s", regionName.c_str(), histogramName.c_str()), sparseHistogram);
        if (!sparseHistogram) {
            std::cerr << "Warning: histogram " << histogramName
                      << " is not a THnSparseD; skipping ND split-template projection." << std::endl;
            continue;
        }
        if (sparseHistogram->GetNdimensions() < 4) {
            std::cerr << "Warning: histogram " << histogramName
                      << " has " << sparseHistogram->GetNdimensions()
                      << " dimensions; expected at least 4 for observable x W1 pT x W2 pT x split variable."
                      << std::endl;
            continue;
        }

        projectTwoPtAndVariableND(
            sparseHistogram,
            regionName,
            ptValues,
            splitBins,
            splitName,
            observableName,
            resultHistograms
        );
    }

    writePtSplitHistograms(
        m_inputFilesPath,
        inputFileName,
        file,
        writeToNewFile,
        resultHistograms,
        "Number of ND split-template histograms"
    );
    file->Close();
    delete file;
}

void Postprocess::splitByPtSmth(const std::string& inputFileName, const std::string& baseNameMultiDHistogram ,const VecFloat& ptValues, const VecFloat& smthValues, const std::string& smthName, bool writeToNewFile){
    // This fct extracts slices from 3D SV/pT/smth histo in b-enhanced region
    // Legacy electron-only splitter: eta mode folds positive and negative eta slices.
    // Keep the projection semantics unchanged until the caller is validated or retired.
    std::cout<< "Processing file " << inputFileName << std::endl;
    std::string absolutePath = PostprocessPaths::inputFilePath(m_inputFilesPath, inputFileName);
    std::string inputFileOpenMode = writeToNewFile ? "READ" : "UPDATE";
    // STEP 1: Open the input file
    TFile* file = TFile::Open(absolutePath.c_str(),inputFileOpenMode.c_str());
    if(!file){
        std::cerr << "Error: could not open the file " << inputFileName << std::endl;
        return;
    }

    RegionHistogramMap histogramNameRegionNameMap =
        collectHistogramsByRegion(file, m_systematicName, baseNameMultiDHistogram, false);

    // Step3: Create the histogram split by pT. 
    // Define the result histograms
    std::vector<std::pair<std::string, TH1D*>> resultHistograms;

    for (const auto& [histogramName,regionName] : histogramNameRegionNameMap){
        
        TH3D* threeDHistogram = nullptr;
        gDirectory->GetObject(Form("%s/%s",regionName.c_str(),histogramName.c_str()),threeDHistogram);
        if (!threeDHistogram) {
            std::cerr << "Warning: histogram " << histogramName
                      << " is not a TH3D; skipping legacy pT/split-variable projection." << std::endl;
            continue;
        }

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

    writePtSplitHistograms(
        m_inputFilesPath,
        inputFileName,
        file,
        writeToNewFile,
        resultHistograms,
        "Number of legacy pT/split-variable histograms"
    );
    file->Close();
    delete file;
}

