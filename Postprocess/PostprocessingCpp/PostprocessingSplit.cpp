#include "PostprocessingPtIntervals.h"

double Postprocess::histogramSumw2(const TH1* histogram) {
    if (!histogram || histogram->GetSumw2N() == 0) return 0.0;
    double total = 0.0;
    for (int cell = 0; cell < histogram->GetNcells(); ++cell) {
        const double error = histogram->GetBinError(cell);
        total += error * error;
    }
    return total;
}

int Postprocess::firstNonFiniteCell(const TH1* histogram) {
    if (!histogram) return -2;
    for (int cell = 0; cell < histogram->GetNcells(); ++cell) {
        if (!std::isfinite(histogram->GetBinContent(cell)) ||
            !std::isfinite(histogram->GetBinError(cell))) return cell;
    }
    return -1;
}

std::vector<double> Postprocess::histogramRangeStats(
    const TH1* histogram, int firstYBin, int lastYBin
) {
    if (!histogram || histogram->GetDimension() < 2 || histogram->GetDimension() > 3) {
        return {};
    }
    double yield = 0.0;
    double error2 = 0.0;
    const int firstZ = histogram->GetDimension() == 3 ? 0 : 0;
    const int lastZ = histogram->GetDimension() == 3 ? histogram->GetNbinsZ() + 1 : 0;
    for (int x = 0; x <= histogram->GetNbinsX() + 1; ++x) {
        for (int y = firstYBin; y <= lastYBin; ++y) {
            for (int z = firstZ; z <= lastZ; ++z) {
                const int cell = histogram->GetBin(x, y, z);
                yield += histogram->GetBinContent(cell);
                const double error = histogram->GetBinError(cell);
                error2 += error * error;
            }
        }
    }
    return {yield, std::sqrt(error2)};
}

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

std::string ptLabel(float low, float high, bool includeOverflow) {
    return edgeLabel(low) + "to" + (includeOverflow ? "inf" : edgeLabel(high));
}

std::string defaultSplitLabel(float low, float high, bool includeOverflow) {
    return edgeLabel(low) + "to" + (includeOverflow ? "inf" : edgeLabel(high));
}

bool splitDebugEnabled() {
    return false;
}

std::pair<int, int> secondaryAxisBinsForRange(TAxis* axis, float low, float high, bool includeOverflow) {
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

bool includeOverflowForEdgeBin(TAxis* axis, const VecFloat& edges, std::size_t index, bool includeOverflowInLastBin) {
    (void)axis;
    const bool isLastBin = (index + 2 == edges.size());
    return includeOverflowInLastBin && isLastBin;
}

std::vector<std::pair<int, int>> axisBinsForEdges(
    TAxis* axis,
    const VecFloat& edges,
    bool includeOverflowInLastBin = false
) {
    std::vector<std::pair<int, int>> bins;
    if (!axis || edges.size() < 2) {
        std::cerr << "Error: pT splitting requires an axis and at least two edges." << std::endl;
        return bins;
    }
    for (std::size_t i = 0; i + 1 < edges.size(); ++i) {
        const bool includeOverflow = includeOverflowForEdgeBin(
            axis,
            edges,
            i,
            includeOverflowInLastBin
        );
        const PtIntervals::Selection selected = PtIntervals::select(
            axis, edges[i], edges[i + 1], includeOverflow
        );
        if (!selected) {
            std::cerr << "Error: invalid pT interval [" << edges[i] << ", "
                      << edges[i + 1] << "): " << selected.error << std::endl;
            bins.clear();
            return bins;
        }
        bins.push_back({selected.firstBin, selected.lastBin});
    }
    return bins;
}

bool axisHasFiveGeVBins(TAxis* axis) {
    return PtIntervals::hasUniformBinWidth(axis, 5.0);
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
        const std::string resolvedOutputSubdir = PostprocessPaths::stripSlashes(outputSubdir);
        const std::string outputDirectory = PostprocessPaths::joinPath(inputFilesPath, resolvedOutputSubdir);
        gSystem->mkdir(outputDirectory.c_str(), kTRUE);
        const std::string outputFileName = outputDirectory + "/" + inputFileName;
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
    const std::string& summaryLabel,
    const std::string& outputSubdir
) {
    return writeSplitHistograms(
        inputFilesPath,
        inputFileName,
        sourceFile,
        writeToNewFile,
        resultHistograms,
        summaryLabel,
        outputSubdir,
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
    RegionHistograms& resultHistograms,
    bool includeOverflow
) {
    const auto ptBins = axisBinsForEdges(histogram->GetYaxis(), ptValues, includeOverflow);
    const bool splitDebug = splitDebugEnabled();
    for (std::size_t i = 0; i + 1 < ptValues.size(); ++i) {
        if (i >= ptBins.size()) break;
        const auto [binLow, binHigh] = ptBins[i];
        const bool binIncludesOverflow = includeOverflowForEdgeBin(histogram->GetYaxis(), ptValues, i, includeOverflow);
        if (splitDebug) {
            std::cout << "[splitByPt debug] file=" << inputFileName
                      << " region=" << regionName
                      << " hist=" << histogramName
                      << " pt=" << ptValues[i] << "-" << ptValues[i + 1]
                      << " bmin=" << binLow
                      << " bmax=" << binHigh
                      << " includeOverflow=" << binIncludesOverflow
                      << std::endl;
        }
        if (binLow < 0 || binHigh < binLow) continue;

        const std::string resultHistogramName =
            outputHistogramBaseName + "_pt" + ptLabel(ptValues[i], ptValues[i + 1], binIncludesOverflow) + "_" + regionName;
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
    RegionHistograms& resultHistograms,
    bool includeOverflow
) {
    const auto yBins = axisBinsForEdges(histogram->GetYaxis(), ptValues, includeOverflow);
    const auto zBins = axisBinsForEdges(histogram->GetZaxis(), ptValues, includeOverflow);
    const bool splitDebug = splitDebugEnabled();

    for (std::size_t y = 0; y + 1 < ptValues.size(); ++y) {
        if (y >= yBins.size()) break;
        const auto [yFirst, yLast] = yBins[y];
        const bool yIncludesOverflow = includeOverflowForEdgeBin(histogram->GetYaxis(), ptValues, y, includeOverflow);
        if (yFirst < 0 || yLast < yFirst) continue;
        for (std::size_t z = 0; z + 1 < ptValues.size(); ++z) {
            if (z >= zBins.size()) break;
            const auto [zFirst, zLast] = zBins[z];
            const bool zIncludesOverflow = includeOverflowForEdgeBin(histogram->GetZaxis(), ptValues, z, includeOverflow);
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
                          << " includeOverflowY=" << yIncludesOverflow
                          << " includeOverflowZ=" << zIncludesOverflow
                          << std::endl;
            }
            if (zFirst < 0 || zLast < zFirst) continue;

            const std::string resultHistogramName =
                outputHistogramBaseName
                + "_ptW1_" + ptLabel(ptValues[y], ptValues[y + 1], yIncludesOverflow)
                + "_ptW2_" + ptLabel(ptValues[z], ptValues[z + 1], zIncludesOverflow)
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
    RegionHistograms& resultHistograms,
    bool includeOverflow
) {
    const auto ptBins = axisBinsForEdges(histogram->GetYaxis(), ptValues, includeOverflow);
    for (std::size_t ipt = 0; ipt + 1 < ptValues.size(); ++ipt) {
        if (ipt >= ptBins.size()) break;
        const auto [ptFirst, ptLast] = ptBins[ipt];
        const bool ptIncludesOverflow = includeOverflowForEdgeBin(histogram->GetYaxis(), ptValues, ipt, includeOverflow);
        if (ptFirst < 0 || ptLast < ptFirst) continue;

        for (const SplitBin& splitBin : splitBins) {
            const auto [splitFirst, splitLast] = secondaryAxisBinsForRange(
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
                + "_pt" + ptLabel(ptValues[ipt], ptValues[ipt + 1], ptIncludesOverflow)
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
    RegionHistograms& resultHistograms,
    bool includeOverflow
) {
    const auto ptBins = axisBinsForEdges(histogram->GetYaxis(), ptValues, includeOverflow);
    const auto etaBins = axisBinsForEdges(histogram->GetZaxis(), etaValues, false);

    for (std::size_t ipt = 0; ipt + 1 < ptValues.size(); ++ipt) {
        if (ipt >= ptBins.size()) break;
        const auto [ptFirst, ptLast] = ptBins[ipt];
        const bool ptIncludesOverflow = includeOverflowForEdgeBin(histogram->GetYaxis(), ptValues, ipt, includeOverflow);
        if (ptFirst < 0 || ptLast < ptFirst) continue;

        for (std::size_t ieta = 0; ieta + 1 < etaValues.size(); ++ieta) {
            if (ieta >= etaBins.size()) break;
            const auto [etaFirst, etaLast] = etaBins[ieta];
            if (etaFirst < 0 || etaLast < etaFirst) continue;

            const std::string resultHistogramName =
                "jet1_SV_mass_pt" + ptLabel(ptValues[ipt], ptValues[ipt + 1], ptIncludesOverflow)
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
    RegionHistograms& resultHistograms,
    bool includeOverflow
) {
    if (!histogram || histogram->GetNdimensions() < 4) return;

    const auto w1Bins = axisBinsForEdges(histogram->GetAxis(1), ptValues, includeOverflow);
    const auto w2Bins = axisBinsForEdges(histogram->GetAxis(2), ptValues, includeOverflow);

    for (std::size_t iw1 = 0; iw1 + 1 < ptValues.size(); ++iw1) {
        if (iw1 >= w1Bins.size()) break;
        const auto [w1First, w1Last] = w1Bins[iw1];
        const bool w1IncludesOverflow = includeOverflowForEdgeBin(histogram->GetAxis(1), ptValues, iw1, includeOverflow);
        if (w1First < 0 || w1Last < w1First) continue;

        for (std::size_t iw2 = 0; iw2 + 1 < ptValues.size(); ++iw2) {
            if (iw2 >= w2Bins.size()) break;
            const auto [w2First, w2Last] = w2Bins[iw2];
            const bool w2IncludesOverflow = includeOverflowForEdgeBin(histogram->GetAxis(2), ptValues, iw2, includeOverflow);
            if (w2First < 0 || w2Last < w2First) continue;

            for (const SplitBin& splitBin : splitBins) {
                const auto [splitFirst, splitLast] = secondaryAxisBinsForRange(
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
                        + "_ptW1_" + ptLabel(ptValues[iw1], ptValues[iw1 + 1], w1IncludesOverflow)
                        + "_ptW2_" + ptLabel(ptValues[iw2], ptValues[iw2 + 1], w2IncludesOverflow)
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
int Postprocess::splitByPt(
    const std::string& inputFileName,
    const std::string& baseNameMultiDHistogram,
    const VecFloat& ptValues,
    bool writeToNewFile
){
    std::cout << "Processing file " << inputFileName << std::endl;
    if (ptValues.size() < 2) {
        std::cerr << "Error: splitByPt needs at least two pT edges." << std::endl;
        return -1;
    }

    std::string absolutePath = PostprocessPaths::appendPath(
        PostprocessPaths::appendPath(m_inputFilesPath, m_inputSubdir), inputFileName
    );
    std::string inputFileOpenMode = writeToNewFile ? "READ" : "UPDATE";
    TFile* file = TFile::Open(absolutePath.c_str(), inputFileOpenMode.c_str());
    if (!file || file->IsZombie()) {
        std::cerr << "Error: could not open the file " << inputFileName << std::endl;
        return -1;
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
            file->Close();
            delete file;
            return -1;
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
                file->Close();
                delete file;
                return -1;
            }
            projectPt2D(
                twoDHistogram,
                inputFileName,
                regionName,
                histogramName,
                "jet_bLep_SV_mass",
                ptValues,
                resultHistograms,
                m_includeFinalPtOverflow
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
                file->Close();
                delete file;
                return -1;
            }
            if (!axisHasFiveGeVBins(threeDHistogram->GetZaxis())) {
                std::cerr << "Error: the z-axis of the histogram "
                          << histogramName
                          << " is not sliced in 5 GeV bins." << std::endl;
                file->Close();
                delete file;
                return -1;
            }
            projectTwoPt3D(
                threeDHistogram,
                inputFileName,
                regionName,
                histogramName,
                "jet_bLep_SV_mass",
                ptValues,
                resultHistograms,
                m_includeFinalPtOverflow
            );
        }
    }

    const int written = static_cast<int>(resultHistograms.size());
    const bool writeOk = writePtSplitHistograms(
        m_inputFilesPath,
        inputFileName,
        file,
        writeToNewFile,
        resultHistograms,
        "Number of split histograms",
        m_outputSubdir
    );
    file->Close();
    delete file;
    return writeOk ? written : -1;
}

int Postprocess::splitByPtZll(const std::string& inputFileName,
                              const std::string& baseNameMultiDHistogram,
                              const VecFloat& ptValues,
                              bool writeToNewFile)
{
    std::cout << "Processing file " << inputFileName << std::endl;
    if (ptValues.size() < 2) {
        std::cerr << "Error: splitByPtZll needs at least two pT edges." << std::endl;
        return -1;
    }

    std::string absolutePath = PostprocessPaths::appendPath(
        PostprocessPaths::appendPath(m_inputFilesPath, m_inputSubdir), inputFileName
    );
    std::string inputFileOpenMode = writeToNewFile ? "READ" : "UPDATE";
    TFile* file = TFile::Open(absolutePath.c_str(), inputFileOpenMode.c_str());
    if (!file || file->IsZombie()) {
        std::cerr << "Error: could not open the file " << inputFileName << std::endl;
        return -1;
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
            resultHistograms,
            m_includeFinalPtOverflow
        );
    }

    const int written = static_cast<int>(resultHistograms.size());
    const bool writeOk = writePtSplitHistograms(
        m_inputFilesPath,
        inputFileName,
        file,
        writeToNewFile,
        resultHistograms,
        "Number of Zll pT-split histograms",
        m_outputSubdir
    );
    file->Close();
    delete file;
    return writeOk ? written : -1;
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

    std::string absolutePath = PostprocessPaths::appendPath(
        PostprocessPaths::appendPath(m_inputFilesPath, m_inputSubdir), inputFileName
    );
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
            resultHistograms,
            m_includeFinalPtOverflow
        );
    }

    writePtSplitHistograms(
        m_inputFilesPath,
        inputFileName,
        file,
        writeToNewFile,
        resultHistograms,
        "Number of W1/W2 pT-split histograms",
        m_outputSubdir
    );
    file->Close();
    delete file;
}
int Postprocess::splitByPtEtaZll(const std::string& inputFileName, const std::string& baseNameMultiDHistogram, const VecFloat& ptValues, const VecFloat& etaValues, bool writeToNewFile){
    std::cout << "Processing file (pT x eta) " << inputFileName << std::endl;
    if (ptValues.size() < 2 || etaValues.size() < 2){
        std::cerr << "Error: need at least two edges for both pT and eta." << std::endl;
        return -1;
    }

    std::string absolutePath = PostprocessPaths::appendPath(
        PostprocessPaths::appendPath(m_inputFilesPath, m_inputSubdir), inputFileName
    );
    std::string inputFileOpenMode = writeToNewFile ? "READ" : "UPDATE";
    TFile* file = TFile::Open(absolutePath.c_str(),inputFileOpenMode.c_str());
    if(!file){
        std::cerr << "Error: could not open the file " << inputFileName << std::endl;
        return -1;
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
            std::cerr << "Error: histogram " << histogramName << " is not a TH3D. pT x eta splitting needs a 3D histogram (SV mass vs pT vs abs(eta))." << std::endl;
            file->Close();
            delete file;
            return -1;
        }

        if (threeDHistogram->GetZaxis()->GetXmin() < -1e-9) {
            std::cerr << "Error: histogram " << histogramName
                      << " has a signed eta axis [" << threeDHistogram->GetZaxis()->GetXmin()
                      << ", " << threeDHistogram->GetZaxis()->GetXmax()
                      << "]; pT x |eta| splitting requires jet1_abs_eta." << std::endl;
            file->Close();
            delete file;
            return -1;
        }
        const std::string etaAxisTitle = threeDHistogram->GetZaxis()->GetTitle();
        if (etaAxisTitle.find('|') == std::string::npos &&
            etaAxisTitle.find("abs") == std::string::npos &&
            etaAxisTitle.find("Abs") == std::string::npos) {
            std::cerr << "Error: histogram " << histogramName
                      << " has an eta axis whose title does not identify absolute eta: '"
                      << etaAxisTitle << "'." << std::endl;
            file->Close();
            delete file;
            return -1;
        }

        projectPtEta3D(
            threeDHistogram,
            regionName,
            ptValues,
            etaValues,
            resultHistograms,
            m_includeFinalPtOverflow
        );
    }

    const int written = static_cast<int>(resultHistograms.size());
    const bool writeOk = writeSplitHistograms(
        m_inputFilesPath,
        inputFileName,
        file,
        writeToNewFile,
        resultHistograms,
        "Number of pT x |eta| histograms",
        m_outputSubdir,
        "pTSplits"
    );
    file->Close();
    delete file;
    return writeOk ? written : -1;
}

int Postprocess::splitByPtAndVariable(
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
        return -1;
    }

    std::string absolutePath = PostprocessPaths::appendPath(
        PostprocessPaths::appendPath(m_inputFilesPath, m_inputSubdir), inputFileName
    );
    std::string inputFileOpenMode = writeToNewFile ? "READ" : "UPDATE";
    TFile* file = TFile::Open(absolutePath.c_str(), inputFileOpenMode.c_str());
    if (!file || file->IsZombie()) {
        std::cerr << "Error: could not open the file " << inputFileName << std::endl;
        return -1;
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
            resultHistograms,
            m_includeFinalPtOverflow
        );
    }

    const int written = static_cast<int>(resultHistograms.size());
    const bool writeOk = writePtSplitHistograms(
        m_inputFilesPath,
        inputFileName,
        file,
        writeToNewFile,
        resultHistograms,
        "Number of split-template histograms",
        m_outputSubdir
    );
    file->Close();
    delete file;
    return writeOk ? written : -1;
}

int Postprocess::splitByTwoJetPtAndVariableND(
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
        return -1;
    }

    std::string absolutePath = PostprocessPaths::appendPath(
        PostprocessPaths::appendPath(m_inputFilesPath, m_inputSubdir), inputFileName
    );
    std::string inputFileOpenMode = writeToNewFile ? "READ" : "UPDATE";
    TFile* file = TFile::Open(absolutePath.c_str(), inputFileOpenMode.c_str());
    if (!file || file->IsZombie()) {
        std::cerr << "Error: could not open the file " << inputFileName << std::endl;
        return -1;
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
            resultHistograms,
            m_includeFinalPtOverflow
        );
    }

    const int written = static_cast<int>(resultHistograms.size());
    const bool writeOk = writePtSplitHistograms(
        m_inputFilesPath,
        inputFileName,
        file,
        writeToNewFile,
        resultHistograms,
        "Number of ND split-template histograms",
        m_outputSubdir
    );
    file->Close();
    delete file;
    return writeOk ? written : -1;
}

void Postprocess::splitByPtSmth(const std::string& inputFileName, const std::string& baseNameMultiDHistogram ,const VecFloat& ptValues, const VecFloat& smthValues, const std::string& smthName, bool writeToNewFile){
    // This fct extracts slices from 3D SV/pT/smth histo in b-enhanced region
    // Legacy electron-only splitter: eta mode folds positive and negative eta slices.
    // Keep the projection semantics unchanged until the caller is validated or retired.
    std::cout<< "Processing file " << inputFileName << std::endl;
    std::string absolutePath = PostprocessPaths::appendPath(
        PostprocessPaths::appendPath(m_inputFilesPath, m_inputSubdir), inputFileName
    );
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


        const bool includeOverflow = m_includeFinalPtOverflow;
        const auto ptBins = axisBinsForEdges(threeDHistogram->GetYaxis(), ptValues, includeOverflow);

        // Store the histograms by projecting the 3D histogram
        for(std::size_t y{0}; y + 1 < ptValues.size(); y++){
            if (y >= ptBins.size()) break;
            const auto [firstBinY, lastBinY] = ptBins[y];
            const bool yIncludesOverflow = includeOverflowForEdgeBin(threeDHistogram->GetYaxis(), ptValues, y, includeOverflow);
            if (firstBinY < 0 || lastBinY < firstBinY) continue;

            for(std::size_t z{0}; z < smthValues.size()-1; z++){
                double smthMin = smthValues[z];
                double smthMax = smthValues[z + 1];

                // Positive smth range: [smthMin, smthMax]
                int posFirstBinZ = threeDHistogram->GetZaxis()->FindBin(smthMin);
                int posLastBinZ  = threeDHistogram->GetZaxis()->FindBin(smthMax) - 1;
                
                std::string yLabel = ptLabel(ptValues[y], ptValues[y + 1], yIncludesOverflow);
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
        "Number of legacy pT/split-variable histograms",
        m_outputSubdir
    );
    file->Close();
    delete file;
}
