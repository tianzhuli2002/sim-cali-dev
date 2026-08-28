#include "PostprocessingPtIntervals.h"
#include <array>
#include <cmath>

#include <stdexcept>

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



class AddDirectoryGuard {
public:
    AddDirectoryGuard() : m_previous(TH1::AddDirectoryStatus()) {
        TH1::AddDirectory(false);
    }

    ~AddDirectoryGuard() {
        TH1::AddDirectory(m_previous);
    }

    AddDirectoryGuard(const AddDirectoryGuard&) = delete;
    AddDirectoryGuard& operator=(const AddDirectoryGuard&) = delete;

private:
    bool m_previous;
};

struct HistogramLocation {
    std::string region;
    std::string name;
};

std::string directoryName(std::string name) {
    while (!name.empty() && name.back() == '/') name.pop_back();
    return name;
}

std::vector<HistogramLocation> collectHistogramLocations(
    TFile& file,
    const std::string& systematicName,
    const std::string& baseName,
    bool keepLegacyPtNameGuard,
    const std::string& regionNameFilter = "",
    const VecStr& exactRegions = {}
) {
    std::vector<HistogramLocation> locations;
    TDirectory* systematic = file.GetDirectory(directoryName(systematicName).c_str());
    if (!systematic) {
        throw std::runtime_error(
            "Could not open systematic directory '" + directoryName(systematicName) + "'"
        );
    }

    if (!exactRegions.empty()) {
        if (!regionNameFilter.empty()) {
            throw std::runtime_error(
                "An exact projection-region contract cannot be combined with a region substring filter"
            );
        }
        const std::string separator =
            !baseName.empty() && baseName.back() == '_' ? "" : "_";
        for (const std::string& regionName : exactRegions) {
            TDirectory* region = systematic->GetDirectory(regionName.c_str());
            if (!region) {
                throw std::runtime_error(
                    "Missing required region directory '" + directoryName(systematicName)
                    + "/" + regionName + "'"
                );
            }
            const std::string histogramName = baseName + separator + regionName;
            if (!region->GetKey(histogramName.c_str())) {
                throw std::runtime_error(
                    "Missing required histogram key '" + directoryName(systematicName)
                    + "/" + regionName + "/" + histogramName + "'"
                );
            }
            locations.push_back({regionName, histogramName});
        }
        return locations;
    }

    TIter nextRegion(systematic->GetListOfKeys());
    while (TKey* regionKey = dynamic_cast<TKey*>(nextRegion())) {
        const std::string regionName = regionKey->GetName();
        if (!regionNameFilter.empty() &&
            regionName.find(regionNameFilter) == std::string::npos) {
            continue;
        }

        TDirectory* region = systematic->GetDirectory(regionName.c_str());
        if (!region) continue;

        TIter nextHistogram(region->GetListOfKeys());
        while (TKey* histogramKey = dynamic_cast<TKey*>(nextHistogram())) {
            const std::string histogramName = histogramKey->GetName();
            if (keepLegacyPtNameGuard &&
                histogramName.rfind("hist_nd_", 0) == 0) {
                continue;
            }

            const bool nameMatches =
                histogramName.find(baseName) != std::string::npos;
            const bool legacyGuardPasses =
                !keepLegacyPtNameGuard ||
                baseName.find("pt_vs") != std::string::npos ||
                histogramName.find("pt_vs") == std::string::npos;

            if (nameMatches && legacyGuardPasses) {
                locations.push_back({regionName, histogramName});
            }
        }
    }

    return locations;
}

std::unique_ptr<TObject> readOwnedObject(
    TFile& file,
    const std::string& systematicName,
    const HistogramLocation& location
) {
    TDirectory* systematic = file.GetDirectory(directoryName(systematicName).c_str());
    if (!systematic) {
        throw std::runtime_error(
            "Missing systematic directory '" + directoryName(systematicName) + "'"
        );
    }

    TDirectory* region = systematic->GetDirectory(location.region.c_str());
    if (!region) {
        throw std::runtime_error("Missing region directory '" + location.region + "'");
    }

    TKey* key = region->GetKey(location.name.c_str());
    if (!key) {
        throw std::runtime_error(
            "Missing histogram key '" + location.region + "/" + location.name + "'"
        );
    }

    std::unique_ptr<TObject> object(key->ReadObj());
    if (!object) {
        throw std::runtime_error(
            "Could not read histogram '" + location.region + "/" + location.name + "'"
        );
    }

    if (TH1* histogram = dynamic_cast<TH1*>(object.get())) {
        histogram->SetDirectory(nullptr);
    }
    return object;
}

class SplitOutputWriter {
public:
    SplitOutputWriter(
        const std::string& inputFilesPath,
        const std::string& inputFileName,
        TFile& sourceFile,
        bool writeToNewFile,
        const std::string& outputSubdir,
        const std::string& rootDirectory = "pTSplits"
    ) :
        m_target(&sourceFile),
        m_rootDirectory(rootDirectory)
    {
        if (writeToNewFile) {
            const std::string resolvedOutputSubdir =
                PostprocessPaths::stripSlashes(outputSubdir);
            const std::string outputDirectory =
                PostprocessPaths::joinPath(inputFilesPath, resolvedOutputSubdir);
            gSystem->mkdir(outputDirectory.c_str(), kTRUE);
            const std::string outputFileName =
                outputDirectory + "/" + inputFileName;

            m_ownedTarget.reset(TFile::Open(outputFileName.c_str(), "UPDATE"));
            if (!m_ownedTarget || m_ownedTarget->IsZombie() ||
                !m_ownedTarget->IsOpen()) {
                throw std::runtime_error(
                    "Could not create writable split output '" + outputFileName + "'"
                );
            }
            m_target = m_ownedTarget.get();
        }

        TDirectory::TContext context(m_target);
        TDirectory* root = m_target->GetDirectory(m_rootDirectory.c_str());
        if (!root) root = m_target->mkdir(m_rootDirectory.c_str());
        if (!root) {
            throw std::runtime_error(
                "Could not create output directory '" + m_rootDirectory + "'"
            );
        }
    }

    ~SplitOutputWriter() {
        if (m_ownedTarget) {
            m_ownedTarget->Close();
        }
    }

    void write(const std::string& regionName, std::unique_ptr<TH1> histogram) {
        if (!histogram) return;
        histogram->SetDirectory(nullptr);

        for (int cell = 0; cell < histogram->GetNcells(); ++cell) {
            const double content = histogram->GetBinContent(cell);
            const double error = histogram->GetBinError(cell);

            if (!std::isfinite(content) || !std::isfinite(error)) {
                throw std::runtime_error(
                    "Non-finite projected histogram cell in '" +
                    std::string(histogram->GetName()) +
                    "', cell=" + std::to_string(cell)
                );
            }
        }

        TDirectory::TContext context(m_target);
        TDirectory* root = m_target->GetDirectory(m_rootDirectory.c_str());
        if (!root) {
            throw std::runtime_error(
                "Missing output directory '" + m_rootDirectory + "'"
            );
        }

        TDirectory* region = root->GetDirectory(regionName.c_str());
        if (!region) region = root->mkdir(regionName.c_str());
        if (!region) {
            throw std::runtime_error(
                "Could not create output region '" + regionName + "'"
            );
        }

        TDirectory::TContext regionContext(region);
        const int written = histogram->Write(
            histogram->GetName(),
            TObject::kOverwrite
        );
        if (written <= 0) {
            throw std::runtime_error(
                "Failed to write split histogram '" +
                std::string(histogram->GetName()) + "'"
            );
        }
        ++m_written;
    }

    int written() const { return m_written; }

    void flush() {
        if (m_target) m_target->Flush();
    }

private:
    TFile* m_target = nullptr;
    std::unique_ptr<TFile> m_ownedTarget;
    std::string m_rootDirectory;
    int m_written = 0;
};

int projectPt2DStreaming(
    TH2* histogram,
    const std::string& inputFileName,
    const std::string& regionName,
    const std::string& histogramName,
    const std::string& outputHistogramBaseName,
    const VecFloat& ptValues,
    SplitOutputWriter& writer,
    bool includeOverflow
) {
    const auto ptBins = axisBinsForEdges(
        histogram->GetYaxis(), ptValues, includeOverflow
    );
    int written = 0;
    for (std::size_t i = 0; i + 1 < ptValues.size(); ++i) {
        if (i >= ptBins.size()) break;
        const auto [binLow, binHigh] = ptBins[i];
        const bool binIncludesOverflow = includeOverflowForEdgeBin(
            histogram->GetYaxis(), ptValues, i, includeOverflow
        );
        if (binLow < 0 || binHigh < binLow) continue;

        if (splitDebugEnabled()) {
            std::cout << "[splitByPt debug] file=" << inputFileName
                      << " region=" << regionName
                      << " hist=" << histogramName
                      << " pt=" << ptValues[i] << "-" << ptValues[i + 1]
                      << " bmin=" << binLow
                      << " bmax=" << binHigh
                      << " includeOverflow=" << binIncludesOverflow
                      << std::endl;
        }

        const std::string resultHistogramName =
            outputHistogramBaseName + "_pt" +
            ptLabel(ptValues[i], ptValues[i + 1], binIncludesOverflow) +
            "_" + regionName;
        std::unique_ptr<TH1D> projected(
            histogram->ProjectionX(
                resultHistogramName.c_str(), binLow, binHigh, "e"
            )
        );
        if (!projected) continue;
        projected->SetDirectory(nullptr);
        writer.write(regionName, std::move(projected));
        ++written;
    }
    return written;
}

int projectTwoPt3DStreaming(
    TH3* histogram,
    const std::string& inputFileName,
    const std::string& regionName,
    const std::string& histogramName,
    const std::string& outputHistogramBaseName,
    const VecFloat& ptValues,
    SplitOutputWriter& writer,
    bool includeOverflow
) {
    const auto yBins = axisBinsForEdges(
        histogram->GetYaxis(), ptValues, includeOverflow
    );
    const auto zBins = axisBinsForEdges(
        histogram->GetZaxis(), ptValues, includeOverflow
    );
    int written = 0;

    for (std::size_t y = 0; y + 1 < ptValues.size(); ++y) {
        if (y >= yBins.size()) break;
        const auto [yFirst, yLast] = yBins[y];
        const bool yIncludesOverflow = includeOverflowForEdgeBin(
            histogram->GetYaxis(), ptValues, y, includeOverflow
        );
        if (yFirst < 0 || yLast < yFirst) continue;

        for (std::size_t z = 0; z + 1 < ptValues.size(); ++z) {
            if (z >= zBins.size()) break;
            const auto [zFirst, zLast] = zBins[z];
            const bool zIncludesOverflow = includeOverflowForEdgeBin(
                histogram->GetZaxis(), ptValues, z, includeOverflow
            );
            if (zFirst < 0 || zLast < zFirst) continue;

            if (splitDebugEnabled()) {
                std::cout << "[splitByPt debug] file=" << inputFileName
                          << " region=" << regionName
                          << " hist=" << histogramName
                          << " ptW1=" << ptValues[y] << "-" << ptValues[y + 1]
                          << " ptW2=" << ptValues[z] << "-" << ptValues[z + 1]
                          << std::endl;
            }

            const std::string resultHistogramName =
                outputHistogramBaseName +
                "_ptW1_" + ptLabel(
                    ptValues[y], ptValues[y + 1], yIncludesOverflow
                ) +
                "_ptW2_" + ptLabel(
                    ptValues[z], ptValues[z + 1], zIncludesOverflow
                ) +
                "_" + regionName;

            std::unique_ptr<TH1D> projected(
                histogram->ProjectionX(
                    resultHistogramName.c_str(),
                    yFirst,
                    yLast,
                    zFirst,
                    zLast,
                    "e"
                )
            );
            if (!projected) continue;
            projected->SetDirectory(nullptr);
            writer.write(regionName, std::move(projected));
            ++written;
        }
    }
    return written;
}

int projectPtAndVariable3DStreaming(
    TH3* histogram,
    const std::string& regionName,
    const VecFloat& ptValues,
    const std::vector<SplitBin>& splitBins,
    const std::string& splitName,
    const std::string& observableName,
    SplitOutputWriter& writer,
    bool includeOverflow
) {
    const auto ptBins = axisBinsForEdges(
        histogram->GetYaxis(), ptValues, includeOverflow
    );
    int written = 0;

    for (std::size_t ipt = 0; ipt + 1 < ptValues.size(); ++ipt) {
        if (ipt >= ptBins.size()) break;
        const auto [ptFirst, ptLast] = ptBins[ipt];
        const bool ptIncludesOverflow = includeOverflowForEdgeBin(
            histogram->GetYaxis(), ptValues, ipt, includeOverflow
        );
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
                ? defaultSplitLabel(
                    splitBin.low, splitBin.high, splitBin.includeOverflow
                )
                : splitBin.label;
            const std::string resultHistogramName =
                observableName +
                "_pt" + ptLabel(
                    ptValues[ipt], ptValues[ipt + 1], ptIncludesOverflow
                ) +
                "_" + splitName + "_" + label +
                "_" + regionName;

            std::unique_ptr<TH1D> projected(
                histogram->ProjectionX(
                    resultHistogramName.c_str(),
                    ptFirst,
                    ptLast,
                    splitFirst,
                    splitLast,
                    "e"
                )
            );
            if (!projected) continue;
            projected->SetDirectory(nullptr);
            writer.write(regionName, std::move(projected));
            ++written;
        }
    }
    return written;
}

int projectPtEta3DStreaming(
    TH3* histogram,
    const std::string& regionName,
    const VecFloat& ptValues,
    const VecFloat& etaValues,
    SplitOutputWriter& writer,
    bool includeOverflow
) {
    const auto ptBins = axisBinsForEdges(
        histogram->GetYaxis(), ptValues, includeOverflow
    );
    const auto etaBins = axisBinsForEdges(
        histogram->GetZaxis(), etaValues, false
    );
    int written = 0;

    for (std::size_t ipt = 0; ipt + 1 < ptValues.size(); ++ipt) {
        if (ipt >= ptBins.size()) break;
        const auto [ptFirst, ptLast] = ptBins[ipt];
        const bool ptIncludesOverflow = includeOverflowForEdgeBin(
            histogram->GetYaxis(), ptValues, ipt, includeOverflow
        );
        if (ptFirst < 0 || ptLast < ptFirst) continue;

        for (std::size_t ieta = 0; ieta + 1 < etaValues.size(); ++ieta) {
            if (ieta >= etaBins.size()) break;
            const auto [etaFirst, etaLast] = etaBins[ieta];
            if (etaFirst < 0 || etaLast < etaFirst) continue;

            const std::string resultHistogramName =
                "jet1_SV_mass_pt" + ptLabel(
                    ptValues[ipt], ptValues[ipt + 1], ptIncludesOverflow
                ) +
                "_eta" + ptLabel(
                    etaValues[ieta], etaValues[ieta + 1]
                ) +
                "_" + regionName;

            std::unique_ptr<TH1D> projected(
                histogram->ProjectionX(
                    resultHistogramName.c_str(),
                    ptFirst,
                    ptLast,
                    etaFirst,
                    etaLast,
                    "e"
                )
            );
            if (!projected) continue;
            projected->SetDirectory(nullptr);
            writer.write(regionName, std::move(projected));
            ++written;
        }
    }
    return written;
}

class SparseAxisRangeGuard {
public:
    explicit SparseAxisRangeGuard(THnSparseD* histogram) : m_histogram(histogram) {}
    ~SparseAxisRangeGuard() {
        if (!m_histogram) return;
        for (int axis = 0; axis < m_histogram->GetNdimensions(); ++axis) {
            m_histogram->GetAxis(axis)->SetRange(0, 0);
        }
    }
private:
    THnSparseD* m_histogram;
};

int projectTwoPtAndVariableNDStreaming(
    THnSparseD* histogram,
    const std::string& regionName,
    const VecFloat& ptValues,
    const std::vector<SplitBin>& splitBins,
    const std::string& splitName,
    const std::string& observableName,
    SplitOutputWriter& writer,
    bool includeOverflow
) {
    if (!histogram || histogram->GetNdimensions() < 4) return 0;
    SparseAxisRangeGuard rangeGuard(histogram);

    const auto w1Bins = axisBinsForEdges(
        histogram->GetAxis(1), ptValues, includeOverflow
    );
    const auto w2Bins = axisBinsForEdges(
        histogram->GetAxis(2), ptValues, includeOverflow
    );
    int written = 0;

    for (std::size_t iw1 = 0; iw1 + 1 < ptValues.size(); ++iw1) {
        if (iw1 >= w1Bins.size()) break;
        const auto [w1First, w1Last] = w1Bins[iw1];
        const bool w1IncludesOverflow = includeOverflowForEdgeBin(
            histogram->GetAxis(1), ptValues, iw1, includeOverflow
        );
        if (w1First < 0 || w1Last < w1First) continue;

        for (std::size_t iw2 = 0; iw2 + 1 < ptValues.size(); ++iw2) {
            if (iw2 >= w2Bins.size()) break;
            const auto [w2First, w2Last] = w2Bins[iw2];
            const bool w2IncludesOverflow = includeOverflowForEdgeBin(
                histogram->GetAxis(2), ptValues, iw2, includeOverflow
            );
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

                std::unique_ptr<TH1D> projected(histogram->Projection(0));
                if (!projected) continue;
                projected->SetDirectory(nullptr);

                const std::string label = splitBin.label.empty()
                    ? defaultSplitLabel(
                        splitBin.low, splitBin.high, splitBin.includeOverflow
                    )
                    : splitBin.label;
                const std::string resultHistogramName =
                    observableName +
                    "_ptW1_" + ptLabel(
                        ptValues[iw1], ptValues[iw1 + 1], w1IncludesOverflow
                    ) +
                    "_ptW2_" + ptLabel(
                        ptValues[iw2], ptValues[iw2 + 1], w2IncludesOverflow
                    ) +
                    "_" + splitName + "_" + label +
                    "_" + regionName;
                projected->SetName(resultHistogramName.c_str());
                projected->SetTitle(resultHistogramName.c_str());
                writer.write(regionName, std::move(projected));
                ++written;
            }
        }
    }

    return written;
}

std::unique_ptr<TH1D> projectSparseObservable(THnSparseD* histogram) {
    std::unique_ptr<TH1D> projected(histogram->Projection(0));
    if (projected) projected->SetDirectory(nullptr);
    return projected;
}

void addProjection(TH1D& target, std::unique_ptr<TH1D> source) {
    if (source) target.Add(source.get());
}

bool exactProjectionClosure(
    const TH1D& parent,
    const TH1D& low,
    const TH1D& high,
    const TH1D& invalid,
    const std::string& context
) {
    for (int cell = 0; cell < parent.GetNcells(); ++cell) {
        const double contentResidual = parent.GetBinContent(cell)
            - low.GetBinContent(cell) - high.GetBinContent(cell) - invalid.GetBinContent(cell);
        const double varianceResidual = std::pow(parent.GetBinError(cell), 2)
            - std::pow(low.GetBinError(cell), 2)
            - std::pow(high.GetBinError(cell), 2)
            - std::pow(invalid.GetBinError(cell), 2);
        const double contentScale = std::max(1.0, std::abs(parent.GetBinContent(cell)));
        const double varianceScale = std::max(1.0, std::pow(parent.GetBinError(cell), 2));
        if (std::abs(contentResidual) > 1e-10 * contentScale ||
            std::abs(varianceResidual) > 1e-10 * varianceScale) {
            std::cerr << "Error: score split closure failed for " << context
                      << " observable cell " << cell
                      << ": sumw residual=" << contentResidual
                      << ", sumw2 residual=" << varianceResidual << std::endl;
            return false;
        }
    }
    return true;
}

int exactScoreEdgeBin(TAxis* axis, float threshold) {
    if (!axis || !std::isfinite(threshold)) return -1;
    const int bin = axis->FindFixBin(threshold);
    if (bin < 1 || bin > axis->GetNbins() ||
        std::abs(axis->GetBinLowEdge(bin) - threshold) > 1e-7) {
        std::cerr << "Error: score threshold " << threshold
                  << " is not an exact parent-axis edge." << std::endl;
        return -1;
    }
    return bin;
}

int writeScoreValidityProjections(
    THnSparseD* histogram,
    const std::string& regionName,
    const VecFloat& ptValues,
    float threshold,
    const std::string& splitName,
    const std::string& observableName,
    SplitOutputWriter& writer,
    bool includeOverflow,
    bool twoPtAxes
) {
    const int scoreAxisIndex = twoPtAxes ? 3 : 2;
    const int statusAxisIndex = twoPtAxes ? 4 : 3;
    const int expectedDimensions = twoPtAxes ? 5 : 4;
    if (!histogram) {
        std::cerr << "Error: score parent '" << regionName
                  << "' is not a THnSparseD." << std::endl;
        return -1;
    }
    if (histogram->GetNdimensions() != expectedDimensions) {
        std::cerr << "Error: score parent '" << regionName << "' has "
                  << histogram->GetNdimensions() << " dimensions; expected exactly "
                  << expectedDimensions << (twoPtAxes ? " for W D1c." : " for Zll.")
                  << std::endl;
        return -1;
    }
    SparseAxisRangeGuard rangeGuard(histogram);
    const int highFirst = exactScoreEdgeBin(histogram->GetAxis(scoreAxisIndex), threshold);
    if (highFirst < 0) return -1;
    TAxis* statusAxis = histogram->GetAxis(statusAxisIndex);
    const int validBin = statusAxis->FindFixBin(0.0);
    if (validBin < 1 || validBin > statusAxis->GetNbins() ||
        std::abs(statusAxis->GetBinCenter(validBin)) > 1e-7) {
        std::cerr << "Error: score status axis has no exact status-0 bin." << std::endl;
        return -1;
    }
    const auto firstPtBins = axisBinsForEdges(histogram->GetAxis(1), ptValues, includeOverflow);
    const auto secondPtBins = twoPtAxes
        ? axisBinsForEdges(histogram->GetAxis(2), ptValues, includeOverflow)
        : std::vector<std::pair<int, int>>{{0, 0}};
    int written = 0;
    for (std::size_t first = 0; first + 1 < ptValues.size(); ++first) {
        if (first >= firstPtBins.size()) break;
        const std::size_t secondCount = twoPtAxes ? ptValues.size() - 1 : 1;
        for (std::size_t second = 0; second < secondCount; ++second) {
            if (second >= secondPtBins.size()) break;
            histogram->GetAxis(1)->SetRange(firstPtBins[first].first, firstPtBins[first].second);
            if (twoPtAxes) histogram->GetAxis(2)->SetRange(secondPtBins[second].first, secondPtBins[second].second);

            histogram->GetAxis(scoreAxisIndex)->SetRange(0, histogram->GetAxis(scoreAxisIndex)->GetNbins() + 1);
            histogram->GetAxis(statusAxisIndex)->SetRange(0, statusAxis->GetNbins() + 1);
            auto parent = projectSparseObservable(histogram);
            histogram->GetAxis(statusAxisIndex)->SetRange(validBin, validBin);
            histogram->GetAxis(scoreAxisIndex)->SetRange(0, highFirst - 1);
            auto low = projectSparseObservable(histogram);
            histogram->GetAxis(scoreAxisIndex)->SetRange(highFirst, histogram->GetAxis(scoreAxisIndex)->GetNbins() + 1);
            auto high = projectSparseObservable(histogram);

            histogram->GetAxis(scoreAxisIndex)->SetRange(0, histogram->GetAxis(scoreAxisIndex)->GetNbins() + 1);
            std::unique_ptr<TH1D> invalid;
            if (validBin > 1) {
                histogram->GetAxis(statusAxisIndex)->SetRange(0, validBin - 1);
                invalid = projectSparseObservable(histogram);
            }
            histogram->GetAxis(statusAxisIndex)->SetRange(validBin + 1, statusAxis->GetNbins() + 1);
            auto invalidHigh = projectSparseObservable(histogram);
            if (!invalid) invalid = std::move(invalidHigh);
            else addProjection(*invalid, std::move(invalidHigh));
            if (!parent || !low || !high || !invalid) return -1;

            std::string ptSuffix;
            if (twoPtAxes) {
                ptSuffix = "_ptW1_" + ptLabel(ptValues[first], ptValues[first + 1],
                    includeOverflowForEdgeBin(histogram->GetAxis(1), ptValues, first, includeOverflow))
                    + "_ptW2_" + ptLabel(ptValues[second], ptValues[second + 1],
                    includeOverflowForEdgeBin(histogram->GetAxis(2), ptValues, second, includeOverflow));
            } else {
                ptSuffix = "_pt" + ptLabel(ptValues[first], ptValues[first + 1],
                    includeOverflowForEdgeBin(histogram->GetAxis(1), ptValues, first, includeOverflow));
            }
            const std::string context = regionName + ptSuffix;
            if (!exactProjectionClosure(*parent, *low, *high, *invalid, context)) return -1;
            for (auto* item : {low.get(), high.get(), invalid.get()}) {
                if (item->GetSumw2N() <= 0) {
                    bool exactlyEmpty = item->GetEntries() == 0;
                    for (int bin = 0; bin <= item->GetNbinsX() + 1; ++bin) {
                        exactlyEmpty = exactlyEmpty
                            && item->GetBinContent(bin) == 0.0
                            && item->GetBinError(bin) == 0.0;
                    }
                    if (!exactlyEmpty) {
                        std::cerr << "Error: non-empty score child has no Sumw2 storage: "
                                  << context << std::endl;
                        return -1;
                    }
                    // ROOT omits Sumw2 for exactly empty sparse projections.
                    // The explicit all-zero array preserves their exact error.
                    item->Sumw2();
                }
                item->SetTitle("");
            }
            const std::array<std::pair<const char*, std::unique_ptr<TH1D>*>, 3> outputs = {{
                {"low", &low}, {"high", &high}, {"invalid", &invalid}
            }};
            for (const auto& [category, output] : outputs) {
                const auto separator = splitName.find('_');
                const std::string categoryToken = separator == std::string::npos
                    ? splitName + "_" + category
                    : splitName.substr(0, separator) + "_" + category + splitName.substr(separator);
                const std::string name = observableName + ptSuffix + "_" + categoryToken + "_" + regionName;
                (*output)->SetName(name.c_str()); (*output)->SetTitle(name.c_str());
                writer.write(regionName, std::move(*output)); ++written;
            }
        }
    }
    return written;
}

} // namespace
int Postprocess::splitByPt(
    const std::string& inputFileName,
    const std::string& baseNameMultiDHistogram,
    const VecFloat& ptValues,
    bool writeToNewFile
) {
    std::cout << "Processing file " << inputFileName << std::endl;
    if (ptValues.size() < 2) {
        std::cerr << "Error: splitByPt needs at least two pT edges." << std::endl;
        return -1;
    }

    try {
        AddDirectoryGuard addDirectoryGuard;
        const std::string absolutePath = PostprocessPaths::appendPath(
            PostprocessPaths::appendPath(m_inputFilesPath, m_inputSubdir),
            inputFileName
        );
        std::unique_ptr<TFile> file(
            TFile::Open(absolutePath.c_str(), writeToNewFile ? "READ" : "UPDATE")
        );
        if (!file || file->IsZombie()) {
            throw std::runtime_error("Could not open input file '" + absolutePath + "'");
        }

        const auto locations = collectHistogramLocations(
            *file,
            m_systematicName,
            baseNameMultiDHistogram,
            true,
            "",
            m_projectionRegions
        );
        SplitOutputWriter writer(
            m_inputFilesPath,
            inputFileName,
            *file,
            writeToNewFile,
            m_outputSubdir
        );

        int parents = 0;
        for (const HistogramLocation& location : locations) {
            std::unique_ptr<TObject> object = readOwnedObject(
                *file, m_systematicName, location
            );
            TH3* threeDHistogram = dynamic_cast<TH3*>(object.get());
            TH2* twoDHistogram = threeDHistogram
                ? nullptr
                : dynamic_cast<TH2*>(object.get());

            if (twoDHistogram) {
                if (!axisHasFiveGeVBins(twoDHistogram->GetYaxis())) {
                    throw std::runtime_error(
                        "Histogram '" + location.name +
                        "' does not have 5 GeV y-axis bins"
                    );
                }
                ++parents;
                projectPt2DStreaming(
                    twoDHistogram,
                    inputFileName,
                    location.region,
                    location.name,
                    "jet_bLep_SV_mass",
                    ptValues,
                    writer,
                    m_includeFinalPtOverflow
                );
                continue;
            }

            if (threeDHistogram) {
                if (!axisHasFiveGeVBins(threeDHistogram->GetYaxis()) ||
                    !axisHasFiveGeVBins(threeDHistogram->GetZaxis())) {
                    throw std::runtime_error(
                        "Histogram '" + location.name +
                        "' does not have 5 GeV y/z-axis bins"
                    );
                }
                ++parents;
                projectTwoPt3DStreaming(
                    threeDHistogram,
                    inputFileName,
                    location.region,
                    location.name,
                    "jet_bLep_SV_mass",
                    ptValues,
                    writer,
                    m_includeFinalPtOverflow
                );
                continue;
            }

            throw std::runtime_error(
                "Required histogram '" + location.region + "/" + location.name
                + "' is not TH2 or TH3"
            );
        }

        writer.flush();
        std::cout << "method=splitByPt parents=" << parents
                  << " projections_written=" << writer.written()
                  << std::endl;
        return writer.written();
    } catch (const std::exception& error) {
        std::cerr << "Error in splitByPt: " << error.what() << std::endl;
        return -1;
    }
}

int Postprocess::splitByPtZll(
    const std::string& inputFileName,
    const std::string& baseNameMultiDHistogram,
    const VecFloat& ptValues,
    bool writeToNewFile
) {
    std::cout << "Processing file " << inputFileName << std::endl;
    if (ptValues.size() < 2) {
        std::cerr << "Error: splitByPtZll needs at least two pT edges." << std::endl;
        return -1;
    }

    try {
        AddDirectoryGuard addDirectoryGuard;
        const std::string absolutePath = PostprocessPaths::appendPath(
            PostprocessPaths::appendPath(m_inputFilesPath, m_inputSubdir),
            inputFileName
        );
        std::unique_ptr<TFile> file(
            TFile::Open(absolutePath.c_str(), writeToNewFile ? "READ" : "UPDATE")
        );
        if (!file || file->IsZombie()) {
            throw std::runtime_error("Could not open input file '" + absolutePath + "'");
        }

        const auto locations = collectHistogramLocations(
            *file,
            m_systematicName,
            baseNameMultiDHistogram,
            true,
            "",
            m_projectionRegions
        );
        SplitOutputWriter writer(
            m_inputFilesPath,
            inputFileName,
            *file,
            writeToNewFile,
            m_outputSubdir
        );

        int parents = 0;
        for (const HistogramLocation& location : locations) {
            std::unique_ptr<TObject> object = readOwnedObject(
                *file, m_systematicName, location
            );
            TH2* histogram = dynamic_cast<TH2*>(object.get());
            if (!histogram || dynamic_cast<TH3*>(object.get())) {
                throw std::runtime_error(
                    "Required histogram '" + location.region + "/" + location.name
                    + "' is not exactly TH2"
                );
            }
            ++parents;
            projectPt2DStreaming(
                histogram,
                inputFileName,
                location.region,
                location.name,
                "jet1_SV_mass",
                ptValues,
                writer,
                m_includeFinalPtOverflow
            );
        }

        writer.flush();
        std::cout << "method=splitByPtZll parents=" << parents
                  << " projections_written=" << writer.written()
                  << std::endl;
        return writer.written();
    } catch (const std::exception& error) {
        std::cerr << "Error in splitByPtZll: " << error.what() << std::endl;
        return -1;
    }
}

void Postprocess::splitByTwoJetPt(
    const std::string& inputFileName,
    const std::string& baseNameMultiDHistogram,
    const std::string& outputHistogramBaseName,
    const VecFloat& ptValues,
    bool writeToNewFile
) {
    std::cout << "Processing file (W1/W2 pT split) "
              << inputFileName << std::endl;
    if (ptValues.size() < 2) {
        std::cerr << "Error: need at least two pT edges." << std::endl;
        return;
    }

    try {
        AddDirectoryGuard addDirectoryGuard;
        const std::string absolutePath = PostprocessPaths::appendPath(
            PostprocessPaths::appendPath(m_inputFilesPath, m_inputSubdir),
            inputFileName
        );
        std::unique_ptr<TFile> file(
            TFile::Open(absolutePath.c_str(), writeToNewFile ? "READ" : "UPDATE")
        );
        if (!file || file->IsZombie()) {
            throw std::runtime_error("Could not open input file '" + absolutePath + "'");
        }

        const auto locations = collectHistogramLocations(
            *file,
            m_systematicName,
            baseNameMultiDHistogram,
            false,
            "",
            m_projectionRegions
        );
        SplitOutputWriter writer(
            m_inputFilesPath,
            inputFileName,
            *file,
            writeToNewFile,
            m_outputSubdir
        );

        int parents = 0;
        for (const HistogramLocation& location : locations) {
            std::unique_ptr<TObject> object = readOwnedObject(
                *file, m_systematicName, location
            );
            TH3* histogram = dynamic_cast<TH3*>(object.get());
            if (!histogram) {
                std::cerr << "Warning: histogram " << location.name
                          << " is not TH3; skipping." << std::endl;
                continue;
            }
            ++parents;
            projectTwoPt3DStreaming(
                histogram,
                inputFileName,
                location.region,
                location.name,
                outputHistogramBaseName,
                ptValues,
                writer,
                m_includeFinalPtOverflow
            );
        }

        writer.flush();
        std::cout << "method=splitByTwoJetPt parents=" << parents
                  << " projections_written=" << writer.written()
                  << std::endl;
    } catch (const std::exception& error) {
        std::cerr << "Error in splitByTwoJetPt: " << error.what() << std::endl;
    }
}

int Postprocess::splitByPtEtaZll(
    const std::string& inputFileName,
    const std::string& baseNameMultiDHistogram,
    const VecFloat& ptValues,
    const VecFloat& etaValues,
    bool writeToNewFile
) {
    std::cout << "Processing file (pT x eta) " << inputFileName << std::endl;
    if (ptValues.size() < 2 || etaValues.size() < 2) {
        std::cerr << "Error: need at least two edges for pT and eta." << std::endl;
        return -1;
    }

    try {
        AddDirectoryGuard addDirectoryGuard;
        const std::string absolutePath = PostprocessPaths::appendPath(
            PostprocessPaths::appendPath(m_inputFilesPath, m_inputSubdir),
            inputFileName
        );
        std::unique_ptr<TFile> file(
            TFile::Open(absolutePath.c_str(), writeToNewFile ? "READ" : "UPDATE")
        );
        if (!file || file->IsZombie()) {
            throw std::runtime_error("Could not open input file '" + absolutePath + "'");
        }

        const auto locations = collectHistogramLocations(
            *file,
            m_systematicName,
            baseNameMultiDHistogram,
            false,
            "",
            m_projectionRegions
        );
        SplitOutputWriter writer(
            m_inputFilesPath,
            inputFileName,
            *file,
            writeToNewFile,
            m_outputSubdir
        );

        int parents = 0;
        for (const HistogramLocation& location : locations) {
            std::unique_ptr<TObject> object = readOwnedObject(
                *file, m_systematicName, location
            );
            TH3* histogram = dynamic_cast<TH3*>(object.get());
            if (!histogram) {
                throw std::runtime_error(
                    "Histogram '" + location.name + "' is not TH3"
                );
            }

            if (histogram->GetZaxis()->GetXmin() < -1e-9) {
                throw std::runtime_error(
                    "Histogram '" + location.name +
                    "' has signed eta; absolute eta is required"
                );
            }
            const std::string title = histogram->GetZaxis()->GetTitle();
            if (title.find('|') == std::string::npos &&
                title.find("abs") == std::string::npos &&
                title.find("Abs") == std::string::npos) {
                throw std::runtime_error(
                    "Histogram '" + location.name +
                    "' does not identify absolute eta on its z-axis"
                );
            }

            ++parents;
            projectPtEta3DStreaming(
                histogram,
                location.region,
                ptValues,
                etaValues,
                writer,
                m_includeFinalPtOverflow
            );
        }

        writer.flush();
        std::cout << "method=splitByPtEtaZll parents=" << parents
                  << " projections_written=" << writer.written()
                  << std::endl;
        return writer.written();
    } catch (const std::exception& error) {
        std::cerr << "Error in splitByPtEtaZll: " << error.what() << std::endl;
        return -1;
    }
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
) {
    std::cout << "Processing split templates in file "
              << inputFileName << std::endl;
    if (ptValues.size() < 2 || splitBins.empty()) {
        std::cerr << "Error: splitByPtAndVariable needs pT edges and split bins."
                  << std::endl;
        return -1;
    }

    try {
        AddDirectoryGuard addDirectoryGuard;
        const std::string absolutePath = PostprocessPaths::appendPath(
            PostprocessPaths::appendPath(m_inputFilesPath, m_inputSubdir),
            inputFileName
        );
        std::unique_ptr<TFile> file(
            TFile::Open(absolutePath.c_str(), writeToNewFile ? "READ" : "UPDATE")
        );
        if (!file || file->IsZombie()) {
            throw std::runtime_error("Could not open input file '" + absolutePath + "'");
        }

        const auto locations = collectHistogramLocations(
            *file,
            m_systematicName,
            baseNameMultiDHistogram,
            false,
            regionNameFilter
        );
        SplitOutputWriter writer(
            m_inputFilesPath,
            inputFileName,
            *file,
            writeToNewFile,
            m_outputSubdir
        );

        int parents = 0;
        for (const HistogramLocation& location : locations) {
            std::unique_ptr<TObject> object = readOwnedObject(
                *file, m_systematicName, location
            );
            TH3* histogram = dynamic_cast<TH3*>(object.get());
            if (!histogram) {
                std::cerr << "Warning: histogram " << location.name
                          << " is not TH3; skipping." << std::endl;
                continue;
            }
            ++parents;
            projectPtAndVariable3DStreaming(
                histogram,
                location.region,
                ptValues,
                splitBins,
                splitName,
                observableName,
                writer,
                m_includeFinalPtOverflow
            );
        }

        writer.flush();
        std::cout << "method=splitByPtAndVariable parents=" << parents
                  << " projections_written=" << writer.written()
                  << std::endl;
        return writer.written();
    } catch (const std::exception& error) {
        std::cerr << "Error in splitByPtAndVariable: "
                  << error.what() << std::endl;
        return -1;
    }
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
) {
    std::cout << "Processing ND split templates in file "
              << inputFileName << std::endl;
    if (ptValues.size() < 2 || splitBins.empty()) {
        std::cerr << "Error: splitByTwoJetPtAndVariableND needs pT edges and split bins."
                  << std::endl;
        return -1;
    }

    try {
        AddDirectoryGuard addDirectoryGuard;
        const std::string absolutePath = PostprocessPaths::appendPath(
            PostprocessPaths::appendPath(m_inputFilesPath, m_inputSubdir),
            inputFileName
        );
        std::unique_ptr<TFile> file(
            TFile::Open(absolutePath.c_str(), writeToNewFile ? "READ" : "UPDATE")
        );
        if (!file || file->IsZombie()) {
            throw std::runtime_error("Could not open input file '" + absolutePath + "'");
        }

        const auto locations = collectHistogramLocations(
            *file,
            m_systematicName,
            baseNameMultiDHistogram,
            false,
            regionNameFilter
        );
        SplitOutputWriter writer(
            m_inputFilesPath,
            inputFileName,
            *file,
            writeToNewFile,
            m_outputSubdir
        );

        int parents = 0;
        for (const HistogramLocation& location : locations) {
            std::unique_ptr<TObject> object = readOwnedObject(
                *file, m_systematicName, location
            );
            THnSparseD* histogram = dynamic_cast<THnSparseD*>(object.get());
            if (!histogram) {
                std::cerr << "Warning: histogram " << location.name
                          << " is not THnSparseD; skipping." << std::endl;
                continue;
            }
            if (histogram->GetNdimensions() < 4) {
                std::cerr << "Warning: histogram " << location.name
                          << " has fewer than four dimensions; skipping."
                          << std::endl;
                continue;
            }
            ++parents;
            projectTwoPtAndVariableNDStreaming(
                histogram,
                location.region,
                ptValues,
                splitBins,
                splitName,
                observableName,
                writer,
                m_includeFinalPtOverflow
            );
        }

        writer.flush();
        std::cout << "method=splitByTwoJetPtAndVariableND parents=" << parents
                  << " projections_written=" << writer.written()
                  << std::endl;
        return writer.written();
    } catch (const std::exception& error) {
        std::cerr << "Error in splitByTwoJetPtAndVariableND: "
                  << error.what() << std::endl;
        return -1;
    }
}

namespace {
int splitByScoreValidityNDImpl(
    const std::string& inputFilesPath,
    const std::string& inputSubdir,
    const std::string& outputSubdir,
    const std::string& systematicName,
    bool includeFinalPtOverflow,
    const std::string& inputFileName,
    const std::string& baseNameMultiDHistogram,
    const VecFloat& ptValues,
    float threshold,
    const std::string& splitName,
    const std::string& observableName,
    bool writeToNewFile,
    const std::string& regionNameFilter,
    bool twoPtAxes
) {
    try {
        AddDirectoryGuard addDirectoryGuard;
        const std::string absolutePath = PostprocessPaths::appendPath(
            PostprocessPaths::appendPath(inputFilesPath, inputSubdir), inputFileName
        );
        std::unique_ptr<TFile> file(TFile::Open(absolutePath.c_str(), writeToNewFile ? "READ" : "UPDATE"));
        if (!file || file->IsZombie()) throw std::runtime_error("Could not open input file '" + absolutePath + "'");
        const auto locations = collectHistogramLocations(*file, systematicName, baseNameMultiDHistogram, false, regionNameFilter);
        if (locations.empty()) {
            throw std::runtime_error(
                "No score parent named '" + baseNameMultiDHistogram
                + "' matched region filter '" + regionNameFilter + "'"
            );
        }
        SplitOutputWriter writer(inputFilesPath, inputFileName, *file, writeToNewFile, outputSubdir);
        int parents = 0;
        for (const HistogramLocation& location : locations) {
            std::unique_ptr<TObject> object = readOwnedObject(*file, systematicName, location);
            auto* histogram = dynamic_cast<THnSparseD*>(object.get());
            if (!histogram) {
                throw std::runtime_error(
                    "Score parent '" + location.region + "/" + location.name
                    + "' is not a THnSparseD"
                );
            }
            ++parents;
            const int count = writeScoreValidityProjections(histogram, location.region, ptValues, threshold,
                splitName, observableName, writer, includeFinalPtOverflow, twoPtAxes);
            if (count < 0) return -1;
        }
        writer.flush();
        std::cout << "method=splitByScoreValidityND parents=" << parents
                  << " projections_written=" << writer.written() << std::endl;
        return writer.written();
    } catch (const std::exception& error) {
        std::cerr << "Error in splitByScoreValidityND: " << error.what() << std::endl;
        return -1;
    }
}
} // namespace

int Postprocess::splitByTwoJetPtAndScoreValidityND(
    const std::string& inputFileName, const std::string& baseNameMultiDHistogram,
    const VecFloat& ptValues, float threshold, const std::string& splitName,
    const std::string& observableName, bool writeToNewFile, const std::string& regionNameFilter
) {
    return splitByScoreValidityNDImpl(m_inputFilesPath, m_inputSubdir, m_outputSubdir,
        m_systematicName, m_includeFinalPtOverflow, inputFileName, baseNameMultiDHistogram, ptValues,
        threshold, splitName, observableName, writeToNewFile, regionNameFilter, true);
}

int Postprocess::splitByPtAndScoreValidityND(
    const std::string& inputFileName, const std::string& baseNameMultiDHistogram,
    const VecFloat& ptValues, float threshold, const std::string& splitName,
    const std::string& observableName, bool writeToNewFile, const std::string& regionNameFilter
) {
    return splitByScoreValidityNDImpl(m_inputFilesPath, m_inputSubdir, m_outputSubdir,
        m_systematicName, m_includeFinalPtOverflow, inputFileName, baseNameMultiDHistogram, ptValues,
        threshold, splitName, observableName, writeToNewFile, regionNameFilter, false);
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
