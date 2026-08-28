#pragma once

// This file contains the class that serves as the main entry point for the postprocessing of the analysis results.
#include<map>
#include<string>
#include<vector>

using VecStr = std::vector<std::string>;
using VecFloat = std::vector<float>;
using VecInt = std::vector<int>;
extern bool DEBUG_MODE;
class TH1;

struct SplitBin {
    float low;
    float high;
    std::string label;
    bool includeOverflow = false;
};

struct ProjectionSpec {
    std::string inputHistBase;
    std::string observableName;
    VecFloat ptEdges;
    std::vector<SplitBin> splitBins;
    std::string splitName;
    std::string regionNameFilter = "";
};

namespace PlotUtils {

struct FlavourScheme {
    std::vector<std::string> flavours;
    std::string reference;
    std::map<std::string, int> colours;
    std::map<std::string, int> lineStyles;
    std::map<std::string, std::string> labels;
};

enum class HistogramPathMode {
    RegionVariableSuffix,
    ExplicitHistBaseSuffix
};

struct HistogramPathSpec {
    std::string regionBase;
    std::string variableName;
    std::string histBase = "";
    HistogramPathMode mode = HistogramPathMode::RegionVariableSuffix;
};

struct RegionPlotRequest {
    std::string inputFile;
    HistogramPathSpec pathSpec;

    std::string xAxisTitle;
    std::string outputName;

    FlavourScheme flavourScheme;

    int rebinFactor = 1;
    double ratioYMin = 0.5;
    double ratioYMax = 1.5;

    std::vector<double> customBins = {};

    bool logY = true;
    bool densityNormalise = true;
    bool widthNormaliseBeforeArea = false;
    bool drawRatio = true;

    std::string yAxisTitle = "Density";
    std::string ratioYAxisTitle = "";
    std::string defaultOutputSubdir = "plots";

    double topMinimum = 1e-5;
    double topMaximumScale = 10.0;

    bool setVisibleXRange = false;
    double xMin = 0.0;
    double xMax = 0.0;

    bool ratioGridY = false;
    bool zllRatioMarkers = false;
    bool threeColumnLegend = false;
};

}  // namespace PlotUtils

using RegionPlotRequest = PlotUtils::RegionPlotRequest;

class Postprocess {
    public:
    explicit Postprocess(
        const std::string& outputPath,
        const std::string& inputSubdir = "all",
        const std::string& outputSubdir = "splitByPt"
    );
    ~Postprocess();

    // Compiled validation helpers used by the Python transaction layer.  Keep
    // the cell loops in C++: production TH2/TH3 outputs contain millions of
    // cells and PyROOT iteration is prohibitively slow and memory hungry.
    static double histogramSumw2(const TH1* histogram);
    static int firstNonFiniteCell(const TH1* histogram);
    static std::vector<double> histogramRangeStats(
        const TH1* histogram, int firstYBin, int lastYBin
    );
    void setIncludeFinalPtOverflow(bool enabled) {
        m_includeFinalPtOverflow = enabled;
    }
    void setProjectionRegions(const VecStr& regions) {
        m_projectionRegions = regions;
    }
    void setProjectionSystematic(const std::string& systematic);

    // Methods to do postprocessing
    void Draw(const std::string& inputFile, const std::string& histogramName);
    bool calculateTtbarCategoryFlavourFractions(
        const std::string& inputFile, const std::string& channelName
    );
    void calculateFlavourFractionsZll(const std::string& inputFile,const std::string& channelName,VecStr& jetNames);
    int splitByPt(const std::string& inputFileName, const std::string& baseNameMultiDHistogram ,const VecFloat& ptValues, bool writeToNewFile = true);
    void splitByTwoJetPt(const std::string& inputFileName, const std::string& baseNameMultiDHistogram, const std::string& outputHistogramBaseName, const VecFloat& ptValues, bool writeToNewFile = true);
    int splitByPtZll(const std::string& inputFileName, const std::string& baseNameMultiDHistogram ,const VecFloat& ptValues, bool writeToNewFile = true);
    int splitByPtEtaZll(const std::string& inputFileName, const std::string& baseNameMultiDHistogram, const VecFloat& ptValues, const VecFloat& etaValues, bool writeToNewFile = true);
    void splitByPtSmth(const std::string& inputFileName, const std::string& baseNameMultiDHistogram ,const VecFloat& ptValues, const VecFloat& smthValues, const std::string& smthName, bool writeToNewFile = true);
    int splitByPtAndVariable(
        const std::string& inputFileName,
        const std::string& baseNameMultiDHistogram,
        const VecFloat& ptValues,
        const std::vector<SplitBin>& splitBins,
        const std::string& splitName,
        const std::string& observableName,
        bool writeToNewFile = true,
        const std::string& regionNameFilter = ""
    );
    int splitByTwoJetPtAndVariableND(
        const std::string& inputFileName,
        const std::string& baseNameMultiDHistogram,
        const VecFloat& ptValues,
        const std::vector<SplitBin>& splitBins,
        const std::string& splitName,
        const std::string& observableName,
        bool writeToNewFile = true,
        const std::string& regionNameFilter = ""
    );
    int splitByTwoJetPtAndScoreValidityND(
        const std::string& inputFileName,
        const std::string& baseNameMultiDHistogram,
        const VecFloat& ptValues,
        float threshold,
        const std::string& splitName,
        const std::string& observableName,
        bool writeToNewFile = true,
        const std::string& regionNameFilter = ""
    );
    int splitByPtAndScoreValidityND(
        const std::string& inputFileName,
        const std::string& baseNameMultiDHistogram,
        const VecFloat& ptValues,
        float threshold,
        const std::string& splitName,
        const std::string& observableName,
        bool writeToNewFile = true,
        const std::string& regionNameFilter = ""
    );
    void produceSVMassPerFlavourPlots(const std::string& inputFileName);
    void producePerFlavourPlot(const RegionPlotRequest& request);
    void producePerFlavourPlotsZll(
    const std::string& inputFileName,
    const std::string& histBase,
    const std::string& xAxisTitle,
    const std::string& outputName,
    int rebinFactor = 1,              // Optional: merge N bins into 1
    double ratioYMin = 0.5,           // Optional: ratio panel y-min
    double ratioYMax = 1.5            // Optional: ratio panel y-max
);
    void producePerFlavourPlots(
    const std::string& inputFileName,
    const std::string& regionName,
    const std::string& variableName,
    const std::string& xAxisTitle,
    const std::string& outputName,
    int rebinFactor = 1,
    double ratioYMin = 0.5,
    double ratioYMax = 1.5,
    const std::vector<double>& customBins = {},
    const std::vector<std::string>& customFlavours = {},
    const std::string& customReferenceFlavour = ""
);
    void producePerFlavourPlotsImprovedMuon(
    const std::string& inputFileName,
    const std::string& regionName,
    const std::string& variableName,
    const std::string& xAxisTitle,
    const std::string& outputName,
    int rebinFactor = 1,
    double ratioYMin = 0.5,
    double ratioYMax = 1.5,
    const std::vector<double>& customBins = {}
);
    void producePerFlavourPlots3x3Grid(
    const std::string& inputFileName,
    const std::string& regionName,
    const std::string& variableName,
    const std::string& xAxisTitle,
    const std::string& outputName,
    int rebinFactor = 1,
    const std::vector<double>& customBins = {}
);
    void calculatePerFlavourSeparationMetrics(
    const std::string& inputFileName,
    const std::string& regionName,
    const std::string& variableName,
    int rebinFactor = 1,
    const std::vector<double>& customBins = {},
    const std::string& metricsOutputFile = ""
);
    void produceSVMassPerFlavourPlotsZll(
    const std::string& inputFileName,
    bool drawRatio = true,
    int rebinFactor = 1,              // Optional: merge N bins into 1
    double ratioYMin = 0.0,           // Optional: ratio panel y-min (default wider for SV mass)
    double ratioYMax = 4.0            // Optional: ratio panel y-max
);
void compareFlavourFractions(const std::string& inputFile1, 
                             const std::string& inputDir1,  // NEW
                             const std::string& inputFile2,
                             const std::string& inputDir2,  // NEW
                             const std::string& channelName,
                             const std::string& outputName,
                             std::vector<std::string>& jetNames,
                             const std::string& label1 = "Nominal",
                             const std::string& label2 = "Alternative");

void produceMSVRatioPlots(const std::string& inputFile1,
                          const std::string& inputDir1,
                          const std::string& inputFile2,
                          const std::string& inputDir2,
                          const std::string& channelName,
                          const std::string& jetName,
                          const std::string& outputBaseName,
                          const std::string& flavor = "all",
                          bool drawLogY = true,
                          bool drawRatioPanel = true,
                          const std::string& label1 = "",  // Optional: auto-generated if empty
                          const std::string& label2 = "",
                        bool loopOverRegions = false); // Optional: auto-generated if empty

    void produceSVMassPerFlavourSuperPlot(const std::string& inputFileName);

    private:
    std::string m_inputFilesPath;
    std::string m_inputSubdir;
    std::string m_outputSubdir;
    std::string m_systematicName = "NOSYS/";
    bool m_includeFinalPtOverflow = false;
    VecStr m_projectionRegions;

};
