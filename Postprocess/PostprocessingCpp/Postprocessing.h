#pragma once

// This file contains the class that serves as the main entry point for the postprocessing of the analysis results.
#include<string>
#include<vector>

using VecStr = std::vector<std::string>;
using VecFloat = std::vector<float>;
using VecInt = std::vector<int>;
extern bool DEBUG_MODE;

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

class Postprocess {
    public:
    Postprocess(std::string& outputPath);
    ~Postprocess();

    // Methods to do postprocessing
    void Draw(const std::string& inputFile, const std::string& histogramName);
    void calculateFlavourFractions(const std::string& inputFile,const std::string& channelName,VecStr& jetNames);
    void calculateFlavourFractionsZll(const std::string& inputFile,const std::string& channelName,VecStr& jetNames);
    void flavourFractionNominalComparison(VecStr& jetNames);
    void splitByPt(const std::string& inputFileName, const std::string& baseNameMultiDHistogram ,const VecFloat& ptValues, bool writeToNewFile = true);
    void splitByTwoJetPt(const std::string& inputFileName, const std::string& baseNameMultiDHistogram, const std::string& outputHistogramBaseName, const VecFloat& ptValues, bool writeToNewFile = true);
    void splitByPtZll(const std::string& inputFileName, const std::string& baseNameMultiDHistogram ,const VecFloat& ptValues, bool writeToNewFile = true);
    void splitByPtEtaZll(const std::string& inputFileName, const std::string& baseNameMultiDHistogram, const VecFloat& ptValues, const VecFloat& etaValues, bool writeToNewFile = true);
    void splitByPtSmth(const std::string& inputFileName, const std::string& baseNameMultiDHistogram ,const VecFloat& ptValues, const VecFloat& smthValues, const std::string& smthName, bool writeToNewFile = true);
    void splitByPtAndVariable(
        const std::string& inputFileName,
        const std::string& baseNameMultiDHistogram,
        const VecFloat& ptValues,
        const std::vector<SplitBin>& splitBins,
        const std::string& splitName,
        const std::string& observableName,
        bool writeToNewFile = true,
        const std::string& regionNameFilter = ""
    );
    void splitByTwoJetPtAndVariableND(
        const std::string& inputFileName,
        const std::string& baseNameMultiDHistogram,
        const VecFloat& ptValues,
        const std::vector<SplitBin>& splitBins,
        const std::string& splitName,
        const std::string& observableName,
        bool writeToNewFile = true,
        const std::string& regionNameFilter = ""
    );
    void produceSVMassPerFlavourPlots(const std::string& inputFileName);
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
    std::string m_systematicName = "NOSYS/";

};
