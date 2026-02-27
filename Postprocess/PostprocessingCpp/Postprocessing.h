#pragma once

// This file contains the class that serves as the main entry point for the postprocessing of the analysis results.
#include<string>
#include<vector>

using VecStr = std::vector<std::string>;
using VecFloat = std::vector<float>;
using VecInt = std::vector<int>;
bool DEBUG_MODE = false;

class Postprocess {
    public:
    Postprocess(std::string& outputPath) : m_inputFilesPath(outputPath) {};
    ~Postprocess() {};

    // Methods to do postprocessing
    void Draw(const std::string& inputFile, const std::string& histogramName);
    void calculateFlavourFractions(const std::string& inputFile,const std::string& channelName,VecStr& jetNames);
    void calculateFlavourFractionsZll(const std::string& inputFile,const std::string& channelName,VecStr& jetNames);
    void flavourFractionNominalComparison(VecStr& jetNames);
    void splitByPt(const std::string& inputFileName, const std::string& baseNameMultiDHistogram ,const VecFloat& ptValues, bool writeToNewFile = true);
    void splitByPtZll(const std::string& inputFileName, const std::string& baseNameMultiDHistogram ,const VecFloat& ptValues, bool writeToNewFile = true);
    void produceSVMassPerFlavourPlots(const std::string& inputFileName);
    void produceSVMassPerFlavourPlotsZll(const std::string& inputFileName, bool drawRatio = false);
    void produceSVMassPerFlavourSuperPlot(const std::string& inputFileName);

    private:
    std::string m_inputFilesPath;
    std::string m_systematicName = "NOSYS/";
};