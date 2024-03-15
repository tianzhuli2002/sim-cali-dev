// This file contains the class that serves as the main entry point for the postprocessing of the analysis results.

class Postprocess {
    public:
    Postprocess(std::string& extResultsDirectory) : m_externalResultsDirectory(extResultsDirectory) {
        m_outputFile = new TFile("output.root", "RECREATE");
    };
    ~Postprocess() {m_outputFile->Close();};

    // Methods to do postprocessing
    void Draw(const std::string& inputFile, const std::string& histogramName);
    void calculateFlavourFractions(const std::string& inputFile,const std::string& channelName,const std::vector<std::string>& jetNames);

    private:
    std::string m_externalResultsDirectory;
    std::string m_internalResultsDirectory = "NOSYS/";
    TFile* m_outputFile;
};