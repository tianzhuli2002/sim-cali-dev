// ROOT ACLiC umbrella for the postprocessing implementation.
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "TCanvas.h"
#include "TColor.h"
#include "TFile.h"
#include "TGraphAsymmErrors.h"
#include "TH1.h"
#include "TH2.h"
#include "TH3.h"
#include "THnSparse.h"
#include "TKey.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TPad.h"
#include "TString.h"
#include "TStyle.h"
#include "TSystem.h"

#include "Postprocessing.h"
#include "PostprocessingPaths.h"

bool DEBUG_MODE = false;

Postprocess::Postprocess(
    const std::string& outputPath,
    const std::string& inputSubdir,
    const std::string& outputSubdir
) :
    m_inputFilesPath(outputPath),
    m_inputSubdir(PostprocessPaths::stripSlashes(inputSubdir)),
    m_outputSubdir(PostprocessPaths::stripSlashes(outputSubdir))
{}
Postprocess::~Postprocess() {}

void Postprocess::setProjectionSystematic(const std::string& systematic) {
    if (systematic.empty() || systematic.find('/') != std::string::npos) {
        throw std::invalid_argument(
            "Projection systematic must be one non-empty ROOT directory name"
        );
    }
    m_systematicName = systematic + "/";
}

#include "PostprocessingSplit.cpp"
#include "PostprocessingPlotUtils.cpp"
#include "PostprocessingPlots.cpp"
#include "PostprocessingFlavourFractions.cpp"

int Postprocessing() {
    return 0;
}
