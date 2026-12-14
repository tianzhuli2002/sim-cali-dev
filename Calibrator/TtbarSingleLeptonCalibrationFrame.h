#pragma once

#include "Calibrator/Calibrator.h"

#include <memory>

class TtbarSingleLeptonCalibrationFrame : public ChannelFrame {
public:

  explicit TtbarSingleLeptonCalibrationFrame(Calibrator* calibratorPtr) : ChannelFrame(calibratorPtr) {}

  virtual ~TtbarSingleLeptonCalibrationFrame() = default;

  virtual ROOT::RDF::RNode defineVariables(ROOT::RDF::RNode mainNode,
                                           const std::shared_ptr<Sample>& sample,
                                           const UniqueSampleID& id);
  
  virtual ROOT::RDF::RNode defineVariablesNtuple(ROOT::RDF::RNode mainNode,
                                                 const std::shared_ptr<Sample>& sample,
                                                 const UniqueSampleID& id);

  virtual ROOT::RDF::RNode defineVariablesTruth(ROOT::RDF::RNode node,
                                                const std::string& truth,
                                                const std::shared_ptr<Sample>& sample,
                                                const UniqueSampleID& sampleID);
                                                                                  

};

// Backward-compatible alias for older configs that still request "MyFrame".
using MyFrame = TtbarSingleLeptonCalibrationFrame;

