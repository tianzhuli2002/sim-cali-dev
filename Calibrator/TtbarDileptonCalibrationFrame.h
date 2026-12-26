#pragma once

#include "Calibrator/Calibrator.h"

#include <memory>

// tt dilepton b probes: exactly two tight leptons and two jets; probe 1 (2) is the leading (second) jet when the
// other jet passes the GN2v01 77 % WP.
class TtbarDileptonCalibrationFrame : public ChannelFrame {
public:

  explicit TtbarDileptonCalibrationFrame(Calibrator* calibratorPtr) : ChannelFrame(calibratorPtr) {}

  virtual ~TtbarDileptonCalibrationFrame() = default;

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
