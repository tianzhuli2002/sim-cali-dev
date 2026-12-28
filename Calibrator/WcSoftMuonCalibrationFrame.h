#pragma once

#include "Calibrator/Calibrator.h"

#include <memory>

// W+c population: exactly one tight lepton and a tight soft muon with pT > 6 GeV inside a jet (dR < 0.4). The jet of
// the leading such soft muon is the probe; Wc_sign is +1 (-1) for opposite (same) charges of lepton and soft muon.
class WcSoftMuonCalibrationFrame : public ChannelFrame {
public:

  explicit WcSoftMuonCalibrationFrame(Calibrator* calibratorPtr) : ChannelFrame(calibratorPtr) {}

  virtual ~WcSoftMuonCalibrationFrame() = default;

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
