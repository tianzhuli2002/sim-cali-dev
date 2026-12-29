#pragma once

#include "Calibrator/Calibrator.h"

#include <memory>
#include <string>
#include <utility>

// W+c population: exactly one tight lepton and a tight soft muon with pT > 6 GeV inside a jet (dR < 0.4). The jet of
// the leading such soft muon is the probe; Wc_sign is +1 (-1) for opposite (same) charges of lepton and soft muon.
// Data also need the Z veto event list (custom option wc_z_veto_file).
class WcSoftMuonCalibrationFrame : public ChannelFrame {
public:

  WcSoftMuonCalibrationFrame(Calibrator* calibratorPtr, std::string zVetoFile)
      : ChannelFrame(calibratorPtr), m_zVetoFile(std::move(zVetoFile)) {}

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

private:

  std::string m_zVetoFile;

};
