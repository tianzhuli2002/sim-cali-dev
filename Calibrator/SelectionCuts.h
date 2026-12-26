#pragma once

#include <cstddef>
#include <vector>

// the transverse mass (CommonVariables::transverseMass) is in GeV.
namespace CommonCuts {
    // Whether the jet at `index` passes `algorithm` (a per-jet selection flag); false for an invalid index.
    bool selectedByAlgorithmFromIndexStoredInColumn(const std::vector<char>& algorithm, int index);
    bool greaterThan(const std::vector<float>& vec, std::size_t index, float value);

    // Truth flavour (HadronConeExclTruthLabelID): 0 light, 4 charm, 5 bottom.
    bool lFlavour(int jetFlavour);
    bool cFlavour(int jetFlavour);
    bool bFlavour(int jetFlavour);

    bool met(float met);                                    // MET > 30 GeV
    bool transverseMass(const std::vector<float>& transverseMassVec,
                        const std::vector<std::size_t>& ptIndex);   // leading lepton mT(W) > 40 GeV
    bool hyperScore(float score);                           // valid HyPER reconstruction
}

namespace ElectronSelection {
    // Single-electron triggers: the OR of the six chains of the campaign's list.
    bool triggers(const bool& T1_2022, const bool& T2_2022, const bool& T3_2022,
                  const bool& T1_2018, const bool& T2_2018, const bool& T3_2018);
    bool triggers2024(const bool& e26_lhtight_ivarloose_L1eEM26M, const bool& e60_lhmedium_L1eEM26M,
                      const bool& e140_lhloose_L1eEM26M, const bool& e26_lhtight_nod0_ivarloose,
                      const bool& e60_lhmedium_nod0, const bool& e140_lhloose_nod0);
    // e+jets ntuple flag, exactly one tight electron, 4 or 5 jets, trigger and trigger match.
    bool basic(const char& nTupleFlag, int numberOfElectrons, int numberOfJets, bool triggered, bool triggerMatched);
    bool electronPt(const std::vector<float>& ptVec, const std::vector<std::size_t>& ptIndex);  // > 30 GeV
}

// tt dilepton: exactly two opposite-charge tight leptons (pT > 25 GeV, leading > 27 GeV) and two good jets.
namespace DileptonSelection {
    // Two tight leptons, two good jets, a trigger of either single-lepton list and the trigger match.
    bool basic(int numberOfElectrons, int numberOfMuons, int numberOfJets, bool electronTriggered,
               bool muonTriggered, bool triggerMatched);
    // Opposite charge, leading pT > 27 GeV, m_ll > 15 GeV; same flavour also |m_ll - 91.2| > 15 GeV and MET > 40 GeV.
    bool kinematics(int numberOfElectrons, int numberOfMuons, float chargeProduct, float leadingPt, float mll,
                    float met);   // leadingPt and met in MeV, mll in GeV
}

namespace MuonSelection {
    // Single-muon triggers: the OR of the four chains of the campaign's list.
    bool triggers(const bool& T1_2022, const bool& T2_2022, const bool& T1_2018, const bool& T2_2018);
    bool triggers2024(const bool& mu24_ivarmedium_L1MU14FCH, const bool& mu50_L1MU14FCH,
                      const bool& mu26_ivarmedium, const bool& mu50);
    // mu+jets ntuple flag, exactly one tight muon, 4 or 5 jets, trigger and trigger match.
    bool basic(const char& nTupleFlag, int numberOfMuons, int numberOfJets, bool triggered, bool triggerMatched);
    bool muonPt(const std::vector<float>& ptVec, const std::vector<std::size_t>& ptIndex);      // > 30 GeV

    // Fixed-WP tags of the two reconstructed W jets (jet indices; an invalid index is untagged).
    bool bothLightJetsTagged(const std::vector<char>& algorithm, int indexJet1, int indexJet2);
    bool exactlyOneLightJetTagged(const std::vector<char>& algorithm, int indexJet1, int indexJet2);
    bool lightJetTagged(const std::vector<char>& algorithm, int indexJet);
    bool noLightJetsTagged(const std::vector<char>& algorithm, int indexJet1, int indexJet2);

    // Ordered truth-flavour pair of the two W jets (W1, W2).
    bool llFlavour(int jetFlavour1, int jetFlavour2);
    bool lcFlavour(int jetFlavour1, int jetFlavour2);
    bool lbFlavour(int jetFlavour1, int jetFlavour2);
    bool blFlavour(int jetFlavour1, int jetFlavour2);
    bool clFlavour(int jetFlavour1, int jetFlavour2);
    bool cbFlavour(int jetFlavour1, int jetFlavour2);
    bool bcFlavour(int jetFlavour1, int jetFlavour2);
    bool ccFlavour(int jetFlavour1, int jetFlavour2);
    bool bbFlavour(int jetFlavour1, int jetFlavour2);
}
