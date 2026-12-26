#include "Calibrator/SelectionCuts.h"

#include <cmath>

namespace CommonCuts {
    bool selectedByAlgorithmFromIndexStoredInColumn(const std::vector<char>& algorithm, int index) {
        if (index < 0 || algorithm.size() <= static_cast<std::size_t>(index)) return false;
        return static_cast<bool>(algorithm[index]);
    }

    bool greaterThan(const std::vector<float>& vec, std::size_t index, float value) {
        if (index >= vec.size()) return false;
        return vec[index] > value;
    }

    bool lFlavour(int jetFlavour) { return jetFlavour == 0; }
    bool cFlavour(int jetFlavour) { return jetFlavour == 4; }
    bool bFlavour(int jetFlavour) { return jetFlavour == 5; }

    bool met(const float met) { return met > 30000; }   // MeV

    bool transverseMass(const std::vector<float>& transverseMassVec, const std::vector<std::size_t>& ptIndex) {
        if (ptIndex.empty()) return false;
        return greaterThan(transverseMassVec, ptIndex[0], 40);   // GeV
    }

    bool hyperScore(float score) { return score > 0; }
}

namespace ElectronSelection {
    bool triggers(const bool& T1_2022, const bool& T2_2022, const bool& T3_2022,
                  const bool& T1_2018, const bool& T2_2018, const bool& T3_2018) {
        return T1_2018 || T2_2018 || T3_2018 || T1_2022 || T2_2022 || T3_2022;
    }

    bool triggers2024(const bool& e26_lhtight_ivarloose_L1eEM26M, const bool& e60_lhmedium_L1eEM26M,
                      const bool& e140_lhloose_L1eEM26M, const bool& e26_lhtight_nod0_ivarloose,
                      const bool& e60_lhmedium_nod0, const bool& e140_lhloose_nod0) {
        return e26_lhtight_ivarloose_L1eEM26M || e60_lhmedium_L1eEM26M || e140_lhloose_L1eEM26M
               || e26_lhtight_nod0_ivarloose || e60_lhmedium_nod0 || e140_lhloose_nod0;
    }

    bool basic(const char& nTupleFlag, int numberOfElectrons, int numberOfJets, bool triggered, bool triggerMatched) {
        return nTupleFlag && numberOfElectrons == 1 && triggered && triggerMatched
               && (numberOfJets == 4 || numberOfJets == 5);
    }

    bool electronPt(const std::vector<float>& ptVec, const std::vector<std::size_t>& ptIndex) {
        if (ptIndex.empty()) return false;
        return CommonCuts::greaterThan(ptVec, ptIndex[0], 30000);   // MeV
    }
}

namespace DileptonSelection {
    bool basic(int numberOfElectrons, int numberOfMuons, int numberOfJets, bool electronTriggered,
               bool muonTriggered, bool triggerMatched) {
        return numberOfElectrons + numberOfMuons == 2 && numberOfJets == 2
               && (electronTriggered || muonTriggered) && triggerMatched;
    }

    bool kinematics(int numberOfElectrons, int numberOfMuons, float chargeProduct, float leadingPt, float mll,
                    float met) {
        if (!(chargeProduct < 0) || !(leadingPt > 27000) || !(mll > 15)) return false;
        if (numberOfElectrons == 1 && numberOfMuons == 1) return true;
        return std::abs(mll - 91.2f) > 15 && met > 40000;
    }
}

namespace MuonSelection {
    bool triggers(const bool& T1_2022, const bool& T2_2022, const bool& T1_2018, const bool& T2_2018) {
        return T1_2018 || T2_2018 || T1_2022 || T2_2022;
    }

    bool triggers2024(const bool& mu24_ivarmedium_L1MU14FCH, const bool& mu50_L1MU14FCH,
                      const bool& mu26_ivarmedium, const bool& mu50) {
        return mu24_ivarmedium_L1MU14FCH || mu50_L1MU14FCH || mu26_ivarmedium || mu50;
    }

    bool basic(const char& nTupleFlag, int numberOfMuons, int numberOfJets, bool triggered, bool triggerMatched) {
        return nTupleFlag && numberOfMuons == 1 && triggered && triggerMatched
               && (numberOfJets == 4 || numberOfJets == 5);
    }

    bool muonPt(const std::vector<float>& ptVec, const std::vector<std::size_t>& ptIndex) {
        if (ptIndex.empty()) return false;
        return CommonCuts::greaterThan(ptVec, ptIndex[0], 30000);   // MeV
    }

    using CommonCuts::selectedByAlgorithmFromIndexStoredInColumn;

    bool bothLightJetsTagged(const std::vector<char>& algorithm, int indexJet1, int indexJet2) {
        return selectedByAlgorithmFromIndexStoredInColumn(algorithm, indexJet1)
               && selectedByAlgorithmFromIndexStoredInColumn(algorithm, indexJet2);
    }

    bool exactlyOneLightJetTagged(const std::vector<char>& algorithm, int indexJet1, int indexJet2) {
        return selectedByAlgorithmFromIndexStoredInColumn(algorithm, indexJet1)
               != selectedByAlgorithmFromIndexStoredInColumn(algorithm, indexJet2);
    }

    bool lightJetTagged(const std::vector<char>& algorithm, int indexJet) {
        return selectedByAlgorithmFromIndexStoredInColumn(algorithm, indexJet);
    }

    bool noLightJetsTagged(const std::vector<char>& algorithm, int indexJet1, int indexJet2) {
        return !selectedByAlgorithmFromIndexStoredInColumn(algorithm, indexJet1)
               && !selectedByAlgorithmFromIndexStoredInColumn(algorithm, indexJet2);
    }

    using CommonCuts::bFlavour;
    using CommonCuts::cFlavour;
    using CommonCuts::lFlavour;

    bool llFlavour(int jetFlavour1, int jetFlavour2) { return lFlavour(jetFlavour1) && lFlavour(jetFlavour2); }
    bool lcFlavour(int jetFlavour1, int jetFlavour2) { return lFlavour(jetFlavour1) && cFlavour(jetFlavour2); }
    bool lbFlavour(int jetFlavour1, int jetFlavour2) { return lFlavour(jetFlavour1) && bFlavour(jetFlavour2); }
    bool blFlavour(int jetFlavour1, int jetFlavour2) { return bFlavour(jetFlavour1) && lFlavour(jetFlavour2); }
    bool clFlavour(int jetFlavour1, int jetFlavour2) { return cFlavour(jetFlavour1) && lFlavour(jetFlavour2); }
    bool cbFlavour(int jetFlavour1, int jetFlavour2) { return cFlavour(jetFlavour1) && bFlavour(jetFlavour2); }
    bool bcFlavour(int jetFlavour1, int jetFlavour2) { return bFlavour(jetFlavour1) && cFlavour(jetFlavour2); }
    bool ccFlavour(int jetFlavour1, int jetFlavour2) { return cFlavour(jetFlavour1) && cFlavour(jetFlavour2); }
    bool bbFlavour(int jetFlavour1, int jetFlavour2) { return bFlavour(jetFlavour1) && bFlavour(jetFlavour2); }
}
