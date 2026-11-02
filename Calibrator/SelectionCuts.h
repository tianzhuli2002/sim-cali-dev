#pragma once
#include <vector>
#include <string>
#include <iostream> // Only if printVector stays inline
#include "Math/Vector4D.h"
#include "ROOT/RDataFrame.hxx"
#include "TClass.h"

#include "ROOT/RVec.hxx"
using TLV = ROOT::Math::PtEtaPhiEVector;
// Debug helper
template <typename T>
void printVector(const std::vector<T>& vec, std::string name = "");

// Small rule-based inline cuts (template must stay in header)
namespace CommonCuts {
    // Functions to check if a certain variable is equal/greater to a cut value (T)
    template <typename T, int cut>
    bool isEqual(T variable){
        return variable == cut;
    }
    template <typename T, int cut>
    bool isGreater(T variable){
        return variable > cut;
    }

    bool returnTrue(const char& dummy);

    // Declare longer functions only — no body!
    bool greaterThan(const std::vector<float>& vec, std::size_t index, float value);
    bool selectedByAlgorithmAtIndex(const std::vector<char>& algorithm, std::size_t index);
    bool selectedByAlgorithmFromIndexStoredInColumn(const std::vector<char>& algorithm, int indexInColumn);
    bool lOrOtherlavour(int jetFlavour);
    bool lFlavour(int jetFlavour);
    bool cFlavour(int jetFlavour);
    bool bFlavour(int jetFlavour);
    bool met(float met);
    bool transverseMass(const std::vector<float>& transverseMassVec,const std::vector<std::size_t>& ptIndex);
    bool hyperScore(float score);
    bool fullyMatched(int truthDownIndex, int truthUpIndex, int truthBHadIndex, int truthBLepIndex, bool isTtbarSL);
}

namespace ElectronSelection {
    bool triggers(const bool& T1_2022,const bool& T2_2022, const bool& T3_2022,
                  const bool& T1_2018,const bool& T2_2018, const bool& T3_2018);

    bool triggers2024(
        const bool& e26_lhtight_ivarloose_L1eEM26M,
        const bool& e60_lhmedium_L1eEM26M,
        const bool& e140_lhloose_L1eEM26M,
        const bool& e26_lhtight_nod0_ivarloose,
        const bool& e60_lhmedium_nod0,
        const bool& e140_lhloose_nod0
    );
    bool basic(const char& nTupleFlag, int numberOfElectrons, int numberOfJets,bool triggered, bool triggerMatched);

    bool electronPt(const std::vector<float>& ptVec,const std::vector<std::size_t>& ptIndex);
}

namespace MuonSelection {
    bool triggers(const bool& T1_2022,const bool& T2_2022,
                  const bool& T1_2018,const bool& T2_2018);
    bool triggers2024(
        const bool& mu24_ivarmedium_L1MU14FCH,
        const bool& mu50_L1MU14FCH,
        const bool& mu26_ivarmedium,
        const bool& mu50
    );
    bool basic(const char& nTupleFlag, int numberOfMuons, int numberOfJets,bool triggered, bool triggerMatched);
    // Diagnostic control selection: preserve every basic requirement while
    // changing only the canonical 4/5-jet window to nJets >= 5.
    bool basicRelaxedHighMult(const char& nTupleFlag, int numberOfMuons,
                              int numberOfJets, bool triggered,
                              bool triggerMatched);

    bool muonPt(const std::vector<float>& ptVec,const std::vector<std::size_t>& ptIndex);

    bool bothLightJetsTagged(const std::vector<char>& algorithm, int indexJet1, int indexJet2);
    bool exactlyOneLightJetTagged(const std::vector<char>& algorithm, int indexJet1, int indexJet2);
    bool lightJetTagged(const std::vector<char>& algorithm, int indexJet);
    bool noLightJetsTagged(const std::vector<char>& algorithm, int indexJet1, int indexJet2);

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

namespace ZllSelection{

       // Basic selection with number of good objects, triggers and correct ntuple branch.
    bool basic(const char& nTupleFlag, int numberOfLeptons, int numberOfJets,bool triggered, bool triggerMatched);

    bool dileptonMass(const ROOT::VecOps::RVec<TLV>& sorted_elTLV,
                  const ROOT::VecOps::RVec<TLV>& sorted_muTLV);
    bool Zpt(const ROOT::VecOps::RVec<TLV>& sorted_elTLV,
         const ROOT::VecOps::RVec<TLV>& sorted_muTLV);
    
}
