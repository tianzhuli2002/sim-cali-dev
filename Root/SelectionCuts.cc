#include "Calibrator/SelectionCuts.h"
#include "ROOT/RVec.hxx"
using TLV = ROOT::Math::PtEtaPhiEVector;

// This functions are used frequently in the selection cuts
namespace CommonCuts {
    bool returnTrue(const char& dummy){
        bool dummy2 = dummy;
        dummy2=true;
        return dummy2;
    }

    // Function to see if certain vector variable is greater than a value.
    bool greaterThan(const std::vector<float>& vec, std::size_t index, float value){
        if (index >= vec.size()) return false;
        return vec[index] > value;
    }
    // See if the object located at index is selected by the algorithm
    bool selectedByAlgorithmAtIndex(const std::vector<char>& algorithm, std::size_t index){
        if (index >= algorithm.size()) return false;
        return algorithm[index];
    }
    // See if the object located at index is selected by the algorithm.
    // The index is given by another column that contains the index of the object.
    bool selectedByAlgorithmFromIndexStoredInColumn(const std::vector<char>& algorithm, int indexInColumn){
        if (indexInColumn < 0) return false;
        if (algorithm.size() <= static_cast<std::size_t>(indexInColumn)) return false;
        return static_cast<bool>(algorithm[indexInColumn]);
    }

    // Flavour selectors
    bool lOrOtherlavour(int jetFlavour){
        return jetFlavour == 0;
    }
    bool lFlavour(int jetFlavour){
        return CommonCuts::lOrOtherlavour(jetFlavour);
    }
    bool cFlavour(int jetFlavour){
        return jetFlavour == 4;
    }
    bool bFlavour(int jetFlavour){
        return jetFlavour == 5;
    }

    // MET cut
    bool met(const float met){ return met > 30000; }

    // Transverse mass cut
    bool transverseMass(const std::vector<float>& transverseMassVec,const std::vector<std::size_t>& ptIndex){
        if (ptIndex.size() == 0) return false;
        return CommonCuts::greaterThan(transverseMassVec,ptIndex[0],40);
    }

    bool hyperScore(float score){ return score > 0; }

    bool fullyMatched(int truthDownIndex, int truthUpIndex, int truthBHadIndex, int truthBLepIndex, bool isTtbarSL){
        if (!isTtbarSL) return true;
        return truthDownIndex > -1 && truthUpIndex > -1 && truthBHadIndex > -1 && truthBLepIndex > -1;
    }
}


// Selection cuts for the electron channel
namespace ElectronSelection {
    // Events firing any of the triggers
    bool triggers(const bool& T1_2022,const bool& T2_2022, const bool& T3_2022,
                  const bool& T1_2018,const bool& T2_2018, const bool& T3_2018){

        bool pass_2018 = T1_2018 || T2_2018 || T3_2018; 
        bool pass_2022 = T1_2022 || T2_2022 || T3_2022;
        return pass_2018 || pass_2022;
    }

    // Basic selection with number of good objects, triggers and correct ntuple branch.
    bool basic(const char& nTupleFlag, int numberOfElectrons, int numberOfJets,bool triggered, bool triggerMatched){
        return nTupleFlag && numberOfElectrons == 1 && triggered && triggerMatched && (numberOfJets == 4 || numberOfJets == 5);
    }

    // Electron pT cut
    bool electronPt(const std::vector<float>& ptVec,const std::vector<std::size_t>& ptIndex){
        if (ptIndex.size() == 0) return false;
        return CommonCuts::greaterThan(ptVec,ptIndex[0], 30000);
    }

    bool triggers2024(
        const bool& e26_lhtight_ivarloose_L1eEM26M,
        const bool& e60_lhmedium_L1eEM26M,
        const bool& e140_lhloose_L1eEM26M,
        const bool& e26_lhtight_nod0_ivarloose,
        const bool& e60_lhmedium_nod0,
        const bool& e140_lhloose_nod0
    ) {
        const bool pass_phase1 =
        e26_lhtight_ivarloose_L1eEM26M ||
        e60_lhmedium_L1eEM26M ||
        e140_lhloose_L1eEM26M;

        const bool pass_nod0 =
        e26_lhtight_nod0_ivarloose ||
        e60_lhmedium_nod0 ||
        e140_lhloose_nod0;

        return pass_phase1 || pass_nod0;
    }


}

// Selection cuts for the electron channel
namespace MuonSelection {
    // Events firing any of the triggers
    bool triggers(const bool& T1_2022,const bool& T2_2022,
                  const bool& T1_2018,const bool& T2_2018){

        bool pass_2018 = T1_2018 || T2_2018;
        bool pass_2022 = T1_2022 || T2_2022;
        return pass_2018 || pass_2022;
    }

    bool triggers2024(
        const bool& mu24_ivarmedium_L1MU14FCH,
        const bool& mu50_L1MU14FCH,
        const bool& mu26_ivarmedium,
        const bool& mu50
    ) {
        const bool pass_phase1 =
        mu24_ivarmedium_L1MU14FCH ||
        mu50_L1MU14FCH;

        const bool pass_compat =
        mu26_ivarmedium ||
        mu50;

        return pass_phase1 || pass_compat;
    }



    // Basic selection with number of good objects, triggers and correct ntuple branch.
    bool basic(const char& nTupleFlag, int numberOfMuons, int numberOfJets,bool triggered, bool triggerMatched){
        return nTupleFlag && numberOfMuons == 1 && triggered && triggerMatched && (numberOfJets == 4 || numberOfJets == 5);
    }

    bool basicRelaxedHighMult(const char& nTupleFlag, int numberOfMuons,
                              int numberOfJets, bool triggered,
                              bool triggerMatched){
        return nTupleFlag && numberOfMuons == 1 && triggered && triggerMatched
            && numberOfJets >= 5;
    }

    // Muon pT cut
    bool muonPt(const std::vector<float>& ptVec,const std::vector<std::size_t>& ptIndex){
        if (ptIndex.size() == 0) return false;
        return CommonCuts::greaterThan(ptVec,ptIndex[0], 30000);
    }

    bool bothLightJetsTagged(const std::vector<char>& algorithm, int indexJet1, int indexJet2){
        bool tagged1 = CommonCuts::selectedByAlgorithmFromIndexStoredInColumn(algorithm,indexJet1);
        bool tagged2 = CommonCuts::selectedByAlgorithmFromIndexStoredInColumn(algorithm,indexJet2);
        return tagged1 && tagged2;
    }

    bool exactlyOneLightJetTagged(const std::vector<char>& algorithm, int indexJet1, int indexJet2){
        bool tagged1 = CommonCuts::selectedByAlgorithmFromIndexStoredInColumn(algorithm,indexJet1);
        bool tagged2 = CommonCuts::selectedByAlgorithmFromIndexStoredInColumn(algorithm,indexJet2);
        return tagged1 != tagged2;
    }

    bool lightJetTagged(const std::vector<char>& algorithm, int indexJet){
        bool tagged = CommonCuts::selectedByAlgorithmFromIndexStoredInColumn(algorithm,indexJet);
        return tagged;
    }

    bool noLightJetsTagged(const std::vector<char>& algorithm, int indexJet1, int indexJet2){
        bool tagged1 = CommonCuts::selectedByAlgorithmFromIndexStoredInColumn(algorithm,indexJet1);
        bool tagged2 = CommonCuts::selectedByAlgorithmFromIndexStoredInColumn(algorithm,indexJet2);
        return !tagged1 && !tagged2;
    }
    
    // Flavour selectors
    bool llFlavour(int jetFlavour1, int jetFlavour2){
        return CommonCuts::lOrOtherlavour(jetFlavour1) && CommonCuts::lOrOtherlavour(jetFlavour2);
    }
    bool lcFlavour(int jetFlavour1, int jetFlavour2){
        return CommonCuts::lOrOtherlavour(jetFlavour1) && jetFlavour2 == 4;
    }

    bool lbFlavour(int jetFlavour1, int jetFlavour2){
        return CommonCuts::lOrOtherlavour(jetFlavour1) && jetFlavour2 == 5;
    }

    bool blFlavour(int jetFlavour1, int jetFlavour2){
        return jetFlavour1 == 5 && CommonCuts::lOrOtherlavour(jetFlavour2);
    }

    bool clFlavour(int jetFlavour1, int jetFlavour2){
        return jetFlavour1 == 4 && CommonCuts::lOrOtherlavour(jetFlavour2);
    }
    bool cbFlavour(int jetFlavour1, int jetFlavour2){
        return jetFlavour1 == 4 && jetFlavour2 == 5;
    }
    bool bcFlavour(int jetFlavour1, int jetFlavour2){
        return jetFlavour1 == 5 && jetFlavour2 == 4;
    }
    bool ccFlavour(int jetFlavour1, int jetFlavour2){
        return jetFlavour1 == 4 && jetFlavour2 == 4;
    }
    bool bbFlavour(int jetFlavour1, int jetFlavour2){
        return jetFlavour1 == 5 && jetFlavour2 == 5;
    }
}
#include "ROOT/RVec.hxx"
using TLV = ROOT::Math::PtEtaPhiEVector;

namespace ZllSelection{

       // Basic selection with number of good objects, triggers and correct ntuple branch.
    bool basic(const char& nTupleFlag, int numberOfLeptons, int numberOfJets,bool triggered, bool triggerMatched){
        return nTupleFlag && numberOfLeptons == 2 && triggered && triggerMatched && numberOfJets >= 1;
    }

    bool dileptonMass(const ROOT::VecOps::RVec<TLV>& sorted_elTLV,
                  const ROOT::VecOps::RVec<TLV>& sorted_muTLV)
{
    float mll = -1.0;

    if (sorted_elTLV.size() >= 2) {
        TLV Z = sorted_elTLV[0] + sorted_elTLV[1];
        mll = Z.M();   // GeV
    }
    else if (sorted_muTLV.size() >= 2) {
        TLV Z = sorted_muTLV[0] + sorted_muTLV[1];
        mll = Z.M();   // GeV
    }
    else {
        return false;
    }

    return (mll > 81000.0 && mll < 101000.0);
}


    bool Zpt(const ROOT::VecOps::RVec<TLV>& sorted_elTLV,
         const ROOT::VecOps::RVec<TLV>& sorted_muTLV)
{
    float zpt = -1.0;

    if (sorted_elTLV.size() >= 2) {
        TLV Z = sorted_elTLV[0] + sorted_elTLV[1];
        zpt = Z.Pt();   // GeV
    }
    else if (sorted_muTLV.size() >= 2) {
        TLV Z = sorted_muTLV[0] + sorted_muTLV[1];
        zpt = Z.Pt();   // GeV
    }
    else {
        return false;
    }

    return zpt > 50000.0;
}



}
