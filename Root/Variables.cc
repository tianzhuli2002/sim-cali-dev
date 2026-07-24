#include "Calibrator/Variables.h"
#include "FastFrames/MainFrame.h"
#include "FastFrames/DefineHelpers.h"

#include <cmath>
#include <iostream>
#include<vector>
#include <string>
#include <algorithm>
#include <cmath>
#include "Math/Vector4D.h"
#include "ROOT/RDataFrame.hxx"
#include "Math/Vector4D.h"
#include "Math/VectorUtil.h"

namespace CommonVariables {

bool charToBool(Char_t myVariable){
    return static_cast<int>(myVariable) == 1;
}

float returnValue(float myVariable){
    return myVariable;
}

bool dummyBool(){
    return true;
}

float DeltaPhi(const float phi1, const float phi2){
    float deltaPhi = std::abs(phi1 - phi2);
    if (deltaPhi > ROOT::Math::Pi()) deltaPhi = 2*ROOT::Math::Pi() - deltaPhi;
    return deltaPhi;
}

float DeltaEta(const float eta1, const float eta2){
    return std::abs(eta1 - eta2);
}

float DeltaR(const float DeltaEta, const float DeltaPhi){
    return std::sqrt(DeltaEta*DeltaEta + DeltaPhi*DeltaPhi);
}

bool PassQuantile(const double quantile, const std::vector<float>& ptSortedVec){
    if (ptSortedVec.empty()) return false;
    return ptSortedVec.at(0) == static_cast<float>(quantile);
}

std::vector<float> transverseMass(const std::vector<float>& particlePt,
                                  const std::vector<float>& particlePhi,
                                  const float met_pt, const float met_phi){
    std::vector<float> transverseMassVector{};
    if (particlePt.empty()) return transverseMassVector;
    for (std::size_t i = 0; i < particlePt.size(); ++i){
        float deltaPhi = DeltaPhi(particlePhi[i], met_phi);
        transverseMassVector.push_back(std::sqrt(2.0*particlePt[i]*met_pt*(1.0 - std::cos(deltaPhi))) / 1000.0f);
    }
    return transverseMassVector;
}

int nGoodLeptons(const std::vector<float>& ptVec,
                 const std::vector<char>& selected1,
                 const std::vector<char>& selected2){
    return DefineHelpers::numberOfObjects(ptVec, 25000, selected1, selected2);
}

int nGoodJets(const std::vector<float>& ptVec,
              const std::vector<char>& selected1,
              const std::vector<char>& selected2){
    return DefineHelpers::numberOfObjects(ptVec, 20000, selected1, selected2);
}

int nBJets(const std::vector<std::size_t>& ptIndices,
           const std::vector<char>& bTagDecisions){
    int nBJets = 0;
    for (auto index : ptIndices){
        if (bTagDecisions.at(index)) nBJets++;
    }
    return nBJets;
}

std::vector<std::size_t> indexPtOrderedGoodOneSelec(const std::vector<float>& ptVec,
                                                    const std::vector<char>& selection){
    return DefineHelpers::sortedPassedIndices(ptVec, selection);
}

std::vector<std::size_t> indexPtOrderedGoodTwoSelec(const std::vector<float>& ptVec,
                                                    const std::vector<char>& selection1,
                                                    const std::vector<char>& selection2){
    return DefineHelpers::sortedPassedIndices(ptVec, selection1, selection2);
}

int fromKLFToNtupleIndex(const std::vector<unsigned int>& klfIndex){
    if (klfIndex.empty()) return -1;
    return klfIndex[0];
}

int getPartonTruthDown(const std::vector<int>& eventJetTruthIndex){
    if (eventJetTruthIndex.size() <= 5) return -1;
    if (eventJetTruthIndex[2] != -1 && eventJetTruthIndex[5] == -1) return eventJetTruthIndex[2];
    if (eventJetTruthIndex[2] == -1 && eventJetTruthIndex[5] != -1) return eventJetTruthIndex[5];
    return -1;
}

int getPartonTruthUp(const std::vector<int>& eventJetTruthIndex){
    if (eventJetTruthIndex.size() <= 5) return -1;
    if (eventJetTruthIndex[1] != -1 && eventJetTruthIndex[4] == -1) return eventJetTruthIndex[1];
    if (eventJetTruthIndex[1] == -1 && eventJetTruthIndex[4] != -1) return eventJetTruthIndex[4];
    return -1;
}

int getPartonTruthBHad(const std::vector<int>& eventJetTruthIndex){
    if (eventJetTruthIndex.size() <= 5) return -1;
    if (eventJetTruthIndex[0] != -1 && eventJetTruthIndex[1] != -1 && eventJetTruthIndex[2] != -1) return eventJetTruthIndex[0];
    if (eventJetTruthIndex[3] != -1 && eventJetTruthIndex[4] != -1 && eventJetTruthIndex[5] != -1) return eventJetTruthIndex[3];
    return -1;
}

int getPartonTruthBLep(const std::vector<int>& eventJetTruthIndex){
    if (eventJetTruthIndex.size() <= 5) return -1;
    if (eventJetTruthIndex[0] != -1 && eventJetTruthIndex[1] == -1 && eventJetTruthIndex[2] == -1) return eventJetTruthIndex[0];
    if (eventJetTruthIndex[3] != -1 && eventJetTruthIndex[4] == -1 && eventJetTruthIndex[5] == -1) return eventJetTruthIndex[3];
    return -1;
}

int getHyPERbLepIndex(const std::vector<int>& HyPER_indices){
    if (HyPER_indices.empty()) return -1;
    return HyPER_indices[0];
}

int getHyPERbHadIndex(const std::vector<int>& TopHad_HyPER_indices,
                      const std::vector<int>& WHad_HyPER_indices){
    if (TopHad_HyPER_indices.size() < 3 || WHad_HyPER_indices.size() < 2) return -1;
    for (const int index : TopHad_HyPER_indices){
        if (index != WHad_HyPER_indices[0] && index != WHad_HyPER_indices[1]) return index;
    }
    return -1;
}

int getHyPERW1Index(const std::vector<int>& HyPER_indices,
                    const std::vector<float>& ptVec){
    if (HyPER_indices.size() < 2) return -1;
    const int first = HyPER_indices[0];
    const int second = HyPER_indices[1];
    if (first < 0 || second < 0) return -1;
    if (static_cast<std::size_t>(first) >= ptVec.size() || static_cast<std::size_t>(second) >= ptVec.size()) return -1;
    return (ptVec[first] >= ptVec[second]) ? first : second;
}

int getHyPERW2Index(const std::vector<int>& HyPER_indices,
                    const std::vector<float>& ptVec){
    if (HyPER_indices.size() < 2) return -1;
    const int first = HyPER_indices[0];
    const int second = HyPER_indices[1];
    if (first < 0 || second < 0) return -1;
    if (static_cast<std::size_t>(first) >= ptVec.size() || static_cast<std::size_t>(second) >= ptVec.size()) return -1;
    return (ptVec[first] < ptVec[second]) ? first : second;
}

int regionDependentProbeIndex(const char& isMuonEvent,
                              const char& isElectronEvent,
                              const int electronProbeIndex,
                              const int muonProbeIndex){
    if (isMuonEvent && isElectronEvent) return -1;
    if (isElectronEvent) return electronProbeIndex;
    if (isMuonEvent) return muonProbeIndex;
    return -1;
}

std::vector<float> GN2BDiscriminant(const std::vector<float>& pu,
                                    const std::vector<float>& pb,
                                    const std::vector<float>& pc,
                                    const std::vector<float>& ptau){
    const double f_c = 0.2;
    const double f_tau = 0.01;
    if (pu.size() != pb.size() || pc.size() != pb.size() || ptau.size() != pb.size()) {
        throw std::runtime_error(
            "GN2BDiscriminant probability-vector size mismatch: pu="
            + std::to_string(pu.size()) + ", pb=" + std::to_string(pb.size())
            + ", pc=" + std::to_string(pc.size()) + ", ptau=" + std::to_string(ptau.size())
        );
    }
    std::vector<float> D_b;
    D_b.reserve(pb.size());
    for (std::size_t i = 0; i < pb.size(); ++i){
        const double denominator =
            f_c * pc[i] + f_tau * ptau[i] + (1 - f_c - f_tau) * pu[i];
        if (!std::isfinite(pb[i]) || !std::isfinite(denominator)
            || pb[i] <= 0.0 || denominator <= 0.0) {
            throw std::runtime_error(
                "GN2BDiscriminant invalid probability at jet index " + std::to_string(i)
                + ": pb=" + std::to_string(pb[i])
                + ", denominator=" + std::to_string(denominator)
            );
        }
        D_b.push_back(static_cast<float>(std::log(pb[i] / denominator)));
    }
    return D_b;
}

std::vector<int> GN2ContinuousQuantile(const std::vector<float>& D_b){
    std::vector<int> tagBins;
    tagBins.reserve(D_b.size());
    for (const float discriminant : D_b){
        int tagBin = -1;
        if (discriminant <= -1.34f) tagBin = 1;
        if (discriminant > -1.34f && discriminant <= -0.378f) tagBin = 2;
        if (discriminant > -0.378f && discriminant <= 0.844f) tagBin = 3;
        if (discriminant > 0.844f && discriminant <= 1.892f) tagBin = 4;
        if (discriminant > 1.892f && discriminant <= 2.669f) tagBin = 5;
        if (discriminant > 2.669f) tagBin = 6;
        tagBins.push_back(tagBin);
    }
    return tagBins;
}

float mult3(float a, float b, float c){
    return a * b * c;
}

float sumMult2(float a, float b, float c){
    return a * b + a * c + b * c;
}

double min2(double a, double b){
    return std::min(a, b);
}

double max2(double a, double b){
    return std::max(a, b);
}

double mean2(double a, double b){
    return 0.5 * (a + b);
}

// ----------------------------------------------------
// Functor implementations are header-only templates
// ----------------------------------------------------

float threeJetMass(const FourVectorContainer& jetContainer,
                   const FourVectorContainer& muonContainer,
                   const FourVectorContainer& electronContainer,
                   const char& isMuonEvent,
                   const char& isElectronEvent){

    if (isMuonEvent && isElectronEvent) throw std::runtime_error("Event cannot be both muon and electron");
    if (!isMuonEvent && !isElectronEvent) return -1;
    if (jetContainer.size() < 3) throw std::runtime_error("Less than 3 jets in event");

    const FourVectorContainer& lepContainer = isMuonEvent ? muonContainer : electronContainer;
    if (lepContainer.size() < 1) throw std::runtime_error("No leptons in event");

    FourVectorContainer sortedJets = jetContainer;
    std::sort(sortedJets.begin(), sortedJets.end(), [&lepContainer](const FourVector& jet1, const FourVector& jet2){
        float dR1 = DeltaR(DeltaEta(jet1.Eta(), lepContainer[0].Eta()), DeltaPhi(jet1.Phi(), lepContainer[0].Phi()));
        float dR2 = DeltaR(DeltaEta(jet2.Eta(), lepContainer[0].Eta()), DeltaPhi(jet2.Phi(), lepContainer[0].Phi()));
        return dR1 > dR2;
    });

    FourVector threeJetSystem = sortedJets[0] + sortedJets[1] + sortedJets[2];
    return threeJetSystem.M() / 1000.0;
}

float invariantMassLeptonProbeFromIndex(const FourVectorContainer& jetContainer,
                                        const FourVectorContainer& muonContainer,
                                        const FourVectorContainer& electronContainer,
                                        const char& isMuonEvent,
                                        const char& isElectronEvent,
                                        const int probeIndex){
    if (isMuonEvent && isElectronEvent) return -1.0f;
    if (probeIndex < 0 || static_cast<std::size_t>(probeIndex) >= jetContainer.size()) return -1.0f;
    if (isMuonEvent){
        if (muonContainer.empty()) return -1.0f;
        return static_cast<float>((jetContainer[probeIndex] + muonContainer[0]).M()/1000.0);
    }
    if (isElectronEvent){
        if (electronContainer.empty()) return -1.0f;
        return static_cast<float>((jetContainer[probeIndex] + electronContainer[0]).M()/1000.0);
    }
    return -1.0f;
}

float massJetLepton(const FourVectorContainer& jetContainer,
                    const FourVectorContainer& muonContainer,
                    const FourVectorContainer& electronContainer,
                    int bLep_index,
                    char pass_mujets,
                    char pass_ejets){
    return invariantMassLeptonProbeFromIndex(jetContainer, muonContainer, electronContainer,
                                             pass_mujets, pass_ejets, bLep_index);
}

float sVMass(const std::vector<float>& SVMassVec, std::size_t indexJet){
    if (SVMassVec.size() <= indexJet) return -1000.0f;
    if (SVMassVec[indexJet] > 0.0) return SVMassVec[indexJet];
    return -1000.0f;
}

ROOT::VecOps::RVec<float> sortedPassedChargeVector25(
        const ROOT::VecOps::RVec<float>& chargeV,
        const ROOT::VecOps::RVec<float>& ptV,
        const ROOT::VecOps::RVec<char>& selection){

        // Create a vector of decisions to test pT > 25 GeV.
        ROOT::VecOps::RVec<char> gt25 = ptV > 25000;

        // Get the pt-sorted indices of the leptons that pass the selection
        auto passedIndices = DefineHelpers::sortedPassedIndices(ptV, gt25 ,selection);
        // Create a vector to hold the sorted charges
        ROOT::VecOps::RVec<float> sortedCharges;

        // Loop over the passed indices and fill the sorted charges vector
        for (const auto& index : passedIndices) {
            sortedCharges.push_back(chargeV[index]);
        }

        return sortedCharges;
    }

    std::string regionName(
        const ROOT::VecOps::RVec<TLV>& sorted_elTLV,
        const ROOT::VecOps::RVec<TLV>& sorted_muTLV,
        const ROOT::VecOps::RVec<float>& sorted_elCharge,
        const ROOT::VecOps::RVec<float>& sorted_muCharge) {
            std::size_t nMuons = sorted_muTLV.size();
            std::size_t nElectrons = sorted_elTLV.size();

            // Get the leading lepton pT. Note: params are (nElectrons, nMuons, elTLV, muTLV)
            float leadingMuonPt = nMuons > 0 ? sorted_muTLV.at(0).Pt() : 0.0f;
            float leadingElectronPt = nElectrons > 0 ? sorted_elTLV.at(0).Pt() : 0.0f;
            float leadingLeptonPt = std::max(leadingMuonPt, leadingElectronPt);
            if (leadingLeptonPt < 28000 ) return "other";
            if (nMuons + nElectrons == 2) {
                int totalCharge = 0;

                // Sum muon charges
                for (auto& mu : sorted_muCharge) totalCharge += mu;
                // Sum electron charges
                for (auto& el : sorted_elCharge) totalCharge += el;

                // Require charge = 0 (opposite-sign)
                if (totalCharge == 0) return "2l";
            }
            return "other";
    }

    float mll(
        const ROOT::VecOps::RVec<TLV>& sorted_elTLV,
        const ROOT::VecOps::RVec<TLV>& sorted_muTLV,
        const ROOT::VecOps::RVec<float>& sorted_elCharge,
        const ROOT::VecOps::RVec<float>& sorted_muCharge) {
            std::size_t nMuons = sorted_muTLV.size();
            std::size_t nElectrons = sorted_elTLV.size();

            // Get the leading lepton pT. Note: params are (nElectrons, nMuons, elTLV, muTLV)
            if (nMuons + nElectrons == 2) {
                int totalCharge = 0;

                // Sum muon charges
                for (auto& mu : sorted_muCharge) totalCharge += mu;
                // Sum electron charges
                for (auto& el : sorted_elCharge) totalCharge += el;

                // Require charge = 0 (opposite-sign)
                if (totalCharge == 0){
                    if (nMuons == 2){
                        TLV dileptonSystem = sorted_muTLV.at(0) + sorted_muTLV.at(1);
                        return dileptonSystem.M() / 1000.0f;
                    }
                    if (nElectrons == 2){
                        TLV dileptonSystem = sorted_elTLV.at(0) + sorted_elTLV.at(1);
                        return dileptonSystem.M() / 1000.0f;
                    }
                }
                 return -1.0f;
            }
            return -1.0f;
    }
float pTZ(
    const ROOT::VecOps::RVec<TLV>& sorted_elTLV,
    const ROOT::VecOps::RVec<TLV>& sorted_muTLV,
    const ROOT::VecOps::RVec<float>& sorted_elCharge,
    const ROOT::VecOps::RVec<float>& sorted_muCharge) {

    std::size_t nMuons = sorted_muTLV.size();
    std::size_t nElectrons = sorted_elTLV.size();

    // Require exactly two leptons
    if (nMuons + nElectrons == 2) {
        int totalCharge = 0;

        for (auto& mu : sorted_muCharge) totalCharge += mu;
        for (auto& el : sorted_elCharge) totalCharge += el;

        // Opposite-sign
        if (totalCharge == 0) {
            if (nMuons == 2) {
                TLV dileptonSystem = sorted_muTLV.at(0) + sorted_muTLV.at(1);
                return dileptonSystem.Pt() / 1000.0f;  // GeV
            }
            if (nElectrons == 2) {
                TLV dileptonSystem = sorted_elTLV.at(0) + sorted_elTLV.at(1);
                return dileptonSystem.Pt() / 1000.0f;  // GeV
            }
        }
    }

    return -1.0f;
}
float mZjet1(
    const ROOT::VecOps::RVec<TLV>& sorted_elTLV,
    const ROOT::VecOps::RVec<TLV>& sorted_muTLV,
    const ROOT::VecOps::RVec<float>& sorted_elCharge,
    const ROOT::VecOps::RVec<float>& sorted_muCharge,
    const ROOT::VecOps::RVec<TLV>& sorted_jetTLV) {

    std::size_t nMuons = sorted_muTLV.size();
    std::size_t nElectrons = sorted_elTLV.size();

    if (sorted_jetTLV.empty()) {
        return -1.0f;
    }

    // Require exactly two leptons.
    if (nMuons + nElectrons != 2) {
        return -1.0f;
    }

    int totalCharge = 0;

    for (auto& mu : sorted_muCharge) totalCharge += mu;
    for (auto& el : sorted_elCharge) totalCharge += el;

    // Require opposite-sign leptons.
    if (totalCharge != 0) {
        return -1.0f;
    }

    TLV dileptonSystem;

    if (nMuons == 2) {
        dileptonSystem = sorted_muTLV.at(0) + sorted_muTLV.at(1);
    } else if (nElectrons == 2) {
        dileptonSystem = sorted_elTLV.at(0) + sorted_elTLV.at(1);
    } else {
        // e-mu events are not part of the Zll same-flavour region.
        return -1.0f;
    }

    TLV zjetSystem = dileptonSystem + sorted_jetTLV.at(0);

    return zjetSystem.M() / 1000.0f;
}


    
std::pair<std::vector<ROOT::Math::PtEtaPhiEVector>, std::vector<float>>  sortedPassedVectorandFloat(
    const std::vector<ROOT::Math::PtEtaPhiEVector>& tlv,
    const std::vector<char>& passedSelection,
    const std::vector<float>& charge)  {

    if (tlv.size() != passedSelection.size() || tlv.size() != charge.size()) {
        throw std::invalid_argument("Sizes of the vectors do not match!");
    }

    std::vector<ROOT::Math::PtEtaPhiEVector> selectedTLVs;
    std::vector<float> selectedCharges;

    for (size_t i = 0; i < tlv.size(); ++i) {
        if (passedSelection[i]) {
            selectedTLVs.push_back(tlv[i]);
            selectedCharges.push_back(charge[i]);
        }
    }


    std::vector<std::pair<ROOT::Math::PtEtaPhiEVector, float>> combined;
    for (size_t i = 0; i < selectedTLVs.size(); ++i) {
        combined.emplace_back(selectedTLVs[i], selectedCharges[i]);
    }


    std::sort(combined.begin(), combined.end(),
              [](const std::pair<ROOT::Math::PtEtaPhiEVector, float>& a,
                 const std::pair<ROOT::Math::PtEtaPhiEVector, float>& b) {
                  return a.first.pt() > b.first.pt();
              });


    std::vector<ROOT::Math::PtEtaPhiEVector> sortedTLVs;
    std::vector<float> sortedCharges;
    for (const auto& pair : combined) {
        sortedTLVs.push_back(pair.first);
        sortedCharges.push_back(pair.second);
    }

    return {sortedTLVs, sortedCharges};
}



bool passes_ee(
    const std::vector<ROOT::Math::PtEtaPhiEVector>& electrons,
    const std::vector<char>& elLHwpPassed,
    const std::vector<float>& el_charge,
    const std::vector<ROOT::Math::PtEtaPhiEVector>& muons,
    const std::vector<char>& muonLHwpPassed,
    const std::vector<float>& mu_charge)  {

    auto [sortedElectrons, sortedEl_charge] = sortedPassedVectorandFloat(electrons, elLHwpPassed, el_charge);
    auto [sortedMuons, sortedMuon_charge] = sortedPassedVectorandFloat(muons, muonLHwpPassed, mu_charge);

    int nEl = sortedElectrons.size();
    int nMuon = sortedMuons.size();

    if (nEl == 2 && nMuon == 0) {
        if (sortedElectrons.at(0).pt() >= 18e3 && std::abs(sortedElectrons.at(0).eta()) <= 2.7 &&
            sortedElectrons.at(1).pt() >= 18e3 && std::abs(sortedElectrons.at(1).eta()) <= 2.7) {
            if (sortedEl_charge[0] * sortedEl_charge[1] < 0) {
                return true;
            }
        }
    }

    return false;
}


std::size_t sortedPassedIndex(const std::vector<float>& pt,
                                             const std::vector<float>& eta,
                                             const std::vector<char>& selection) {

  const std::size_t size = pt.size();
  if (size != selection.size() || size != eta.size()) {
    LOG(ERROR) << "Sizes of the vectors do not match!\n";
    throw std::invalid_argument("Vectors have different sizes");
  }


  std::vector<std::pair<float, std::size_t>> forSorting;
  forSorting.reserve(size);


  for (std::size_t i = 0; i < size; ++i) {
    if (selection[i] && std::abs(eta[i]) < 2.5 && pt[i] > 20000) {
      forSorting.emplace_back(pt[i], i);
    }
  }

  if (forSorting.empty()) {
    // LOG(WARNING) << "No valid jets found! Returning 0.";
    return -1;
  }


  std::sort(forSorting.begin(), forSorting.end(),
            [](const auto& lhs, const auto& rhs) { return lhs.first > rhs.first; });


  return forSorting.front().second;
}




int getPtBin(double leadingjetpt) {
    // if (leadingjetpt < 20 || leadingjetpt > 500) {
    //     return "x";
    if (leadingjetpt >= 20 && leadingjetpt < 50) {
        return 2;
    } else if (leadingjetpt >= 50 && leadingjetpt < 100) {
        return 3;
    } else if (leadingjetpt >= 100 && leadingjetpt < 150) {
        return 4;
    } else if (leadingjetpt >= 150 && leadingjetpt < 300) {
        return 5;
    } else { // 300 ≤ leadingjetpt ≤ 500
        return 6;
    }
}

       

} // namespace CommonVariables

// ----------------------------------------------------
// MultipleVariables
// ----------------------------------------------------

namespace MultipleVariables {

// Template functions are header-only. This helper is non-template and must be
// compiled into libCalibrator for custom frames that decorate indexed objects.
void addKinematics(MainFrame* mainFrame, ROOT::RDF::RNode& mainNode,
                   const char* baseVariableName, const char* objectIndex,
                   const char* pTContainer, const char* etaContainer,
                   const char* phiContainer) {
  const std::string originalVariableName = baseVariableName;
  const std::string postfix = "NOSYS";

  std::string variableName = originalVariableName + "_pt_" + postfix;
  LOG(INFO) << "Adding variable: " << variableName << std::endl;
  mainNode = mainFrame->systematicDefine(
      mainNode, variableName,
      CommonVariables::variableFromIndexStoredInColumn<float, int>(-100.0f, 1000.0f),
      {pTContainer, objectIndex});

  variableName = originalVariableName + "_eta_" + postfix;
  LOG(INFO) << "Adding variable: " << variableName << std::endl;
  mainNode = mainFrame->systematicDefine(
      mainNode, variableName,
      CommonVariables::variableFromIndexStoredInColumn<float, int>(-10.0f, 1.0f),
      {etaContainer, objectIndex});

  variableName = originalVariableName + "_phi_" + postfix;
  LOG(INFO) << "Adding variable: " << variableName << std::endl;
  mainNode = mainFrame->systematicDefine(
      mainNode, variableName,
      CommonVariables::variableFromIndexStoredInColumn<float, int>(4.0f, 1.0f),
      {phiContainer, objectIndex});
}

} // namespace MultipleVariables

// ----------------------------------------------------
// MuonVariables
// ----------------------------------------------------

namespace MuonVariables {

int tagJetIndex(const std::vector<char>& algorithm, int indexJet1, int indexJet2){
    bool tagged1 = CommonCuts::selectedByAlgorithmFromIndexStoredInColumn(algorithm,indexJet1);
    bool tagged2 = CommonCuts::selectedByAlgorithmFromIndexStoredInColumn(algorithm,indexJet2);
    if (tagged1 && tagged2) std::cerr << "Both jets tagged" << std::endl;
    if (tagged1) return indexJet1;
    if (tagged2) return indexJet2;
    std::cerr << "No jets tagged" << std::endl;
    return -1;
}

int untagJetIndex(const std::vector<char>& algorithm, int indexJet1, int indexJet2){
    bool tagged1 = CommonCuts::selectedByAlgorithmFromIndexStoredInColumn(algorithm,indexJet1);
    bool tagged2 = CommonCuts::selectedByAlgorithmFromIndexStoredInColumn(algorithm,indexJet2);
    if (tagged1 && tagged2) std::cerr << "Both jets tagged" << std::endl;
    if (tagged1) return indexJet2;
    if (tagged2) return indexJet1;
    std::cerr << "No jets tagged" << std::endl;
    return -1;
}

float averageLightJetsSVMass(const std::vector<float>& SVMassVec, int indexJet1, int indexJet2){
    if (indexJet1 < 0 || indexJet2 < 0) return -1.0f;
    if (SVMassVec.size() <= static_cast<std::size_t>(indexJet1) ||
        SVMassVec.size() <= static_cast<std::size_t>(indexJet2)) {
        return -1.0f;
    }
    float oneK = 1000.0;
    if (SVMassVec[indexJet1] > 0.0 && SVMassVec[indexJet2] > 0.0){
        float average = (SVMassVec[indexJet1]+SVMassVec[indexJet2])/2.0;
        return (average > 10*oneK) ? 9.9*oneK : average;
    }
    if (SVMassVec[indexJet1] > 0.0 && SVMassVec[indexJet2] == 0.0){
        float result = 10*oneK + SVMassVec[indexJet1];
        return (result > 20*oneK) ? 19.9*oneK : result;
    }
    if (SVMassVec[indexJet1] == 0.0 && SVMassVec[indexJet2] > 0.0){
        float result = 20*oneK + SVMassVec[indexJet2];
        return (result > 30*oneK) ? 29.9*oneK : result;
    }
    if (SVMassVec[indexJet1] == 0.0 && SVMassVec[indexJet2] == 0.0) return -1.0;
    return 35*oneK;
}

} // namespace MuonVariables
