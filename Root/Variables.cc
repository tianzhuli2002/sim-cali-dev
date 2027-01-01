#include "Calibrator/Variables.h"
#include "FastFrames/MainFrame.h"
#include "FastFrames/DefineHelpers.h"

#include <cmath>
#include <iostream>
#include<vector>
#include <string>
#include <algorithm>
#include "Math/Vector4D.h"
#include "ROOT/RDataFrame.hxx"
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

float gn2ProbabilityAtIndex(const std::vector<float>& probabilities, int index){
    if (index < 0 || static_cast<std::size_t>(index) >= probabilities.size()) return -1.0f;
    const float value = probabilities[static_cast<std::size_t>(index)];
    return std::isfinite(value) && value >= 0.0f && value <= 1.0f ? value : -1.0f;
}

float gn2LightProbability(float pu, float ptau){
    if (pu < 0.0f || ptau < 0.0f || !std::isfinite(pu) || !std::isfinite(ptau)) return -1.0f;
    const float value = pu + ptau;
    return std::isfinite(value) && value <= 1.0f ? value : -1.0f;
}

float gn2ProbabilitySum(float pb, float pc, float pu, float ptau){
    if (pb < 0.0f || pc < 0.0f || pu < 0.0f || ptau < 0.0f) return -1.0f;
    const float value = pb + pc + pu + ptau;
    return std::isfinite(value) && value > 0.0f ? value : -1.0f;
}

float gn2CvsB(float pb, float pc){
    if (!std::isfinite(pb) || !std::isfinite(pc) || pb < 0.0f || pc < 0.0f) return -1000.0f;
    const float denominator = pb + pc;
    return denominator > 0.0f ? pc / denominator : -1000.0f;
}

float gn2LogCOverB(float pb, float pc){
    if (!std::isfinite(pb) || !std::isfinite(pc) || pb <= 0.0f || pc <= 0.0f) return -1000.0f;
    return std::log(pc / pb);
}

float gn2CVsLight(float pc, float plight){
    if (!std::isfinite(pc) || !std::isfinite(plight) || pc < 0.0f || plight < 0.0f) return -1000.0f;
    const float denominator = pc + plight;
    return denominator > 0.0f ? pc / denominator : -1000.0f;
}

float gn2CVsU(float pc, float pu){
  return gn2CVsLight(pc, pu);
}

float gn2LogCOverLight(float pc, float plight){
  if (!std::isfinite(pc) || !std::isfinite(plight) || pc <= 0.f || plight <= 0.f) {
    return -99.f;
  }
  return std::log(pc / plight);
}

int gn2ProbabilityStatus(int index,
                         const std::vector<float>& pb,
                         const std::vector<float>& pc,
                         const std::vector<float>& pu,
                         const std::vector<float>& ptau){
    if (index < 0) return 1; // invalid HyPER bLep index
    const auto position = static_cast<std::size_t>(index);
    if (position >= pb.size() || position >= pc.size() || position >= pu.size() || position >= ptau.size()) return 2;
    const float values[4] = {pb[position], pc[position], pu[position], ptau[position]};
    for (const float value : values) if (!std::isfinite(value)) return 3;
    for (const float value : values) if (value < 0.0f || value > 1.0f) return 4;
    const float sum = values[0] + values[1] + values[2] + values[3];
    const float cVsLightDenominator = values[1] + values[2] + values[3];
    return std::isfinite(sum) && sum > 0.0f
        && std::isfinite(cVsLightDenominator) && cVsLightDenominator > 0.0f
        ? 0 : 5;
}

namespace {

bool validWProbeCharmScores(float w1CvsLight, int w1Status,
                            float w2CvsLight, int w2Status) {
    return w1Status == 0 && w2Status == 0
        && std::isfinite(w1CvsLight) && std::isfinite(w2CvsLight)
        && w1CvsLight >= 0.0f && w1CvsLight <= 1.0f
        && w2CvsLight >= 0.0f && w2CvsLight <= 1.0f;
}

}

float wProbeD1c(float w1CvsLight, int w1Status,
                float w2CvsLight, int w2Status){
    if (!validWProbeCharmScores(w1CvsLight, w1Status, w2CvsLight, w2Status)) return -1.0f;
    return std::max(w1CvsLight, w2CvsLight);
}

int wProbeD1cStatus(int w1Status, int w2Status){
    if (w1Status == 0 && w2Status == 0) return 0;
    if (w1Status != 0 && w2Status == 0) return 1;
    if (w1Status == 0 && w2Status != 0) return 2;
    return 3;
}

float wProbePll(float w1CvsLight, int w1Status,
                float w2CvsLight, int w2Status){
    if (!validWProbeCharmScores(w1CvsLight, w1Status, w2CvsLight, w2Status)) return -1.0f;
    return (1.0f - w1CvsLight) * (1.0f - w2CvsLight);
}

float wProbePlc(float w1CvsLight, int w1Status,
                float w2CvsLight, int w2Status){
    if (!validWProbeCharmScores(w1CvsLight, w1Status, w2CvsLight, w2Status)) return -1.0f;
    return (1.0f - w1CvsLight) * w2CvsLight;
}

float wProbePcl(float w1CvsLight, int w1Status,
                float w2CvsLight, int w2Status){
    if (!validWProbeCharmScores(w1CvsLight, w1Status, w2CvsLight, w2Status)) return -1.0f;
    return w1CvsLight * (1.0f - w2CvsLight);
}

float wProbePcc(float w1CvsLight, int w1Status,
                float w2CvsLight, int w2Status){
    if (!validWProbeCharmScores(w1CvsLight, w1Status, w2CvsLight, w2Status)) return -1.0f;
    return w1CvsLight * w2CvsLight;
}

float wProbeExact1c(float w1CvsLight, int w1Status,
                    float w2CvsLight, int w2Status){
    if (!validWProbeCharmScores(w1CvsLight, w1Status, w2CvsLight, w2Status)) return -1.0f;
    return (1.0f - w1CvsLight) * w2CvsLight
        + w1CvsLight * (1.0f - w2CvsLight);
}

float wProbeExact1cVsLl(float w1CvsLight, int w1Status,
                        float w2CvsLight, int w2Status){
    if (!validWProbeCharmScores(w1CvsLight, w1Status, w2CvsLight, w2Status)) return -1.0f;
    const float pll = (1.0f - w1CvsLight) * (1.0f - w2CvsLight);
    const float p1c = (1.0f - w1CvsLight) * w2CvsLight
        + w1CvsLight * (1.0f - w2CvsLight);
    const float denominator = pll + p1c;
    return denominator > 0.0f ? p1c / denominator : -1.0f;
}

int wProbeAmbiguityReason(int w1, int w2, int down, int up, int hadB, int lepB,
                          bool truthMatchingAvailable, bool isData){
    using Reason = WProbeAmbiguityReason;
    if (isData) return static_cast<int>(Reason::DataNotApplicable);
    if (!truthMatchingAvailable) return static_cast<int>(Reason::UnavailableTruthMatchingInput);
    if (w1 < 0) return static_cast<int>(Reason::InvalidW1Index);
    if (w2 < 0) return static_cast<int>(Reason::InvalidW2Index);
    if (down < 0) return static_cast<int>(Reason::UnavailableDownWDaughter);
    if (up < 0) return static_cast<int>(Reason::UnavailableUpWDaughter);
    if (down == up) return static_cast<int>(Reason::DuplicatedWDaughterIndex);

    // A one- or two-daughter match is already exact without using either top-b
    // role.  For zero matches those roles are required to distinguish top-b
    // contamination from additional heavy flavour or radiation.
    const int matches = wDaughterMatchCount(w1, w2, down, up);
    if (matches > 0) return static_cast<int>(Reason::NotAmbiguous);
    if (hadB < 0) return static_cast<int>(Reason::UnavailableHadronicTopB);
    if (lepB < 0) return static_cast<int>(Reason::UnavailableLeptonicTopB);
    const int roles[] = {down, up, hadB, lepB};
    for (std::size_t left = 0; left < 4; ++left) {
        for (std::size_t right = left + 1; right < 4; ++right) {
            if (roles[left] == roles[right]) {
                return static_cast<int>(Reason::OverlappingTruthRoleIndices);
            }
        }
    }
    if (matches == 0) return static_cast<int>(Reason::NotAmbiguous);
    return static_cast<int>(Reason::OtherInconsistentInput);
}

int wDaughterMatchCount(int w1, int w2, int down, int up){
    if (w1 < 0 || w2 < 0 || down < 0 || up < 0 || down == up) return -1;
    return static_cast<int>(w1 == down || w2 == down)
         + static_cast<int>(w1 == up || w2 == up);
}

bool wPairContainsIndex(int w1, int w2, int index){
    return index >= 0 && (w1 == index || w2 == index);
}

bool wPairContainsAdditionalFlavour(int w1, int w2, int down, int up,
                                    int hadB, int lepB, int w1Flavour,
                                    int w2Flavour, int targetFlavour){
    const auto additional = [&](int index, int flavour){
        return index >= 0 && flavour == targetFlavour && index != down && index != up
            && index != hadB && index != lepB;
    };
    return additional(w1, w1Flavour) || additional(w2, w2Flavour);
}

int wPairPrimaryOrigin(int w1, int w2, int down, int up, int hadB, int lepB,
                       int w1Flavour, int w2Flavour, int ambiguityReason){
    if (ambiguityReason != static_cast<int>(WProbeAmbiguityReason::NotAmbiguous)) return 7;
    const int matches = wDaughterMatchCount(w1, w2, down, up);
    if (matches < 0) return 7;
    if (matches == 2) return 0;
    if (matches == 1) return 1;
    if (wPairContainsIndex(w1, w2, lepB)) return 2;
    if (wPairContainsIndex(w1, w2, hadB)) return 3;
    if (wPairContainsAdditionalFlavour(w1, w2, down, up, hadB, lepB,
                                       w1Flavour, w2Flavour, 5)) return 4;
    if (wPairContainsAdditionalFlavour(w1, w2, down, up, hadB, lepB,
                                       w1Flavour, w2Flavour, 4)) return 5;
    return 6; // radiation or unmatched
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

int fitFlavourCategory(int hadronConeExclTruthLabel){
    if (hadronConeExclTruthLabel == 5) return 2;
    if (hadronConeExclTruthLabel == 4) return 1;
    return 0;
}

int orderedFitFlavourPairCategory(int w1HadronConeExclTruthLabel,
                                  int w2HadronConeExclTruthLabel){
    // Ordered categories are ll, lc, lb, cl, cc, cb, bl, bc, bb.  Keeping
    // W1 as the major coordinate preserves the physical higher-pT/lower-pT
    // orientation without spending two truth axes in every sparse parent.
    return 3 * fitFlavourCategory(w1HadronConeExclTruthLabel)
        + fitFlavourCategory(w2HadronConeExclTruthLabel);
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

float minValidGN2Discriminant(float a, float b){
    if (a == GN2_INVALID_DISCRIMINANT || b == GN2_INVALID_DISCRIMINANT) {
        return GN2_INVALID_DISCRIMINANT;
    }
    return std::min(a, b);
}

float maxValidGN2Discriminant(float a, float b){
    if (a == GN2_INVALID_DISCRIMINANT || b == GN2_INVALID_DISCRIMINANT) {
        return GN2_INVALID_DISCRIMINANT;
    }
    return std::max(a, b);
}

int maxWTagRank(const std::vector<char>& passWP77,
                const std::vector<char>& passWP85,
                const std::vector<char>& passWP90,
                int w1Index,
                int w2Index){
    // Rank is monotonic in b-likeness and is defined from the established
    // fixed-WP decisions: 0 fails WP90, 1 passes WP90 only, 2 passes WP85,
    // and 3 passes WP77. Invalid HyPER assignments use the explicit -1
    // sentinel and must therefore fail every W-jet anti-tag projection.
    const auto validIndex = [&](int index) {
        if (index < 0) return false;
        const auto position = static_cast<std::size_t>(index);
        return position < passWP77.size()
            && position < passWP85.size()
            && position < passWP90.size();
    };
    if (!validIndex(w1Index) || !validIndex(w2Index)) return -1;

    const auto rank = [&](int index) {
        const auto position = static_cast<std::size_t>(index);
        const bool wp77 = static_cast<bool>(passWP77[position]);
        const bool wp85 = static_cast<bool>(passWP85[position]);
        const bool wp90 = static_cast<bool>(passWP90[position]);
        if ((wp77 && !wp85) || (wp85 && !wp90)) {
            throw std::runtime_error(
                "Inconsistent GN2 fixed-WP decisions while deriving max W b-likeness rank"
            );
        }
        if (wp77) return 3;
        if (wp85) return 2;
        if (wp90) return 1;
        return 0;
    };

    return std::max(rank(w1Index), rank(w2Index));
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

float dijetMassFromIndices(const FourVectorContainer& jetContainer, int indexJet1, int indexJet2){
    const int size = static_cast<int>(jetContainer.size());
    if (indexJet1 < 0 || indexJet2 < 0 || indexJet1 >= size || indexJet2 >= size || indexJet1 == indexJet2)
        return -1.0f;
    return static_cast<float>((jetContainer[indexJet1] + jetContainer[indexJet2]).M()/1000.0);
}

int isTauLabel(int hadronConeExclTruthLabel){
    return hadronConeExclTruthLabel == 15 ? 1 : 0;
}

int wPairTauState(int w1HadronConeExclTruthLabel, int w2HadronConeExclTruthLabel){
    return isTauLabel(w1HadronConeExclTruthLabel) + 2 * isTauLabel(w2HadronConeExclTruthLabel);
}

int wPairCorrect(const std::vector<int>& eventJetTruthIndex, int indexJet1, int indexJet2){
    if (eventJetTruthIndex.size() <= 5 || indexJet1 < 0 || indexJet2 < 0 || indexJet1 == indexJet2) return 0;
    const auto matches = [&](std::size_t first, std::size_t second){
        const int down = eventJetTruthIndex[first];
        const int up = eventJetTruthIndex[second];
        return (indexJet1 == down && indexJet2 == up) || (indexJet1 == up && indexJet2 == down);
    };
    return matches(1, 2) || matches(4, 5);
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

bool isValidSVMass(float mass){
    return std::isfinite(mass) && mass > 0.0f;
}

float sVMass(const std::vector<float>& SVMassVec, std::size_t indexJet){
    if (SVMassVec.size() <= indexJet) return -1000.0f;
    const float mass = SVMassVec[indexJet];
    return isValidSVMass(mass) ? mass : -1000.0f;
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
    if (selection[i] && std::abs(eta[i]) < 2.5 && pt[i] >= 20000) {
      forSorting.emplace_back(pt[i], i);
    }
  }

  if (forSorting.empty()) {
    return -1;
  }

  std::sort(forSorting.begin(), forSorting.end(),
            [](const auto& lhs, const auto& rhs) {
              if (lhs.first != rhs.first) return lhs.first > rhs.first;
              // Preserve the documented HyPER/jet ordering for exact pT ties:
              // the jet with the lower original input index is leading.
              return lhs.second < rhs.second;
            });

  return forSorting.front().second;
}

std::size_t acceptedLeadingIndexFromOrder(
    const std::vector<std::size_t>& ptOrder,
    const std::vector<float>& pt,
    const std::vector<float>& eta,
    const std::vector<char>& selection) {
  if (pt.size() != eta.size() || pt.size() != selection.size()) {
    throw std::invalid_argument(
        "Cannot reconstruct accepted leading jet from vectors with different sizes");
  }

  for (const std::size_t index : ptOrder) {
    if (index >= pt.size()) {
      throw std::out_of_range(
          "pT-ordered jet index is outside the input jet collection");
    }
    if (selection[index] && pt[index] >= 20000.0f && std::abs(eta[index]) < 2.5f) {
      return index;
    }
  }
  return static_cast<std::size_t>(-1);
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
// DileptonVariables
// ----------------------------------------------------

namespace DileptonVariables {

std::vector<Lepton> tightLeptons(const std::vector<TLV>& electrons, const std::vector<char>& electronTight,
                                 const std::vector<float>& electronCharge, const std::vector<TLV>& muons,
                                 const std::vector<char>& muonTight, const std::vector<float>& muonCharge){
    std::vector<Lepton> leptons;
    const auto add = [&leptons](const std::vector<TLV>& p4, const std::vector<char>& tight,
                                const std::vector<float>& charge){
        if (p4.size() != tight.size() || p4.size() != charge.size()) {
            throw std::runtime_error("Lepton four-momentum, selection and charge vectors differ in size");
        }
        for (std::size_t i = 0; i < p4.size(); ++i){
            if (tight[i] && p4[i].Pt() >= 25000) leptons.push_back({p4[i], charge[i]});
        }
    };
    add(electrons, electronTight, electronCharge);
    add(muons, muonTight, muonCharge);
    std::stable_sort(leptons.begin(), leptons.end(),
                     [](const Lepton& a, const Lepton& b){ return a.p4.Pt() > b.p4.Pt(); });
    return leptons;
}

float chargeProduct(const std::vector<Lepton>& leptons){
    return leptons.size() == 2 ? leptons[0].charge * leptons[1].charge : 0.0f;
}

float leadingPt(const std::vector<Lepton>& leptons){
    return leptons.empty() ? -1.0f : static_cast<float>(leptons[0].p4.Pt());
}

float dileptonMass(const std::vector<Lepton>& leptons){
    return leptons.size() == 2 ? static_cast<float>((leptons[0].p4 + leptons[1].p4).M() / 1000.0) : -1.0f;
}

int probeIndex::operator()(const std::vector<std::size_t>& jetPtOrder, const std::vector<char>& tagged) const {
    if (jetPtOrder.size() != 2) return -1;
    const std::size_t probe = jetPtOrder[m_probeRank];
    const std::size_t other = jetPtOrder[1 - m_probeRank];
    return tagged.at(other) ? static_cast<int>(probe) : -1;
}

float minLeptonJetMass(const std::vector<TLV>& jets, const std::vector<Lepton>& leptons, int jetIndex){
    if (jetIndex < 0 || leptons.size() != 2) return -1.0f;
    const TLV& jet = jets.at(static_cast<std::size_t>(jetIndex));
    return static_cast<float>(std::min((jet + leptons[0].p4).M(), (jet + leptons[1].p4).M()) / 1000.0);
}

} // namespace DileptonVariables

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
    constexpr float missing = -1000.0f;
    constexpr float oneGeV = 1000.0f;

    if (indexJet1 < 0 || indexJet2 < 0) return missing;
    if (SVMassVec.size() <= static_cast<std::size_t>(indexJet1) ||
        SVMassVec.size() <= static_cast<std::size_t>(indexJet2)) {
        return missing;
    }

    const float mass1 = SVMassVec[indexJet1];
    const float mass2 = SVMassVec[indexJet2];
    const bool valid1 = CommonVariables::isValidSVMass(mass1);
    const bool valid2 = CommonVariables::isValidSVMass(mass2);

    if (valid1 && valid2){
        return std::min(0.5f * (mass1 + mass2), 9.9f * oneGeV);
    }
    if (valid1 && !valid2){
        return std::min(10.0f * oneGeV + mass1, 19.9f * oneGeV);
    }
    if (!valid1 && valid2){
        return std::min(20.0f * oneGeV + mass2, 29.9f * oneGeV);
    }
    return missing;
}

int lightJetsSVState(const std::vector<float>& SVMassVec, int indexJet1, int indexJet2){
    if (indexJet1 < 0 || indexJet2 < 0 ||
        SVMassVec.size() <= static_cast<std::size_t>(indexJet1) ||
        SVMassVec.size() <= static_cast<std::size_t>(indexJet2)) {
        return 3;  // neither jet has a usable SV
    }
    const bool valid1 = CommonVariables::isValidSVMass(SVMassVec[indexJet1]);
    const bool valid2 = CommonVariables::isValidSVMass(SVMassVec[indexJet2]);
    if (valid1 && valid2) return 0;
    if (valid1) return 1;
    if (valid2) return 2;
    return 3;
}

} // namespace MuonVariables
