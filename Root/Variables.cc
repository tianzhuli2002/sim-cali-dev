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

std::vector<int> goodJetFiducialMask(const std::vector<float>& ptVec,
                                     const std::vector<float>& etaVec,
                                     const std::vector<char>& baselineJvt){
    if (ptVec.size() != etaVec.size() || ptVec.size() != baselineJvt.size()) {
        throw std::runtime_error(
            "Jet pT, eta and baseline-JVT vectors are not aligned: "
            + std::to_string(ptVec.size()) + ", "
            + std::to_string(etaVec.size()) + ", "
            + std::to_string(baselineJvt.size()));
    }
    std::vector<int> result(ptVec.size(), 0);
    for (std::size_t jet = 0; jet < ptVec.size(); ++jet) {
        result[jet] = baselineJvt[jet]
            && std::isfinite(ptVec[jet]) && ptVec[jet] >= 20000.f
            && std::isfinite(etaVec[jet]) && std::abs(etaVec[jet]) < 2.5f;
    }
    return result;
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

std::vector<int> topPairPartonTruthIndices(
    const std::vector<float>& recoJetPt,
    const std::vector<int>& matchedJetIndices,
    const std::vector<int>& matchedJetCounts){
    if (matchedJetIndices.size() != 6 || matchedJetCounts.size() != 6) {
        throw std::runtime_error(
            "Top-pair truth-match indices and counts must each contain six parton roles; got "
            + std::to_string(matchedJetIndices.size()) + " indices and "
            + std::to_string(matchedJetCounts.size()) + " counts");
    }
    std::vector<int> result(6, -1);
    for (std::size_t role = 0; role < matchedJetIndices.size(); ++role) {
        const int index = matchedJetIndices[role];
        const int count = matchedJetCounts[role];
        if (count < 0) {
            throw std::runtime_error(
                "Top-pair truth-match count is negative for parton role "
                + std::to_string(role) + ": " + std::to_string(count));
        }
        if (count == 0) {
            if (index != -1) {
                throw std::runtime_error(
                    "Top-pair truth-match index/count disagree for parton role "
                    + std::to_string(role) + ": index=" + std::to_string(index)
                    + ", count=0");
            }
            continue;
        }
        if (index < 0 || static_cast<std::size_t>(index) >= recoJetPt.size()) {
            throw std::runtime_error(
                "Top-pair truth-match index is outside jet_pt_NOSYS for parton role "
                + std::to_string(role) + ": index=" + std::to_string(index)
                + ", nJets=" + std::to_string(recoJetPt.size())
                + ", count=" + std::to_string(count));
        }
        // For multiplicity > 1 the scalar branch records the nearest jet, but
        // does not identify a unique truth link.  Keep that event ambiguous.
        if (count == 1) result[role] = index;
    }
    return result;
}

std::vector<int> topPairPartonTruthCounts(
    int bCount, int w1Count, int w2Count,
    int bbarCount, int w1barCount, int w2barCount){
    return {bCount, w1Count, w2Count, bbarCount, w1barCount, w2barCount};
}

int leptonicTopSideFromWDecayPdgIds(
    int topW1PdgId, int topW2PdgId,
    int antitopW1PdgId, int antitopW2PdgId){
    const auto decayType = [](int first, int second) {
        const int absFirst = std::abs(first);
        const int absSecond = std::abs(second);
        const auto isQuark = [](int pdgId) { return pdgId >= 1 && pdgId <= 5; };
        const auto isChargedLepton = [](int pdgId) {
            return pdgId == 11 || pdgId == 13 || pdgId == 15;
        };
        const auto isNeutrino = [](int pdgId) {
            return pdgId == 12 || pdgId == 14 || pdgId == 16;
        };
        if (isQuark(absFirst) && isQuark(absSecond)) return 0; // hadronic
        if ((isChargedLepton(absFirst) && isNeutrino(absSecond))
            || (isNeutrino(absFirst) && isChargedLepton(absSecond))) {
            return 1; // leptonic, including W -> tau nu
        }
        return -1;
    };

    const int topDecay = decayType(topW1PdgId, topW2PdgId);
    const int antitopDecay = decayType(antitopW1PdgId, antitopW2PdgId);
    if (topDecay == 1 && antitopDecay == 0) return 0;
    if (topDecay == 0 && antitopDecay == 1) return 1;
    // A semileptonic calibration chain has one identifiable leptonic-top b.
    // Fully hadronic and dileptonic events are valid ttbar decays, but neither
    // has a unique leptonic-top side for this coordinate; retain the explicit
    // invalid-side sentinel so downstream truth accounting can count them.
    if ((topDecay == 0 && antitopDecay == 0)
        || (topDecay == 1 && antitopDecay == 1)) return -1;
    throw std::runtime_error(
        "Cannot identify exactly one leptonic top from W daughter PDG IDs: "
        "top=(" + std::to_string(topW1PdgId) + ","
        + std::to_string(topW2PdgId) + "), antitop=("
        + std::to_string(antitopW1PdgId) + ","
        + std::to_string(antitopW2PdgId) + ")");
}

int leptonicTopBMatchedJetIndex(
    int leptonicTopSide,
    const std::vector<int>& partonIndices,
    const std::vector<int>& matchedJetCounts){
    if (leptonicTopSide == -1) return -1; // No unique leptonic-top b in 0W/2W decays.
    if (leptonicTopSide != 0 && leptonicTopSide != 1) {
        throw std::runtime_error(
            "Leptonic top side must be 0 (top) or 1 (antitop); got "
            + std::to_string(leptonicTopSide));
    }
    // The vector producer uses a three-slot all-unmatched sentinel for events
    // without top-role matches; its counts are normalized to six zeros.
    const bool threeSlotAllUnmatched = partonIndices.size() == 3
        && std::all_of(partonIndices.begin(), partonIndices.end(),
                       [](int index) { return index == -1; })
        && matchedJetCounts.size() == 6
        && std::all_of(matchedJetCounts.begin(), matchedJetCounts.end(),
                       [](int count) { return count == 0; });
    if (threeSlotAllUnmatched) return -1;
    if (partonIndices.size() != 6 || matchedJetCounts.size() != 6) {
        throw std::runtime_error(
            "Direct leptonic-b matching requires six top-pair parton roles; got "
            + std::to_string(partonIndices.size()) + " indices and "
            + std::to_string(matchedJetCounts.size()) + " counts");
    }
    const std::size_t bRole = leptonicTopSide == 0 ? 0u : 3u;
    const int count = matchedJetCounts[bRole];
    const int index = partonIndices[bRole];
    if (count < 0) {
        throw std::runtime_error(
            "Direct leptonic-b truth-match count is negative: "
            + std::to_string(count));
    }
    if (count == 0) {
        if (index != -1) {
            throw std::runtime_error(
                "Direct leptonic-b truth-match index/count disagree: index="
                + std::to_string(index) + ", count=0");
        }
        return -1;
    }
    // The six-role index vector intentionally retains only unique matches.
    if (count > 1) {
        if (index != -1) {
            throw std::runtime_error(
                "Non-unique direct leptonic-b match unexpectedly retained an index: "
                + std::to_string(index));
        }
        return -1;
    }
    // Vector matching inputs can report a candidate count without a unique
    // reco-jet index.  Keep that role explicitly unmatched, as the other
    // top-association helpers do, rather than aborting the event processing.
    if (index < 0) return -1;
    return index;
}

bool hasNonUniquePartonMatch(const std::vector<int>& matchedJetCounts){
    if (matchedJetCounts.size() != 6) {
        throw std::runtime_error(
            "Top-pair truth-match counts must contain six parton roles; got "
            + std::to_string(matchedJetCounts.size()));
    }
    for (std::size_t role = 0; role < matchedJetCounts.size(); ++role) {
        if (matchedJetCounts[role] < 0) {
            throw std::runtime_error(
                "Top-pair truth-match count is negative for parton role "
                + std::to_string(role) + ": "
                + std::to_string(matchedJetCounts[role]));
        }
        if (matchedJetCounts[role] > 1) return true;
    }
    return false;
}

bool hasThreeSlotAllUnmatchedTruthSentinel(
    const std::vector<int>& partonIndices,
    const std::vector<int>& partonCandidateCounts){
    if (partonIndices.size() != 3 || partonCandidateCounts.size() != 3) return false;
    for (std::size_t slot = 0; slot < 3; ++slot) {
        if (partonIndices[slot] != -1 || partonCandidateCounts[slot] != 0) return false;
    }
    return true;
}

bool hasThreeSlotTruthUnavailablePlaceholder(
    const std::vector<int>& partonIndices,
    const std::vector<int>& partonCandidateCounts){
    if (partonIndices.size() != 3 || partonCandidateCounts.size() != 3) return false;
    for (std::size_t slot = 0; slot < 3; ++slot) {
        if (partonIndices[slot] != -1 || partonCandidateCounts[slot] != 1) return false;
    }
    return true;
}

std::vector<int> partonMatchCountsFromIndices(
    const std::vector<int>& partonIndices,
    const std::vector<int>& partonCandidateCounts,
    const std::vector<float>& recoJetPt){
    if (hasThreeSlotAllUnmatchedTruthSentinel(partonIndices, partonCandidateCounts)
        || hasThreeSlotTruthUnavailablePlaceholder(partonIndices, partonCandidateCounts)) {
        return std::vector<int>(6, 0);
    }
    if (partonIndices.size() != 6 || partonCandidateCounts.size() != 6) {
        throw std::runtime_error(
            "event_jet_truth_idx and event_jet_truth_candidates must each contain six roles; got "
            + std::to_string(partonIndices.size()) + " indices and "
            + std::to_string(partonCandidateCounts.size()) + " candidate counts");
    }
    for (std::size_t role = 0; role < partonIndices.size(); ++role) {
        if (partonIndices[role] < -1) {
            throw std::runtime_error(
                "event_jet_truth_idx contains an invalid negative jet index for parton role "
                + std::to_string(role) + ": " + std::to_string(partonIndices[role]));
        }
        if (partonCandidateCounts[role] < 0) {
            throw std::runtime_error(
                "event_jet_truth_candidates contains a negative role count for parton role "
                + std::to_string(role) + ": " + std::to_string(partonCandidateCounts[role]));
        }
        if (partonIndices[role] >= 0 && partonCandidateCounts[role] == 0) {
            throw std::runtime_error(
                "event_jet_truth_idx and event_jet_truth_candidates disagree for parton role "
                + std::to_string(role) + ": index="
                + std::to_string(partonIndices[role]) + " candidates="
                + std::to_string(partonCandidateCounts[role]));
        }
        if (partonIndices[role] >= 0
            && static_cast<std::size_t>(partonIndices[role]) >= recoJetPt.size()) {
            throw std::runtime_error(
                "event_jet_truth_idx is outside jet_pt_NOSYS for parton role "
                + std::to_string(role) + ": index="
                + std::to_string(partonIndices[role]) + " jets="
                + std::to_string(recoJetPt.size()));
        }
    }
    return partonCandidateCounts;
}

std::vector<int> jetTopAssociationStatus(
    const std::vector<int>& partonIndices,
    const std::vector<int>& partonCandidateCounts,
    std::size_t recoJetCount){
    std::vector<int> status(recoJetCount, -1);
    if (hasThreeSlotAllUnmatchedTruthSentinel(partonIndices, partonCandidateCounts)) {
        return std::vector<int>(recoJetCount, 0);
    }
    if (hasThreeSlotTruthUnavailablePlaceholder(partonIndices, partonCandidateCounts)) {
        return status;
    }
    const bool expandedAllUnmatchedSentinel = partonIndices.size() == 3
        && partonCandidateCounts.size() == 6
        && std::all_of(partonIndices.begin(), partonIndices.end(),
                       [](int index) { return index == -1; })
        && std::all_of(partonCandidateCounts.begin(), partonCandidateCounts.end(),
                       [](int count) { return count == 0; });
    if (expandedAllUnmatchedSentinel) return std::vector<int>(recoJetCount, 0);
    if (partonIndices.size() != 6 || partonCandidateCounts.size() != 6) {
        throw std::runtime_error(
            "Top association requires six producer-supported roles; got "
            + std::to_string(partonIndices.size()) + " indices and "
            + std::to_string(partonCandidateCounts.size()) + " candidate counts");
    }
    bool incompleteRole = false;
    for (std::size_t role = 0; role < 6; ++role) {
        const int index = partonIndices[role];
        const int candidates = partonCandidateCounts[role];
        if (index < -1 || candidates < 0 || (index >= 0 && candidates == 0)) {
            throw std::runtime_error(
                "Malformed top association for role " + std::to_string(role)
                + ": index=" + std::to_string(index)
                + " candidates=" + std::to_string(candidates));
        }
        if (index >= 0) {
            if (static_cast<std::size_t>(index) >= recoJetCount) {
                throw std::runtime_error(
                    "Top association index is outside the reco-jet vectors for role "
                    + std::to_string(role) + ": index=" + std::to_string(index)
                    + " jets=" + std::to_string(recoJetCount));
            }
            status[static_cast<std::size_t>(index)] = 1;
        } else if (candidates > 0) {
            // The producer reports candidates but no unique reco-jet index.
            incompleteRole = true;
        }
    }
    for (int& state : status) {
        if (state != 1) state = incompleteRole ? -1 : 0;
    }
    return status;
}

std::vector<int> jetTopRoleMask(const std::vector<int>& partonIndices,
                                std::size_t recoJetCount){
    std::vector<int> masks(recoJetCount, 0);
    if (partonIndices.size() != 6) return masks;
    for (std::size_t role = 0; role < 6; ++role) {
        const int index = partonIndices[role];
        if (index >= 0 && static_cast<std::size_t>(index) < recoJetCount) {
            masks[static_cast<std::size_t>(index)] |= (1 << role);
        }
    }
    return masks;
}

int hadronicTopSideFromMatchCounts(const std::vector<int>& matchedJetCounts){
    if (matchedJetCounts.size() != 6) {
        throw std::runtime_error(
            "Top-parton truth-match counts must contain six roles; got "
            + std::to_string(matchedJetCounts.size()));
    }
    for (std::size_t role = 0; role < matchedJetCounts.size(); ++role) {
        if (matchedJetCounts[role] < 0) {
            throw std::runtime_error(
                "Top-pair truth-match count is negative for parton role "
                + std::to_string(role) + ": "
                + std::to_string(matchedJetCounts[role]));
        }
    }
    const int topWMatches = matchedJetCounts[1] + matchedJetCounts[2];
    const int antitopWMatches = matchedJetCounts[4] + matchedJetCounts[5];
    if (topWMatches > 0 && antitopWMatches == 0) return 0;
    if (antitopWMatches > 0 && topWMatches == 0) return 1;
    return -1;
}

int wProbeTopSideMatchState(const std::vector<int>& matchedJetCounts){
    if (matchedJetCounts.size() != 6) {
        throw std::runtime_error(
            "Top-parton truth-match counts must contain six roles; got "
            + std::to_string(matchedJetCounts.size()));
    }
    for (std::size_t role = 0; role < matchedJetCounts.size(); ++role) {
        if (matchedJetCounts[role] < 0) {
            throw std::runtime_error(
                "Top-parton truth-match count is negative for parton role "
                + std::to_string(role) + ": "
                + std::to_string(matchedJetCounts[role]));
        }
    }
    const int topWMatches = matchedJetCounts[1] + matchedJetCounts[2];
    const int antitopWMatches = matchedJetCounts[4] + matchedJetCounts[5];
    if (topWMatches > 0 && antitopWMatches == 0) return 0;
    if (topWMatches == 0 && antitopWMatches > 0) return 1;
    if (topWMatches == 0 && antitopWMatches == 0) return 2;
    return 3;
}

std::vector<int> hadronicTopOriginRoleIndices(
    const std::vector<int>& partonIndices,
    const std::vector<int>& matchedJetCounts){
    const bool threeSlotUnavailable = partonIndices.size() == 3
        && std::all_of(partonIndices.begin(), partonIndices.end(),
                       [](int index) { return index == -1; });
    if (threeSlotUnavailable) {
        if (matchedJetCounts.size() != 6
            || std::any_of(matchedJetCounts.begin(), matchedJetCounts.end(),
                           [](int count) { return count != 0; })) {
            throw std::runtime_error(
                "Three-slot all-unmatched truth sentinel requires six normalized zero role counts");
        }
        return std::vector<int>(4, -1);
    }
    if (partonIndices.size() != 6) {
        throw std::runtime_error(
            "Top-parton truth-index vector must contain six parton roles; got "
            + std::to_string(partonIndices.size()));
    }
    if (matchedJetCounts.size() != 6) {
        throw std::runtime_error(
            "Top-parton truth-match counts must contain six roles; got "
            + std::to_string(matchedJetCounts.size()));
    }
    const int side = hadronicTopSideFromMatchCounts(matchedJetCounts);
    if (side < 0) return std::vector<int>(4, -1);

    const std::array<std::size_t, 4> roles = side == 0
        ? std::array<std::size_t, 4>{{1, 2, 0, 3}}
        : std::array<std::size_t, 4>{{4, 5, 3, 0}};
    std::vector<int> result(4, -1);
    for (std::size_t role = 0; role < roles.size(); ++role) {
        const std::size_t partonRole = roles[role];
        if (matchedJetCounts[partonRole] == 1) {
            result[role] = partonIndices[partonRole];
        }
    }
    return result;
}

int bLepTopOrigin(int bLepIndex,
                  const std::vector<int>& partonIndices,
                  const std::vector<int>& matchedJetCounts,
                  int bLepTruthFlavour,
                  int recoJetCount,
                  bool hasTruthMatchingInput){
    constexpr int correctLeptonicTopB = 0;
    constexpr int hadronicTopB = 1;
    constexpr int wDaughter = 2;
    constexpr int additionalB = 3;
    constexpr int additionalC = 4;
    constexpr int unmatchedOrRadiation = 5;
    constexpr int ambiguous = 6;

    if (!hasTruthMatchingInput) return ambiguous;
    const bool threeSlotUnavailable = partonIndices.size() == 3
        && std::all_of(partonIndices.begin(), partonIndices.end(),
                       [](int index) { return index == -1; });
    if (threeSlotUnavailable && matchedJetCounts.size() == 6
        && std::all_of(matchedJetCounts.begin(), matchedJetCounts.end(),
                       [](int count) { return count == 0; })) {
        return ambiguous;
    }
    if (partonIndices.size() != 6 || matchedJetCounts.size() != 6) {
        throw std::runtime_error(
            "bLep top-origin classification requires six top-parton indices and match counts");
    }
    if (recoJetCount < 0 || bLepIndex < 0 || bLepIndex >= recoJetCount) {
        return ambiguous;
    }
    for (std::size_t role = 0; role < 6; ++role) {
        const int index = partonIndices[role];
        const int count = matchedJetCounts[role];
        if (index < -1 || (index >= 0 && index >= recoJetCount) || count < 0) {
            throw std::runtime_error(
                "Invalid top-parton match while classifying bLep origin at role "
                + std::to_string(role));
        }
    }

    std::vector<std::size_t> matchedRoles;
    for (std::size_t role = 0; role < 6; ++role) {
        if (partonIndices[role] != bLepIndex || matchedJetCounts[role] == 0) continue;
        if (matchedJetCounts[role] != 1) return ambiguous;
        matchedRoles.push_back(role);
    }
    if (matchedRoles.size() > 1) return ambiguous;
    if (matchedRoles.size() == 1) {
        const std::size_t role = matchedRoles.front();
        if (role == 1 || role == 2 || role == 4 || role == 5) return wDaughter;
        if (role != 0 && role != 3) return ambiguous;

        const int hadronicSide = hadronicTopSideFromMatchCounts(matchedJetCounts);
        if (hadronicSide < 0) return ambiguous;
        const std::size_t hadronicBRole = hadronicSide == 0 ? 0 : 3;
        const std::size_t leptonicBRole = hadronicSide == 0 ? 3 : 0;
        if (role == leptonicBRole) return correctLeptonicTopB;
        if (role == hadronicBRole) return hadronicTopB;
        return ambiguous;
    }

    // An unmatched b/c jet is called additional only when the top b roles and
    // the hadronic W daughters are all uniquely assigned to other jets.
    // Otherwise a missing or ambiguous top-parton match could be the bLep jet.
    const int hadronicSide = hadronicTopSideFromMatchCounts(matchedJetCounts);
    if (hadronicSide < 0) return ambiguous;
    const std::array<std::size_t, 4> requiredRoles = hadronicSide == 0
        ? std::array<std::size_t, 4>{{0, 3, 1, 2}}
        : std::array<std::size_t, 4>{{0, 3, 4, 5}};
    std::array<int, 4> requiredIndices{};
    for (std::size_t i = 0; i < requiredRoles.size(); ++i) {
        const std::size_t role = requiredRoles[i];
        if (matchedJetCounts[role] != 1 || partonIndices[role] < 0) return ambiguous;
        requiredIndices[i] = partonIndices[role];
        if (requiredIndices[i] == bLepIndex) return ambiguous;
        for (std::size_t j = 0; j < i; ++j) {
            if (requiredIndices[j] == requiredIndices[i]) return ambiguous;
        }
    }

    if (bLepTruthFlavour == 5) return additionalB;
    if (bLepTruthFlavour == 4) return additionalC;
    if (bLepTruthFlavour < 0) return ambiguous;
    return unmatchedOrRadiation;
}

int bLepTopOriginReason(int bLepIndex,
                        const std::vector<int>& partonIndices,
                        const std::vector<int>& matchedJetCounts,
                        int bLepTruthFlavour,
                        int recoJetCount,
                        bool hasTruthMatchingInput){
    if (bLepTopOrigin(bLepIndex, partonIndices, matchedJetCounts,
                      bLepTruthFlavour, recoJetCount, hasTruthMatchingInput) != 6) {
        return 0;
    }
    if (!hasTruthMatchingInput) return 1;
    const bool threeSlotUnavailable = partonIndices.size() == 3
        && std::all_of(partonIndices.begin(), partonIndices.end(),
                       [](int index) { return index == -1; });
    if (threeSlotUnavailable && matchedJetCounts.size() == 6
        && std::all_of(matchedJetCounts.begin(), matchedJetCounts.end(),
                       [](int count) { return count == 0; })) {
        return 1;
    }
    if (recoJetCount < 0 || bLepIndex < 0 || bLepIndex >= recoJetCount) return 2;

    std::vector<std::size_t> matchedRoles;
    for (std::size_t role = 0; role < 6; ++role) {
        if (partonIndices[role] != bLepIndex || matchedJetCounts[role] == 0) continue;
        if (matchedJetCounts[role] != 1) return 3;
        matchedRoles.push_back(role);
    }
    if (matchedRoles.size() > 1) return 4;
    const int hadronicSide = hadronicTopSideFromMatchCounts(matchedJetCounts);
    if (hadronicSide < 0) return 5;
    if (matchedRoles.size() == 1) return 7;

    const std::array<std::size_t, 4> requiredRoles = hadronicSide == 0
        ? std::array<std::size_t, 4>{{0, 3, 1, 2}}
        : std::array<std::size_t, 4>{{0, 3, 4, 5}};
    std::array<int, 4> requiredIndices{};
    for (std::size_t i = 0; i < requiredRoles.size(); ++i) {
        const std::size_t role = requiredRoles[i];
        if (matchedJetCounts[role] != 1 || partonIndices[role] < 0) return 6;
        requiredIndices[i] = partonIndices[role];
        if (requiredIndices[i] == bLepIndex) return 6;
        for (std::size_t j = 0; j < i; ++j) {
            if (requiredIndices[j] == requiredIndices[i]) return 6;
        }
    }
    if (bLepTruthFlavour < 0) return 7;
    return 7;
}

int topReconstructionMechanism(int bHad, int w1, int w2,
                               int down, int up, int hadB, int lepB,
                               const std::vector<float>& recoJetPt){
    const int selected[] = {bHad, w1, w2};
    const int roles[] = {down, up, hadB, lepB};
    const auto validIndex = [&recoJetPt](int index) {
        return index >= 0 && static_cast<std::size_t>(index) < recoJetPt.size();
    };
    for (const int index : selected) {
        if (!validIndex(index)) return 3;
    }
    for (const int index : roles) {
        if (!validIndex(index)) return 3;
    }
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = i + 1; j < 3; ++j) {
            if (selected[i] == selected[j]) return 3;
        }
    }
    for (std::size_t i = 0; i < 4; ++i) {
        for (std::size_t j = i + 1; j < 4; ++j) {
            if (roles[i] == roles[j]) return 3;
        }
    }

    if (w1 == lepB || w2 == lepB) return 2;

    const bool selectedIsHadronicSet =
        (bHad == down || bHad == up || bHad == hadB)
        && (w1 == down || w1 == up || w1 == hadB)
        && (w2 == down || w2 == up || w2 == hadB);
    if (selectedIsHadronicSet) return bHad == hadB ? 3 : 0;
    return 1;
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
                          int w1Flavour, int w2Flavour,
                          bool nonUniqueRecoMatch,
                          int hadronicTopSide,
                          bool missingWLinksAreUnmatched,
                          bool truthMatchingAvailable, bool isData){
    using Reason = WProbeAmbiguityReason;
    if (isData) return static_cast<int>(Reason::DataNotApplicable);
    if (!truthMatchingAvailable) return static_cast<int>(Reason::UnavailableTruthMatchingInput);
    if (w1 < 0) return static_cast<int>(Reason::InvalidW1Index);
    if (w2 < 0) return static_cast<int>(Reason::InvalidW2Index);
    if (nonUniqueRecoMatch) return static_cast<int>(Reason::NonUniqueRecoMatch);
    if (missingWLinksAreUnmatched && hadronicTopSide < 0) {
        return static_cast<int>(Reason::AmbiguousHadronicTopSide);
    }
    if (!missingWLinksAreUnmatched && down < 0) {
        return static_cast<int>(Reason::UnavailableDownWDaughter);
    }
    if (!missingWLinksAreUnmatched && up < 0) {
        return static_cast<int>(Reason::UnavailableUpWDaughter);
    }
    if (down >= 0 && up >= 0 && down == up) {
        return static_cast<int>(Reason::DuplicatedWDaughterIndex);
    }

    const int availableRoles[] = {down, up, hadB, lepB};
    for (std::size_t left = 0; left < 4; ++left) {
        if (availableRoles[left] < 0) continue;
        for (std::size_t right = left + 1; right < 4; ++right) {
            if (availableRoles[right] >= 0
                && availableRoles[left] == availableRoles[right]) {
                return static_cast<int>(Reason::OverlappingTruthRoleIndices);
            }
        }
    }
    if (missingWLinksAreUnmatched
        && !wPairContainsIndex(w1, w2, hadB)
        && !wPairContainsIndex(w1, w2, lepB)) {
        const auto isUnassignedHeavyFlavour = [down, up, hadB, lepB](
            int index, int flavour) {
            return index >= 0 && (flavour == 4 || flavour == 5)
                && index != down && index != up && index != hadB && index != lepB;
        };
        const bool hasUnassignedHeavyFlavour =
            isUnassignedHeavyFlavour(w1, w1Flavour)
            || isUnassignedHeavyFlavour(w2, w2Flavour);
        // An unmatched b/c jet can be a top b whose reco link is absent.  Call
        // it additional heavy flavour only when both top-b roles are linked.
        if (hasUnassignedHeavyFlavour && hadB < 0) {
            return static_cast<int>(Reason::UnavailableHadronicTopB);
        }
        if (hasUnassignedHeavyFlavour && lepB < 0) {
            return static_cast<int>(Reason::UnavailableLeptonicTopB);
        }
    }
    const int matches = missingWLinksAreUnmatched
        ? wDaughterMatchCountAllowMissing(w1, w2, down, up)
        : wDaughterMatchCount(w1, w2, down, up);
    if (matches > 0) return static_cast<int>(Reason::NotAmbiguous);
    if (!missingWLinksAreUnmatched && hadB < 0) {
        return static_cast<int>(Reason::UnavailableHadronicTopB);
    }
    if (!missingWLinksAreUnmatched && lepB < 0) {
        return static_cast<int>(Reason::UnavailableLeptonicTopB);
    }
    if (matches == 0) return static_cast<int>(Reason::NotAmbiguous);
    return static_cast<int>(Reason::OtherInconsistentInput);
}

int wDaughterMatchCount(int w1, int w2, int down, int up){
    if (w1 < 0 || w2 < 0 || down < 0 || up < 0 || down == up) return -1;
    return static_cast<int>(w1 == down || w2 == down)
         + static_cast<int>(w1 == up || w2 == up);
}

int wDaughterMatchCountAllowMissing(int w1, int w2, int down, int up){
    if (w1 < 0 || w2 < 0 || w1 == w2) return -1;
    if (down >= 0 && up >= 0 && down == up) return -1;
    return static_cast<int>(down >= 0 && (w1 == down || w2 == down))
         + static_cast<int>(up >= 0 && (w1 == up || w2 == up));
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
                       int w1Flavour, int w2Flavour, int ambiguityReason,
                       bool missingWLinksAreUnmatched){
    if (ambiguityReason != static_cast<int>(WProbeAmbiguityReason::NotAmbiguous)) return 7;
    const int matches = missingWLinksAreUnmatched
        ? wDaughterMatchCountAllowMissing(w1, w2, down, up)
        : wDaughterMatchCount(w1, w2, down, up);
    if (matches < 0) return 7;
    const bool containsLeptonicTopB = wPairContainsIndex(w1, w2, lepB);
    const bool containsHadronicTopB = wPairContainsIndex(w1, w2, hadB);
    if (containsLeptonicTopB && containsHadronicTopB) return 7;
    // Classify b contamination before W-daughter matches: a mixed pair with
    // one genuine W daughter and one top b is a top-b background, not a
    // one-daughter signal pair.
    if (containsLeptonicTopB) return 2;
    if (containsHadronicTopB) return 3;
    if (wPairContainsAdditionalFlavour(w1, w2, down, up, hadB, lepB,
                                       w1Flavour, w2Flavour, 5)) return 4;
    if (wPairContainsAdditionalFlavour(w1, w2, down, up, hadB, lepB,
                                       w1Flavour, w2Flavour, 4)) return 5;
    if (matches == 2) return 0;
    if (matches == 1) return 1;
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

int wProbeC65RawGN2State(double w1Rank, double w2Rank,
                         double w1RawGN2, double w2RawGN2){
    double activeRawGN2 = GN2_INVALID_DISCRIMINANT;
    if (w1Rank == 6.0 && w2Rank == 1.0) activeRawGN2 = w1RawGN2;
    else if (w1Rank == 1.0 && w2Rank == 6.0) activeRawGN2 = w2RawGN2;
    else return -1;

    if (!std::isfinite(activeRawGN2)
        || activeRawGN2 == GN2_INVALID_DISCRIMINANT) return 2;
    return activeRawGN2 < 6.0 ? 0 : 1;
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

float wPairMassFromIndices(const FourVectorContainer& jets, int w1, int w2){
    if (w1 < 0 || w2 < 0 || w1 == w2 ||
        static_cast<std::size_t>(w1) >= jets.size() || static_cast<std::size_t>(w2) >= jets.size()) return -1.0f;
    const double mass = (jets[w1] + jets[w2]).M()/1000.0;
    return std::isfinite(mass) && mass >= 0 ? static_cast<float>(mass) : -1.0f;
}

float hadronicTopMassFromIndices(const FourVectorContainer& jets, int bhad, int w1, int w2){
    if (bhad < 0 || static_cast<std::size_t>(bhad) >= jets.size() || bhad == w1 || bhad == w2 ||
        wPairMassFromIndices(jets, w1, w2) < 0) return -1.0f;
    const double mass = (jets[bhad] + jets[w1] + jets[w2]).M()/1000.0;
    return std::isfinite(mass) && mass >= 0 ? static_cast<float>(mass) : -1.0f;
}

float hadronicTopRoleSwapDeltaChi2(const FourVectorContainer& jets,
                                   int bhad, int w1, int w2){
    constexpr double wMass = 80.379;
    constexpr double topMass = 172.5;
    constexpr double sigmaW = 15.0;
    constexpr double sigmaTop = 25.0;
    constexpr float invalid = -999.0f;

    const float nominalW = wPairMassFromIndices(jets, w1, w2);
    const float nominalTop = hadronicTopMassFromIndices(jets, bhad, w1, w2);
    const float swapW1 = wPairMassFromIndices(jets, bhad, w2);
    const float swapTopW1 = hadronicTopMassFromIndices(jets, w1, bhad, w2);
    const float swapW2 = wPairMassFromIndices(jets, w1, bhad);
    const float swapTopW2 = hadronicTopMassFromIndices(jets, w2, w1, bhad);
    if (nominalW < 0.0f || nominalTop < 0.0f || swapW1 < 0.0f
        || swapTopW1 < 0.0f || swapW2 < 0.0f || swapTopW2 < 0.0f) {
        return invalid;
    }

    const auto chi2 = [=](double candidateW, double candidateTop) {
        const double wPull = (candidateW - wMass) / sigmaW;
        const double topPull = (candidateTop - topMass) / sigmaTop;
        return wPull * wPull + topPull * topPull;
    };
    const double nominal = chi2(nominalW, nominalTop);
    const double bestSwap = std::min(chi2(swapW1, swapTopW1),
                                     chi2(swapW2, swapTopW2));
    const double delta = nominal - bestSwap;
    return std::isfinite(delta) ? static_cast<float>(delta) : invalid;
}

float fourVectorEnergyFromIndex(const FourVectorContainer& jets, int index){
    if (index < 0 || static_cast<std::size_t>(index) >= jets.size()) return -1.0f;
    const double energyGeV = jets[index].E() / 1000.0;
    return std::isfinite(energyGeV) && energyGeV >= 0.0
        ? static_cast<float>(energyGeV) : -1.0f;
}

float wMassDistance(float mass){
    return std::isfinite(mass) && mass >= 0 ? std::abs(mass - 80.379f) : -1.0f;
}

float topMassDistance(float mass){
    return std::isfinite(mass) && mass >= 0 ? std::abs(mass - 172.5f) : -1.0f;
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
    // LOG(WARNING) << "No valid jets found! Returning 0.";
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
