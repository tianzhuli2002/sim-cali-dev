#pragma once

#include <vector>
#include <array>
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <type_traits>
#include "Math/Vector4D.h"
#include "ROOT/RDataFrame.hxx"
#include "SelectionCuts.h"
#include "FastFrames/MainFrame.h"
#include "Math/VectorUtil.h"
#include "ROOT/RVec.hxx"
//#include "FastFrames/DefineHelpers.h"


using TLV = ROOT::Math::PtEtaPhiEVector;
//using TLV = ROOT::Math::LorentzVector<ROOT::Math::PtEtaPhiE4D<double>>;
//using sorted_particle_1sel = ROOT::VecOps::RVec<TLV>;
// Variables used in both channels
namespace CommonVariables {

    bool charToBool(Char_t myVariable);
    float returnValue(float myVariable);
    bool dummyBool();

    class isSampleTTbarSL {
        public:
        isSampleTTbarSL(int dsid = -1) : m_dsid(dsid) {}
        bool operator()() const {
            return (m_dsid == 601229) || (m_dsid == 410470) || (m_dsid == 601414) ||
                   (m_dsid == 411233) || (m_dsid == 411234) || (m_dsid == 411235) ||
                   (m_dsid == 411236) || (m_dsid == 411237) || (m_dsid == 411238) ||
                   (m_dsid == 411239) || (m_dsid == 410155) || (m_dsid == 410156) ||
                   (m_dsid == 410157) || (m_dsid == 410158) || (m_dsid == 410159);
        }
        private:
        int m_dsid;
    };

    // DeltaPhi, DeltaEta, DeltaR
    float DeltaPhi(const float phi1, const float phi2);
    float DeltaEta(const float eta1, const float eta2);
    float DeltaR(const float DeltaEta, const float DeltaPhi);
    bool PassQuantile(const double quantile, const std::vector<float>& ptSortedVec);
    std::vector<float> transverseMass(const std::vector<float>& particlePt,
                                      const std::vector<float>& particlePhi,
                                      const float met_pt, const float met_phi);

    int nGoodLeptons(const std::vector<float>& ptVec,
                     const std::vector<char>& selected1,
                     const std::vector<char>& selected2);

    int nGoodJets(const std::vector<float>& ptVec,
                  const std::vector<char>& selected1,
                  const std::vector<char>& selected2);

    // Calibration good-jet mask with the study's common |eta| fiducial cut.
    // pT is stored in MeV; the output stays aligned with the input jet vectors.
    std::vector<int> goodJetFiducialMask(const std::vector<float>& ptVec,
                                         const std::vector<float>& etaVec,
                                         const std::vector<char>& baselineJvt);

    int nBJets(const std::vector<std::size_t>& ptIndices,
               const std::vector<char>& bTagDecisions);

    std::vector<std::size_t> indexPtOrderedGoodOneSelec(const std::vector<float>& ptVec,
                                                        const std::vector<char>& selection);

    std::vector<std::size_t> indexPtOrderedGoodTwoSelec(const std::vector<float>& ptVec,
                                                        const std::vector<char>& selection1,
                                                        const std::vector<char>& selection2);

    // The six-role top-pair matcher stores the closest reco-jet index and the
    // number of jets within its matching cone for each after-FSR decay parton.
    // Preserve only unique links in the six-slot event_jet_truth_idx convention.
    std::vector<int> topPairPartonTruthIndices(
        const std::vector<float>& recoJetPt,
        const std::vector<int>& matchedJetIndices,
        const std::vector<int>& matchedJetCounts);
    std::vector<int> topPairPartonTruthCounts(
        int bCount, int w1Count, int w2Count,
        int bbarCount, int w1barCount, int w2barCount);
    // Truth decay classification uses the generator W daughters directly:
    // 0=top is leptonic, 1=antitop is leptonic.  Throws unless exactly one
    // side is hadronic (two quarks) and the other is leptonic (charged lepton
    // plus neutrino).
    int leptonicTopSideFromWDecayPdgIds(
        int topW1PdgId, int topW2PdgId,
        int antitopW1PdgId, int antitopW2PdgId);
    int leptonicTopBMatchedJetIndex(
        int leptonicTopSide,
        const std::vector<int>& partonIndices,
        const std::vector<int>& matchedJetCounts);
    bool hasNonUniquePartonMatch(const std::vector<int>& matchedJetCounts);
    bool hasThreeSlotAllUnmatchedTruthSentinel(
        const std::vector<int>& partonIndices,
        const std::vector<int>& partonCandidateCounts);
    bool hasThreeSlotTruthUnavailablePlaceholder(
        const std::vector<int>& partonIndices,
        const std::vector<int>& partonCandidateCounts);
    std::vector<int> partonMatchCountsFromIndices(
        const std::vector<int>& partonIndices,
        const std::vector<int>& partonCandidateCounts,
        const std::vector<float>& recoJetPt);
    // Association status: 1=top-associated, 0=known non-top-associated,
    // -1=association unavailable. Unassigned jets remain unknown if a role
    // has candidates but no unique producer-supplied reco-jet index.
    std::vector<int> jetTopAssociationStatus(
        const std::vector<int>& partonIndices,
        const std::vector<int>& partonCandidateCounts,
        std::size_t recoJetCount);
    std::vector<int> jetTopRoleMask(const std::vector<int>& partonIndices,
                                    std::size_t recoJetCount);
    int hadronicTopSideFromMatchCounts(const std::vector<int>& matchedJetCounts);
    // 0=top W side only, 1=antitop W side only, 2=no W side matches, 3=both sides.
    int wProbeTopSideMatchState(const std::vector<int>& matchedJetCounts);
    std::vector<int> hadronicTopOriginRoleIndices(
        const std::vector<int>& partonIndices,
        const std::vector<int>& matchedJetCounts);
    // 0=correct leptonic-top b, 1=hadronic-top b, 2=W daughter,
    // 3=additional b, 4=additional c, 5=unmatched/radiation, 6=ambiguous.
    int bLepTopOrigin(int bLepIndex,
                      const std::vector<int>& partonIndices,
                      const std::vector<int>& matchedJetCounts,
                      int bLepTruthFlavour,
                      int recoJetCount,
                      bool hasTruthMatchingInput);
    // 0=origin is not ambiguous, 1=truth input unavailable, 2=invalid bLep
    // index, 3=non-unique match to bLep, 4=multiple top roles on bLep,
    // 5=hadronic top side unresolved, 6=required top-role matches incomplete
    // or overlapping, 7=other unclassified ambiguity.
    int bLepTopOriginReason(int bLepIndex,
                            const std::vector<int>& partonIndices,
                            const std::vector<int>& matchedJetCounts,
                            int bLepTruthFlavour,
                            int recoJetCount,
                            bool hasTruthMatchingInput);
    // 0=hadronic role permutation, 1=wrong triplet, 2=leptonic-top b in W,
    // 3=ambiguous/other. Reco indices are checked against recoJetPt.
    int topReconstructionMechanism(int bHad, int w1, int w2,
                                   int down, int up, int hadB, int lepB,
                                   const std::vector<float>& recoJetPt);

    int getHyPERbLepIndex(const std::vector<int>& HyPER_indices);
    int getHyPERbHadIndex(const std::vector<int>& TopHad_HyPER_indices,
                          const std::vector<int>& WHad_HyPER_indices);
    int getHyPERW1Index(const std::vector<int>& HyPER_indices,
                        const std::vector<float>& ptVec);
    int getHyPERW2Index(const std::vector<int>& HyPER_indices,
                        const std::vector<float>& ptVec);
    int regionDependentProbeIndex(const char& isMuonEvent,
                                  const char& isElectronEvent,
                                  const int electronProbeIndex,
                                  const int muonProbeIndex);

    std::vector<float> GN2BDiscriminant(const std::vector<float>& pu,
                                        const std::vector<float>& pb,
                                        const std::vector<float>& pc,
                                        const std::vector<float>& ptau);
    float gn2ProbabilityAtIndex(const std::vector<float>& probabilities, int index);
    float gn2LightProbability(float pu, float ptau);
    float gn2ProbabilitySum(float pb, float pc, float pu, float ptau);
    float gn2CvsB(float pb, float pc);
    float gn2LogCOverB(float pb, float pc);
    float gn2CVsLight(float pc, float plight);
    float gn2CVsU(float pc, float pu);
    float gn2LogCOverLight(float pc, float plight);
    int gn2ProbabilityStatus(int index,
                             const std::vector<float>& pb,
                             const std::vector<float>& pc,
                             const std::vector<float>& pu,
                             const std::vector<float>& ptau);
    float wProbeD1c(float w1CvsLight, int w1Status,
                    float w2CvsLight, int w2Status);
    int wProbeD1cStatus(int w1Status, int w2Status);
    // Pair-level charm/light probabilities.  These use the same conditional
    // c_vs_light inputs as wProbeD1c; invalid W probabilities return -1.
    float wProbePll(float w1CvsLight, int w1Status,
                    float w2CvsLight, int w2Status);
    float wProbePlc(float w1CvsLight, int w1Status,
                    float w2CvsLight, int w2Status);
    float wProbePcl(float w1CvsLight, int w1Status,
                    float w2CvsLight, int w2Status);
    float wProbePcc(float w1CvsLight, int w1Status,
                    float w2CvsLight, int w2Status);
    float wProbeExact1c(float w1CvsLight, int w1Status,
                        float w2CvsLight, int w2Status);
    float wProbeExact1cVsLl(float w1CvsLight, int w1Status,
                            float w2CvsLight, int w2Status);
    enum class WProbeAmbiguityReason : int {
        NotAmbiguous = 0,
        InvalidW1Index = 1,
        InvalidW2Index = 2,
        UnavailableDownWDaughter = 3,
        UnavailableUpWDaughter = 4,
        DuplicatedWDaughterIndex = 5,
        UnavailableHadronicTopB = 6,
        UnavailableLeptonicTopB = 7,
        OverlappingTruthRoleIndices = 8,
        UnavailableTruthMatchingInput = 9,
        DataNotApplicable = 10,
        OtherInconsistentInput = 11,
        NonUniqueRecoMatch = 12,
        AmbiguousHadronicTopSide = 13,
    };
    int wProbeAmbiguityReason(int w1, int w2, int down, int up, int hadB, int lepB,
                              int w1Flavour, int w2Flavour,
                              bool nonUniqueRecoMatch,
                              int hadronicTopSide,
                              bool missingWLinksAreUnmatched,
                              bool truthMatchingAvailable, bool isData);
    int wDaughterMatchCount(int w1, int w2, int down, int up);
    int wDaughterMatchCountAllowMissing(int w1, int w2, int down, int up);
    bool wPairContainsIndex(int w1, int w2, int index);
    bool wPairContainsAdditionalFlavour(int w1, int w2, int down, int up,
                                        int hadB, int lepB, int w1Flavour,
                                        int w2Flavour, int targetFlavour);
    int wPairPrimaryOrigin(int w1, int w2, int down, int up, int hadB, int lepB,
                           int w1Flavour, int w2Flavour, int ambiguityReason,
                           bool missingWLinksAreUnmatched);
    std::vector<int> GN2ContinuousQuantile(const std::vector<float>& D_b);
    int fitFlavourCategory(int hadronConeExclTruthLabel);
    int orderedFitFlavourPairCategory(int w1HadronConeExclTruthLabel,
                                      int w2HadronConeExclTruthLabel);
    // 0=valid <6, 1=valid >=6, 2=invalid raw score, -1=not a 65x100 pair.
    int wProbeC65RawGN2State(double w1Rank, double w2Rank,
                             double w1RawGN2, double w2RawGN2);
    float mult3(float a, float b, float c);
    float sumMult2(float a, float b, float c);
    double min2(double a, double b);
    double max2(double a, double b);
    double mean2(double a, double b);
    constexpr float GN2_INVALID_DISCRIMINANT = -1000.0f;
    float minValidGN2Discriminant(float a, float b);
    float maxValidGN2Discriminant(float a, float b);
    int maxWTagRank(const std::vector<char>& passWP77,
                    const std::vector<char>& passWP85,
                    const std::vector<char>& passWP90,
                    int w1Index,
                    int w2Index);

    
    /**
     * @brief Template functor class to get the value of a variable at a particular index that is stored in a column.
     * @param referenceValue The value to return if the index is out of range
     * @param scale The scale to apply to the variable
     * @param T The type of of the returned variable 
     * @param V The type of of the index stored in the column
     */
    template <typename T, typename V>
    class variableFromIndexStoredInColumn {
        public:
        variableFromIndexStoredInColumn(const T referenceValue, const T scale) : m_referenceValue(referenceValue), m_scale(scale) {}
        // Overload operator ()
        T operator()(const std::vector<T>& vec, const V indexFromColumn){
            if constexpr (std::is_signed_v<V>) {
                if (indexFromColumn < 0) return m_referenceValue;
            }
            if (vec.size() <= static_cast<std::size_t>(indexFromColumn)) return m_referenceValue;
            return vec[indexFromColumn]/m_scale;
        }
        private:
        T m_referenceValue;
        T m_scale;
    };

    /**
     * @brief Template functor class to get the value of a variable at a particular index defined at compile time.
     * @param index The index given at compile time.
     * @param referenceValue The value to return if the index is out of range
     * @param scale The scale to apply to the variable
     * @param T The type of of the variable at the given index
     */
    template <typename T>
    class variableFromStaticIndex {
        public:
        variableFromStaticIndex(std::size_t index,const T referenceValue, const T scale) : m_index(index), m_referenceValue(referenceValue),
        m_scale(scale) {}
        // Overload operator ()
        T operator()(const std::vector<T>& vec){
            if (vec.size() <= m_index) return m_referenceValue;
            return vec[m_index]/m_scale;
        }
        private:
        std::size_t m_index;
        T m_referenceValue;
        T m_scale;
    };

    /**
     * @brief Template functor class to get the value of a variable at the index defined at compile time in the pT ordered vector of indices.
     * The leading object should be retrieved with index 0.
     * @param index The position of the object in the pT ordered list.
     * @param referenceValue The value to return if the index is out of range.
     * @param scale The scale to apply to the variable.
     * @param T The type of the return variable.
     * @return T The type of the variable at the given index.
     */
    template <typename T>
    class variableAtPtIndex {
        public:
        variableAtPtIndex(std::size_t index,const T referenceValue, const T scale) :
        m_index(index), m_referenceValue(referenceValue),
        m_scale(scale) {}
        // Overload operator ()
        T operator()(const std::vector<T>& vec, const std::vector<std::size_t>& ptIndices){
            if (ptIndices.size() <= m_index) return m_referenceValue;
            return vec[ptIndices[m_index]]/m_scale;
        }
        private:
        std::size_t m_index;
        T m_referenceValue;
        T m_scale;
    };
    
    bool isValidSVMass(float mass);
    float sVMass(const std::vector<float>& SVMassVec, std::size_t indexJet);

    class svMassFromIndexStoredInColumn {
        public:
        float operator()(const std::vector<float>& svMassVec, const int indexFromColumn) {
            if (indexFromColumn < 0) return -1000.0f;
            return sVMass(svMassVec, static_cast<std::size_t>(indexFromColumn));
        }
    };

    /**
     * @brief Template functor class to get the value of the SV mass at the index defined at compile time in the pT ordered vector of indices.
     * The leading object should be retrieved with index 0.
     * @param index The position of the object in the pT ordered list.
     */
    class svMassAtPtIndex {
        public:
        svMassAtPtIndex(std::size_t index) : m_index(index) {}
        // Overload operator ()
        float operator()(const std::vector<float>& svMassVec, const std::vector<std::size_t>& ptIndices){
            if (ptIndices.size() <= m_index) return -1000.0f;
            std::size_t index = ptIndices[m_index];
            return sVMass(svMassVec,index);
        }
        private:
        std::size_t m_index;
    };

    /**
     * @brief Template functor class to get the value of a variable at an index defined at compile time.
     * The index in the column storing the , and the column holds a vector.
     * @param index The index in the column that holds the final index. 
     * @param referenceValue The value to return if the index is out of range
     * @param scale The scale to apply to the variable
     * @param T The type of the variable at the given index
     * @param V The type of the index column
     */
    template <typename T, typename V>
    class variableFromIndexStoredInVectorColumn {
        public:
        variableFromIndexStoredInVectorColumn(std::size_t index,const T referenceValue, const T scale) : m_index(index), m_referenceValue(referenceValue),
        m_scale(scale) {}
        // Overload operator ()
        T operator()(const std::vector<T>& vec, const std::vector<V>& indexVec){
            if (indexVec.size()<=static_cast<std::size_t>(m_index)) return m_referenceValue;
            std::size_t indexInColumn = indexVec[m_index];
            if (vec.size() <= indexInColumn) return m_referenceValue;
            return vec[indexInColumn]/m_scale;
        }
        private:
        std::size_t m_index;
        T m_referenceValue;
        T m_scale;
    };

    /**
     * @brief Template functor class to calculate the SFs for a lepton in a particular position of pT odering.
     * @param index The pT index. 
     * @param referenceValue The value to return if the index is out of range
     * @param T The return type of the SF.     
     * @param V The type of the colum holding the SF in the ntuples.
     */
    template <typename T, typename V>
    class leptonSFAtPtIndex {
        public:
        leptonSFAtPtIndex(std::size_t index,const T referenceValue) : m_index(index), m_referenceValue(referenceValue) {}
        // Overload operator ()
        T operator()(const std::vector<V>& vecSF, const std::vector<std::size_t>& ptIndices){
            if (ptIndices.size() <= m_index) return m_referenceValue;
            return vecSF[ptIndices[m_index]];
        }
        private:
        std::size_t m_index;
        T m_referenceValue;
    }; 

    /**
     * @brief Template functor class to create a column with the WP of GN2 for a particular cut value.
     * @param T The type of the GN2 cut value to define the WP. It should be castable to double.
     * @param cutValue The value of the GN2 cut to define the WP.
     * @param gN2ScoreVec The vector with the GN2 scores.
     */
    template <typename T>
    class defineBTagWP {
        public:
        defineBTagWP(const T cutValue) : m_cutValue(cutValue){}
        // Overload operator ()
        std::vector<char> operator()(const std::vector<T>& gN2ScoreVec){
            std::vector<char> bTagWPVec{};
            for (T gN2Score : gN2ScoreVec){
                if (gN2Score > static_cast<double>(m_cutValue)) bTagWPVec.push_back(true);
                else bTagWPVec.push_back(false);
            }
            return bTagWPVec;
        }
        private:
        T m_cutValue;
    };   

    /**
     * @brief Template functor class to create a column with the WP of GN2 for a particular cut value.
     * @param T The type of the GN2 cut value to define the WP. It should be castable to double.
     * @param cutValue The value of the GN2 cut to define the WP.
     * @param gN2ScoreVec The vector with the GN2 scores.
     */
    template <typename T>
    class definePCBTagWP {
        public:
        definePCBTagWP(const std::vector<T>& cutValuesVec, const char cutMode =' ') : m_cutValues(cutValuesVec) , m_cutMode(cutMode){
            // Throw error if the vector size is not 1 or 2.
            if (cutValuesVec.size() != 1 && cutValuesVec.size() != 2) throw std::runtime_error("The vector of cut values should have size 1 or 2.");
            // Check that cut mode is valid if the vector size is 2.
            if (cutValuesVec.size() == 2) {if (m_cutMode != ' ') throw std::runtime_error("When two cuts are provided cut mode should be empty.");}
            if (cutValuesVec.size() == 1) {if (m_cutMode != 'G' and m_cutMode != 'L') throw std::runtime_error("When one cut is provided cut mode should be G or L.");}
            // Finally check that if the user passes two cuts they should be in the right order.
            if (cutValuesVec.size() == 2) {if (cutValuesVec[0] >= cutValuesVec[1]) throw std::runtime_error("The cuts should be in ascending order.");}
        }
        // Overload operator ()
        std::vector<char> operator()(const std::vector<T>& gN2ScoreVec){
            std::vector<char> bTagWPVec{}; // Vector that stores the decisions for each jet.
            // Case where we have one cut
            if (m_cutValues.size() == 1){
                if (m_cutMode == 'G'){
                    for (T gN2Score : gN2ScoreVec){
                        if (gN2Score > static_cast<double>(m_cutValues[0])) bTagWPVec.push_back(true);
                        else bTagWPVec.push_back(false);
                    }
                } else if (m_cutMode == 'L'){
                    for (T gN2Score : gN2ScoreVec){
                        if (gN2Score < static_cast<double>(m_cutValues[0])) bTagWPVec.push_back(true);
                        else bTagWPVec.push_back(false);
                    }
                } else throw std::runtime_error("The code logic is bad, this should not happen!");
            } else if (m_cutValues.size() == 2){
                for (T gN2Score : gN2ScoreVec){
                    bool inRange = gN2Score > static_cast<double>(m_cutValues[0]) && gN2Score < static_cast<double>(m_cutValues[1]);
                    if (inRange) bTagWPVec.push_back(true);
                    else bTagWPVec.push_back(false);
                }
            } else throw std::runtime_error("The code logic is bad, this should not happen!");
            
            // Check that the size of the vector is the same as the input vector.
            if (bTagWPVec.size() != gN2ScoreVec.size()) throw std::runtime_error("The size of the output vector is different from the input vector. This should not happen.");
            return bTagWPVec;
        }
        private:
        const std::vector<T> m_cutValues;
        const char m_cutMode;
    };   

    /**
     * @brief Template functor class to calculate the SFs for a lepton in a particular position of pT odering.
     * @param jetContainer The collection of jets. 
     * @param muonContainer The collection of muons.
     * @param electronContainer The collection of electrons.
     * @param isMuonEvent The boolean that tells if the event is a muon event.
     * @param isElectronEvent The boolean that tells if the event is an electron event.
     * @param jetPtIndices The indices of the jets in pT ordering.
     * @param muonPtIndices The indices of the muons in pT ordering.
     * @param electronPtIndices The indices of the electrons in pT ordering.
     * @return float mass The mass of the 3-jet system.
     */
    using FourVector = ROOT::Math::PtEtaPhiEVector;
    using FourVectorContainer = std::vector<FourVector>;
    // Reconstructed jet masses in GeV; invalid/duplicate indices return -1.
    float wPairMassFromIndices(const FourVectorContainer& jets, int w1, int w2);
    float hadronicTopMassFromIndices(const FourVectorContainer& jets, int bhad, int w1, int w2);
    // Positive values favour a bHad<->W1/W2 role swap. Fixed resolutions are
    // sigmaW=15 GeV and sigmaTop=25 GeV; the top term cancels for these swaps.
    float hadronicTopRoleSwapDeltaChi2(const FourVectorContainer& jets,
                                       int bhad, int w1, int w2);
    float fourVectorEnergyFromIndex(const FourVectorContainer& jets, int index);
    float wMassDistance(float mass); // fixed mW = 80.379 GeV
    float topMassDistance(float mass); // fixed mt = 172.5 GeV
    float threeJetMass(const FourVectorContainer& jetContainer, const FourVectorContainer& muonContainer, const FourVectorContainer& electronContainer,
                       const char& isMuonEvent, const char& isElectronEvent);

    float invariantMassLeptonProbeFromIndex(const FourVectorContainer& jetContainer,
                                            const FourVectorContainer& muonContainer,
                                            const FourVectorContainer& electronContainer,
                                            const char& isMuonEvent,
                                            const char& isElectronEvent,
                                            const int probeIndex);

    float massJetLepton(const FourVectorContainer& jetContainer,
                        const FourVectorContainer& muonContainer,
                        const FourVectorContainer& electronContainer,
                        int bLep_index,
                        char pass_mujets,
                        char pass_ejets);

    ROOT::VecOps::RVec<float> sortedPassedChargeVector25(
        const ROOT::VecOps::RVec<float>& chargeV,
        const ROOT::VecOps::RVec<float>& ptV,
        const ROOT::VecOps::RVec<char>& selection);


    std::string regionName(
        const ROOT::VecOps::RVec<TLV>& sorted_elTLV,
        const ROOT::VecOps::RVec<TLV>& sorted_muTLV,
        const ROOT::VecOps::RVec<float>& sorted_elCharge,
        const ROOT::VecOps::RVec<float>& sorted_muCharge);        
        
    // ROOT::VecOps::RVec<float> pTSortedContainer(
    //     const ROOT::VecOps::RVec<float>& values,
    //     const ROOT::VecOps::RVec<char>& selection)    

    float mll(
        const ROOT::VecOps::RVec<TLV>& sorted_elTLV,
        const ROOT::VecOps::RVec<TLV>& sorted_muTLV,
        const ROOT::VecOps::RVec<float>& sorted_elCharge,
        const ROOT::VecOps::RVec<float>& sorted_muCharge);

    float pTZ(
        const ROOT::VecOps::RVec<TLV>& sorted_elTLV,
        const ROOT::VecOps::RVec<TLV>& sorted_muTLV,
        const ROOT::VecOps::RVec<float>& sorted_elCharge,
        const ROOT::VecOps::RVec<float>& sorted_muCharge);
   float mZjet1(
    const ROOT::VecOps::RVec<TLV>& sorted_elTLV,
    const ROOT::VecOps::RVec<TLV>& sorted_muTLV,
    const ROOT::VecOps::RVec<float>& sorted_elCharge,
    const ROOT::VecOps::RVec<float>& sorted_muCharge,
    const ROOT::VecOps::RVec<TLV>& sorted_jetTLV);

    std::pair<std::vector<ROOT::Math::PtEtaPhiEVector>, std::vector<float>> sortedPassedVectorandFloat(
    const std::vector<ROOT::Math::PtEtaPhiEVector>& tlv,
    const std::vector<char>& passedSelection,
    const std::vector<float>& charge);

    bool passes_ee(
        const std::vector<ROOT::Math::PtEtaPhiEVector>& electrons,
        const std::vector<char>& elLHwpPassed,
        const std::vector<float>& el_charge,
        const std::vector<ROOT::Math::PtEtaPhiEVector>& muons,
        const std::vector<char>& muonLHwpPassed,
        const std::vector<float>& mu_charge);

    std::size_t sortedPassedIndex(
        const std::vector<float>& pt,
        const std::vector<float>& eta,
        const std::vector<char>& selection);

    /** Diagnostic reconstruction of the accepted leading jet from an
     * independently supplied pT ordering.  This must not define production.
     */
    std::size_t acceptedLeadingIndexFromOrder(
        const std::vector<std::size_t>& ptOrder,
        const std::vector<float>& pt,
        const std::vector<float>& eta,
        const std::vector<char>& selection);

    /**
     * @brief Create a container from a variable stored in a column. The container is created with the indices of the pT ordered objects.
     * @param scale The unit scale to apply to the variable.
     * @return T The type of the variables inside the container to register.
     */
     
    template <typename T>
    class CreatePtOrderedContainer{
        public:
        CreatePtOrderedContainer(float scale = 1.0f) : m_scale(scale) {}
        // Overload operator ()
        std::vector<T> operator()(const std::vector<T>& inputCollection, const std::vector<std::size_t>& ptIndices){
            std::vector<T> container{};
            for (std::size_t index : ptIndices){
                if (inputCollection.size() <= index) {
                    LOG(ERROR) << "An index in the ptIndices vector is greater than the size of the passed collection." << std::endl;
                    throw std::runtime_error("");
                }
                else container.push_back(inputCollection[index]/m_scale);
            }
            return container;
        }

        private:
        float m_scale;
    };
    

}

// MultipleVariables namespace
namespace MultipleVariables {

   template <typename T>
    void addVariableForNObjectsOrderedPt(MainFrame* mainFrame,ROOT::RDF::RNode& mainNode, const char* baseVariableName, const char* indicesContainerName,
                                        T referenceValue, T scale ,std::size_t nObjects){
        // First set up the sub-variable names
        std::string originalVariableName = baseVariableName;
        std::size_t index = originalVariableName.find("_");
        // Check the "_" is present, if not throw an error
        if (index == std::string::npos) throw std::runtime_error("The variable name should contain an underscore to be able to add the index");
        std::string prefix = originalVariableName.substr(0,index);
        std::string postfix = originalVariableName.substr(index+1, originalVariableName.size());

        // Handle cases where base variable does not have NOSYS in the name and add it at the end.
        if (postfix.find("NOSYS") == std::string::npos) postfix += "_NOSYS";

        // Register the variables
        for(std::size_t i{0}; i < nObjects; i++){
            std::string subVariableName = prefix+std::to_string(i+1)+"_"+postfix;            
            LOG(INFO) << "Adding variable: "<<subVariableName<<std::endl;
            mainNode = mainFrame->systematicDefine(mainNode,
                                        subVariableName,
                                        CommonVariables::variableAtPtIndex<T>(i,referenceValue,scale),
                                        {baseVariableName, indicesContainerName});   
        }
    }


    void addKinematics(MainFrame* mainFrame,
                       ROOT::RDF::RNode& mainNode,
                       const char* baseVariableName,
                       const char* objectIndex,
                       const char* pTContainer,
                       const char* etaContainer,
                       const char* phiContainer);

}

// Muon channel variables
namespace MuonVariables {

    int tagJetIndex(const std::vector<char>& algorithm, int indexJet1, int indexJet2);
    int untagJetIndex(const std::vector<char>& algorithm, int indexJet1, int indexJet2);
    float averageLightJetsSVMass(const std::vector<float>& SVMassVec, int indexJet1, int indexJet2);
    int lightJetsSVState(const std::vector<float>& SVMassVec, int indexJet1, int indexJet2);

}

namespace ElectronVariables {

    template <typename T, typename V>
    class SVFromIndexStoredInColumn {
        public:
        SVFromIndexStoredInColumn(const T referenceValue, const T scale) :
            m_referenceValue(referenceValue), m_scale(scale) {}

        T operator()(const std::vector<T>& vec, const V indexFromColumn) {
            if constexpr (std::is_signed_v<V>) {
                if (indexFromColumn < 0) return m_referenceValue;
            }
            if (vec.size() <= static_cast<std::size_t>(indexFromColumn)) return m_referenceValue;
            if (!CommonVariables::isValidSVMass(static_cast<float>(vec[indexFromColumn]))) {
                return m_referenceValue;
            }
            return vec[indexFromColumn] / m_scale;
        }

        private:
        T m_referenceValue;
        T m_scale;
    };

}
