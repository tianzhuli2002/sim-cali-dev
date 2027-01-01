#pragma once

#include <vector>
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

using TLV = ROOT::Math::PtEtaPhiEVector;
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

    int nBJets(const std::vector<std::size_t>& ptIndices,
               const std::vector<char>& bTagDecisions);

    std::vector<std::size_t> indexPtOrderedGoodOneSelec(const std::vector<float>& ptVec,
                                                        const std::vector<char>& selection);

    std::vector<std::size_t> indexPtOrderedGoodTwoSelec(const std::vector<float>& ptVec,
                                                        const std::vector<char>& selection1,
                                                        const std::vector<char>& selection2);

    int getPartonTruthDown(const std::vector<int>& eventJetTruthIndex);
    int getPartonTruthUp(const std::vector<int>& eventJetTruthIndex);
    int getPartonTruthBHad(const std::vector<int>& eventJetTruthIndex);
    int getPartonTruthBLep(const std::vector<int>& eventJetTruthIndex);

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
    };
    int wProbeAmbiguityReason(int w1, int w2, int down, int up, int hadB, int lepB,
                              bool truthMatchingAvailable, bool isData);
    int wDaughterMatchCount(int w1, int w2, int down, int up);
    bool wPairContainsIndex(int w1, int w2, int index);
    bool wPairContainsAdditionalFlavour(int w1, int w2, int down, int up,
                                        int hadB, int lepB, int w1Flavour,
                                        int w2Flavour, int targetFlavour);
    int wPairPrimaryOrigin(int w1, int w2, int down, int up, int hadB, int lepB,
                           int w1Flavour, int w2Flavour, int ambiguityReason);
    std::vector<int> GN2ContinuousQuantile(const std::vector<float>& D_b);
    int fitFlavourCategory(int hadronConeExclTruthLabel);
    int orderedFitFlavourPairCategory(int w1HadronConeExclTruthLabel,
                                      int w2HadronConeExclTruthLabel);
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
    float threeJetMass(const FourVectorContainer& jetContainer, const FourVectorContainer& muonContainer, const FourVectorContainer& electronContainer,
                       const char& isMuonEvent, const char& isElectronEvent);

    // Invariant mass [GeV] of two jets of the container; -1 for an unavailable or repeated index.
    float dijetMassFromIndices(const FourVectorContainer& jetContainer, int indexJet1, int indexJet2);
    // 1 if the two jets are the jets matched to the two daughters of one W (event_jet_truth_idx entries 1, 2 or
    // 4, 5), else 0, also without a matching.
    int wPairCorrect(const std::vector<int>& eventJetTruthIndex, int indexJet1, int indexJet2);
    // 1 for the truth label of a hadronic tau (15), else 0.
    int isTauLabel(int hadronConeExclTruthLabel);
    // Taus among the two W jets (W1 = harder): 0 none, 1 jet W1, 2 jet W2, 3 both.
    int wPairTauState(int w1HadronConeExclTruthLabel, int w2HadronConeExclTruthLabel);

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

// tt dilepton variables
namespace DileptonVariables {

    // The tight leptons of both flavours with pT >= 25 GeV (four-momenta in MeV), ordered in pT.
    struct Lepton {
        TLV p4;
        float charge;
    };
    std::vector<Lepton> tightLeptons(const std::vector<TLV>& electrons, const std::vector<char>& electronTight,
                                     const std::vector<float>& electronCharge, const std::vector<TLV>& muons,
                                     const std::vector<char>& muonTight, const std::vector<float>& muonCharge);
    float chargeProduct(const std::vector<Lepton>& leptons);      // 0 unless there are exactly two leptons
    float leadingPt(const std::vector<Lepton>& leptons);          // MeV; -1 without leptons
    float dileptonMass(const std::vector<Lepton>& leptons);       // GeV; -1 unless there are exactly two leptons
    // Jet index of the probe of rank `probeRank` (0 leading, 1 second jet): valid (>= 0) only for two jets of
    // which the other one is tagged.
    class probeIndex {
        public:
        explicit probeIndex(std::size_t probeRank) : m_probeRank(probeRank) {}
        int operator()(const std::vector<std::size_t>& jetPtOrder, const std::vector<char>& tagged) const;
        private:
        std::size_t m_probeRank;
    };
    float minLeptonJetMass(const std::vector<TLV>& jets, const std::vector<Lepton>& leptons, int jetIndex);  // GeV; -1 without probe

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
