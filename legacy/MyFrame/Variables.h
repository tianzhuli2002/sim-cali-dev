// File with functions to calculate variables
#pragma once
// Inlcude the math library
#include<vector>
#include <algorithm>
#include "Math/Vector4D.h"
#include "ROOT/RDataFrame.hxx"
#include "SelectionCuts.h"
#include "Math/Vector4D.h"

// Variables used in both channels
namespace CommonVariables{

    /**
     * @brief Turn Char_t variable to bool.
     * @param myVariable variable that should be used as boolean
     */
     bool charToBool(Char_t myVariable){
        return static_cast<int>(myVariable) == 1;
    }

    /**
     * @brief Return boolean informing if event is ttbar SL or not. Unsure on how to pass the dsid as argument without creating a class, will ask Diego when he comes back from his holidays.
     * @param dsid The dsid of the sample.
     * @return bool 1 if event is ttbar SL, 0 otherwise.
     */
    class isSampleTTbarSL{
        public:
        isSampleTTbarSL (int dsid = -1) : m_dsid(dsid) {}
        // Overload operator ()
        bool operator()(){
            bool isTTbarSL = false;
            if ( (m_dsid == 601229) || (m_dsid == 410470) || (m_dsid == 601414) || (m_dsid == 411233) || (m_dsid == 411234) || (m_dsid == 411235) || (m_dsid == 411236) || (m_dsid == 411237) || (m_dsid == 411238) || (m_dsid == 411239) || (m_dsid == 410155) || (m_dsid == 410156) || (m_dsid == 410157) || (m_dsid == 410158) || (m_dsid == 410159) ){
                isTTbarSL = true;
            }
            return isTTbarSL;
        }

        private:
        int m_dsid;
    };

    /**
     * @brief Just return value.
     * @param myVariable variable that should be used as boolean
     */
     float returnValue(float myVariable){
        return myVariable;
    }

    /**
     * @brief Return a bool set as true.
     */
     bool dummyBool(){
        return 1;
    }

    float DeltaPhi(const float phi1, const float phi2){
        float deltaPhi = abs(phi1 - phi2);
        if (deltaPhi > ROOT::Math::Pi()) deltaPhi = 2*ROOT::Math::Pi()-deltaPhi;
        return deltaPhi;
    }

    float DeltaEta(const float eta1, const float eta2){
        float deltaEta = abs(eta1 - eta2);
        return deltaEta;
    }

    float DeltaR(const float DeltaEta, const float DeltaPhi){
        float deltaR = sqrt(DeltaEta*DeltaEta + DeltaPhi*DeltaPhi);
        return deltaR;
    }

    std::vector<float> transverseMass(const std::vector<float>& particlePt, const std::vector<float>& particlePhi, const float met_pt, const float met_phi){
        std::vector<float> transverseMassVector{};
        if (particlePt.size() == 0) return transverseMassVector; // Return empty vector in case no particles are found
        for (std::size_t particleIndex{} ; particleIndex< particlePt.size() ; ++particleIndex){
            float particle_pt = particlePt[particleIndex];
            float particle_phi = particlePhi[particleIndex];
            float deltaPhi = DeltaPhi(particle_phi,met_phi);
            float transverseMass = sqrt(2.0*particle_pt*met_pt*(1.0-cos(deltaPhi)))/1000.0f; // Return in GeV
            transverseMassVector.push_back(transverseMass);
        }
        return transverseMassVector; 
    }

    int nGoodLeptons(const std::vector<float>& ptVec,
                        const std::vector<char>& selected1,
                        const std::vector<char>& selected2){
        return DefineHelpers::numberOfObjects(ptVec,25000,selected1,selected2);
    }

    int nGoodJets(const std::vector<float>& ptVec,
                        const std::vector<char>& selected1,
                        const std::vector<char>& selected2){
        return DefineHelpers::numberOfObjects(ptVec,20000,selected1,selected2);
    }

    int nBJets(const std::vector<std::size_t>& ptIndices , const std::vector<char>& bTagDecisions){
        int nBJets{0};
        for (std::size_t index : ptIndices){
            if (bTagDecisions.at(index)) nBJets++;
        }
        return nBJets;
    }

    std::vector<std::size_t> indexPtOrderedGoodOneSelec(const std::vector<float>& ptVec,
                                        const std::vector<char>& selection){
        return DefineHelpers::sortedPassedIndices(ptVec,selection);
    }

    std::vector<std::size_t> indexPtOrderedGoodTwoSelec(const std::vector<float>& ptVec,
                                        const std::vector<char>& selection1,
                                        const std::vector<char>& selection2){
        return DefineHelpers::sortedPassedIndices(ptVec,selection1,selection2);
    }

    /* LEGACY CODE = When KLF was not sorted in pT 
    int fromKLFToNtupleIndex(const std::vector<std::size_t>& ptIndices, const std::vector<unsigned int>& klfIndex){
        if (klfIndex.size() == 0) return -1;
        if (ptIndices.size() <= klfIndex[0]) return -1;
        return ptIndices[klfIndex[0]];
    }*/
    
    int fromKLFToNtupleIndex(const std::vector<unsigned int>& klfIndex){
        if (klfIndex.size() == 0) return -1;
        return klfIndex[0];
    }

    /**
     * @brief Get index of true down jet
     * @param event_jet_truth_idx  vector of int describing the detector-level jet index corresponding to a topology-dependent parton-level object 
     * @return Int_t index of true down jet
     */
    Int_t getPartonTruthDown(const std::vector<int>& event_jet_truth_idx){

        Int_t myIndex = -1;

        if (!event_jet_truth_idx.empty()) {
            if((event_jet_truth_idx[2] != -1) && (event_jet_truth_idx[5] == -1)){

                myIndex = event_jet_truth_idx[2];
            
            }else if((event_jet_truth_idx[2] == -1) && (event_jet_truth_idx[5] != -1)){
                
                myIndex = event_jet_truth_idx[5];
            }
        }

        return myIndex;
    }

    /**
     * @brief Get index of true up jet
     * @param event_jet_truth_idx  vector of int describing the detector-level jet index corresponding to a topology-dependent parton-level object 
     * @return Int_t index of true up jet
     */
    Int_t getPartonTruthUp(const std::vector<int>& event_jet_truth_idx){

        Int_t myIndex = -1;

        if (!event_jet_truth_idx.empty()) {
            if((event_jet_truth_idx[1] != -1) && (event_jet_truth_idx[4] == -1)){

                myIndex = event_jet_truth_idx[1];
            
            }else if((event_jet_truth_idx[1] == -1) && (event_jet_truth_idx[4] != -1)){
                
                myIndex = event_jet_truth_idx[4];
            }
        }
        
        return myIndex;
    }

    /**
     * @brief Get index of true hadronic b jet
     * @param event_jet_truth_idx  vector of int describing the detector-level jet index corresponding to a topology-dependent parton-level object 
     * @return Int_t index of true hadronic b jet
     */
    Int_t getPartonTruthBHad(const std::vector<int>& event_jet_truth_idx){

        Int_t myIndex = -1;

        if (!event_jet_truth_idx.empty()) {
            if((event_jet_truth_idx[0] != -1) && (event_jet_truth_idx[1] != -1) && (event_jet_truth_idx[2] != -1)){

                myIndex = event_jet_truth_idx[0];
            
            }else if((event_jet_truth_idx[3] != -1) && (event_jet_truth_idx[4] != -1) && (event_jet_truth_idx[5] != -1)){
                
                myIndex = event_jet_truth_idx[3];
            }
        }
        
        return myIndex;
    }

    /**
     * @brief Get index of true leptonic b jet
     * @param event_jet_truth_idx  vector of int describing the detector-level jet index corresponding to a topology-dependent parton-level object 
     * @return Int_t index of true leptonic b jet
     */
    Int_t getPartonTruthBLep(const std::vector<int>& event_jet_truth_idx){

        Int_t myIndex = -1;
        
        if (!event_jet_truth_idx.empty()) {
            if((event_jet_truth_idx[0] != -1) && (event_jet_truth_idx[1] != -1) && (event_jet_truth_idx[2] != -1)){

                myIndex = event_jet_truth_idx[0];
            
            }else if((event_jet_truth_idx[3] != -1) && (event_jet_truth_idx[4] != -1) && (event_jet_truth_idx[5] != -1)){
                
                myIndex = event_jet_truth_idx[3];
            }
        }
        
        return myIndex;
    }

    /**
     * @brief Return HyPER reco jet index for a specific final state
     * @return std::vector<int> The updated version of the HyPER indices.
     * @param HyPER_indices HyPER indices vector.
     */
     int getHyPERbLepIndex(const std::vector<int>& HyPER_indices){
        if(HyPER_indices.size() == 0) return -1;
        return HyPER_indices[0];
     }

     /**
     * @brief Return HyPER reco jet index for a specific final state
     * @return std::vector<int> The updated version of the HyPER indices.
     * @param HyPER_indices HyPER indices vector.
     */
     int getHyPERbHadIndex(const std::vector<int>& TopHad_HyPER_indices, const std::vector<int>& WHad_HyPER_indices){
        if(TopHad_HyPER_indices.size() == 0) return -1;

        if (TopHad_HyPER_indices[0] != WHad_HyPER_indices[0] && TopHad_HyPER_indices[0] != WHad_HyPER_indices[1]){
            return TopHad_HyPER_indices[0];
        } else if (TopHad_HyPER_indices[1] != WHad_HyPER_indices[0] && TopHad_HyPER_indices[1] != WHad_HyPER_indices[1]){
            return TopHad_HyPER_indices[1];
        } else if (TopHad_HyPER_indices[2] != WHad_HyPER_indices[0] && TopHad_HyPER_indices[2] != WHad_HyPER_indices[1]){
            return TopHad_HyPER_indices[2];
        }
        return -1;
     }


     /**
     * @brief Return HyPER reco jet index for a specific final state
     * @return std::vector<int> The updated version of the HyPER indices.
     * @param HyPER_indices HyPER indices vector.
     * @param ptVec pT vector of the jets.
     */
     int getHyPERW1Index(const std::vector<int>& HyPER_indices, const std::vector<float>& ptVec){
        if(HyPER_indices.size() == 0) return -1;

        if (ptVec[HyPER_indices[0]] > ptVec[HyPER_indices[1]]){
            return HyPER_indices[0];
        } else if (ptVec[HyPER_indices[0]] < ptVec[HyPER_indices[1]]){
            return HyPER_indices[1];
        }
        return HyPER_indices[0];
     }

     /**
     * @brief Return HyPER reco jet index for a specific final state
     * @return std::vector<int> The updated version of the HyPER indices.
     * @param HyPER_indices HyPER indices vector.
     * @param ptVec pT vector of the jets.
     */
     int getHyPERW2Index(const std::vector<int>& HyPER_indices, const std::vector<float>& ptVec){
        if(HyPER_indices.size() == 0) return -1;

        if (ptVec[HyPER_indices[0]] < ptVec[HyPER_indices[1]]){
            return HyPER_indices[0];
        } else if (ptVec[HyPER_indices[0]] > ptVec[HyPER_indices[1]]){
            return HyPER_indices[1];
        }
        return HyPER_indices[1];
     }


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
    
    float sVMass(const std::vector<float>& SVMassVec, std::size_t indexJet);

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
            if (ptIndices.size() <= m_index) return -1000.0;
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
     * @param T The type of the GN2 cut value to define the WP. It should be castable to float.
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
                if (gN2Score > static_cast<float>(m_cutValue)) bTagWPVec.push_back(true);
                else bTagWPVec.push_back(false);
            }
            return bTagWPVec;
        }
        private:
        T m_cutValue;
    };   

    /**
     * @brief Template functor class to create a column with the WP of GN2 for a particular cut value.
     * @param T The type of the GN2 cut value to define the WP. It should be castable to float.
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
                        if (gN2Score > static_cast<float>(m_cutValues[0])) bTagWPVec.push_back(true);
                        else bTagWPVec.push_back(false);
                    }
                } else if (m_cutMode == 'L'){
                    for (T gN2Score : gN2ScoreVec){
                        if (gN2Score < static_cast<float>(m_cutValues[0])) bTagWPVec.push_back(true);
                        else bTagWPVec.push_back(false);
                    }
                } else throw std::runtime_error("The code logic is bad, this should not happen!");
            } else if (m_cutValues.size() == 2){
                for (T gN2Score : gN2ScoreVec){
                    bool inRange = gN2Score > static_cast<float>(m_cutValues[0]) && gN2Score < static_cast<float>(m_cutValues[1]);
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
                       const char& isMuonEvent, const char& isElectronEvent){
        // Check that the event makes sense
        if (isMuonEvent && isElectronEvent) throw std::runtime_error("The event cannot be both muon and electron");
        // If the event is not one of the two categories return -1
        if (!isMuonEvent && !isElectronEvent) return -1;
        
        // Check we have the right number of jets
        if (jetContainer.size() < 3) throw std::runtime_error("The event being passed has less than 3 jets!");

        // Create correct reference to the lepton container
        const FourVectorContainer& lepContainer = isMuonEvent ? muonContainer : electronContainer; 
        // Check the same for the lepton
        if (lepContainer.size() < 1) throw std::runtime_error("The event being passed has no leptons!");

        // Sort the jets by delta R to the lepton using std::sort
        // Make a copy of the jet container
        FourVectorContainer sortedJets = jetContainer;
        std::sort(sortedJets.begin(),sortedJets.end(),[&lepContainer](const FourVector& jet1, const FourVector& jet2){
            float deltaR1 = DeltaR(DeltaEta(jet1.Eta(),lepContainer[0].Eta()),DeltaPhi(jet1.Phi(),lepContainer[0].Phi()));
            float deltaR2 = DeltaR(DeltaEta(jet2.Eta(),lepContainer[0].Eta()),DeltaPhi(jet2.Phi(),lepContainer[0].Phi()));
            return deltaR1 > deltaR2;
        });

        // Finally compute the three jet mass
        FourVector threeJetSystem = sortedJets[0]+sortedJets[1]+sortedJets[2];
        return threeJetSystem.M()/1000.0; // Return in GeV
    }

    float sVMass(const std::vector<float>& SVMassVec, std::size_t indexJet){
        // Three cases:
        // 1. The index is out of range.
        // 2. The SV mass is greater than 0.
        // 3. The SV mass is 0.
        
        //Case 1
        if (SVMassVec.size() <= indexJet) return -1000.0;
        //Case 2
        if (SVMassVec[indexJet] > 0.0) return SVMassVec[indexJet];
        //Case 3
        return -1.0;
    }

    /**
     * @brief Multiply the 3 inputs
     * @return Mult of the three inputs
     * @param a First input
     * @param b Second input
     * @param c Third input
     */
     float mult3(float a, float b, float c){
        return a*b*c;
     }

     /**
     * @brief Multiply every combination of the three inputs and sum them up.
     * @return Sum of the mult of the three inputs
     * @param a First input
     * @param b Second input
     * @param c Third input
     */
     float sumMult2(float a, float b, float c){
        return a*b + a*c + b*c;
     }

     float massJetLepton(
            const std::vector<ROOT::Math::LorentzVector<ROOT::Math::PtEtaPhiE4D<double>>>& jet_TLV,
            const std::vector<ROOT::Math::LorentzVector<ROOT::Math::PtEtaPhiE4D<double>>>& mu_TLV,
            const std::vector<ROOT::Math::LorentzVector<ROOT::Math::PtEtaPhiE4D<double>>>& el_TLV,
            int bLep_index,
            char pass_mujets,
            char pass_ejets){
        
        if (bLep_index < 0 || bLep_index >= static_cast<int>(jet_TLV.size())) {
            return -1.f;
        }

        if (pass_mujets && !mu_TLV.empty()) {
            return static_cast<float>((jet_TLV[bLep_index] + mu_TLV[0]).M()/1000.0); // Return in GeV
        }

        if (pass_ejets && !el_TLV.empty()) {
            return static_cast<float>((jet_TLV[bLep_index] + el_TLV[0]).M()/1000.0);
        }

        std::cerr << "Error: No valid lepton TLV found." << std::endl;
        return -1.f;
    }
}

// These functions add multiple variables at the same time.
namespace MultipleVariables{
    /**
     * @brief Add the same variable for a defined number of objects ordered in pT.
     * The leading object should be retrieved with index 1.
     * @param mainFrame The MainFrame object
     * @param mainNode The main RNode
     * @param baseVariableName The name of the variable container
     * @param indicesContainerName The name of the container with the indices of the pT ordered objects
     * @param referenceValue The value to return if the index is out of range
     * @param scale The scale to apply to the variable
     * @param nObjects The number of objects to register
     * @return T The type of the variables to register.
     */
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

    /**
     * @brief Registers the kinematic variables for a particle given an index stored in a column.
     * @param mainFrame The MainFrame object
     * @param mainNode The main RNode
     * @param baseVariableName The name to be given to the decorated object.
     * @param objectIndex The column that holds the index where to look for the object.
     * @param pTContainer The containers storing the kinematics.
     * @param etaContainer 
     * @param phiContainer
     */ 
    void addKinematics(MainFrame* mainFrame,ROOT::RDF::RNode& mainNode, const char* baseVariableName,
                        const char* objectIndex,
                        const char* pTContainer, const char* etaContainer, const char* phiContainer){
        std::string originalVariableName = baseVariableName;
        // Used to add NOSYS at the end of every variable.
        std::string postfix = "NOSYS";
        
        // Register the variables
        // pT
        std::string label = "_pt_";
        std::string variableName = originalVariableName+label+postfix;
        LOG(INFO) << "Adding variable: "<<variableName<<std::endl;
            mainNode = mainFrame->systematicDefine(mainNode,
                                         variableName,
                                         CommonVariables::variableFromIndexStoredInColumn<float,int>(-100.0f,1000.0f),
                                         {pTContainer, objectIndex}); 
        // eta
        label = "_eta_";
        variableName = originalVariableName+label+postfix;
        LOG(INFO) << "Adding variable: "<<variableName<<std::endl;
            mainNode = mainFrame->systematicDefine(mainNode,
                                         variableName,
                                         CommonVariables::variableFromIndexStoredInColumn<float,int>(-10.0f,1.0f),
                                         {etaContainer, objectIndex}); 
        // 
        label = "_phi_";
        variableName = originalVariableName+label+postfix;
        LOG(INFO) << "Adding variable: "<<variableName<<std::endl;
            mainNode = mainFrame->systematicDefine(mainNode,
                                         variableName,
                                         CommonVariables::variableFromIndexStoredInColumn<float,int>(4.0f,1.0f),
                                         {phiContainer, objectIndex});

    }
}

// Variables used in the muon channel
namespace MuonVariables{
    int tagJetIndex(const std::vector<char>& algorithm, int indexJet1, int indexJet2){
        bool tagged1 = CommonCuts::selectedByAlgorithmFromIndexStoredInColumn(algorithm,indexJet1);
        bool tagged2 = CommonCuts::selectedByAlgorithmFromIndexStoredInColumn(algorithm,indexJet2);
        if (tagged1 && tagged2) {
            LOG(ERROR) << "Both jets are tagged, do not call this function when this can happen"<<std::endl;
        }
        if (tagged1) return indexJet1;
        if (tagged2) return indexJet2;
        LOG(ERROR) << "No jet is tagged, do not call this function when this can happen"<<std::endl;
        return -1;
    }

    int untagJetIndex(const std::vector<char>& algorithm, int indexJet1, int indexJet2){
        bool tagged1 = CommonCuts::selectedByAlgorithmFromIndexStoredInColumn(algorithm,indexJet1);
        bool tagged2 = CommonCuts::selectedByAlgorithmFromIndexStoredInColumn(algorithm,indexJet2);
        if (tagged1 && tagged2) {
            LOG(ERROR) << "Both jets are tagged, do not call this function when this can happen"<<std::endl;
        }
        if (tagged1) return indexJet2;
        if (tagged2) return indexJet1;
        LOG(ERROR) << "No jet is tagged, do not call this function when this can happen"<<std::endl;
        return -1;
    }

    float averageLightJetsSVMass(const std::vector<float>& SVMassVec, int indexJet1, int indexJet2){
        if (SVMassVec.size() <= static_cast<std::size_t>(indexJet1)) LOG(ERROR) << "The SV Mass jet1 is badly defined." << std::endl;
        if (SVMassVec.size() <= static_cast<std::size_t>(indexJet2)) LOG(ERROR) << "The SV Mass jet2 is badly defined." << std::endl;
        // We will split the SV mass in various cases:
        // 1. Both jets have SV mass > 0
        // 2. Jet2 has SV mass == 0
        // 3. Jet1 has SV mass == 0
        // 4. Both jets have SV mass == 0
        // Everytime we protect the calculation from being more than 10 GeV + starting point.
        
        float oneK = 1000.0;
        // Case 1
        if (SVMassVec[indexJet1] > 0.0 && SVMassVec[indexJet2] > 0.0){
            float average = (SVMassVec[indexJet1]+SVMassVec[indexJet2])/2.0;
            if (average > 10*oneK) return 9.9*oneK;
            return average;
        }
        // Case 2
        if (SVMassVec[indexJet1] > 0.0 && SVMassVec[indexJet2] == 0.0){
            float result = 10*oneK + SVMassVec[indexJet1];
            if (result > 20*oneK) return 19.9*oneK;
            return result;
        }
        // Case 3
        if (SVMassVec[indexJet1] == 0.0 && SVMassVec[indexJet2] > 0.0){
            float result = 20*oneK + SVMassVec[indexJet2];
            if (result > 30*oneK) return 29.9*oneK;
            return result;
        }
        // Case 4
        if (SVMassVec[indexJet1] == 0.0 && SVMassVec[indexJet2] == 0.0){
            return -1.0;
        }
        // Otherwise something went wrong and put it on the histogram overflow.
        return 35*oneK;
    }
}

namespace ElectronVariables{
   
    /**
     * @brief Functor class to get the value of SV mass at a particular index that is stored in a column.
     * @param referenceValue The value to return if the index is out of range
     * @param scale The scale to apply to the SV mass
     * @param T The type of the SV mass variable
     * @param V The type of of the index stored in the column
     */
    template <typename T, typename V>
    class SVFromIndexStoredInColumn {
        public:
        SVFromIndexStoredInColumn(const T referenceValue, const T scale) : m_referenceValue(referenceValue), m_scale(scale) {}
        // Overload operator ()
        T operator()(const std::vector<T>& vec, const V indexFromColumn){
            if (vec.size() <= static_cast<std::size_t>(indexFromColumn)) return m_referenceValue;
            if (vec[indexFromColumn] == 0) return -1.0; // If the SV mass is 0, return -1
            return vec[indexFromColumn]/m_scale;
        }
        private:
        T m_referenceValue;
        T m_scale;
    };
}