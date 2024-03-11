// File with functions to calculate variables
#pragma once
// Inlcude the math library
#include<vector>
#include "Math/Vector4D.h"
#include "ROOT/RDataFrame.hxx"
#include "SelectionCuts.h"

// Variables used in both channels

namespace CommonVariables{

    float DeltaPhi(const float phi1, const float phi2){
        float deltaPhi = abs(phi1 - phi2);
        if (deltaPhi > ROOT::Math::Pi()) deltaPhi = 2*ROOT::Math::Pi()-deltaPhi;
        return deltaPhi;
    }

    std::vector<float> transverseMass(const std::vector<ROOT::Math::PtEtaPhiEVector>& fourVec, const float met_pt, const float met_phi){
        std::vector<float> transverseMassVector{};
        for (auto& particle : fourVec){
            float particle_pt = particle.Pt();
            float particle_phi = particle.Phi();
            float deltaPhi = DeltaPhi(particle_phi,met_phi);
            float transverseMass = sqrt(2.0*particle_pt*met_pt*(1.0-cos(deltaPhi)))/1000.0f; // Return in GeV
            transverseMassVector.push_back(transverseMass);
        }
        return transverseMassVector; 
    }

    int nGoodLeptons(const std::vector<ROOT::Math::PtEtaPhiEVector>& fourVec,
                        const std::vector<char>& selected1,
                        const std::vector<char>& selected2){
        return DefineHelpers::numberOfObjects(fourVec,25000,selected1,selected2);
    }

    int nGoodJets(const std::vector<ROOT::Math::PtEtaPhiEVector>& fourVec,
                        const std::vector<char>& selected1,
                        const std::vector<char>& selected2){
        return DefineHelpers::numberOfObjects(fourVec,25000,selected1,selected2);
    }

    std::vector<std::size_t> indexPtOrderedGoodOneSelec(const std::vector<ROOT::Math::PtEtaPhiEVector>& fourVec,
                                        const std::vector<char>& selection){
        return DefineHelpers::sortedPassedIndices(fourVec,selection);
    }

    std::vector<std::size_t> indexPtOrderedGoodTwoSelec(const std::vector<ROOT::Math::PtEtaPhiEVector>& fourVec,
                                        const std::vector<char>& selection1,
                                        const std::vector<char>& selection2){
        return DefineHelpers::sortedPassedIndices(fourVec,selection1,selection2);
    }

    /**
     * @brief Template functor class to get the value of a variable at a particular index.
     * @param index The position of the object in the in the index column.
     * @param referenceValue The value to return if the index is out of range
     * @param scale The scale to apply to the variable
     * @param T The type of of the variable at the given index
     */
    template <typename T>
    class variableAtIndex {
        public:
        variableAtIndex(std::size_t index,const T referenceValue, const T scale) : m_index(index), m_referenceValue(referenceValue),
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
     * @brief Template functor class to get the value of a variable at the index of objects ordered in pT.
     * The leading object should be retrieved with index 0.
     * @param index The position of the object in the pT ordered list
     * @param referenceValue The value to return if the index is out of range
     * @param scale The scale to apply to the variable
     * @return T The type of the variable at the given index
     */
    template <typename T>
    class variableAtPtIndex {
        public:
        variableAtPtIndex(std::size_t index,const T referenceValue, const T scale) : m_index(index), m_referenceValue(referenceValue),
        m_scale(scale) {}
        // Overload operator ()
        T operator()(const std::vector<T>& vec, const std::vector<std::size_t> ptIndices){
            if (ptIndices.size() <= m_index) return m_referenceValue;
            return vec[ptIndices[m_index]]/m_scale;
        }
        private:
        std::size_t m_index;
        T m_referenceValue;
        T m_scale;
    };

    /**
     * @brief Template functor class to get the value of a variable at a particular index given by another column.
     * @param index The position of the object in the in the index column.
     * @param referenceValue The value to return if the index is out of range
     * @param scale The scale to apply to the variable
     * @param T The type of the variable at the given index
     * @param V The type of the index column
     */
    template <typename T, typename V>
    class variableAtIndexFromColumn {
        public:
        variableAtIndexFromColumn(std::size_t index,const T referenceValue, const T scale) : m_index(index), m_referenceValue(referenceValue),
        m_scale(scale) {}
        // Overload operator ()
        T operator()(const std::vector<T>& vec, const std::vector<V> indexVec){
            if (indexVec.size() <= m_index) return m_referenceValue;
            return vec[indexVec[m_index]]/m_scale;
        }
        private:
        std::size_t m_index;
        T m_referenceValue;
        T m_scale;
    };

    /**
     * @brief Template functor class to get the value of a variable at a particular index in the pT order vector, the index given by another column.
     * @param referenceValue The value to return if the index is out of range
     * @param scale The scale to apply to the variable
     * @param T The type of the variable at the given index
     * @param V The type of the index column
     */
    template <typename T, typename V>
    class variableAtPtIndexFromColumn {
        public:
        variableAtPtIndexFromColumn(const T referenceValue, const T scale) : m_referenceValue(referenceValue), m_scale(scale) {}
        // Overload operator ()
        T operator()(const std::vector<T>& variableVec, const std::vector<std::size_t>& ptIndices, const std::vector<V>& indexVec){
            if (indexVec.size() == 0) return m_referenceValue;
            std::size_t index = static_cast<std::size_t>(ptIndices[indexVec[0]]);
            return variableVec[index]/m_scale;
        }
        private:
        T m_referenceValue;
        T m_scale;
    };

    /**
     * @brief Functor class to get the value of a variable at a particular index given by another column.
     * @param referenceValue The value to return if the index is out of range
     * @param scale The scale to apply to the variable
     */
    class SVMassFromPtOrderAndKLFitterIndex {
        public:
        SVMassFromPtOrderAndKLFitterIndex(const float referenceValue, const float scale) : m_referenceValue(referenceValue), m_scale(scale) {}
        // Overload operator ()
        float operator()(const std::vector<float>& svMassVec, const std::vector<std::size_t>& pTIndexVec, const std::vector<unsigned int>& klfIndexVec){
            if (klfIndexVec.size() == 0) return m_referenceValue;
            std::size_t index = static_cast<std::size_t>(pTIndexVec[klfIndexVec[0]]);
            return svMassVec[index]/m_scale;
        }
        private:
        float m_referenceValue;
        float m_scale;
    };

}

// Variables used in the electron channel

namespace ElectronVariables{

    // IMPORTANT: If both jets are tagged we test the SVMass of the leptonic top
    float SVMassTaggedJet(bool passedSelection, const std::vector<unsigned int>& bFromHadIndexVec, const std::vector<unsigned int> bFromLepIndexVec, std::vector<std::size_t>& ptOrderedIndices,
                         const std::vector<char>& bTagDecision, const std::vector<float>& SVMassVec){
        if (!passedSelection) return -1000; // This will be a marker of a bad event.

        // We need to convert the indices from the KLFitter results to the ntuple indices
        std::size_t bFromHadIndex = ptOrderedIndices[bFromHadIndexVec[0]];
        std::size_t bFromLepIndex = ptOrderedIndices[bFromLepIndexVec[0]];

        // If the hadrinic top is tagged we return the mass of the hadronic top
        bool hadronicTopTagged = bTagDecision[bFromHadIndex];
        bool leptonicTopTagged = bTagDecision[bFromLepIndex];
        if (hadronicTopTagged && leptonicTopTagged) return SVMassVec[bFromHadIndex];
        if (hadronicTopTagged) return SVMassVec[bFromHadIndex];
        if (leptonicTopTagged) return SVMassVec[bFromLepIndex];
        // This should never happen but this turns off compiler warnings
        LOG(ERROR) << "Event passed the selection but no jet from top was tagged! THIS SHOULD NOT HAPPEN!\n";
        return -1000;
    }
    float SVMassTestJet(bool passedSelection, const std::vector<unsigned int>& bFromHadIndexVec, const std::vector<unsigned int> bFromLepIndexVec, std::vector<std::size_t>& ptOrderedIndices,
                         const std::vector<char>& bTagDecision, const std::vector<float>& SVMassVec){
        if (!passedSelection) return -1000; // This will be a marker of a bad event.

        // We need to convert the indices from the KLFitter results to the ntuple indices
        std::size_t bFromHadIndex = ptOrderedIndices[bFromHadIndexVec[0]];
        std::size_t bFromLepIndex = ptOrderedIndices[bFromLepIndexVec[0]];

        // If the hadrinic top is tagged we return the mass of the hadronic top
        bool hadronicTopTagged = bTagDecision[bFromHadIndex];
        bool leptonicTopTagged = bTagDecision[bFromLepIndex];
        if (hadronicTopTagged && leptonicTopTagged) return SVMassVec[bFromLepIndex];
        if (hadronicTopTagged) return SVMassVec[bFromLepIndex];
        if (leptonicTopTagged) return SVMassVec[bFromHadIndex];
        // This should never happen but this turns off compiler warnings
        LOG(ERROR) << "Event passed the selection but no jet from top was tagged! THIS SHOULD NOT HAPPEN!\n";
        return -1000;
    }

    float SVMassTestJetFromNtuple(bool passedSelection, const std::vector<unsigned int>& bFromHadIndexVec, const std::vector<unsigned int> bFromLepIndexVec,
                                  const std::vector<char>& bTagDecision, const std::vector<float>& SVMassVec){
        if (!passedSelection) return -1000; // This will be a marker of a bad event.
        
        // We need to convert the indices from the KLFitter results to the ntuple indices
        std::size_t bFromHadIndex = bFromHadIndexVec[0];
        std::size_t bFromLepIndex = bFromLepIndexVec[0];

        // If the hadrinic top is tagged we return the mass of the hadronic top
        bool hadronicTopTagged = bTagDecision[bFromHadIndex];
        bool leptonicTopTagged = bTagDecision[bFromLepIndex];
        if (hadronicTopTagged && leptonicTopTagged) return SVMassVec[bFromLepIndex];
        if (hadronicTopTagged) return SVMassVec[bFromLepIndex];
        if (leptonicTopTagged) return SVMassVec[bFromHadIndex];
        // This should never happen but this turns off compiler warnings
        LOG(ERROR) << "Event passed the selection but no jet from top was tagged! THIS SHOULD NOT HAPPEN!\n";
        return -1000;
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
            LOG(INFO) << "Adding variable: "<<subVariableName<<"\n";
            mainNode = mainFrame->systematicDefine(mainNode,
                                         subVariableName,
                                         CommonVariables::variableAtPtIndex<T>(i,referenceValue,scale),
                                         {baseVariableName, indicesContainerName}); 
        }
    }

    void addKinematics(MainFrame* mainFrame,ROOT::RDF::RNode& mainNode, const char* baseVariableName,
                        const char* ptOrderIndicesContainer, const char* objectIndexContainer,
                        const char* pTContainer, const char* etaContainer, const char* phiContainer){
        std::string originalVariableName = baseVariableName;
        // Used to add NOSYS at the end of every variable.
        std::string postfix = "NOSYS";
        
        // Register the variables
        // pT
        std::string label = "_pt_";
        std::string variableName = originalVariableName+label+postfix;
        LOG(INFO) << "Adding variable: "<<variableName<<"\n";
            mainNode = mainFrame->systematicDefine(mainNode,
                                         variableName,
                                         CommonVariables::variableAtPtIndexFromColumn<float,unsigned int>(-100.0f,1000.0f),
                                         {pTContainer, ptOrderIndicesContainer, objectIndexContainer}); 
        // eta
        label = "_eta_";
        variableName = originalVariableName+label+postfix;
        LOG(INFO) << "Adding variable: "<<variableName<<"\n";
            mainNode = mainFrame->systematicDefine(mainNode,
                                         variableName,
                                         CommonVariables::variableAtPtIndexFromColumn<float,unsigned int>(-10.0f,1.0f),
                                         {etaContainer, ptOrderIndicesContainer, objectIndexContainer}); 
        // 
        label = "_phi_";
        variableName = originalVariableName+label+postfix;
        LOG(INFO) << "Adding variable: "<<variableName<<"\n";
            mainNode = mainFrame->systematicDefine(mainNode,
                                         variableName,
                                         CommonVariables::variableAtPtIndexFromColumn<float,unsigned int>(4.0f,1.0f),
                                         {phiContainer, ptOrderIndicesContainer, objectIndexContainer});

    }
}