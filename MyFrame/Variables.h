// File with functions to calculate variables
#pragma once
// Inlcude the math library
#include<vector>
#include "Math/Vector4D.h"
#include "ROOT/RDataFrame.hxx"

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
            float transverseMass = sqrt(2.0*particle_pt*met_pt*(1.0-cos(deltaPhi)));
            transverseMassVector.push_back(transverseMass);
        }
        return transverseMassVector;
    }

    int nGoodLeptons(const std::vector<ROOT::Math::PtEtaPhiEVector>& fourVec,
                        const std::vector<char>& selected){
        return DefineHelpers::numberOfObjects(fourVec,25000,selected);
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

}

// Variables used in the electron channel

namespace ElectronVariables{

    // IMPORTANT: If both jets are tagged we test the SVMass of the leptonic top
    float SVMassTaggedJet(bool passedSelection, const std::vector<unsigned int>& bFromHadIndexVec, const std::vector<unsigned int> bFromLepIndexVec,
                         const std::vector<char>& bTagDecision, const std::vector<float>& SVMassVec){
        if (!passedSelection) return -1000; // This will be a marker of a bad event.
        // If the hadrinic top is tagged we return the mass of the hadronic top
        bool hadronicTopTagged = bTagDecision[bFromHadIndexVec[0]];
        bool leptonicTopTagged = bTagDecision[bFromLepIndexVec[0]];
        if (hadronicTopTagged && leptonicTopTagged) return SVMassVec[bFromHadIndexVec[0]];
        if (hadronicTopTagged) return SVMassVec[bFromHadIndexVec[0]];
        if (leptonicTopTagged) return SVMassVec[bFromLepIndexVec[0]];
    }
    float SVMassTestJet(bool passedSelection, const std::vector<unsigned int>& bFromHadIndexVec, const std::vector<unsigned int> bFromLepIndexVec,
                         const std::vector<char>& bTagDecision, const std::vector<float>& SVMassVec){
        if (!passedSelection) return -1000; // This will be a marker of a bad event.
        // If the hadrinic top is tagged we return the mass of the hadronic top
        bool hadronicTopTagged = bTagDecision[bFromHadIndexVec[0]];
        bool leptonicTopTagged = bTagDecision[bFromLepIndexVec[0]];
        if (hadronicTopTagged && leptonicTopTagged) return SVMassVec[bFromLepIndexVec[0]];
        if (hadronicTopTagged) return SVMassVec[bFromLepIndexVec[0]];
        if (leptonicTopTagged) return SVMassVec[bFromHadIndexVec[0]];
    }
}