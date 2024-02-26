#pragma once
#include<vector>

// This function is used to print the elements of a vector, it is used for debugging
template <typename T>
void printVector(const std::vector<T>& vec, std::string name = ""){
    std::cout<< std::endl;
    std::cout<< "Vector "<< name <<" size = " << vec.size() << std::endl;
    std::cout<< "Elements = ";
    for (const auto& element : vec){
        std::cout << element << " ";
    }
    std::cout<< std::endl;
}


// This functions are used frequently in the selection cuts
namespace CommonCuts {
    // Function to see if certain vector variable is greater than a value.
    bool greaterThan(const std::vector<float>& vec, std::size_t index, float value){
        return vec[index] > value;
    }
    // See if the object located at index is selected by the algorithm
    bool indexSelectedByAlgorithm(const std::vector<char>& algorithm, std::size_t index){
        return algorithm[index];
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
        return nTupleFlag && numberOfElectrons == 1 && triggered && triggerMatched && numberOfJets == 4;
    }

    // Transverse mass cut
    bool transverseMass40(const std::vector<float>& transverseMassVec,const std::vector<std::size_t>& ptIndex){
        if (ptIndex.size() == 0) return false;
        return CommonCuts::greaterThan(transverseMassVec,ptIndex[0],40000);
    }

    // Electron pT cut
    bool electronPt30(const std::vector<float>& ptVec,const std::vector<std::size_t>& ptIndex){
        if (ptIndex.size() == 0) return false;
        return CommonCuts::greaterThan(ptVec,ptIndex[0],30000);
    }

    // MET cut
    bool met20(const float met){ return met > 20000; }

    // Leading jet passing the b-tagging
    bool leadingJetBtag(const std::vector<char>& btagged,const std::vector<std::size_t>& ptIndex){
        if (ptIndex.size() == 0) return false;
        return CommonCuts::indexSelectedByAlgorithm(btagged,ptIndex[0]);
    }

    // Pass a certain KLFitterScore
    bool klfitterLH(const std::vector<float>& klfitterLH){
        if (klfitterLH.size()==0) return false;
        return CommonCuts::greaterThan(klfitterLH,0,-48);
    }

    // Either the b-from-top or the b-from-Lep or both pass the given b-taggingWP
    // Note the indices present in KLFitter results correspond to the indices of pT ordered jets.
    // Then, we need to convert back to the ntuple indices. This is why we need also the jetPtOderedIndex vector.
    bool atLeastOneBFromTopTagged(const std::vector<unsigned int>& bFromHadIndexVec, const std::vector<unsigned int>&bFromLepIndexVec, std::vector<std::size_t>& ptOrderedIndices,
                                  const std::vector<char>& bTagDecision){
        // If no KLFitter results are present return false
        if (bFromHadIndexVec.size() == 0 || bFromLepIndexVec.size() == 0 || ptOrderedIndices.size() != 4) return false;

        //printVector(ptOrderedIndices,"ptOrdered");
        //printVector(bFromHadIndexVec,"bFromHad");
        //printVector(bFromLepIndexVec,"bFromLep");
        // Otherwise, we need to convert the indices from the KLFitter results to the ntuple indices
        std::size_t bFromHadIndex = ptOrderedIndices[bFromHadIndexVec[0]];
        std::size_t bFromLepIndex = ptOrderedIndices[bFromLepIndexVec[0]];

        //std::cout << "bFromHadIndex = " << bFromHadIndex  << " bFromLepIndex = " << bFromLepIndex << std::endl;

        return  CommonCuts::indexSelectedByAlgorithm(bTagDecision,bFromHadIndex) || CommonCuts::indexSelectedByAlgorithm(bTagDecision,bFromLepIndex);
    }

    bool atLeastOneBFromTopTaggedAlternative(const std::vector<unsigned int>& bFromHadIndexVec, const std::vector<unsigned int>&bFromLepIndexVec,
                                  const std::vector<char>& bTagDecision){
        // If no KLFitter results are present return false
        if (bFromHadIndexVec.size() == 0 || bFromLepIndexVec.size() == 0) return false;

        //printVector(bFromHadIndexVec,"bFromHad");
        //printVector(bFromLepIndexVec,"bFromLep");
        // Otherwise, we need to convert the indices from the KLFitter results to the ntuple indices
        std::size_t bFromHadIndex = bFromHadIndexVec[0];
        std::size_t bFromLepIndex = bFromLepIndexVec[0];

        //std::cout << "bFromHadIndex = " << bFromHadIndex  << " bFromLepIndex = " << bFromLepIndex << std::endl;

        return  CommonCuts::indexSelectedByAlgorithm(bTagDecision,bFromHadIndex) || CommonCuts::indexSelectedByAlgorithm(bTagDecision,bFromLepIndex);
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

    // Basic selection with number of good objects, triggers and correct ntuple branch.
    bool basic(const char& nTupleFlag, int numberOfMuons, int numberOfJets,bool triggered, bool triggerMatched){
        return nTupleFlag && numberOfMuons == 1 && triggered && triggerMatched && numberOfJets == 4;
    }

    // Transverse mass cut
    bool transverseMass40(const std::vector<float>& transverseMassVec,const std::vector<std::size_t>& ptIndex){
        if (ptIndex.size() == 0) return false;
        return CommonCuts::greaterThan(transverseMassVec,ptIndex[0],40000);
    }

    // Muon pT cut
    bool muonPt30(const std::vector<float>& ptVec,const std::vector<std::size_t>& ptIndex){
        if (ptIndex.size() == 0) return false;
        return CommonCuts::greaterThan(ptVec,ptIndex[0],30000);
    }

    // MET cut
    bool met20(const float met){ return met > 20000; }

    // Leading jet passing the b-tagging
    bool leadingJetBtag(const std::vector<char>& btagged,const std::vector<std::size_t>& ptIndex){
        return ElectronSelection::leadingJetBtag(btagged,ptIndex);
    }

    // Pass a certain KLFitterScore
    bool klfitterLH(const std::vector<float>& klfitterLH){
        if (klfitterLH.size()==0) return false;
        return CommonCuts::greaterThan(klfitterLH,0,-48);
    }

    // Both b-from-top and b-from-Lep pass the given b-taggingWP
    bool bothBFromTopTagged(const std::vector<unsigned int>& bFromHadIndex, const std::vector<unsigned int>& bFromLepIndex, std::vector<std::size_t>& ptOrderedIndices,
                            const std::vector<char>& bTagDecision){
        return  CommonCuts::indexSelectedByAlgorithm(bTagDecision,bFromHadIndex[0]) && CommonCuts::indexSelectedByAlgorithm(bTagDecision,bFromLepIndex[0]);
    }
}

