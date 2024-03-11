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
    bool selectedByAlgorithmAtIndex(const std::vector<char>& algorithm, std::size_t index){
        return algorithm[index];
    }
    // See if the object located at index is selected by the algorithm.
    // The index is given by another column that contains the index of the object in the pt-ordered list.
    bool selectedByAlgorithmAtPtIndexFromColumn(const std::vector<char>& algorithm, const std::vector<std::size_t>& pTIndexVec, const std::vector<unsigned int>& columnIndex){
        if (columnIndex.size() == 0) return false;
        return algorithm[pTIndexVec[columnIndex[0]]];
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
        return CommonCuts::greaterThan(transverseMassVec,ptIndex[0],30);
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
        return CommonCuts::selectedByAlgorithmAtIndex(btagged,ptIndex[0]);
    }

    // Pass a certain KLFitterScore
    bool klfitterLH(const std::vector<float>& klfitterLH){
        if (klfitterLH.size()==0) return false;
        return CommonCuts::greaterThan(klfitterLH,0,-53);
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
        return CommonCuts::greaterThan(transverseMassVec,ptIndex[0],30);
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
        return CommonCuts::greaterThan(klfitterLH,0,-53);
    }

    // Both b-from-top and b-from-Lep pass the given b-taggingWP
    bool bothBFromTopTagged(const std::vector<unsigned int>& bFromHadIndex, const std::vector<unsigned int>& bFromLepIndex, //std::vector<std::size_t>& ptOrderedIndices,
                            const std::vector<char>& bTagDecision){
        return  CommonCuts::selectedByAlgorithmAtIndex(bTagDecision,bFromHadIndex[0]) && CommonCuts::selectedByAlgorithmAtIndex(bTagDecision,bFromLepIndex[0]);
    }
}

