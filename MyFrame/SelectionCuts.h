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
    bool returnTrue(const char& dummy){
        bool dummy2 = dummy;
        dummy2=true;
        return dummy2;
    }

    // Functions to check if a certain variable is equal/greater to a cut value (T)
    template <typename T, int cut>
    bool isEqual(T variable){
        return variable == cut;
    }
    template <typename T, int cut>
    bool isGreater(T variable){
        return variable > cut;
    }

    // Function to see if certain vector variable is greater than a value.
    bool greaterThan(const std::vector<float>& vec, std::size_t index, float value){
        return vec[index] > value;
    }
    // See if the object located at index is selected by the algorithm
    bool selectedByAlgorithmAtIndex(const std::vector<char>& algorithm, std::size_t index){
        return algorithm[index];
    }
    // See if the object located at index is selected by the algorithm.
    // The index is given by another column that contains the index of the object.
    bool selectedByAlgorithmFromIndexStoredInColumn(const std::vector<char>& algorithm, int indexInColumn){
        if (algorithm.size() <= static_cast<std::size_t>(indexInColumn)) return false;
        return static_cast<bool>(algorithm[indexInColumn]);
    }

    // Flavour selectors
    bool lOrOtherlavour(int jetFlavour){
        bool isC = jetFlavour == 4;
        bool isB = jetFlavour == 5;
        bool isBorC = isC || isB;
        return !isBorC; // If jet is light this also returns true
    }
    bool lFlavour(int jetFlavour){
        return CommonCuts::lOrOtherlavour(jetFlavour);
    }
    bool cFlavour(int jetFlavour){
        return jetFlavour == 4;
    }
    bool bFlavour(int jetFlavour){
        return jetFlavour == 5;
    }

    // MET cut
    bool met(const float met){ return met > 30000; }

    // Transverse mass cut
    bool transverseMass(const std::vector<float>& transverseMassVec,const std::vector<std::size_t>& ptIndex){
        if (ptIndex.size() == 0) return false;
        return CommonCuts::greaterThan(transverseMassVec,ptIndex[0],40);
    }

    // Pass a certain KLFitter score
    bool klfitterLH(const std::vector<float>& klfitterLH){
        if (klfitterLH.size()==0) return false;
        return CommonCuts::greaterThan(klfitterLH,0,-53);
    }

    // Pass a certain HyPER classification score
    bool hyperScore(const float hyperScore){ return hyperScore > 0.0;}

    // Only fully matched ttbar events
    bool fullyMatched(Int_t truth_down_index, Int_t truth_up_index, Int_t truth_bhad_index, Int_t truth_blep_index, bool isTtbarSL){

        // if(isTtbarSL) { //TO DO: find a way to make this only for ttbar SL events
            bool have_down = (truth_down_index > -1);
            bool have_up   = (truth_up_index > -1);
            bool have_bhad = (truth_bhad_index > -1);
            bool have_blep = (truth_blep_index > -1);

            return (have_down && have_up && have_bhad && have_blep);
        // }else{
        //     return true;
        // }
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
        return nTupleFlag && numberOfElectrons == 1 && triggered && triggerMatched && (numberOfJets == 4 || numberOfJets == 5);
    }

    // Electron pT cut
    bool electronPt(const std::vector<float>& ptVec,const std::vector<std::size_t>& ptIndex){
        if (ptIndex.size() == 0) return false;
        return CommonCuts::greaterThan(ptVec,ptIndex[0], 30000);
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
        return nTupleFlag && numberOfMuons == 1 && triggered && triggerMatched && (numberOfJets == 4 || numberOfJets == 5);
    }

    // Muon pT cut
    bool muonPt(const std::vector<float>& ptVec,const std::vector<std::size_t>& ptIndex){
        if (ptIndex.size() == 0) return false;
        return CommonCuts::greaterThan(ptVec,ptIndex[0], 30000);
    }

    bool bothLightJetsTagged(const std::vector<char>& algorithm, int indexJet1, int indexJet2){
        bool tagged1 = CommonCuts::selectedByAlgorithmFromIndexStoredInColumn(algorithm,indexJet1);
        bool tagged2 = CommonCuts::selectedByAlgorithmFromIndexStoredInColumn(algorithm,indexJet2);
        return tagged1 && tagged2;
    }

    bool exactlyOneLightJetTagged(const std::vector<char>& algorithm, int indexJet1, int indexJet2){
        bool tagged1 = CommonCuts::selectedByAlgorithmFromIndexStoredInColumn(algorithm,indexJet1);
        bool tagged2 = CommonCuts::selectedByAlgorithmFromIndexStoredInColumn(algorithm,indexJet2);
        return tagged1 != tagged2;
    }

    bool lightJetTagged(const std::vector<char>& algorithm, int indexJet){
        bool tagged = CommonCuts::selectedByAlgorithmFromIndexStoredInColumn(algorithm,indexJet);
        return tagged;
    }

    bool noLightJetsTagged(const std::vector<char>& algorithm, int indexJet1, int indexJet2){
        bool tagged1 = CommonCuts::selectedByAlgorithmFromIndexStoredInColumn(algorithm,indexJet1);
        bool tagged2 = CommonCuts::selectedByAlgorithmFromIndexStoredInColumn(algorithm,indexJet2);
        return !tagged1 && !tagged2;
    }
    
    // Flavour selectors
    bool llFlavour(int jetFlavour1, int jetFlavour2){
        return CommonCuts::lOrOtherlavour(jetFlavour1) && CommonCuts::lOrOtherlavour(jetFlavour2);
    }
    bool lcFlavour(int jetFlavour1, int jetFlavour2){
        return CommonCuts::lOrOtherlavour(jetFlavour1) && jetFlavour2 == 4;
    }

    bool lbFlavour(int jetFlavour1, int jetFlavour2){
        return CommonCuts::lOrOtherlavour(jetFlavour1) && jetFlavour2 == 5;
    }

    bool blFlavour(int jetFlavour1, int jetFlavour2){
        return jetFlavour1 == 5 && CommonCuts::lOrOtherlavour(jetFlavour2);
    }

    bool clFlavour(int jetFlavour1, int jetFlavour2){
        return jetFlavour1 == 4 && CommonCuts::lOrOtherlavour(jetFlavour2);
    }
    bool cbFlavour(int jetFlavour1, int jetFlavour2){
        return jetFlavour1 == 4 && jetFlavour2 == 5;
    }
    bool bcFlavour(int jetFlavour1, int jetFlavour2){
        return jetFlavour1 == 5 && jetFlavour2 == 4;
    }
    bool ccFlavour(int jetFlavour1, int jetFlavour2){
        return jetFlavour1 == 4 && jetFlavour2 == 4;
    }
    bool bbFlavour(int jetFlavour1, int jetFlavour2){
        return jetFlavour1 == 5 && jetFlavour2 == 5;
    }
}

