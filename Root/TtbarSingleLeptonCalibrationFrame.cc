#include <algorithm>
#include "Calibrator/TtbarSingleLeptonCalibrationFrame.h"
#include "FastFrames/DefineHelpers.h"
#include "FastFrames/UniqueSampleID.h"
#include "Calibrator/SelectionCuts.h"
#include "Calibrator/Variables.h"

ROOT::RDF::RNode TtbarSingleLeptonCalibrationFrame::defineVariables(ROOT::RDF::RNode mainNode,
                                              const std::shared_ptr<Sample>& sample,
                                              const UniqueSampleID& id) {

  // You can also use the UniqueSampleID object to apply a custom define
  // based on the sample:
  //   id.dsid() returns sample DSID
  //   id.campaign() returns sample campaign
  //   id.simulation() return simulation flavour
  // You can use it in your functions to apply only per sample define

  // Add all the variables needed for the analysisx
  LOG(INFO) << "You are running custom class: TtbarSingleLeptonCalibrationFrame"<<std::endl;

  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////// Object multiplicity ////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

  // The SL ntuples used here do not provide separate *_select_or_NOSYS columns.
  // Follow the existing Zll/Simon ttbar convention and reuse the object
  // selection column as the second mask.
  std::string el_OR_flag = "el_select_tight_NOSYS";
  std::string mu_OR_flag = "mu_select_tight_NOSYS";
  std::string jet_OR_flag = "jet_select_baselineJvt_NOSYS";

  auto initialColNames = mainNode.GetColumnNames();
  const auto hasInputColumn = [&](const std::string& name) {
    return std::find(initialColNames.begin(), initialColNames.end(), name) != initialColNames.end();
  };

  const bool hasKLFitterInput =
    hasInputColumn("KLFitter_bhad_jetIndex_NOSYS") &&
    hasInputColumn("KLFitter_blep_jetIndex_NOSYS") &&
    hasInputColumn("KLFitter_lq1_jetIndex_NOSYS") &&
    hasInputColumn("KLFitter_lq2_jetIndex_NOSYS") &&
    hasInputColumn("KLFitter_logLikelihood_NOSYS");

  auto defineMissingInt = [&](const std::string& name) {
    LOG(INFO) << "Adding missing-KLF sentinel int variable: " << name << "\n";
    mainNode = m_Calibrator->systematicDefine(mainNode, name, []() { return -1; }, {});
  };
  auto defineMissingKLFIndexVector = [&](const std::string& name) {
    LOG(INFO) << "Adding missing-KLF sentinel index vector: " << name << "\n";
    mainNode = m_Calibrator->systematicDefine(mainNode, name, []() { return std::vector<unsigned int>{}; }, {});
  };
  auto defineMissingFloat = [&](const std::string& name) {
    LOG(INFO) << "Adding missing-KLF sentinel float variable: " << name << "\n";
    mainNode = m_Calibrator->systematicDefine(mainNode, name, []() { return -999.0f; }, {});
  };
  auto defineMissingSVMass = [&](const std::string& name) {
    LOG(INFO) << "Adding missing-KLF sentinel SV-mass variable: " << name << "\n";
    mainNode = m_Calibrator->systematicDefine(mainNode, name, []() { return -1000.0f; }, {});
  };
  auto defineMissingBool = [&](const std::string& name) {
    LOG(INFO) << "Adding missing-KLF false selection: " << name << "\n";
    mainNode = m_Calibrator->systematicDefine(mainNode, name, []() { return false; }, {});
  };

  if (!hasKLFitterInput) {
    LOG(INFO) << "KLFitter branches are missing. KLFitter regions and selections will select zero events.\n";
  }

  const bool isMC = !id.isData();
  LOG(INFO) << "Adding variable: Common_isMC_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(
      mainNode, "Common_isMC_NOSYS", [isMC]() { return isMC; }, {});
  if (std::find(initialColNames.begin(), initialColNames.end(), "globalTriggerMatch_NOSYS") != initialColNames.end()){
    LOG(INFO) << "Adding variable: globalTriggerMatch_bool_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                           "globalTriggerMatch_bool_NOSYS",
                                           CommonVariables::charToBool,
                                           {"globalTriggerMatch_NOSYS"});
  } else {
    LOG(INFO) << "Adding variable: globalTriggerMatch_bool_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                           "globalTriggerMatch_bool_NOSYS",
                                           CommonVariables::dummyBool,
                                           {});
  }

  LOG(INFO) << "Adding variable: nElectrons_tight_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "nElectrons_tight_NOSYS",
                                         CommonVariables::nGoodLeptons,
                                         {"el_pt_NOSYS", "el_select_tight_NOSYS",el_OR_flag});

  LOG(INFO) << "Adding variable: nMuons_tight_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "nMuons_tight_NOSYS",
                                         CommonVariables::nGoodLeptons,
                                         {"mu_pt_NOSYS", "mu_select_tight_NOSYS",mu_OR_flag});

  LOG(INFO) << "Adding variable: nJets_good_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "nJets_good_NOSYS",
                                         CommonVariables::nGoodJets,
                                         {"jet_pt_NOSYS", "jet_select_baselineJvt_NOSYS",jet_OR_flag});

  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////// Transverse mass of leptons ////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////


  LOG(INFO) << "Adding variable: el_transMass_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "el_transMass_NOSYS",
                                         CommonVariables::transverseMass,
                                         {"el_pt_NOSYS", "el_phi","met_met_NOSYS","met_phi_NOSYS"});           

  LOG(INFO) << "Adding variable: mu_transMass_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "mu_transMass_NOSYS",
                                         CommonVariables::transverseMass,
                                         {"mu_pt_NOSYS", "mu_phi", "met_met_NOSYS","met_phi_NOSYS"});  

  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////// Pt indices ////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////


  LOG(INFO) << "Adding variable: jets_ptOrderIndex_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jets_ptOrderIndex_NOSYS",
                                         CommonVariables::indexPtOrderedGoodTwoSelec,
                                         {"jet_pt_NOSYS", "jet_select_baselineJvt_NOSYS",jet_OR_flag});  
  
  LOG(INFO) << "Adding variable: el_ptOrderIndex_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "el_ptOrderIndex_NOSYS",
                                         CommonVariables::indexPtOrderedGoodTwoSelec,
                                         {"el_pt_NOSYS", "el_select_tight_NOSYS",el_OR_flag});

  LOG(INFO) << "Adding variable: mu_ptOrderIndex_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "mu_ptOrderIndex_NOSYS",
                                         CommonVariables::indexPtOrderedGoodTwoSelec,
                                         {"mu_pt_NOSYS", "mu_select_tight_NOSYS",mu_OR_flag});

  if (hasKLFitterInput) {
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////// Jet KLFitter indices ////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

  LOG(INFO) << "Adding variable: bHad_indexKLF_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "bHad_indexKLF_NOSYS",
                                         CommonVariables::fromKLFToNtupleIndex,
                                         {"KLFitter_bhad_jetIndex_NOSYS"});

  LOG(INFO) << "Adding variable: bLep_indexKLF_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "bLep_indexKLF_NOSYS",
                                         CommonVariables::fromKLFToNtupleIndex,
                                         {"KLFitter_blep_jetIndex_NOSYS"});

  LOG(INFO) << "Adding variable: topHad_indexKLF_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "topHad_indexKLF_NOSYS",
                                         CommonVariables::fromKLFToNtupleIndex,
                                         {"KLFitter_bhad_jetIndex_NOSYS"});
    
  LOG(INFO) << "Adding variable: topLep_indexKLF_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "topLep_indexKLF_NOSYS",
                                         CommonVariables::fromKLFToNtupleIndex,
                                         {"KLFitter_blep_jetIndex_NOSYS"});

  LOG(INFO) << "Adding variable: W1_indexKLF_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "W1_indexKLF_NOSYS",
                                         CommonVariables::fromKLFToNtupleIndex,
                                         {"KLFitter_lq1_jetIndex_NOSYS"});

  LOG(INFO) << "Adding variable: W2_indexKLF_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "W2_indexKLF_NOSYS",
                                         CommonVariables::fromKLFToNtupleIndex,
                                         {"KLFitter_lq2_jetIndex_NOSYS"});
  } else {
    defineMissingKLFIndexVector("KLFitter_bhad_jetIndex_NOSYS");
    defineMissingKLFIndexVector("KLFitter_blep_jetIndex_NOSYS");
    defineMissingKLFIndexVector("KLFitter_lq1_jetIndex_NOSYS");
    defineMissingKLFIndexVector("KLFitter_lq2_jetIndex_NOSYS");
    defineMissingInt("bHad_indexKLF_NOSYS");
    defineMissingInt("bLep_indexKLF_NOSYS");
    defineMissingInt("topHad_indexKLF_NOSYS");
    defineMissingInt("topLep_indexKLF_NOSYS");
    defineMissingInt("W1_indexKLF_NOSYS");
    defineMissingInt("W2_indexKLF_NOSYS");
  }


  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////// Jet HyPER indices ////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

  LOG(INFO) << "Adding variable: bHad_indexHyPER_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "bHad_indexHyPER_NOSYS",
                                         CommonVariables::getHyPERbHadIndex,
                                         {"hyper_TtbarLJets_TopHad_Indices_NOSYS", "hyper_TtbarLJets_WHad_Indices_NOSYS"});

  LOG(INFO) << "Adding variable: bLep_indexHyPER_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "bLep_indexHyPER_NOSYS",
                                         CommonVariables::getHyPERbLepIndex,
                                         {"hyper_TtbarLJets_TopLep_Indices_NOSYS"});

  LOG(INFO) << "Adding variable: W1_indexHyPER_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "W1_indexHyPER_NOSYS",
                                         CommonVariables::getHyPERW1Index,
                                         {"hyper_TtbarLJets_WHad_Indices_NOSYS", "jet_pt_NOSYS"});

  LOG(INFO) << "Adding variable: W2_indexHyPER_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "W2_indexHyPER_NOSYS",
                                         CommonVariables::getHyPERW2Index,
                                         {"hyper_TtbarLJets_WHad_Indices_NOSYS", "jet_pt_NOSYS"});

  LOG(INFO) << "Adding variable: probe_indexHyPER_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "probe_indexHyPER_NOSYS",
                                         CommonVariables::regionDependentProbeIndex,
                                         {"pass_mujets_NOSYS", "pass_ejets_NOSYS",
                                          "bLep_indexHyPER_NOSYS", "W1_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: hyper_TtbarLJets_sumMult2_Score_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "hyper_TtbarLJets_sumMult2_Score_NOSYS",
                                         CommonVariables::sumMult2,
                                         {"hyper_TtbarLJets_TopHad_Score_NOSYS", "hyper_TtbarLJets_TopLep_Score_NOSYS", "hyper_TtbarLJets_WHad_Score_NOSYS"});

  LOG(INFO) << "Adding variable: hyper_TtbarLJets_mult3_Score_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "hyper_TtbarLJets_mult3_Score_NOSYS",
                                         CommonVariables::mult3,
                                         {"hyper_TtbarLJets_TopHad_Score_NOSYS", "hyper_TtbarLJets_TopLep_Score_NOSYS", "hyper_TtbarLJets_WHad_Score_NOSYS"});

  LOG(INFO) << "Adding variable: HyPER_class_score_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "HyPER_class_score_NOSYS",
                                         [](float score){ return static_cast<double>(score); },
                                         {"hyper_TtbarLJets_Classification_Score_NOSYS"});

  LOG(INFO) << "Adding variable: probe_HyPER_score_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "probe_HyPER_score_NOSYS",
                                         [](float score){ return static_cast<double>(score); },
                                         {"hyper_TtbarLJets_mult3_Score_NOSYS"});

  LOG(INFO) << "Adding variable: probe_W1_HyPER_score_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "probe_W1_HyPER_score_NOSYS",
                                         [](float score){ return static_cast<double>(score); },
                                         {"hyper_TtbarLJets_mult3_Score_NOSYS"});

  LOG(INFO) << "Adding variable: probe_W2_HyPER_score_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "probe_W2_HyPER_score_NOSYS",
                                         [](float score){ return static_cast<double>(score); },
                                         {"hyper_TtbarLJets_mult3_Score_NOSYS"});

  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////// Electron + Muon kinematics ////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////


  LOG(INFO) << "Adding variable: el1_pt_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "el1_pt_NOSYS",
                                         CommonVariables::variableAtPtIndex<float>(0,-1.f,1000.0f),
                                         {"el_pt_NOSYS", "el_ptOrderIndex_NOSYS"});
  
  LOG(INFO) << "Adding variable: el1_eta_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "el1_eta_NOSYS",
                                         CommonVariables::variableAtPtIndex<float>(0,-10.f,1.0f),
                                         {"el_eta", "el_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: el1_phi_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "el1_phi_NOSYS",
                                         CommonVariables::variableAtPtIndex<float>(0,4.f,1.0f),
                                         {"el_phi", "el_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: el1_transMass_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "el1_transMass_NOSYS",
                                         CommonVariables::variableAtPtIndex<float>(0,-1.f,1.0f),
                                         {"el_transMass_NOSYS", "el_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: el1_passOR_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "el1_passOR_NOSYS",
                                         CommonVariables::variableAtPtIndex<char>(0,2,1),
                                         {el_OR_flag, "el_ptOrderIndex_NOSYS"});
  
  auto defineUnitScaleFactor = [&](const std::string& name) {
    LOG(INFO) << "Adding data-safe unit scale factor: " << name << "\n";
    mainNode = m_Calibrator->systematicDefine(mainNode, name, []() { return 1.0f; }, {});
  };

  if (hasInputColumn("el_id_effSF_tight_NOSYS")) {
  LOG(INFO) << "Adding variable: el1_idSF_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "el1_idSF_NOSYS",
                                         CommonVariables::leptonSFAtPtIndex<float, float>(0,1.0),
                                         {"el_id_effSF_tight_NOSYS", "el_ptOrderIndex_NOSYS"});
  } else {
    defineUnitScaleFactor("el1_idSF_NOSYS");
  }

  if (hasInputColumn("el_reco_effSF_tight_NOSYS")) {
  LOG(INFO) << "Adding variable: el1_recoSF_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "el1_recoSF_NOSYS",
                                         CommonVariables::leptonSFAtPtIndex<float, float>(0,1.0),
                                         {"el_reco_effSF_tight_NOSYS", "el_ptOrderIndex_NOSYS"});
  } else {
    defineUnitScaleFactor("el1_recoSF_NOSYS");
  }

  if (hasInputColumn("el_isol_effSF_tight_NOSYS")) {
  LOG(INFO) << "Adding variable: el1_isolSF_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "el1_isolSF_NOSYS",
                                         CommonVariables::leptonSFAtPtIndex<float, float>(0,1.0),
                                         {"el_isol_effSF_tight_NOSYS", "el_ptOrderIndex_NOSYS"});   
  } else {
    defineUnitScaleFactor("el1_isolSF_NOSYS");
  }                                   
  
  LOG(INFO) << "Adding variable: mu1_pt_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "mu1_pt_NOSYS",
                                         CommonVariables::variableAtPtIndex<float>(0,-1.f,1000.0f),
                                         {"mu_pt_NOSYS", "mu_ptOrderIndex_NOSYS"});
  
  LOG(INFO) << "Adding variable: mu1_eta_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "mu1_eta_NOSYS",
                                         CommonVariables::variableAtPtIndex<float>(0,-10.f,1.0f),
                                         {"mu_eta", "mu_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: mu1_phi_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "mu1_phi_NOSYS",
                                         CommonVariables::variableAtPtIndex<float>(0,4.f,1.0f),
                                         {"mu_phi", "mu_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: mu1_transMass_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "mu1_transMass_NOSYS",
                                         CommonVariables::variableAtPtIndex<float>(0,-1.f,1.0f),
                                         {"mu_transMass_NOSYS", "mu_ptOrderIndex_NOSYS"});

  if (hasInputColumn("mu_reco_effSF_tight_NOSYS")) {
  LOG(INFO) << "Adding variable: mu1_recoSF_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "mu1_recoSF_NOSYS",
                                         CommonVariables::leptonSFAtPtIndex<float, float>(0,1.0),
                                         {"mu_reco_effSF_tight_NOSYS", "mu_ptOrderIndex_NOSYS"});
  } else {
    defineUnitScaleFactor("mu1_recoSF_NOSYS");
  }

  if (hasInputColumn("mu_isol_effSF_tight_NOSYS")) {
  LOG(INFO) << "Adding variable: mu1_isolSF_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "mu1_isolSF_NOSYS",
                                         CommonVariables::leptonSFAtPtIndex<float, float>(0,1.0),
                                         {"mu_isol_effSF_tight_NOSYS", "mu_ptOrderIndex_NOSYS"});
  } else {
    defineUnitScaleFactor("mu1_isolSF_NOSYS");
  }

  if (hasInputColumn("mu_TTVA_effSF_tight_NOSYS")) {
  LOG(INFO) << "Adding variable: mu1_ttvaSF_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "mu1_ttvaSF_NOSYS",
                                         CommonVariables::leptonSFAtPtIndex<float, float>(0,1.0),
                                         {"mu_TTVA_effSF_tight_NOSYS", "mu_ptOrderIndex_NOSYS"});
  } else {
    defineUnitScaleFactor("mu1_ttvaSF_NOSYS");
  }

  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////// Jet kinematics + additional WPs ////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

  auto colNames = mainNode.GetColumnNames();

  auto hasColumn = [&](const std::string& name) {
    return std::find(colNames.begin(), colNames.end(), name) != colNames.end();
  };

  auto defineJetTagAlias = [&](const std::string& expectedName,
                               const std::string& actualName) {
    if (!hasColumn(expectedName) && hasColumn(actualName)) {
      LOG(INFO) << "Adding compatibility alias: "
                << expectedName << " -> " << actualName << "\n";
      mainNode = mainNode.Define(
          expectedName,
          [](const std::vector<char>& tag) { return tag; },
          {actualName});
      colNames.push_back(expectedName);
    }
  };

  defineJetTagAlias("jet_GN2v01_FixedCutBEff_65_select",
                    "jet_select_GN2v01_FixedCutBEff_65");
  defineJetTagAlias("jet_GN2v01_FixedCutBEff_70_select",
                    "jet_select_GN2v01_FixedCutBEff_70");
  defineJetTagAlias("jet_GN2v01_FixedCutBEff_77_select",
                    "jet_select_GN2v01_FixedCutBEff_77");
  defineJetTagAlias("jet_GN2v01_FixedCutBEff_85_select",
                    "jet_select_GN2v01_FixedCutBEff_85");
  defineJetTagAlias("jet_GN2v01_FixedCutBEff_90_select",
                    "jet_select_GN2v01_FixedCutBEff_90");

  std::string jetTruthFlavour = "jet_TruthFlavour";
  if (!id.isData() && hasColumn("jet_TruthFlavour")) {
    const auto jetTruthFlavourType = mainNode.GetColumnType("jet_TruthFlavour");
    LOG(INFO) << "jet_TruthFlavour input type: " << jetTruthFlavourType << "\n";
    if (jetTruthFlavourType.find("float") != std::string::npos) {
      jetTruthFlavour = "jet_TruthFlavour_int_NOSYS";
      LOG(INFO) << "Adding compatibility alias: jet_TruthFlavour_int_NOSYS\n";
      mainNode = m_Calibrator->systematicDefine(
          mainNode,
          jetTruthFlavour,
          [](const std::vector<float>& flavours) {
            std::vector<int> converted;
            converted.reserve(flavours.size());
            for (const float flavour : flavours) {
              converted.push_back(static_cast<int>(flavour));
            }
            return converted;
          },
          {"jet_TruthFlavour"});
      colNames.push_back(jetTruthFlavour);
    }
  }


  LOG(INFO) << "Adding variable: jet_GN2v01_b_discriminant_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_GN2v01_b_discriminant_NOSYS",
                                         CommonVariables::GN2BDiscriminant,
                                         {"jet_GN2v01_pu", "jet_GN2v01_pb", "jet_GN2v01_pc", "jet_GN2v01_ptau"});

  for (const std::string probability : {"pb", "pc", "pu", "ptau"}) {
    const std::string name = "jet_bLep_HyPER_GN2_" + probability + "_NOSYS";
    LOG(INFO) << "Adding variable: " << name << "\n";
    mainNode = m_Calibrator->systematicDefine(
        mainNode, name, CommonVariables::gn2ProbabilityAtIndex,
        {"jet_GN2v01_" + probability, "bLep_indexHyPER_NOSYS"});
  }
  LOG(INFO) << "Adding derived variable: jet_bLep_HyPER_GN2_plight_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(
      mainNode, "jet_bLep_HyPER_GN2_plight_NOSYS",
      CommonVariables::gn2LightProbability,
      {"jet_bLep_HyPER_GN2_pu_NOSYS", "jet_bLep_HyPER_GN2_ptau_NOSYS"});
  LOG(INFO) << "Adding audit variable: jet_bLep_HyPER_GN2_probability_sum_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(
      mainNode, "jet_bLep_HyPER_GN2_probability_sum_NOSYS",
      CommonVariables::gn2ProbabilitySum,
      {"jet_bLep_HyPER_GN2_pb_NOSYS", "jet_bLep_HyPER_GN2_pc_NOSYS",
       "jet_bLep_HyPER_GN2_pu_NOSYS", "jet_bLep_HyPER_GN2_ptau_NOSYS"});
  LOG(INFO) << "Adding audit variable: jet_bLep_HyPER_GN2_probability_status_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(
      mainNode, "jet_bLep_HyPER_GN2_probability_status_NOSYS",
      CommonVariables::gn2ProbabilityStatus,
      {"bLep_indexHyPER_NOSYS", "jet_GN2v01_pb", "jet_GN2v01_pc",
       "jet_GN2v01_pu", "jet_GN2v01_ptau"});
  mainNode = m_Calibrator->systematicDefine(
      mainNode, "jet_bLep_HyPER_GN2_cvsb_NOSYS", CommonVariables::gn2CvsB,
      {"jet_bLep_HyPER_GN2_pb_NOSYS", "jet_bLep_HyPER_GN2_pc_NOSYS"});
  mainNode = m_Calibrator->systematicDefine(
      mainNode, "jet_bLep_HyPER_GN2_log_c_over_b_NOSYS", CommonVariables::gn2LogCOverB,
      {"jet_bLep_HyPER_GN2_pb_NOSYS", "jet_bLep_HyPER_GN2_pc_NOSYS"});
  mainNode = m_Calibrator->systematicDefine(
      mainNode, "jet_bLep_HyPER_GN2_c_vs_light_NOSYS", CommonVariables::gn2CVsLight,
      {"jet_bLep_HyPER_GN2_pc_NOSYS", "jet_bLep_HyPER_GN2_plight_NOSYS"});

  for (const std::string probe : {"W1", "W2"}) {
    const std::string prefix = "probe_" + probe + "_HyPER_GN2_";
    const std::string index = probe + "_indexHyPER_NOSYS";
    for (const std::string probability : {"pb", "pc", "pu", "ptau"}) {
      mainNode = m_Calibrator->systematicDefine(
          mainNode, prefix + probability + "_NOSYS",
          CommonVariables::gn2ProbabilityAtIndex,
          {"jet_GN2v01_" + probability, index});
    }
    mainNode = m_Calibrator->systematicDefine(
        mainNode, prefix + "plight_NOSYS", CommonVariables::gn2LightProbability,
        {prefix + "pu_NOSYS", prefix + "ptau_NOSYS"});
    mainNode = m_Calibrator->systematicDefine(
        mainNode, prefix + "probability_sum_NOSYS", CommonVariables::gn2ProbabilitySum,
        {prefix + "pb_NOSYS", prefix + "pc_NOSYS",
         prefix + "pu_NOSYS", prefix + "ptau_NOSYS"});
    mainNode = m_Calibrator->systematicDefine(
        mainNode, prefix + "probability_status_NOSYS", CommonVariables::gn2ProbabilityStatus,
        {index, "jet_GN2v01_pb", "jet_GN2v01_pc",
         "jet_GN2v01_pu", "jet_GN2v01_ptau"});
    mainNode = m_Calibrator->systematicDefine(
        mainNode, prefix + "c_vs_light_NOSYS", CommonVariables::gn2CVsLight,
        {prefix + "pc_NOSYS", prefix + "plight_NOSYS"});
    mainNode = m_Calibrator->systematicDefine(
        mainNode, prefix + "log_c_over_light_NOSYS", CommonVariables::gn2LogCOverLight,
        {prefix + "pc_NOSYS", prefix + "plight_NOSYS"});
  }
  mainNode = m_Calibrator->systematicDefine(
      mainNode, "probe_W_D1c_status_NOSYS", CommonVariables::wProbeD1cStatus,
      {"probe_W1_HyPER_GN2_probability_status_NOSYS",
       "probe_W2_HyPER_GN2_probability_status_NOSYS"});
  mainNode = m_Calibrator->systematicDefine(
      mainNode, "probe_W_D1c_NOSYS", CommonVariables::wProbeD1c,
      {"probe_W1_HyPER_GN2_c_vs_light_NOSYS",
       "probe_W1_HyPER_GN2_probability_status_NOSYS",
       "probe_W2_HyPER_GN2_c_vs_light_NOSYS",
       "probe_W2_HyPER_GN2_probability_status_NOSYS"});

  const char* jetGN2Score = "jet_GN2v01_b_discriminant_NOSYS";
  // Since datasets were produced in different runs and this WP was later added check if the column exists and if not add it.
  if (std::find(colNames.begin(), colNames.end(), "jet_GN2v01_FixedCutBEff_90_select") == colNames.end()){
    LOG(INFO) << "Adding variable: jet_GN2v01_FixedCutBEff_90_select\n";
    mainNode = mainNode.Define("jet_GN2v01_FixedCutBEff_90_select",
                                           CommonVariables::defineBTagWP<float>(-1.34f),
                                           {jetGN2Score});
  }
  LOG(INFO) << "Adding variable: jet1_GN2v01_score_NOSYS\n";
  mainNode = mainNode.Define("jet1_GN2v01_score_NOSYS",
                                         CommonVariables::variableAtPtIndex<float>(0,-30.f,1.0f),
                                         {"jet_GN2v01_b_discriminant_NOSYS", "jets_ptOrderIndex_NOSYS"});
  LOG(INFO) << "Adding variable: jet2_GN2v01_score_NOSYS\n";
  mainNode = mainNode.Define("jet2_GN2v01_score_NOSYS",
                                         CommonVariables::variableAtPtIndex<float>(1,-30.f,1.0f),
                                         {"jet_GN2v01_b_discriminant_NOSYS", "jets_ptOrderIndex_NOSYS"});
  LOG(INFO) << "Adding variable: jet3_GN2v01_score_NOSYS\n";
  mainNode = mainNode.Define("jet3_GN2v01_score_NOSYS",
                                         CommonVariables::variableAtPtIndex<float>(2,-30.f,1.0f),
                                         {"jet_GN2v01_b_discriminant_NOSYS", "jets_ptOrderIndex_NOSYS"});
  LOG(INFO) << "Adding variable: jet4_GN2v01_score_NOSYS\n";
  mainNode = mainNode.Define("jet4_GN2v01_score_NOSYS",
                                         CommonVariables::variableAtPtIndex<float>(3,-30.f,1.0f),
                                         {"jet_GN2v01_b_discriminant_NOSYS", "jets_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding legacy variable alias: jet1_GN2v01_NOSYS\n";
  mainNode = mainNode.Define("jet1_GN2v01_NOSYS",
                             [](const float score) { return score; },
                             {"jet1_GN2v01_score_NOSYS"});
  LOG(INFO) << "Adding legacy variable alias: jet2_GN2v01_NOSYS\n";
  mainNode = mainNode.Define("jet2_GN2v01_NOSYS",
                             [](const float score) { return score; },
                             {"jet2_GN2v01_score_NOSYS"});
  LOG(INFO) << "Adding legacy variable alias: jet3_GN2v01_NOSYS\n";
  mainNode = mainNode.Define("jet3_GN2v01_NOSYS",
                             [](const float score) { return score; },
                             {"jet3_GN2v01_score_NOSYS"});
  LOG(INFO) << "Adding legacy variable alias: jet4_GN2v01_NOSYS\n";
  mainNode = mainNode.Define("jet4_GN2v01_NOSYS",
                             [](const float score) { return score; },
                             {"jet4_GN2v01_score_NOSYS"});

  LOG(INFO) << "Adding variable: jet_GN2v01_Continuous_quantile_int_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_GN2v01_Continuous_quantile_int_NOSYS",
                                         CommonVariables::GN2ContinuousQuantile,
                                         {"jet_GN2v01_b_discriminant_NOSYS"});

  LOG(INFO) << "Adding variable: jet_GN2v01_Continuous_quantile_double_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_GN2v01_Continuous_quantile_double_NOSYS",
                                         [](const std::vector<int>& v){ return std::vector<double>(v.begin(), v.end()); },
                                         {"jet_GN2v01_Continuous_quantile_int_NOSYS"});

  LOG(INFO) << "Adding variable: jet_GN2v01_Continuous_quantile_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_GN2v01_Continuous_quantile_NOSYS",
                                         CommonVariables::CreatePtOrderedContainer<double>(),
                                         {"jet_GN2v01_Continuous_quantile_double_NOSYS", "jets_ptOrderIndex_NOSYS"});

  const char* jetGN2v01Quantile = "jet_GN2v01_Continuous_quantile_double_NOSYS";
  // GN2 continuous quantile bins: 1=(D_b <= -1.34), 2=(-1.34,-0.378],
  // 3=(-0.378,0.844], 4=(0.844,1.892], 5=(1.892,2.669], 6=(D_b > 2.669).
  LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_100_select\n";
  mainNode = mainNode.Define("jet_GN2v01_PCBT_100_select",
                                         CommonVariables::definePCBTagWP<double>({0.5,1.5}),
                                         {jetGN2v01Quantile});
  
  LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_90_select\n";
  mainNode = mainNode.Define("jet_GN2v01_PCBT_90_select",
                                         CommonVariables::definePCBTagWP<double>({1.5,2.5}),
                                         {jetGN2v01Quantile});

  LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_85_select\n";
  mainNode = mainNode.Define("jet_GN2v01_PCBT_85_select",
                                         CommonVariables::definePCBTagWP<double>({2.5,3.5}),
                                         {jetGN2v01Quantile});

  LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_77_select\n";
  mainNode = mainNode.Define("jet_GN2v01_PCBT_77_select",
                                         CommonVariables::definePCBTagWP<double>({3.5,4.5}),
                                         {jetGN2v01Quantile});

  LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_70_select\n";
  mainNode = mainNode.Define("jet_GN2v01_PCBT_70_select",
                                         CommonVariables::definePCBTagWP<double>({4.5,5.5}),
                                         {jetGN2v01Quantile});

  LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_65_select\n";
  mainNode = mainNode.Define("jet_GN2v01_PCBT_65_select",
                                         CommonVariables::definePCBTagWP<double>({5.5,6.5}),
                                         {jetGN2v01Quantile});
  
  std::string jet_SVMass = "jet_SV1_masssvx";

  LOG(INFO) << "Adding variable: jet1_SVMass_NOSYS\n";
  mainNode = mainNode.Define("jet1_SVMass_NOSYS",
                                         CommonVariables::svMassAtPtIndex(0),
                                         {jet_SVMass,"jets_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: jet2_SVMass_NOSYS\n";
  mainNode = mainNode.Define("jet2_SVMass_NOSYS",
                                         CommonVariables::svMassAtPtIndex(1),
                                         {jet_SVMass,"jets_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: jet3_SVMass_NOSYS\n";
  mainNode = mainNode.Define("jet3_SVMass_NOSYS",
                                         CommonVariables::svMassAtPtIndex(2),
                                         {jet_SVMass,"jets_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: jet4_SVMass_NOSYS\n";
  mainNode = mainNode.Define("jet4_SVMass_NOSYS",
                                         CommonVariables::svMassAtPtIndex(3),
                                         {jet_SVMass,"jets_ptOrderIndex_NOSYS"});

  MultipleVariables::addVariableForNObjectsOrderedPt<float>(m_Calibrator,mainNode,"jet_pt_NOSYS","jets_ptOrderIndex_NOSYS",-1.f,1000.0f,4);
  MultipleVariables::addVariableForNObjectsOrderedPt<float>(m_Calibrator,mainNode,"jet_eta","jets_ptOrderIndex_NOSYS",-10.f,1.0f,4);
  MultipleVariables::addVariableForNObjectsOrderedPt<float>(m_Calibrator,mainNode,"jet_phi","jets_ptOrderIndex_NOSYS",4.f,1.0f,4);
  MultipleVariables::addVariableForNObjectsOrderedPt<float>(m_Calibrator,mainNode,jetGN2Score,"jets_ptOrderIndex_NOSYS",-30.f,1.0f,4);

  if (hasKLFitterInput) {
  LOG(INFO) << "Adding variable: jet_bHad_KLF_SVMass_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_bHad_KLF_SVMass_NOSYS",
                                         ElectronVariables::SVFromIndexStoredInColumn<float,int>(-1000.f,1.0f),
                                         {jet_SVMass, "bHad_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: jet_bLep_KLF_SVMass_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_bLep_KLF_SVMass_NOSYS",
                                         ElectronVariables::SVFromIndexStoredInColumn<float,int>(-1000.f,1.0f),
                                         {jet_SVMass, "bLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: jet_topHad_SVMass_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_topHad_SVMass_NOSYS",
                                         CommonVariables::svMassFromIndexStoredInColumn(),
                                         {jet_SVMass, "topHad_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: jet_topLep_SVMass_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_topLep_SVMass_NOSYS",
                                         CommonVariables::svMassFromIndexStoredInColumn(),
                                         {jet_SVMass, "topLep_indexKLF_NOSYS"});
                                         
  LOG(INFO) << "Adding variable: jet_W1_KLF_SVMass_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_W1_KLF_SVMass_NOSYS",
                                         ElectronVariables::SVFromIndexStoredInColumn<float,int>(-1000.f,1.0f),
                                         {jet_SVMass, "W1_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: jet_W1_SVMass_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_W1_SVMass_NOSYS",
                                         CommonVariables::svMassFromIndexStoredInColumn(),
                                         {jet_SVMass, "W1_indexKLF_NOSYS"});    

  LOG(INFO) << "Adding variable: jet_W2_KLF_SVMass_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_W2_KLF_SVMass_NOSYS",
                                         ElectronVariables::SVFromIndexStoredInColumn<float,int>(-1000.f,1.0f),
                                         {jet_SVMass, "W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: jet_W2_SVMass_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_W2_SVMass_NOSYS",
                                         CommonVariables::svMassFromIndexStoredInColumn(),
                                         {jet_SVMass, "W2_indexKLF_NOSYS"}); 
  }


  LOG(INFO) << "Adding variable: jet_bHad_HyPER_SVMass_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_bHad_HyPER_SVMass_NOSYS",
                                         ElectronVariables::SVFromIndexStoredInColumn<float,int>(-1000.f,1.0f),
                                         {jet_SVMass, "bHad_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: jet_bLep_HyPER_SVMass_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_bLep_HyPER_SVMass_NOSYS",
                                         ElectronVariables::SVFromIndexStoredInColumn<float,int>(-1000.f,1.0f),
                                         {jet_SVMass, "bLep_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: jet_W1_HyPER_SVMass_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_W1_HyPER_SVMass_NOSYS",
                                         ElectronVariables::SVFromIndexStoredInColumn<float,int>(-1000.f,1.0f),
                                         {jet_SVMass, "W1_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: jet_W2_HyPER_SVMass_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_W2_HyPER_SVMass_NOSYS",
                                         ElectronVariables::SVFromIndexStoredInColumn<float,int>(-1000.f,1.0f),
                                         {jet_SVMass, "W2_indexHyPER_NOSYS"});

  if (hasKLFitterInput) {
  LOG(INFO) << "Adding variable: KLFitter_llh_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "KLFitter_llh_NOSYS",
                                         CommonVariables::variableFromStaticIndex<float>(0,1.f,1.0f),
                                         {"KLFitter_logLikelihood_NOSYS"});
  } else {
    defineMissingSVMass("jet_bHad_KLF_SVMass_NOSYS");
    defineMissingSVMass("jet_bLep_KLF_SVMass_NOSYS");
    defineMissingSVMass("jet_topHad_SVMass_NOSYS");
    defineMissingSVMass("jet_topLep_SVMass_NOSYS");
    defineMissingSVMass("jet_W1_KLF_SVMass_NOSYS");
    defineMissingSVMass("jet_W1_SVMass_NOSYS");
    defineMissingSVMass("jet_W2_KLF_SVMass_NOSYS");
    defineMissingSVMass("jet_W2_SVMass_NOSYS");
    defineMissingFloat("KLFitter_llh_NOSYS");
  }


  if (hasColumn("jet_TruthFlavour")) {
    LOG(INFO) << "Adding variable: jet1_Flavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "jet1_Flavour_NOSYS",
                                          CommonVariables::variableAtPtIndex<int>(0,-1,1),
                                          {jetTruthFlavour, "jets_ptOrderIndex_NOSYS"});

    LOG(INFO) << "Adding variable: jet2_Flavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "jet2_Flavour_NOSYS",
                                          CommonVariables::variableAtPtIndex<int>(1,-1,1),
                                          {jetTruthFlavour, "jets_ptOrderIndex_NOSYS"});

    LOG(INFO) << "Adding variable: jet3_Flavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "jet3_Flavour_NOSYS",
                                          CommonVariables::variableAtPtIndex<int>(2,-1,1),
                                          {jetTruthFlavour, "jets_ptOrderIndex_NOSYS"});

    LOG(INFO) << "Adding variable: jet4_Flavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "jet4_Flavour_NOSYS",
                                          CommonVariables::variableAtPtIndex<int>(3,-1,1),
                                          {jetTruthFlavour, "jets_ptOrderIndex_NOSYS"}); 

  if (hasKLFitterInput) {
    LOG(INFO) << "Adding variable: jet_bHad_KLF_Flavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "jet_bHad_KLF_Flavour_NOSYS",
                                          CommonVariables::variableFromIndexStoredInColumn<int,int>(-1,1),
                                          {jetTruthFlavour,"bHad_indexKLF_NOSYS"});

    LOG(INFO) << "Adding variable: jet_bLep_KLF_Flavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "jet_bLep_KLF_Flavour_NOSYS",
                                          CommonVariables::variableFromIndexStoredInColumn<int,int>(-1,1),
                                          {jetTruthFlavour,"bLep_indexKLF_NOSYS"});

    LOG(INFO) << "Adding variable: jet_topHad_Flavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "jet_topHad_Flavour_NOSYS",
                                          CommonVariables::variableFromIndexStoredInColumn<int,int>(-1,1),
                                          {jetTruthFlavour,"topHad_indexKLF_NOSYS"});
    
    LOG(INFO) << "Adding variable: jet_topLep_Flavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "jet_topLep_Flavour_NOSYS",
                                          CommonVariables::variableFromIndexStoredInColumn<int,int>(-1,1),
                                          {jetTruthFlavour,"topLep_indexKLF_NOSYS"});

    LOG(INFO) << "Adding variable: jet_W1_Flavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "jet_W1_Flavour_NOSYS",
                                          CommonVariables::variableFromIndexStoredInColumn<int,int>(-1,1),
                                          {jetTruthFlavour,"W1_indexKLF_NOSYS"});

    LOG(INFO) << "Adding variable: jet_W1_KLF_Flavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "jet_W1_KLF_Flavour_NOSYS",
                                          CommonVariables::variableFromIndexStoredInColumn<int,int>(-1,1),
                                          {jetTruthFlavour,"W1_indexKLF_NOSYS"});

    LOG(INFO) << "Adding variable: jet_W2_Flavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "jet_W2_Flavour_NOSYS",
                                          CommonVariables::variableFromIndexStoredInColumn<int,int>(-1,1),
                                          {jetTruthFlavour,"W2_indexKLF_NOSYS"});


    LOG(INFO) << "Adding variable: jet_W2_KLF_Flavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "jet_W2_KLF_Flavour_NOSYS",
                                          CommonVariables::variableFromIndexStoredInColumn<int,int>(-1,1),
                                          {jetTruthFlavour,"W2_indexKLF_NOSYS"});
    }
    LOG(INFO) << "Adding variable: jet_bHad_HyPER_Flavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "jet_bHad_HyPER_Flavour_NOSYS",
                                          CommonVariables::variableFromIndexStoredInColumn<int,int>(-1,1),
                                          {jetTruthFlavour,"bHad_indexHyPER_NOSYS"});

    LOG(INFO) << "Adding variable: jet_bLep_HyPER_Flavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "jet_bLep_HyPER_Flavour_NOSYS",
                                          CommonVariables::variableFromIndexStoredInColumn<int,int>(-1,1),
                                          {jetTruthFlavour,"bLep_indexHyPER_NOSYS"});

    LOG(INFO) << "Adding variable: jet_W1_HyPER_Flavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "jet_W1_HyPER_Flavour_NOSYS",
                                          CommonVariables::variableFromIndexStoredInColumn<int,int>(-1,1),
                                          {jetTruthFlavour,"W1_indexHyPER_NOSYS"});

    LOG(INFO) << "Adding variable: jet_W2_HyPER_Flavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "jet_W2_HyPER_Flavour_NOSYS",
                                          CommonVariables::variableFromIndexStoredInColumn<int,int>(-1,1),
                                          {jetTruthFlavour,"W2_indexHyPER_NOSYS"});

    if (!hasKLFitterInput) {
      defineMissingInt("jet_bHad_KLF_Flavour_NOSYS");
      defineMissingInt("jet_bLep_KLF_Flavour_NOSYS");
      defineMissingInt("jet_topHad_Flavour_NOSYS");
      defineMissingInt("jet_topLep_Flavour_NOSYS");
      defineMissingInt("jet_W1_Flavour_NOSYS");
      defineMissingInt("jet_W1_KLF_Flavour_NOSYS");
      defineMissingInt("jet_W2_Flavour_NOSYS");
      defineMissingInt("jet_W2_KLF_Flavour_NOSYS");
    }
  } else {
    for (const std::string& name : {"jet1_Flavour_NOSYS", "jet2_Flavour_NOSYS",
                                    "jet3_Flavour_NOSYS", "jet4_Flavour_NOSYS",
                                    "jet_bHad_KLF_Flavour_NOSYS",
                                    "jet_bLep_KLF_Flavour_NOSYS",
                                    "jet_topHad_Flavour_NOSYS",
                                    "jet_topLep_Flavour_NOSYS",
                                    "jet_W1_Flavour_NOSYS",
                                    "jet_W1_KLF_Flavour_NOSYS",
                                    "jet_W2_Flavour_NOSYS",
                                    "jet_W2_KLF_Flavour_NOSYS",
                                    "jet_bHad_HyPER_Flavour_NOSYS",
                                    "jet_bLep_HyPER_Flavour_NOSYS",
                                    "jet_W1_HyPER_Flavour_NOSYS",
                                    "jet_W2_HyPER_Flavour_NOSYS"}) {
      defineMissingInt(name);
    }
  }

  LOG(INFO) << "Adding variable: jet_bLep_HyPER_fit_flavour_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(
      mainNode, "jet_bLep_HyPER_fit_flavour_NOSYS",
      CommonVariables::fitFlavourCategory, {"jet_bLep_HyPER_Flavour_NOSYS"});
  LOG(INFO) << "Adding variable: jet_bHad_HyPER_fit_flavour_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(
      mainNode, "jet_bHad_HyPER_fit_flavour_NOSYS",
      CommonVariables::fitFlavourCategory, {"jet_bHad_HyPER_Flavour_NOSYS"});

  if (hasKLFitterInput) {
  MultipleVariables::addKinematics(m_Calibrator, mainNode, "jet_topHad",
                        "topHad_indexKLF_NOSYS",
                        "jet_pt_NOSYS", "jet_eta", "jet_phi");

  MultipleVariables::addKinematics(m_Calibrator, mainNode, "jet_topLep",
                        "topLep_indexKLF_NOSYS",
                        "jet_pt_NOSYS", "jet_eta", "jet_phi");

  MultipleVariables::addKinematics(m_Calibrator, mainNode, "jet_bHad_KLF",
                        "bHad_indexKLF_NOSYS",
                        "jet_pt_NOSYS", "jet_eta", "jet_phi");

  MultipleVariables::addKinematics(m_Calibrator, mainNode, "jet_bLep_KLF",
                        "bLep_indexKLF_NOSYS",
                        "jet_pt_NOSYS", "jet_eta", "jet_phi");

  MultipleVariables::addKinematics(m_Calibrator, mainNode, "jet_W1",
                        "W1_indexKLF_NOSYS",
                        "jet_pt_NOSYS", "jet_eta", "jet_phi");

  MultipleVariables::addKinematics(m_Calibrator, mainNode, "jet_W2",
                        "W2_indexKLF_NOSYS",
                        "jet_pt_NOSYS", "jet_eta", "jet_phi");

  MultipleVariables::addKinematics(m_Calibrator, mainNode, "jet_W1_KLF",
                        "W1_indexKLF_NOSYS",
                        "jet_pt_NOSYS", "jet_eta", "jet_phi");

  MultipleVariables::addKinematics(m_Calibrator, mainNode, "jet_W2_KLF",
                        "W2_indexKLF_NOSYS",
                        "jet_pt_NOSYS", "jet_eta", "jet_phi");
  } else {
    for (const std::string& baseName : {"jet_topHad", "jet_topLep", "jet_bHad_KLF",
                                        "jet_bLep_KLF", "jet_W1", "jet_W2",
                                        "jet_W1_KLF", "jet_W2_KLF"}) {
      defineMissingFloat(baseName + "_pt_NOSYS");
      defineMissingFloat(baseName + "_eta_NOSYS");
      defineMissingFloat(baseName + "_phi_NOSYS");
    }
  }


  MultipleVariables::addKinematics(m_Calibrator, mainNode, "jet_bHad_HyPER",
                        "bHad_indexHyPER_NOSYS",
                        "jet_pt_NOSYS", "jet_eta", "jet_phi");

  MultipleVariables::addKinematics(m_Calibrator, mainNode, "jet_bLep_HyPER",
                        "bLep_indexHyPER_NOSYS",
                        "jet_pt_NOSYS", "jet_eta", "jet_phi");

  MultipleVariables::addKinematics(m_Calibrator, mainNode, "jet_W1_HyPER",
                        "W1_indexHyPER_NOSYS",
                        "jet_pt_NOSYS", "jet_eta", "jet_phi");

  MultipleVariables::addKinematics(m_Calibrator, mainNode, "jet_W2_HyPER",
                        "W2_indexHyPER_NOSYS",
                        "jet_pt_NOSYS", "jet_eta", "jet_phi");

  if (hasKLFitterInput) {
  LOG(INFO) << "Adding variable: jet_bHad_KLF_GN2_score_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_bHad_KLF_GN2_score_NOSYS",
                                         CommonVariables::variableFromIndexStoredInColumn<float,int>(-100.f,1.0f),
                                         {jetGN2Score,"bHad_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: jet_bLep_KLF_GN2_score_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_bLep_KLF_GN2_score_NOSYS",
                                         CommonVariables::variableFromIndexStoredInColumn<float,int>(-100.f,1.0f),
                                         {jetGN2Score,"bLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: jet_W1_KLF_GN2_score_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_W1_KLF_GN2_score_NOSYS",
                                         CommonVariables::variableFromIndexStoredInColumn<float,int>(-100.f,1.0f),
                                         {jetGN2Score,"W1_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: jet_W2_KLF_GN2_score_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_W2_KLF_GN2_score_NOSYS",
                                         CommonVariables::variableFromIndexStoredInColumn<float,int>(-100.f,1.0f),
                                         {jetGN2Score,"W2_indexKLF_NOSYS"});
  } else {
    defineMissingFloat("jet_bHad_KLF_GN2_score_NOSYS");
    defineMissingFloat("jet_bLep_KLF_GN2_score_NOSYS");
    defineMissingFloat("jet_W1_KLF_GN2_score_NOSYS");
    defineMissingFloat("jet_W2_KLF_GN2_score_NOSYS");
  }


  LOG(INFO) << "Adding variable: jet_bHad_HyPER_GN2_score_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_bHad_HyPER_GN2_score_NOSYS",
                                         CommonVariables::variableFromIndexStoredInColumn<float,int>(-100.f,1.0f),
                                         {jetGN2Score,"bHad_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: jet_bHad_HyPER_GN2_discriminant_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_bHad_HyPER_GN2_discriminant_NOSYS",
                                         CommonVariables::variableFromIndexStoredInColumn<float,int>(
                                             CommonVariables::GN2_INVALID_DISCRIMINANT, 1.0f),
                                         {jetGN2Score,"bHad_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: jet_bLep_HyPER_GN2_score_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_bLep_HyPER_GN2_score_NOSYS",
                                         CommonVariables::variableFromIndexStoredInColumn<float,int>(-100.f,1.0f),
                                         {jetGN2Score,"bLep_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: jet_W1_HyPER_GN2_score_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_W1_HyPER_GN2_score_NOSYS",
                                         CommonVariables::variableFromIndexStoredInColumn<float,int>(-100.f,1.0f),
                                         {jetGN2Score,"W1_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: jet_W2_HyPER_GN2_score_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_W2_HyPER_GN2_score_NOSYS",
                                         CommonVariables::variableFromIndexStoredInColumn<float,int>(-100.f,1.0f),
                                         {jetGN2Score,"W2_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: jet_bLep_HyPER_GN2_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_bLep_HyPER_GN2_NOSYS",
                                         CommonVariables::variableFromIndexStoredInColumn<double,int>(-1.0,1.0),
                                         {"jet_GN2v01_Continuous_quantile_double_NOSYS", "bLep_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: jet_bLep_HyPER_GN2_quantile_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_bLep_HyPER_GN2_quantile_NOSYS",
                                         CommonVariables::variableFromIndexStoredInColumn<double,int>(-1.0,1.0),
                                         {"jet_GN2v01_Continuous_quantile_double_NOSYS", "bLep_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: jet_bHad_HyPER_GN2_quantile_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_bHad_HyPER_GN2_quantile_NOSYS",
                                         CommonVariables::variableFromIndexStoredInColumn<double,int>(-1.0,1.0),
                                         {"jet_GN2v01_Continuous_quantile_double_NOSYS", "bHad_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: jet_W1_HyPER_GN2_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_W1_HyPER_GN2_NOSYS",
                                         CommonVariables::variableFromIndexStoredInColumn<float,int>(-1000.f,1.0f),
                                         {"jet_GN2v01_b_discriminant_NOSYS", "W1_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: jet_W1_HyPER_GN2_discriminant_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_W1_HyPER_GN2_discriminant_NOSYS",
                                         CommonVariables::variableFromIndexStoredInColumn<float,int>(
                                             CommonVariables::GN2_INVALID_DISCRIMINANT, 1.0f),
                                         {jetGN2Score, "W1_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: probe_W1_HyPER_GN2_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "probe_W1_HyPER_GN2_NOSYS",
                                         [](float score){ return static_cast<double>(score); },
                                         {"jet_W1_HyPER_GN2_NOSYS"});

  LOG(INFO) << "Adding variable: jet_W2_HyPER_GN2_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_W2_HyPER_GN2_NOSYS",
                                         CommonVariables::variableFromIndexStoredInColumn<float,int>(-1000.f,1.0f),
                                         {"jet_GN2v01_b_discriminant_NOSYS", "W2_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: jet_W2_HyPER_GN2_discriminant_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_W2_HyPER_GN2_discriminant_NOSYS",
                                         CommonVariables::variableFromIndexStoredInColumn<float,int>(
                                             CommonVariables::GN2_INVALID_DISCRIMINANT, 1.0f),
                                         {jetGN2Score, "W2_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: probe_W2_HyPER_GN2_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "probe_W2_HyPER_GN2_NOSYS",
                                         [](float score){ return static_cast<double>(score); },
                                         {"jet_W2_HyPER_GN2_NOSYS"});

  LOG(INFO) << "Adding variable: max_W_HyPER_GN2_WP_rank_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "max_W_HyPER_GN2_WP_rank_NOSYS",
                                         CommonVariables::maxWTagRank,
                                         {"jet_GN2v01_FixedCutBEff_77_select",
                                          "jet_GN2v01_FixedCutBEff_85_select",
                                          "jet_GN2v01_FixedCutBEff_90_select",
                                          "W1_indexHyPER_NOSYS",
                                          "W2_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: probe_W_min_GN2_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "probe_W_min_GN2_NOSYS",
                                         CommonVariables::min2,
                                         {"probe_W1_HyPER_GN2_NOSYS", "probe_W2_HyPER_GN2_NOSYS"});

  LOG(INFO) << "Adding variable: probe_W_max_GN2_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "probe_W_max_GN2_NOSYS",
                                         CommonVariables::max2,
                                         {"probe_W1_HyPER_GN2_NOSYS", "probe_W2_HyPER_GN2_NOSYS"});

  LOG(INFO) << "Adding variable: min_W_HyPER_GN2_discriminant_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "min_W_HyPER_GN2_discriminant_NOSYS",
                                         CommonVariables::minValidGN2Discriminant,
                                         {"jet_W1_HyPER_GN2_discriminant_NOSYS",
                                          "jet_W2_HyPER_GN2_discriminant_NOSYS"});

  LOG(INFO) << "Adding variable: max_W_HyPER_GN2_discriminant_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "max_W_HyPER_GN2_discriminant_NOSYS",
                                         CommonVariables::maxValidGN2Discriminant,
                                         {"jet_W1_HyPER_GN2_discriminant_NOSYS",
                                          "jet_W2_HyPER_GN2_discriminant_NOSYS"});

  LOG(INFO) << "Adding variable: probe_W_mean_GN2_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "probe_W_mean_GN2_NOSYS",
                                         CommonVariables::mean2,
                                         {"probe_W1_HyPER_GN2_NOSYS", "probe_W2_HyPER_GN2_NOSYS"});

  LOG(INFO) << "Adding variable: probe_W_min_HyPER_score_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "probe_W_min_HyPER_score_NOSYS",
                                         CommonVariables::min2,
                                         {"probe_W1_HyPER_score_NOSYS", "probe_W2_HyPER_score_NOSYS"});

  LOG(INFO) << "Adding variable: probe_W_max_HyPER_score_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "probe_W_max_HyPER_score_NOSYS",
                                         CommonVariables::max2,
                                         {"probe_W1_HyPER_score_NOSYS", "probe_W2_HyPER_score_NOSYS"});

  LOG(INFO) << "Adding variable: probe_W_mean_HyPER_score_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "probe_W_mean_HyPER_score_NOSYS",
                                         CommonVariables::mean2,
                                         {"probe_W1_HyPER_score_NOSYS", "probe_W2_HyPER_score_NOSYS"});

  if (hasKLFitterInput) {
  LOG(INFO) << "Adding variable: ljets_SV_Mass_average_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "ljets_SV_Mass_average_NOSYS",
                                         MuonVariables::averageLightJetsSVMass,
                                         {jet_SVMass,"W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});
  


  LOG(INFO) << "Adding variable: ljets_SV_Mass_average_KLF_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "ljets_SV_Mass_average_KLF_NOSYS",
                                         MuonVariables::averageLightJetsSVMass,
                                         {jet_SVMass,"W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});
  } else {
    defineMissingFloat("ljets_SV_Mass_average_NOSYS");
    defineMissingFloat("ljets_SV_Mass_average_KLF_NOSYS");
  }
  LOG(INFO) << "Adding variable: ljets_SV_Mass_average_HyPER_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "ljets_SV_Mass_average_HyPER_NOSYS",
                                         MuonVariables::averageLightJetsSVMass,
                                         {jet_SVMass,"W1_indexHyPER_NOSYS","W2_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: three_jet_Mass_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "three_jet_Mass_NOSYS",
                                         CommonVariables::threeJetMass,
                                         {"jet_TLV_NOSYS","mu_TLV_NOSYS","el_TLV_NOSYS","pass_mujets_NOSYS","pass_ejets_NOSYS"});

  LOG(INFO) << "Adding variable: jet_bLep_HyPER_m_lb_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_bLep_HyPER_m_lb_NOSYS",
                                         CommonVariables::invariantMassLeptonProbeFromIndex,
                                         {"jet_TLV_NOSYS","mu_TLV_NOSYS","el_TLV_NOSYS","pass_mujets_NOSYS","pass_ejets_NOSYS","bLep_indexHyPER_NOSYS"});

  if (hasKLFitterInput) {
  LOG(INFO) << "Adding variable: mass_bl_KLF_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "mass_bl_KLF_NOSYS",
                                         CommonVariables::massJetLepton,
                                         {"jet_TLV_NOSYS","mu_TLV_NOSYS","el_TLV_NOSYS",
                                          "bLep_indexKLF_NOSYS","pass_mujets_NOSYS","pass_ejets_NOSYS"});
  } else {
    defineMissingFloat("mass_bl_KLF_NOSYS");
  }


  LOG(INFO) << "Adding variable: mass_bl_HyPER_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "mass_bl_HyPER_NOSYS",
                                         CommonVariables::massJetLepton,
                                         {"jet_TLV_NOSYS","mu_TLV_NOSYS","el_TLV_NOSYS",
                                          "bLep_indexHyPER_NOSYS","pass_mujets_NOSYS","pass_ejets_NOSYS"});

  LOG(INFO) << "Adding variable: jet_W1_HyPER_mlj_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_W1_HyPER_mlj_NOSYS",
                                         CommonVariables::invariantMassLeptonProbeFromIndex,
                                         {"jet_TLV_NOSYS","mu_TLV_NOSYS","el_TLV_NOSYS","pass_mujets_NOSYS","pass_ejets_NOSYS","W1_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: jet_W2_HyPER_mlj_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_W2_HyPER_mlj_NOSYS",
                                         CommonVariables::invariantMassLeptonProbeFromIndex,
                                         {"jet_TLV_NOSYS","mu_TLV_NOSYS","el_TLV_NOSYS","pass_mujets_NOSYS","pass_ejets_NOSYS","W2_indexHyPER_NOSYS"});

  // LOG(INFO) << "Adding variable: nJets_bTagGN277_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "nJets_bTagGN277_NOSYS",
  //                                        CommonVariables::nBJets,
  //                                        {"jets_ptOrderIndex_NOSYS", "jet_GN2v01_FixedCutBEff_77_select"});

  const bool isTtbarSL = id.dsid() == 601229 || id.dsid() == 410470 || id.dsid() == 601414 ||
                         id.dsid() == 411233 || id.dsid() == 411234 || id.dsid() == 411235 ||
                         id.dsid() == 411236 || id.dsid() == 411237 || id.dsid() == 411238 ||
                         id.dsid() == 411239 || id.dsid() == 410155 || id.dsid() == 410156 ||
                         id.dsid() == 410157 || id.dsid() == 410158 || id.dsid() == 410159;
  const bool isData = sample ? sample->isData() : id.isData();
  auto sampleIsTtbarSL = [isTtbarSL](){ return isTtbarSL; };
  LOG(INFO) << "Adding variable: isTtbarSL_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "isTtbarSL_NOSYS",
                                         sampleIsTtbarSL,
                                         {});

  const bool hasTruthMatchingInput = std::find(colNames.begin(), colNames.end(), "event_jet_truth_idx") != colNames.end();
  if (!isData && hasTruthMatchingInput) {
    LOG(INFO) << "Adding variable: parton_truth_down_index_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                           "parton_truth_down_index_NOSYS",
                                           CommonVariables::getPartonTruthDown,
                                           {"event_jet_truth_idx"});

    LOG(INFO) << "Adding variable: parton_truth_up_index_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                           "parton_truth_up_index_NOSYS",
                                           CommonVariables::getPartonTruthUp,
                                           {"event_jet_truth_idx"});

    LOG(INFO) << "Adding variable: parton_truth_had_b_index_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                           "parton_truth_had_b_index_NOSYS",
                                           CommonVariables::getPartonTruthBHad,
                                           {"event_jet_truth_idx"});

    LOG(INFO) << "Adding variable: parton_truth_lep_b_index_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                           "parton_truth_lep_b_index_NOSYS",
                                           CommonVariables::getPartonTruthBLep,
                                           {"event_jet_truth_idx"});

    LOG(INFO) << "Adding variable: FM_events_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                           "FM_events_NOSYS",
                                           CommonCuts::fullyMatched,
                                           {"parton_truth_down_index_NOSYS", "parton_truth_up_index_NOSYS",
                                            "parton_truth_had_b_index_NOSYS", "parton_truth_lep_b_index_NOSYS",
                                            "isTtbarSL_NOSYS"});
  } else {
    defineMissingInt("parton_truth_down_index_NOSYS");
    defineMissingInt("parton_truth_up_index_NOSYS");
    defineMissingInt("parton_truth_had_b_index_NOSYS");
    defineMissingInt("parton_truth_lep_b_index_NOSYS");
    auto fmFallback = [isData, hasTruthMatchingInput](){
      return isData || hasTruthMatchingInput;
    };
    LOG(INFO) << "Adding variable: FM_events_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                           "FM_events_NOSYS",
                                           fmFallback,
                                           {});
  }

  LOG(INFO) << "Adding exact W-origin diagnostic variables\n";
  auto ambiguityReason = [isData, hasTruthMatchingInput](
      int w1, int w2, int down, int up, int hadB, int lepB) {
    return CommonVariables::wProbeAmbiguityReason(
        w1, w2, down, up, hadB, lepB, hasTruthMatchingInput, isData);
  };
  mainNode = m_Calibrator->systematicDefine(
      mainNode, "wprobe_ambiguity_reason_NOSYS", ambiguityReason,
      {"W1_indexHyPER_NOSYS", "W2_indexHyPER_NOSYS", "parton_truth_down_index_NOSYS",
       "parton_truth_up_index_NOSYS", "parton_truth_had_b_index_NOSYS",
       "parton_truth_lep_b_index_NOSYS"});
  mainNode = m_Calibrator->systematicDefine(
      mainNode, "wprobe_W_daughter_match_count_NOSYS",
      CommonVariables::wDaughterMatchCount,
      {"W1_indexHyPER_NOSYS", "W2_indexHyPER_NOSYS",
       "parton_truth_down_index_NOSYS", "parton_truth_up_index_NOSYS"});
  mainNode = m_Calibrator->systematicDefine(
      mainNode, "wprobe_leptonic_top_b_in_W_NOSYS",
      CommonVariables::wPairContainsIndex,
      {"W1_indexHyPER_NOSYS", "W2_indexHyPER_NOSYS", "parton_truth_lep_b_index_NOSYS"});
  mainNode = m_Calibrator->systematicDefine(
      mainNode, "wprobe_hadronic_top_b_in_W_NOSYS",
      CommonVariables::wPairContainsIndex,
      {"W1_indexHyPER_NOSYS", "W2_indexHyPER_NOSYS", "parton_truth_had_b_index_NOSYS"});
  mainNode = m_Calibrator->systematicDefine(
      mainNode, "wprobe_additional_b_in_W_NOSYS",
      [](int w1, int w2, int down, int up, int hadB, int lepB, int f1, int f2){
        return CommonVariables::wPairContainsAdditionalFlavour(
            w1, w2, down, up, hadB, lepB, f1, f2, 5);
      },
      {"W1_indexHyPER_NOSYS", "W2_indexHyPER_NOSYS", "parton_truth_down_index_NOSYS",
       "parton_truth_up_index_NOSYS", "parton_truth_had_b_index_NOSYS",
       "parton_truth_lep_b_index_NOSYS", "jet_W1_HyPER_Flavour_NOSYS",
       "jet_W2_HyPER_Flavour_NOSYS"});
  mainNode = m_Calibrator->systematicDefine(
      mainNode, "wprobe_additional_c_in_W_NOSYS",
      [](int w1, int w2, int down, int up, int hadB, int lepB, int f1, int f2){
        return CommonVariables::wPairContainsAdditionalFlavour(
            w1, w2, down, up, hadB, lepB, f1, f2, 4);
      },
      {"W1_indexHyPER_NOSYS", "W2_indexHyPER_NOSYS", "parton_truth_down_index_NOSYS",
       "parton_truth_up_index_NOSYS", "parton_truth_had_b_index_NOSYS",
       "parton_truth_lep_b_index_NOSYS", "jet_W1_HyPER_Flavour_NOSYS",
       "jet_W2_HyPER_Flavour_NOSYS"});
  mainNode = m_Calibrator->systematicDefine(
      mainNode, "wprobe_primary_origin_NOSYS",
      CommonVariables::wPairPrimaryOrigin,
      {"W1_indexHyPER_NOSYS", "W2_indexHyPER_NOSYS", "parton_truth_down_index_NOSYS",
       "parton_truth_up_index_NOSYS", "parton_truth_had_b_index_NOSYS",
       "parton_truth_lep_b_index_NOSYS", "jet_W1_HyPER_Flavour_NOSYS",
       "jet_W2_HyPER_Flavour_NOSYS", "wprobe_ambiguity_reason_NOSYS"});
                                
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////// Define the common selection cuts ////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

  LOG(INFO) << "Adding variable: Common_pass_3jet_mass_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Common_pass_3jet_mass_NOSYS",
                                         CommonCuts::isGreater<float,120>,
                                          {"three_jet_Mass_NOSYS"});

  LOG(INFO) << "Adding variable: Common_pass_met_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Common_pass_met_NOSYS",
                                         CommonCuts::met,
                                         {"met_met_NOSYS"});
  
  if (hasKLFitterInput) {
  LOG(INFO) << "Adding variable: Common_pass_klf_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Common_pass_klf_NOSYS",
                                         CommonCuts::klfitterLH,
                                         {"KLFitter_logLikelihood_NOSYS"});
  } else {
    defineMissingBool("Common_pass_klf_NOSYS");
  }


  LOG(INFO) << "Adding variable: Common_pass_hyper_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Common_pass_hyper_NOSYS",
                                         CommonCuts::hyperScore,
                                         {"hyper_TtbarLJets_Classification_Score_NOSYS"});

  //   LOG(INFO) << "Adding variable: Common_pass_nbjets_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Common_pass_nbjets_NOSYS",
  //                                        CommonCuts::isEqual<int,2>,
  //                                         {"nJets_bTagDl1d77_NOSYS"});
        
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////// Define the electron selection cuts ////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

  // Since datasets were produced in different runs and 2023 data has not yet good trigger SFs, etc we define this variable for this datasets.
  // Lambda funtion to return just true
  if (std::find(colNames.begin(), colNames.end(), "globalTriggerMatch_NOSYS") == colNames.end()){
    LOG(INFO) << "Adding variable: globalTriggerMatch_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "globalTriggerMatch_NOSYS",
                                         CommonCuts::returnTrue,
                                         {"pass_ejets_NOSYS"});

    auto dummySF = [](const char& dummy){(void)(dummy); return 1.0f;};                             
    LOG(INFO) << "Adding variable: globalTriggerEffSF_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "globalTriggerEffSF_NOSYS",
                                         dummySF,
                                         {"pass_ejets_NOSYS"}); 
  }


  if (id.campaign() == "mc23e" || (id.isData() && id.campaign() == "2024")) {

  LOG(INFO)
  << "Campaign is mc23e or 2024 data. "
  << "Adding Electron_pass_triggers_NOSYS using 2024 trigger branches.\n";

mainNode = m_Calibrator->systematicDefine(
  mainNode,
  "Electron_pass_triggers_NOSYS",
  ElectronSelection::triggers2024,
  {
    "trigPassed_HLT_e26_lhtight_ivarloose_L1eEM26M",
    "trigPassed_HLT_e60_lhmedium_L1eEM26M",
    "trigPassed_HLT_e140_lhloose_L1eEM26M",
    "trigPassed_HLT_e26_lhtight_nod0_ivarloose",
    "trigPassed_HLT_e60_lhmedium_nod0",
    "trigPassed_HLT_e140_lhloose_nod0"
  }
);

  LOG(INFO)
  << "Campaign is mc23e or 2024 data. "
  << "Adding Muon_pass_triggers_NOSYS using 2024 trigger branches.\n";

mainNode = m_Calibrator->systematicDefine(
  mainNode,
  "Muon_pass_triggers_NOSYS",
  MuonSelection::triggers2024,
  {
    "trigPassed_HLT_mu24_ivarmedium_L1MU14FCH",
    "trigPassed_HLT_mu50_L1MU14FCH",
    "trigPassed_HLT_mu26_ivarmedium",
    "trigPassed_HLT_mu50"
  }
);

} else {

  LOG(INFO) << "Adding variable: Electron_pass_triggers_NOSYS\n";

  mainNode = m_Calibrator->systematicDefine(
    mainNode,
    "Electron_pass_triggers_NOSYS",
    ElectronSelection::triggers,
    {
      "trigPassed_HLT_e60_lhmedium_L1EM22VHI",
      "trigPassed_HLT_e140_lhloose_L1EM22VHI",
      "trigPassed_HLT_e26_lhtight_ivarloose_L1EM22VHI",
      "trigPassed_HLT_e26_lhtight_nod0_ivarloose",
      "trigPassed_HLT_e140_lhloose_nod0",
      "trigPassed_HLT_e60_lhmedium_nod0"
    }
  );
  

  LOG(INFO) << "Adding variable: Muon_pass_triggers_NOSYS\n";

  mainNode = m_Calibrator->systematicDefine(
    mainNode,
    "Muon_pass_triggers_NOSYS",
    MuonSelection::triggers,
    {
      "trigPassed_HLT_mu24_ivarmedium_L1MU14FCH",
      "trigPassed_HLT_mu50_L1MU14FCH",
      "trigPassed_HLT_mu50",
      "trigPassed_HLT_mu26_ivarmedium"
    }
  );
}

  LOG(INFO) << "Adding variable: Electron_pass_basic_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Electron_pass_basic_NOSYS",
                                         ElectronSelection::basic,
                                         {"pass_ejets_NOSYS", "nElectrons_tight_NOSYS","nJets_good_NOSYS","Electron_pass_triggers_NOSYS","globalTriggerMatch_bool_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_transverseMass_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Electron_pass_transverseMass_NOSYS",
                                         CommonCuts::transverseMass,
                                         {"el_transMass_NOSYS", "el_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_pt_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Electron_pass_pt_NOSYS",
                                         ElectronSelection::electronPt,
                                         {"el_pt_NOSYS", "el_ptOrderIndex_NOSYS"});

  if (hasKLFitterInput) {
  LOG(INFO) << "Adding variable: Electron_pass_bleptag_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Electron_pass_bleptag_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_65_select","topLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_bhadtag_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Electron_pass_bhadtag_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_65_select","topHad_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_WP65_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Electron_pass_probetag_WP65_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_65_select","topLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_PCBTWP65_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Electron_pass_probetag_PCBTWP65_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_PCBT_65_select","topLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_WP70_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Electron_pass_probetag_WP70_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_70_select","topLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_PCBTWP70_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Electron_pass_probetag_PCBTWP70_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_PCBT_70_select","topLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_WP77_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Electron_pass_probetag_WP77_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_77_select","topLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_PCBTWP77_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Electron_pass_probetag_PCBTWP77_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_PCBT_77_select","topLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_WP85_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Electron_pass_probetag_WP85_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_85_select","topLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_PCBTWP85_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Electron_pass_probetag_PCBTWP85_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_PCBT_85_select","topLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_WP90_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Electron_pass_probetag_WP90_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_90_select","topLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_PCBTWP90_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Electron_pass_probetag_PCBTWP90_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_PCBT_90_select","topLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_PCBTWP100_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Electron_pass_probetag_PCBTWP100_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_PCBT_100_select","topLep_indexKLF_NOSYS"});
  } else {
    defineMissingBool("Electron_pass_bleptag_NOSYS");
    defineMissingBool("Electron_pass_bhadtag_NOSYS");
    for (const std::string& wp : {"WP65", "WP70", "WP77", "WP85", "WP90",
                                  "PCBTWP65", "PCBTWP70", "PCBTWP77",
                                  "PCBTWP85", "PCBTWP90", "PCBTWP100"}) {
      defineMissingBool("Electron_pass_probetag_" + wp + "_NOSYS");
    }
  }
  if (!id.isData() && hasKLFitterInput){
    LOG(INFO) << "Adding variable: Electron_pass_lFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Electron_pass_lFlavour_NOSYS",
                                          CommonCuts::lFlavour,
                                          {"jet_topLep_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Electron_pass_cFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Electron_pass_cFlavour_NOSYS",
                                          CommonCuts::cFlavour,
                                          {"jet_topLep_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Electron_pass_bFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Electron_pass_bFlavour_NOSYS",
                                          CommonCuts::bFlavour,
                                          {"jet_topLep_Flavour_NOSYS"});
  } else if (!id.isData()) {
    defineMissingBool("Electron_pass_lFlavour_NOSYS");
    defineMissingBool("Electron_pass_cFlavour_NOSYS");
    defineMissingBool("Electron_pass_bFlavour_NOSYS");
  }

  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////// Define the muon selection cuts ////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

  // LOG(INFO) << "Adding variable: Muon_pass_triggers_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_triggers_NOSYS",
  //                                        MuonSelection::triggers,
  //                                        {"trigPassed_HLT_mu24_ivarmedium_L1MU14FCH", "trigPassed_HLT_mu50_L1MU14FCH",
  //                                        "trigPassed_HLT_mu50","trigPassed_HLT_mu26_ivarmedium"});

  LOG(INFO) << "Adding variable: Muon_pass_basic_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_basic_NOSYS",
                                         MuonSelection::basic,
                                         {"pass_mujets_NOSYS", "nMuons_tight_NOSYS","nJets_good_NOSYS","Muon_pass_triggers_NOSYS","globalTriggerMatch_bool_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_transverseMass_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_transverseMass_NOSYS",
                                         CommonCuts::transverseMass,
                                         {"mu_transMass_NOSYS", "mu_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_pt_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_pt_NOSYS",
                                         MuonSelection::muonPt,
                                         {"mu_pt_NOSYS", "mu_ptOrderIndex_NOSYS"});
if (hasKLFitterInput) {
  LOG(INFO) << "Adding variable: Muon_pass_bleptag_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_bleptag_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_65_select","topLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_bhadtag_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_bhadtag_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_65_select","topHad_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_bleptag70_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_bleptag70_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_70_select","topLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_bhadtag70_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_bhadtag70_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_70_select","topHad_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_bleptag77_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_bleptag77_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_77_select","topLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_bhadtag77_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_bhadtag77_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_77_select","topHad_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_bleptag85_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_bleptag85_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_85_select","topLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_bhadtag85_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_bhadtag85_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_85_select","topHad_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_2bT_WP65_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_2bT_WP65_NOSYS",
                                         MuonSelection::bothLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_65_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_2bT_WP70_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_2bT_WP70_NOSYS",
                                         MuonSelection::bothLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_70_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_2bT_WP77_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_2bT_WP77_NOSYS",
                                         MuonSelection::bothLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_77_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_2bT_WP85_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_2bT_WP85_NOSYS",
                                         MuonSelection::bothLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_85_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_2bT_WP90_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_2bT_WP90_NOSYS",
                                         MuonSelection::bothLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_90_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_1bT_WP65_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_1bT_WP65_NOSYS",
                                         MuonSelection::exactlyOneLightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_65_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_1bT_WP70_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_1bT_WP70_NOSYS",
                                         MuonSelection::exactlyOneLightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_70_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_1bT_WP77_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_1bT_WP77_NOSYS",
                                         MuonSelection::exactlyOneLightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_77_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_1bT_WP85_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_1bT_WP85_NOSYS",
                                         MuonSelection::exactlyOneLightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_85_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_1bT_WP90_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_1bT_WP90_NOSYS",
                                         MuonSelection::exactlyOneLightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_90_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});
                                         
  LOG(INFO) << "Adding variable: Muon_pass_0bT_WP65_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_0bT_WP65_NOSYS",
                                         MuonSelection::noLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_65_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_0bT_WP70_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_0bT_WP70_NOSYS",
                                         MuonSelection::noLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_70_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_0bT_WP77_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_0bT_WP77_NOSYS",
                                         MuonSelection::noLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_77_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_0bT_WP85_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_0bT_WP85_NOSYS",
                                         MuonSelection::noLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_85_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_0bT_WP90_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_0bT_WP90_NOSYS",
                                         MuonSelection::noLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_90_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});                                      
  } else {
    for (const std::string& name : {"Muon_pass_bleptag_NOSYS", "Muon_pass_bhadtag_NOSYS",
                                    "Muon_pass_bleptag70_NOSYS", "Muon_pass_bhadtag70_NOSYS",
                                    "Muon_pass_bleptag77_NOSYS", "Muon_pass_bhadtag77_NOSYS",
                                    "Muon_pass_bleptag85_NOSYS", "Muon_pass_bhadtag85_NOSYS"}) {
      defineMissingBool(name);
    }
    for (const std::string& wp : {"WP65", "WP70", "WP77", "WP85", "WP90"}) {
      defineMissingBool("Muon_pass_2bT_" + wp + "_NOSYS");
      defineMissingBool("Muon_pass_1bT_" + wp + "_NOSYS");
      defineMissingBool("Muon_pass_0bT_" + wp + "_NOSYS");
    }
  }
  if (!id.isData() && hasKLFitterInput){

    LOG(INFO) << "Adding variable: Muon_pass_jetW1_lFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Muon_pass_jetW1_lFlavour_NOSYS",
                                          CommonCuts::lFlavour,
                                          {"jet_W1_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_jetW1_cFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Muon_pass_jetW1_cFlavour_NOSYS",
                                          CommonCuts::cFlavour,
                                          {"jet_W1_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_jetW1_bFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Muon_pass_jetW1_bFlavour_NOSYS",
                                          CommonCuts::bFlavour,
                                          {"jet_W1_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_jetW2_lFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Muon_pass_jetW2_lFlavour_NOSYS",
                                          CommonCuts::lFlavour,
                                          {"jet_W2_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_jetW2_cFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Muon_pass_jetW2_cFlavour_NOSYS",
                                          CommonCuts::cFlavour,
                                          {"jet_W2_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_jetW2_bFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Muon_pass_jetW2_bFlavour_NOSYS",
                                          CommonCuts::bFlavour,
                                          {"jet_W2_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_llFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Muon_pass_llFlavour_NOSYS",
                                          MuonSelection::llFlavour,
                                          {"jet_W1_Flavour_NOSYS","jet_W2_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_lcFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Muon_pass_lcFlavour_NOSYS",
                                          MuonSelection::lcFlavour,
                                          {"jet_W1_Flavour_NOSYS","jet_W2_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_clFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Muon_pass_clFlavour_NOSYS",
                                          MuonSelection::clFlavour,
                                          {"jet_W1_Flavour_NOSYS","jet_W2_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_lbFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Muon_pass_lbFlavour_NOSYS",
                                          MuonSelection::lbFlavour,
                                          {"jet_W1_Flavour_NOSYS","jet_W2_Flavour_NOSYS"}); 

    LOG(INFO) << "Adding variable: Muon_pass_blFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Muon_pass_blFlavour_NOSYS",
                                          MuonSelection::blFlavour,
                                          {"jet_W1_Flavour_NOSYS","jet_W2_Flavour_NOSYS"});      

    LOG(INFO) << "Adding variable: Muon_pass_bcFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Muon_pass_bcFlavour_NOSYS",
                                          MuonSelection::bcFlavour,
                                          {"jet_W1_Flavour_NOSYS","jet_W2_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_cbFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Muon_pass_cbFlavour_NOSYS",
                                          MuonSelection::cbFlavour,
                                          {"jet_W1_Flavour_NOSYS","jet_W2_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_ccFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Muon_pass_ccFlavour_NOSYS",
                                          MuonSelection::ccFlavour,
                                          {"jet_W1_Flavour_NOSYS","jet_W2_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_bbFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Muon_pass_bbFlavour_NOSYS",
                                          MuonSelection::bbFlavour,
                                          {"jet_W1_Flavour_NOSYS","jet_W2_Flavour_NOSYS"});
  } else if (!id.isData()) {
    for (const std::string& name : {"Muon_pass_jetW1_lFlavour_NOSYS",
                                    "Muon_pass_jetW1_cFlavour_NOSYS",
                                    "Muon_pass_jetW1_bFlavour_NOSYS",
                                    "Muon_pass_jetW2_lFlavour_NOSYS",
                                    "Muon_pass_jetW2_cFlavour_NOSYS",
                                    "Muon_pass_jetW2_bFlavour_NOSYS",
                                    "Muon_pass_llFlavour_NOSYS",
                                    "Muon_pass_lcFlavour_NOSYS",
                                    "Muon_pass_clFlavour_NOSYS",
                                    "Muon_pass_lbFlavour_NOSYS",
                                    "Muon_pass_blFlavour_NOSYS",
                                    "Muon_pass_bcFlavour_NOSYS",
                                    "Muon_pass_cbFlavour_NOSYS",
                                    "Muon_pass_ccFlavour_NOSYS",
                                    "Muon_pass_bbFlavour_NOSYS"}) {
      defineMissingBool(name);
    }
  }

  if (hasKLFitterInput) {
  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_WP65_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_WP65_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_65_select","W1_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_WP65_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_WP65_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_65_select","W2_indexKLF_NOSYS"});           

  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_WP70_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_WP70_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_70_select","W1_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_WP70_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_WP70_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_70_select","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_WP77_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_WP77_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_77_select","W1_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_WP77_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_WP77_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_77_select","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_WP85_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_WP85_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_85_select","W1_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_WP85_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_WP85_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_85_select","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_WP90_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_WP90_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_90_select","W1_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_WP90_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_WP90_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_90_select","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_PCBTWP65_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_PCBTWP65_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_65_select","W1_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_PCBTWP65_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_PCBTWP65_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_65_select","W2_indexKLF_NOSYS"});           

  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_PCBTWP70_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_PCBTWP70_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_70_select","W1_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_PCBTWP70_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_PCBTWP70_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_70_select","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_PCBTWP77_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_PCBTWP77_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_77_select","W1_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_PCBTWP77_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_PCBTWP77_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_77_select","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_PCBTWP85_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_PCBTWP85_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_85_select","W1_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_PCBTWP85_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_PCBTWP85_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_85_select","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_PCBTWP90_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_PCBTWP90_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_90_select","W1_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_PCBTWP90_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_PCBTWP90_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_90_select","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_PCBTWP100_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_PCBTWP100_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_100_select","W1_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_PCBTWP100_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_PCBTWP100_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_100_select","W2_indexKLF_NOSYS"});
  } else {
    for (const std::string& wp : {"WP65", "WP70", "WP77", "WP85", "WP90",
                                  "PCBTWP65", "PCBTWP70", "PCBTWP77",
                                  "PCBTWP85", "PCBTWP90", "PCBTWP100"}) {
      defineMissingBool("Muon_pass_W1Tag_" + wp + "_NOSYS");
      defineMissingBool("Muon_pass_W2Tag_" + wp + "_NOSYS");
    }
  }
  if (hasKLFitterInput) {
  auto defineCompatIndexedTag = [&](const std::string& name,
                                    const std::string& algorithm,
                                    const std::string& index) {
    LOG(INFO) << "Adding variable: " << name << "\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                           name,
                                           CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                           {algorithm, index});
  };

  auto defineCompatLightJetTag = [&](const std::string& name,
                                     const std::string& algorithm,
                                     const std::string& index) {
    LOG(INFO) << "Adding variable: " << name << "\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                           name,
                                           MuonSelection::lightJetTagged,
                                           {algorithm, index});
  };

  defineCompatIndexedTag("Electron_pass_bleptag_KLF_NOSYS", "jet_GN2v01_FixedCutBEff_65_select", "bLep_indexKLF_NOSYS");
  defineCompatIndexedTag("Electron_pass_bhadtag_KLF_NOSYS", "jet_GN2v01_FixedCutBEff_65_select", "bHad_indexKLF_NOSYS");
  defineCompatIndexedTag("Muon_pass_bleptag_KLF_NOSYS", "jet_GN2v01_FixedCutBEff_65_select", "bLep_indexKLF_NOSYS");
  defineCompatIndexedTag("Muon_pass_bhadtag_KLF_NOSYS", "jet_GN2v01_FixedCutBEff_65_select", "bHad_indexKLF_NOSYS");

  const std::vector<std::pair<std::string, std::string>> klfFixedWPs = {
    {"WP65", "jet_GN2v01_FixedCutBEff_65_select"},
    {"WP70", "jet_GN2v01_FixedCutBEff_70_select"},
    {"WP77", "jet_GN2v01_FixedCutBEff_77_select"},
    {"WP85", "jet_GN2v01_FixedCutBEff_85_select"},
    {"WP90", "jet_GN2v01_FixedCutBEff_90_select"}
  };
  for (const auto& [wp, algorithm] : klfFixedWPs) {
    defineCompatIndexedTag("Electron_pass_probetag_" + wp + "_KLF_NOSYS", algorithm, "bLep_indexKLF_NOSYS");
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                           "Muon_pass_2bT_" + wp + "_KLF_NOSYS",
                                           MuonSelection::bothLightJetsTagged,
                                           {algorithm, "W1_indexKLF_NOSYS", "W2_indexKLF_NOSYS"});
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                           "Muon_pass_1bT_" + wp + "_KLF_NOSYS",
                                           MuonSelection::exactlyOneLightJetTagged,
                                           {algorithm, "W1_indexKLF_NOSYS", "W2_indexKLF_NOSYS"});
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                           "Muon_pass_0bT_" + wp + "_KLF_NOSYS",
                                           MuonSelection::noLightJetsTagged,
                                           {algorithm, "W1_indexKLF_NOSYS", "W2_indexKLF_NOSYS"});
    defineCompatLightJetTag("Muon_pass_W1Tag_" + wp + "_KLF_NOSYS", algorithm, "W1_indexKLF_NOSYS");
    defineCompatLightJetTag("Muon_pass_W2Tag_" + wp + "_KLF_NOSYS", algorithm, "W2_indexKLF_NOSYS");
  }

  if (hasKLFitterInput) {
    defineCompatIndexedTag("Muon_pass_bleptag70_KLF_NOSYS", "jet_GN2v01_FixedCutBEff_70_select", "bLep_indexKLF_NOSYS");
    defineCompatIndexedTag("Muon_pass_bhadtag70_KLF_NOSYS", "jet_GN2v01_FixedCutBEff_70_select", "bHad_indexKLF_NOSYS");
    defineCompatIndexedTag("Muon_pass_bleptag77_KLF_NOSYS", "jet_GN2v01_FixedCutBEff_77_select", "bLep_indexKLF_NOSYS");
    defineCompatIndexedTag("Muon_pass_bhadtag77_KLF_NOSYS", "jet_GN2v01_FixedCutBEff_77_select", "bHad_indexKLF_NOSYS");
    defineCompatIndexedTag("Muon_pass_bleptag85_KLF_NOSYS", "jet_GN2v01_FixedCutBEff_85_select", "bLep_indexKLF_NOSYS");
    defineCompatIndexedTag("Muon_pass_bhadtag85_KLF_NOSYS", "jet_GN2v01_FixedCutBEff_85_select", "bHad_indexKLF_NOSYS");
  

  const std::vector<std::pair<std::string, std::string>> klfPcbtWPs = {
    {"PCBTWP65", "jet_GN2v01_PCBT_65_select"},
    {"PCBTWP70", "jet_GN2v01_PCBT_70_select"},
    {"PCBTWP77", "jet_GN2v01_PCBT_77_select"},
    {"PCBTWP85", "jet_GN2v01_PCBT_85_select"},
    {"PCBTWP90", "jet_GN2v01_PCBT_90_select"},
    {"PCBTWP100", "jet_GN2v01_PCBT_100_select"}
  };
  for (const auto& [wp, algorithm] : klfPcbtWPs) {
    defineCompatIndexedTag("Electron_pass_probetag_" + wp + "_KLF_NOSYS", algorithm, "bLep_indexKLF_NOSYS");
    defineCompatLightJetTag("Muon_pass_W1Tag_" + wp + "_KLF_NOSYS", algorithm, "W1_indexKLF_NOSYS");
    defineCompatLightJetTag("Muon_pass_W2Tag_" + wp + "_KLF_NOSYS", algorithm, "W2_indexKLF_NOSYS");
  }

  if (!id.isData()){
    LOG(INFO) << "Adding variable: Electron_pass_KLF_lFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Electron_pass_KLF_lFlavour_NOSYS",
                                          CommonCuts::lFlavour,
                                          {"jet_bLep_KLF_Flavour_NOSYS"});
    LOG(INFO) << "Adding variable: Electron_pass_KLF_cFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Electron_pass_KLF_cFlavour_NOSYS",
                                          CommonCuts::cFlavour,
                                          {"jet_bLep_KLF_Flavour_NOSYS"});
    LOG(INFO) << "Adding variable: Electron_pass_KLF_bFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Electron_pass_KLF_bFlavour_NOSYS",
                                          CommonCuts::bFlavour,
                                          {"jet_bLep_KLF_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_jetW1_KLF_lFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Muon_pass_jetW1_KLF_lFlavour_NOSYS",
                                          CommonCuts::lFlavour,
                                          {"jet_W1_KLF_Flavour_NOSYS"});
    LOG(INFO) << "Adding variable: Muon_pass_jetW1_KLF_cFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Muon_pass_jetW1_KLF_cFlavour_NOSYS",
                                          CommonCuts::cFlavour,
                                          {"jet_W1_KLF_Flavour_NOSYS"});
    LOG(INFO) << "Adding variable: Muon_pass_jetW1_KLF_bFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Muon_pass_jetW1_KLF_bFlavour_NOSYS",
                                          CommonCuts::bFlavour,
                                          {"jet_W1_KLF_Flavour_NOSYS"});
    LOG(INFO) << "Adding variable: Muon_pass_jetW2_KLF_lFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Muon_pass_jetW2_KLF_lFlavour_NOSYS",
                                          CommonCuts::lFlavour,
                                          {"jet_W2_KLF_Flavour_NOSYS"});
    LOG(INFO) << "Adding variable: Muon_pass_jetW2_KLF_cFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Muon_pass_jetW2_KLF_cFlavour_NOSYS",
                                          CommonCuts::cFlavour,
                                          {"jet_W2_KLF_Flavour_NOSYS"});
    LOG(INFO) << "Adding variable: Muon_pass_jetW2_KLF_bFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Muon_pass_jetW2_KLF_bFlavour_NOSYS",
                                          CommonCuts::bFlavour,
                                          {"jet_W2_KLF_Flavour_NOSYS"});

    using MuonFlavourPairFunction = bool (*)(int, int);
    const std::vector<std::pair<std::string, MuonFlavourPairFunction>> klfPairFlavours = {
      {"Muon_pass_KLF_llFlavour_NOSYS", MuonSelection::llFlavour},
      {"Muon_pass_KLF_lcFlavour_NOSYS", MuonSelection::lcFlavour},
      {"Muon_pass_KLF_clFlavour_NOSYS", MuonSelection::clFlavour},
      {"Muon_pass_KLF_ccFlavour_NOSYS", MuonSelection::ccFlavour},
      {"Muon_pass_KLF_lbFlavour_NOSYS", MuonSelection::lbFlavour},
      {"Muon_pass_KLF_blFlavour_NOSYS", MuonSelection::blFlavour},
      {"Muon_pass_KLF_cbFlavour_NOSYS", MuonSelection::cbFlavour},
      {"Muon_pass_KLF_bcFlavour_NOSYS", MuonSelection::bcFlavour},
      {"Muon_pass_KLF_bbFlavour_NOSYS", MuonSelection::bbFlavour}
    };
    for (const auto& [variableName, function] : klfPairFlavours) {
      LOG(INFO) << "Adding variable: " << variableName << "\n";
      mainNode = m_Calibrator->systematicDefine(mainNode,
                                             variableName,
                                             function,
                                             {"jet_W1_KLF_Flavour_NOSYS","jet_W2_KLF_Flavour_NOSYS"});
    }
  }
  }
  }

  else {
    for (const std::string& name : {"Electron_pass_bleptag_KLF_NOSYS",
                                    "Electron_pass_bhadtag_KLF_NOSYS",
                                    "Muon_pass_bleptag_KLF_NOSYS",
                                    "Muon_pass_bhadtag_KLF_NOSYS",
                                    "Muon_pass_bleptag70_KLF_NOSYS",
                                    "Muon_pass_bhadtag70_KLF_NOSYS",
                                    "Muon_pass_bleptag77_KLF_NOSYS",
                                    "Muon_pass_bhadtag77_KLF_NOSYS",
                                    "Muon_pass_bleptag85_KLF_NOSYS",
                                    "Muon_pass_bhadtag85_KLF_NOSYS"}) {
      defineMissingBool(name);
    }
    for (const std::string& wp : {"WP65", "WP70", "WP77", "WP85", "WP90"}) {
      defineMissingBool("Electron_pass_probetag_" + wp + "_KLF_NOSYS");
      defineMissingBool("Muon_pass_2bT_" + wp + "_KLF_NOSYS");
      defineMissingBool("Muon_pass_1bT_" + wp + "_KLF_NOSYS");
      defineMissingBool("Muon_pass_0bT_" + wp + "_KLF_NOSYS");
      defineMissingBool("Muon_pass_W1Tag_" + wp + "_KLF_NOSYS");
      defineMissingBool("Muon_pass_W2Tag_" + wp + "_KLF_NOSYS");
    }
    for (const std::string& wp : {"PCBTWP65", "PCBTWP70", "PCBTWP77",
                                  "PCBTWP85", "PCBTWP90", "PCBTWP100"}) {
      defineMissingBool("Electron_pass_probetag_" + wp + "_KLF_NOSYS");
      defineMissingBool("Muon_pass_W1Tag_" + wp + "_KLF_NOSYS");
      defineMissingBool("Muon_pass_W2Tag_" + wp + "_KLF_NOSYS");
    }
    for (const std::string& name : {"Electron_pass_KLF_lFlavour_NOSYS",
                                    "Electron_pass_KLF_cFlavour_NOSYS",
                                    "Electron_pass_KLF_bFlavour_NOSYS",
                                    "Muon_pass_jetW1_KLF_lFlavour_NOSYS",
                                    "Muon_pass_jetW1_KLF_cFlavour_NOSYS",
                                    "Muon_pass_jetW1_KLF_bFlavour_NOSYS",
                                    "Muon_pass_jetW2_KLF_lFlavour_NOSYS",
                                    "Muon_pass_jetW2_KLF_cFlavour_NOSYS",
                                    "Muon_pass_jetW2_KLF_bFlavour_NOSYS",
                                    "Muon_pass_KLF_llFlavour_NOSYS",
                                    "Muon_pass_KLF_lcFlavour_NOSYS",
                                    "Muon_pass_KLF_clFlavour_NOSYS",
                                    "Muon_pass_KLF_ccFlavour_NOSYS",
                                    "Muon_pass_KLF_lbFlavour_NOSYS",
                                    "Muon_pass_KLF_blFlavour_NOSYS",
                                    "Muon_pass_KLF_cbFlavour_NOSYS",
                                    "Muon_pass_KLF_bcFlavour_NOSYS",
                                    "Muon_pass_KLF_bbFlavour_NOSYS"}) {
      defineMissingBool(name);
    }
  }

  auto defineIndexedTag = [&](const std::string& name,
                              const std::string& algorithm,
                              const std::string& index) {
    LOG(INFO) << "Adding variable: " << name << "\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                           name,
                                           CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                           {algorithm, index});
  };

  defineIndexedTag("Electron_pass_bleptag_HyPER_NOSYS", "jet_GN2v01_FixedCutBEff_65_select", "bLep_indexHyPER_NOSYS");
  defineIndexedTag("Electron_pass_bhadtag_HyPER_NOSYS", "jet_GN2v01_FixedCutBEff_65_select", "bHad_indexHyPER_NOSYS");
  defineIndexedTag("Muon_pass_bleptag_HyPER_NOSYS", "jet_GN2v01_FixedCutBEff_65_select", "bLep_indexHyPER_NOSYS");
  defineIndexedTag("Muon_pass_bhadtag_HyPER_NOSYS", "jet_GN2v01_FixedCutBEff_65_select", "bHad_indexHyPER_NOSYS");
  defineIndexedTag("Muon_pass_bleptag70_HyPER_NOSYS", "jet_GN2v01_FixedCutBEff_70_select", "bLep_indexHyPER_NOSYS");
  defineIndexedTag("Muon_pass_bhadtag70_HyPER_NOSYS", "jet_GN2v01_FixedCutBEff_70_select", "bHad_indexHyPER_NOSYS");
  defineIndexedTag("Muon_pass_bleptag77_HyPER_NOSYS", "jet_GN2v01_FixedCutBEff_77_select", "bLep_indexHyPER_NOSYS");
  defineIndexedTag("Muon_pass_bhadtag77_HyPER_NOSYS", "jet_GN2v01_FixedCutBEff_77_select", "bHad_indexHyPER_NOSYS");
  defineIndexedTag("Muon_pass_bleptag85_HyPER_NOSYS", "jet_GN2v01_FixedCutBEff_85_select", "bLep_indexHyPER_NOSYS");
  defineIndexedTag("Muon_pass_bhadtag85_HyPER_NOSYS", "jet_GN2v01_FixedCutBEff_85_select", "bHad_indexHyPER_NOSYS");

  const std::vector<std::pair<std::string, std::string>> fixedWPs = {
    {"WP65", "jet_GN2v01_FixedCutBEff_65_select"},
    {"WP70", "jet_GN2v01_FixedCutBEff_70_select"},
    {"WP77", "jet_GN2v01_FixedCutBEff_77_select"},
    {"WP85", "jet_GN2v01_FixedCutBEff_85_select"},
    {"WP90", "jet_GN2v01_FixedCutBEff_90_select"}
  };
  for (const auto& [wp, algorithm] : fixedWPs) {
    defineIndexedTag("Electron_pass_probetag_" + wp + "_HyPER_NOSYS", algorithm, "bLep_indexHyPER_NOSYS");
    LOG(INFO) << "Adding variable: Muon_pass_W1Tag_" << wp << "_HyPER_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                           "Muon_pass_W1Tag_" + wp + "_HyPER_NOSYS",
                                           MuonSelection::lightJetTagged,
                                           {algorithm, "W1_indexHyPER_NOSYS"});
    LOG(INFO) << "Adding variable: Muon_pass_W2Tag_" << wp << "_HyPER_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                           "Muon_pass_W2Tag_" + wp + "_HyPER_NOSYS",
                                           MuonSelection::lightJetTagged,
                                           {algorithm, "W2_indexHyPER_NOSYS"});
    LOG(INFO) << "Adding variable: Muon_pass_2bT_" << wp << "_HyPER_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                           "Muon_pass_2bT_" + wp + "_HyPER_NOSYS",
                                           MuonSelection::bothLightJetsTagged,
                                           {algorithm, "W1_indexHyPER_NOSYS", "W2_indexHyPER_NOSYS"});
    LOG(INFO) << "Adding variable: Muon_pass_1bT_" << wp << "_HyPER_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                           "Muon_pass_1bT_" + wp + "_HyPER_NOSYS",
                                           MuonSelection::exactlyOneLightJetTagged,
                                           {algorithm, "W1_indexHyPER_NOSYS", "W2_indexHyPER_NOSYS"});
    LOG(INFO) << "Adding variable: Muon_pass_0bT_" << wp << "_HyPER_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                           "Muon_pass_0bT_" + wp + "_HyPER_NOSYS",
                                           MuonSelection::noLightJetsTagged,
                                           {algorithm, "W1_indexHyPER_NOSYS", "W2_indexHyPER_NOSYS"});
  }

  const std::vector<std::pair<std::string, std::string>> pcbtWPs = {
    {"PCBTWP65", "jet_GN2v01_PCBT_65_select"},
    {"PCBTWP70", "jet_GN2v01_PCBT_70_select"},
    {"PCBTWP77", "jet_GN2v01_PCBT_77_select"},
    {"PCBTWP85", "jet_GN2v01_PCBT_85_select"},
    {"PCBTWP90", "jet_GN2v01_PCBT_90_select"},
    {"PCBTWP100", "jet_GN2v01_PCBT_100_select"}
  };
  for (const auto& [wp, algorithm] : pcbtWPs) {
    defineIndexedTag("Electron_pass_probetag_" + wp + "_HyPER_NOSYS", algorithm, "bLep_indexHyPER_NOSYS");
    LOG(INFO) << "Adding variable: Muon_pass_W1Tag_" << wp << "_HyPER_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                           "Muon_pass_W1Tag_" + wp + "_HyPER_NOSYS",
                                           MuonSelection::lightJetTagged,
                                           {algorithm, "W1_indexHyPER_NOSYS"});
    LOG(INFO) << "Adding variable: Muon_pass_W2Tag_" << wp << "_HyPER_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                           "Muon_pass_W2Tag_" + wp + "_HyPER_NOSYS",
                                           MuonSelection::lightJetTagged,
                                           {algorithm, "W2_indexHyPER_NOSYS"});
  }

  if (!id.isData()){
    LOG(INFO) << "Adding variable: Electron_pass_HyPER_lFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Electron_pass_HyPER_lFlavour_NOSYS",
                                          CommonCuts::lFlavour,
                                          {"jet_bLep_HyPER_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Electron_pass_HyPER_cFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Electron_pass_HyPER_cFlavour_NOSYS",
                                          CommonCuts::cFlavour,
                                          {"jet_bLep_HyPER_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Electron_pass_HyPER_bFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Electron_pass_HyPER_bFlavour_NOSYS",
                                          CommonCuts::bFlavour,
                                          {"jet_bLep_HyPER_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_jetW1_HyPER_lFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Muon_pass_jetW1_HyPER_lFlavour_NOSYS",
                                          CommonCuts::lFlavour,
                                          {"jet_W1_HyPER_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_jetW1_HyPER_cFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Muon_pass_jetW1_HyPER_cFlavour_NOSYS",
                                          CommonCuts::cFlavour,
                                          {"jet_W1_HyPER_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_jetW1_HyPER_bFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Muon_pass_jetW1_HyPER_bFlavour_NOSYS",
                                          CommonCuts::bFlavour,
                                          {"jet_W1_HyPER_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_jetW2_HyPER_lFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Muon_pass_jetW2_HyPER_lFlavour_NOSYS",
                                          CommonCuts::lFlavour,
                                          {"jet_W2_HyPER_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_jetW2_HyPER_cFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Muon_pass_jetW2_HyPER_cFlavour_NOSYS",
                                          CommonCuts::cFlavour,
                                          {"jet_W2_HyPER_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_jetW2_HyPER_bFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Muon_pass_jetW2_HyPER_bFlavour_NOSYS",
                                          CommonCuts::bFlavour,
                                          {"jet_W2_HyPER_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_HyPER_llFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Muon_pass_HyPER_llFlavour_NOSYS",
                                          MuonSelection::llFlavour,
                                          {"jet_W1_HyPER_Flavour_NOSYS","jet_W2_HyPER_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_HyPER_lcFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Muon_pass_HyPER_lcFlavour_NOSYS",
                                          MuonSelection::lcFlavour,
                                          {"jet_W1_HyPER_Flavour_NOSYS","jet_W2_HyPER_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_HyPER_clFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Muon_pass_HyPER_clFlavour_NOSYS",
                                          MuonSelection::clFlavour,
                                          {"jet_W1_HyPER_Flavour_NOSYS","jet_W2_HyPER_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_HyPER_lbFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Muon_pass_HyPER_lbFlavour_NOSYS",
                                          MuonSelection::lbFlavour,
                                          {"jet_W1_HyPER_Flavour_NOSYS","jet_W2_HyPER_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_HyPER_blFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Muon_pass_HyPER_blFlavour_NOSYS",
                                          MuonSelection::blFlavour,
                                          {"jet_W1_HyPER_Flavour_NOSYS","jet_W2_HyPER_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_HyPER_bcFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Muon_pass_HyPER_bcFlavour_NOSYS",
                                          MuonSelection::bcFlavour,
                                          {"jet_W1_HyPER_Flavour_NOSYS","jet_W2_HyPER_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_HyPER_cbFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Muon_pass_HyPER_cbFlavour_NOSYS",
                                          MuonSelection::cbFlavour,
                                          {"jet_W1_HyPER_Flavour_NOSYS","jet_W2_HyPER_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_HyPER_ccFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Muon_pass_HyPER_ccFlavour_NOSYS",
                                          MuonSelection::ccFlavour,
                                          {"jet_W1_HyPER_Flavour_NOSYS","jet_W2_HyPER_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_HyPER_bbFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Muon_pass_HyPER_bbFlavour_NOSYS",
                                          MuonSelection::bbFlavour,
                                          {"jet_W1_HyPER_Flavour_NOSYS","jet_W2_HyPER_Flavour_NOSYS"});
  } else {
    for (const std::string& name : {"Electron_pass_HyPER_lFlavour_NOSYS",
                                    "Electron_pass_HyPER_cFlavour_NOSYS",
                                    "Electron_pass_HyPER_bFlavour_NOSYS",
                                    "Muon_pass_jetW1_HyPER_lFlavour_NOSYS",
                                    "Muon_pass_jetW1_HyPER_cFlavour_NOSYS",
                                    "Muon_pass_jetW1_HyPER_bFlavour_NOSYS",
                                    "Muon_pass_jetW2_HyPER_lFlavour_NOSYS",
                                    "Muon_pass_jetW2_HyPER_cFlavour_NOSYS",
                                    "Muon_pass_jetW2_HyPER_bFlavour_NOSYS",
                                    "Muon_pass_HyPER_llFlavour_NOSYS",
                                    "Muon_pass_HyPER_lcFlavour_NOSYS",
                                    "Muon_pass_HyPER_clFlavour_NOSYS",
                                    "Muon_pass_HyPER_ccFlavour_NOSYS",
                                    "Muon_pass_HyPER_lbFlavour_NOSYS",
                                    "Muon_pass_HyPER_blFlavour_NOSYS",
                                    "Muon_pass_HyPER_cbFlavour_NOSYS",
                                    "Muon_pass_HyPER_bcFlavour_NOSYS",
                                    "Muon_pass_HyPER_bbFlavour_NOSYS"}) {
      defineMissingBool(name);
    }
  }

  return mainNode;
}

ROOT::RDF::RNode TtbarSingleLeptonCalibrationFrame::defineVariablesNtuple(ROOT::RDF::RNode mainNode,
                                                    const std::shared_ptr<Sample>& sample,
                                                    const UniqueSampleID& id) {
  mainNode = this->defineVariables(mainNode, sample, id);
  return mainNode;
}

ROOT::RDF::RNode TtbarSingleLeptonCalibrationFrame::defineVariablesTruth(ROOT::RDF::RNode node,
                                                   const std::string& treeName,
                                                   const std::shared_ptr<Sample>& /*sample*/,
                                                   const UniqueSampleID& /*sampleID*/) {

  if (treeName != "parton") return node; // do not do anything for other trees ("truth" = parton truth)

  return node;
}

// Custom functions and variables
