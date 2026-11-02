#include <algorithm>
#include <stdexcept>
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

  auto defineMissingInt = [&](const std::string& name) {
    LOG(INFO) << "Adding unavailable-truth sentinel int variable: " << name << "\n";
    mainNode = m_Calibrator->systematicDefine(mainNode, name, []() { return -1; }, {});
  };
  auto defineMissingBool = [&](const std::string& name) {
    LOG(INFO) << "Adding unavailable-truth false selection: " << name << "\n";
    mainNode = m_Calibrator->systematicDefine(mainNode, name, []() { return false; }, {});
  };

  const bool isMC = !id.isData();
  // Trigger behaviour is an analysis choice, not something inferred from
  // whichever optional branches happen to be present in a particular ntuple.
  const bool useGlobalTriggerMatch =
      id.campaign() == "mc23e" || (id.isData() && id.campaign() == "2024");
  const bool useGlobalTriggerEffSF =
      !id.isData() && id.campaign() == "mc23e";

  // Only fail when an input is genuinely required by the chosen physics
  // prescription. Extra unused branches are harmless.
  if (useGlobalTriggerMatch && !hasInputColumn("globalTriggerMatch_NOSYS")) {
    throw std::runtime_error(
        "Campaign " + id.campaign() +
        " requires globalTriggerMatch_NOSYS");
  }
  if (useGlobalTriggerEffSF && !hasInputColumn("globalTriggerEffSF_NOSYS")) {
    throw std::runtime_error(
        "Campaign " + id.campaign() +
        " requires globalTriggerEffSF_NOSYS");
  }

  LOG(INFO) << "Adding variable: Common_isMC_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(
      mainNode, "Common_isMC_NOSYS", [isMC]() { return isMC; }, {});
  if (useGlobalTriggerMatch) {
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

  LOG(INFO) << "Adding variable: ttbar_triggerEffSF_NOSYS\n";
  if (useGlobalTriggerEffSF) {
    mainNode = m_Calibrator->systematicDefine(
        mainNode,
        "ttbar_triggerEffSF_NOSYS",
        [](float sf) { return sf; },
        {"globalTriggerEffSF_NOSYS"});
  } else {
    mainNode = m_Calibrator->systematicDefine(
        mainNode,
        "ttbar_triggerEffSF_NOSYS",
        []() { return 1.0f; },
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
        mainNode, prefix + "c_vs_b_NOSYS", CommonVariables::gn2CvsB,
        {prefix + "pb_NOSYS", prefix + "pc_NOSYS"});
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

  // Keep the two W scores jointly available.  The fit parent stores the
  // per-W inputs and these event-level quantities together with SV mass, so
  // Postprocess can test max-D1c, exactly-one-charm and ordered categories
  // without combining statistically independent marginal projections.
  const std::vector<std::string> wCharmInputs = {
      "probe_W1_HyPER_GN2_c_vs_light_NOSYS",
      "probe_W1_HyPER_GN2_probability_status_NOSYS",
      "probe_W2_HyPER_GN2_c_vs_light_NOSYS",
      "probe_W2_HyPER_GN2_probability_status_NOSYS"};
  // Keep these as explicit definitions.  Apart from being easier to audit,
  // this avoids hiding the RDataFrame callable type behind a function-pointer
  // container in the FastFrames template machinery.
  mainNode = m_Calibrator->systematicDefine(
      mainNode, "probe_W_P_ll_NOSYS", CommonVariables::wProbePll, wCharmInputs);
  mainNode = m_Calibrator->systematicDefine(
      mainNode, "probe_W_P_lc_NOSYS", CommonVariables::wProbePlc, wCharmInputs);
  mainNode = m_Calibrator->systematicDefine(
      mainNode, "probe_W_P_cl_NOSYS", CommonVariables::wProbePcl, wCharmInputs);
  mainNode = m_Calibrator->systematicDefine(
      mainNode, "probe_W_P_cc_NOSYS", CommonVariables::wProbePcc, wCharmInputs);
  mainNode = m_Calibrator->systematicDefine(
      mainNode, "probe_W_exact1c_NOSYS", CommonVariables::wProbeExact1c, wCharmInputs);
  mainNode = m_Calibrator->systematicDefine(
      mainNode, "probe_W_exact1c_vs_ll_NOSYS",
      CommonVariables::wProbeExact1cVsLl, wCharmInputs);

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

  } else {
    for (const std::string& name : {"jet1_Flavour_NOSYS", "jet2_Flavour_NOSYS",
                                    "jet3_Flavour_NOSYS", "jet4_Flavour_NOSYS",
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

  LOG(INFO) << "Adding variable: jet_W_HyPER_ordered_fit_flavour_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(
      mainNode, "jet_W_HyPER_ordered_fit_flavour_NOSYS",
      CommonVariables::orderedFitFlavourPairCategory,
      {"jet_W1_HyPER_Flavour_NOSYS", "jet_W2_HyPER_Flavour_NOSYS"});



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

  const auto addRoleEnergy = [&](const std::string& role,
                                 const std::string& indexColumn) {
    mainNode = m_Calibrator->systematicDefine(
        mainNode, "jet_" + role + "_HyPER_energy_GeV_NOSYS",
        CommonVariables::fourVectorEnergyFromIndex,
        {"jet_TLV_NOSYS", indexColumn});
  };
  addRoleEnergy("bHad", "bHad_indexHyPER_NOSYS");
  addRoleEnergy("W1", "W1_indexHyPER_NOSYS");
  addRoleEnergy("W2", "W2_indexHyPER_NOSYS");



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

  // Pre-tag top-b coordinates use exactly the same exclusive physical ranks as W1/W2.
  // Keep the selected legacy parents unchanged; downstream chooses nested WPs.
  for (const std::string probe : {"bLep", "bHad"}) {
    LOG(INFO) << "Adding pre-tag variable: jet_" << probe << "_HyPER_PCBT_rank_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(
        mainNode, "jet_" + probe + "_HyPER_PCBT_rank_NOSYS",
        CommonVariables::variableFromIndexStoredInColumn<double,int>(-1.0, 1.0),
        {"jet_GN2v01_Continuous_quantile_double_NOSYS", probe + "_indexHyPER_NOSYS"});
  }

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

  LOG(INFO) << "Adding variable: jet_W1_HyPER_PCBT_rank_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(
      mainNode, "jet_W1_HyPER_PCBT_rank_NOSYS",
      CommonVariables::variableFromIndexStoredInColumn<double,int>(-1.0, 1.0),
      {"jet_GN2v01_Continuous_quantile_double_NOSYS", "W1_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: jet_W2_HyPER_PCBT_rank_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(
      mainNode, "jet_W2_HyPER_PCBT_rank_NOSYS",
      CommonVariables::variableFromIndexStoredInColumn<double,int>(-1.0, 1.0),
      {"jet_GN2v01_Continuous_quantile_double_NOSYS", "W2_indexHyPER_NOSYS"});

  mainNode = m_Calibrator->systematicDefine(
      mainNode, "pass_C65_C100_Wprobe_NOSYS",
      [](double w1Rank, double w2Rank) {
        return (w1Rank == 6.0 && w2Rank == 1.0)
            || (w1Rank == 1.0 && w2Rank == 6.0);
      },
      {"jet_W1_HyPER_PCBT_rank_NOSYS", "jet_W2_HyPER_PCBT_rank_NOSYS"});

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

  mainNode = m_Calibrator->systematicDefine(
      mainNode, "wprobe_c65_raw_gn2_state_NOSYS",
      CommonVariables::wProbeC65RawGN2State,
      {"jet_W1_HyPER_PCBT_rank_NOSYS", "jet_W2_HyPER_PCBT_rank_NOSYS",
       "probe_W1_HyPER_GN2_NOSYS", "probe_W2_HyPER_GN2_NOSYS"});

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

  LOG(INFO) << "Adding variable: ljets_SV_Mass_average_HyPER_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode, "jet_W1_HyPER_SV_mass_NOSYS",
      CommonVariables::svMassFromIndexStoredInColumn{}, {jet_SVMass, "W1_indexHyPER_NOSYS"});
  mainNode = m_Calibrator->systematicDefine(mainNode, "jet_W2_HyPER_SV_mass_NOSYS",
      CommonVariables::svMassFromIndexStoredInColumn{}, {jet_SVMass, "W2_indexHyPER_NOSYS"});
  mainNode = m_Calibrator->systematicDefine(mainNode, "W_HyPER_mjj_NOSYS",
      CommonVariables::wPairMassFromIndices, {"jet_TLV_NOSYS", "W1_indexHyPER_NOSYS", "W2_indexHyPER_NOSYS"});
  mainNode = m_Calibrator->systematicDefine(mainNode, "W_HyPER_abs_mjj_minus_mW_NOSYS",
      CommonVariables::wMassDistance, {"W_HyPER_mjj_NOSYS"});
  mainNode = m_Calibrator->systematicDefine(mainNode, "TopHad_HyPER_mbjj_NOSYS",
      CommonVariables::hadronicTopMassFromIndices,
      {"jet_TLV_NOSYS", "bHad_indexHyPER_NOSYS", "W1_indexHyPER_NOSYS", "W2_indexHyPER_NOSYS"});
  mainNode = m_Calibrator->systematicDefine(mainNode,
      "TopHad_HyPER_role_swap_delta_chi2_NOSYS",
      CommonVariables::hadronicTopRoleSwapDeltaChi2,
      {"jet_TLV_NOSYS", "bHad_indexHyPER_NOSYS",
       "W1_indexHyPER_NOSYS", "W2_indexHyPER_NOSYS"});
  mainNode = m_Calibrator->systematicDefine(mainNode, "TopHad_HyPER_abs_mbjj_minus_mt_NOSYS",
      CommonVariables::topMassDistance, {"TopHad_HyPER_mbjj_NOSYS"});
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "ljets_SV_Mass_average_HyPER_NOSYS",
                                         MuonVariables::averageLightJetsSVMass,
                                         {jet_SVMass,"W1_indexHyPER_NOSYS","W2_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: W_HyPER_sv_state_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "W_HyPER_sv_state_NOSYS",
                                         MuonVariables::lightJetsSVState,
                                         {jet_SVMass,"W1_indexHyPER_NOSYS","W2_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: jet_bLep_HyPER_m_lb_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_bLep_HyPER_m_lb_NOSYS",
                                         CommonVariables::invariantMassLeptonProbeFromIndex,
                                         {"jet_TLV_NOSYS","mu_TLV_NOSYS","el_TLV_NOSYS","pass_mujets_NOSYS","pass_ejets_NOSYS","bLep_indexHyPER_NOSYS"});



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

  const bool isSherpaTtbar = id.dsid() == 700809 || id.dsid() == 700810;
  const bool hasTopPairTruthContract = isTtbarSL || id.dsid() == 601230 || isSherpaTtbar;
  const std::array<std::string, 6> topPairMatchIndexColumns = {{
      "jet_dRmatched_to_Ttbar_MC_b_afterFSR_from_t",
      "jet_dRmatched_to_Ttbar_MC_Wdecay1_afterFSR_from_t",
      "jet_dRmatched_to_Ttbar_MC_Wdecay2_afterFSR_from_t",
      "jet_dRmatched_to_Ttbar_MC_bbar_afterFSR_from_tbar",
      "jet_dRmatched_to_Ttbar_MC_Wdecay1_afterFSR_from_tbar",
      "jet_dRmatched_to_Ttbar_MC_Wdecay2_afterFSR_from_tbar"}};
  const std::array<std::string, 6> topPairMatchCountColumns = {{
      "n_jet_matched_to_Ttbar_MC_b_afterFSR_from_t",
      "n_jet_matched_to_Ttbar_MC_Wdecay1_afterFSR_from_t",
      "n_jet_matched_to_Ttbar_MC_Wdecay2_afterFSR_from_t",
      "n_jet_matched_to_Ttbar_MC_bbar_afterFSR_from_tbar",
      "n_jet_matched_to_Ttbar_MC_Wdecay1_afterFSR_from_tbar",
      "n_jet_matched_to_Ttbar_MC_Wdecay2_afterFSR_from_tbar"}};
  const std::array<std::string, 8> topPairTruthKinematicColumns = {{
      "Ttbar_MC_b_afterFSR_from_t_pt",
      "Ttbar_MC_b_afterFSR_from_t_eta",
      "Ttbar_MC_bbar_afterFSR_from_tbar_pt",
      "Ttbar_MC_bbar_afterFSR_from_tbar_eta",
      "Ttbar_MC_Wdecay1_afterFSR_from_t_pdgId",
      "Ttbar_MC_Wdecay2_afterFSR_from_t_pdgId",
      "Ttbar_MC_Wdecay1_afterFSR_from_tbar_pdgId",
      "Ttbar_MC_Wdecay2_afterFSR_from_tbar_pdgId"}};
  const bool hasAnyTopPairTruthKinematicsInput = std::any_of(
      topPairTruthKinematicColumns.begin(), topPairTruthKinematicColumns.end(), hasColumn);
  const bool hasCompleteTopPairTruthKinematicsInput = std::all_of(
      topPairTruthKinematicColumns.begin(), topPairTruthKinematicColumns.end(), hasColumn);
  if (!isData && hasTopPairTruthContract && hasAnyTopPairTruthKinematicsInput
      && !hasCompleteTopPairTruthKinematicsInput) {
    std::string missing;
    for (const auto& name : topPairTruthKinematicColumns) {
      if (!hasColumn(name)) missing += " " + name;
    }
    throw std::runtime_error(
        "Partial top-pair truth-kinematics schema for DSID "
        + std::to_string(id.dsid()) + "; missing:" + missing);
  }
  const bool hasVectorTruthMatchingInput = hasColumn("event_jet_truth_idx");
  const bool hasVectorTruthCandidatesInput = hasColumn("event_jet_truth_candidates");
  if (!isData && hasTopPairTruthContract
      && hasVectorTruthMatchingInput != hasVectorTruthCandidatesInput) {
    throw std::runtime_error(
        "Incomplete vector top-parton truth schema for DSID "
        + std::to_string(id.dsid())
        + ": event_jet_truth_idx and event_jet_truth_candidates must be provided together");
  }
  const bool hasAnyTopPairMatchInput = std::any_of(
      topPairMatchIndexColumns.begin(), topPairMatchIndexColumns.end(), hasColumn)
      || std::any_of(topPairMatchCountColumns.begin(), topPairMatchCountColumns.end(), hasColumn);
  // These six-role branches identify top-pair decay roles. Other samples,
  // including single-top files with a different candidate schema, keep origin
  // unknown rather than being forced into the top-pair role contract.
  const bool hasTopPairScalarTruthMatchingInput = !hasVectorTruthMatchingInput
      && std::all_of(topPairMatchIndexColumns.begin(), topPairMatchIndexColumns.end(), hasColumn)
      && std::all_of(topPairMatchCountColumns.begin(), topPairMatchCountColumns.end(), hasColumn);
  if (!isData && hasTopPairTruthContract && !hasVectorTruthMatchingInput
      && hasAnyTopPairMatchInput
      && !hasTopPairScalarTruthMatchingInput) {
    std::string missing;
    for (const auto& name : topPairMatchIndexColumns) {
      if (!hasColumn(name)) missing += " " + name;
    }
    for (const auto& name : topPairMatchCountColumns) {
      if (!hasColumn(name)) missing += " " + name;
    }
    throw std::runtime_error(
        "Partial top-pair parton truth-match schema for DSID "
        + std::to_string(id.dsid()) + "; missing:" + missing);
  }
  if (!isData && isSherpaTtbar && !hasVectorTruthMatchingInput
      && !hasTopPairScalarTruthMatchingInput) {
    throw std::runtime_error(
        "Sherpa ttbar DSID " + std::to_string(id.dsid())
        + " requires event_jet_truth_idx or the complete six-role match-index/count schema");
  }

  std::string truthMatchIndexColumn = "event_jet_truth_idx";
  if (!isData && hasTopPairScalarTruthMatchingInput && !hasColumn("jet_pt_NOSYS")) {
    throw std::runtime_error(
        "Top-pair scalar truth-match indices require jet_pt_NOSYS for range validation");
  }
  if (!isData && hasTopPairScalarTruthMatchingInput) {
    std::vector<std::string> topPairMatchInputs = {"jet_pt_NOSYS"};
    for (std::size_t role = 0; role < topPairMatchIndexColumns.size(); ++role) {
      topPairMatchInputs.push_back(topPairMatchIndexColumns[role]);
      topPairMatchInputs.push_back(topPairMatchCountColumns[role]);
    }
    auto topPairTruthIndices = [](
        const std::vector<float>& recoJetPt,
        int bIndex, int bCount, int w1Index, int w1Count, int w2Index, int w2Count,
        int bbarIndex, int bbarCount, int w1barIndex, int w1barCount,
        int w2barIndex, int w2barCount) {
      return CommonVariables::topPairPartonTruthIndices(
          recoJetPt,
          std::vector<int>{bIndex, w1Index, w2Index, bbarIndex, w1barIndex, w2barIndex},
          std::vector<int>{bCount, w1Count, w2Count, bbarCount, w1barCount, w2barCount});
    };
    mainNode = m_Calibrator->systematicDefine(
        mainNode, "top_pair_parton_truth_indices_NOSYS", topPairTruthIndices,
        topPairMatchInputs);
    truthMatchIndexColumn = "top_pair_parton_truth_indices_NOSYS";
  }

  const bool hasTruthMatchingInput = !isData && hasTopPairTruthContract
      && (hasVectorTruthMatchingInput || hasTopPairScalarTruthMatchingInput);
  if (hasTruthMatchingInput) {
    if (hasTopPairScalarTruthMatchingInput) {
      auto topPairMatchCounts = [](int bCount, int w1Count, int w2Count,
                                  int bbarCount, int w1barCount, int w2barCount) {
        return CommonVariables::topPairPartonTruthCounts(
            bCount, w1Count, w2Count, bbarCount, w1barCount, w2barCount);
      };
      mainNode = m_Calibrator->systematicDefine(
          mainNode, "parton_truth_match_counts_NOSYS", topPairMatchCounts,
          {topPairMatchCountColumns[0], topPairMatchCountColumns[1],
           topPairMatchCountColumns[2], topPairMatchCountColumns[3],
           topPairMatchCountColumns[4], topPairMatchCountColumns[5]});
    } else {
      auto truthUnavailableSchema3 = [](
          const std::vector<int>& indices,
          const std::vector<int>& candidates) {
        return CommonVariables::hasThreeSlotTruthUnavailablePlaceholder(indices, candidates)
            ? 1 : 0;
      };
      mainNode = m_Calibrator->systematicDefine(
          mainNode, "wquality_truth_unavailable_schema3_NOSYS",
          truthUnavailableSchema3,
          {truthMatchIndexColumn, "event_jet_truth_candidates"});
      auto vectorTruthMatchCounts = [](const std::vector<int>& indices,
                                       const std::vector<int>& candidates,
                                       const std::vector<float>& recoJetPt) {
        return CommonVariables::partonMatchCountsFromIndices(
            indices, candidates, recoJetPt);
      };
      mainNode = m_Calibrator->systematicDefine(
          mainNode, "parton_truth_match_counts_NOSYS",
          vectorTruthMatchCounts,
          {truthMatchIndexColumn, "event_jet_truth_candidates", "jet_pt_NOSYS"});
    }
    auto copyPartonIndices = [](const std::vector<int>& indices) { return indices; };
    mainNode = m_Calibrator->systematicDefine(
        mainNode, "parton_truth_origin_indices_NOSYS", copyPartonIndices,
        {truthMatchIndexColumn});
    if (hasTopPairScalarTruthMatchingInput) {
      mainNode = m_Calibrator->systematicDefine(
          mainNode, "wquality_truth_unavailable_schema3_NOSYS", []() { return 0; }, {});
    }
    auto hadronicSide = [](const std::vector<int>& matchCounts) {
      return CommonVariables::hadronicTopSideFromMatchCounts(matchCounts);
    };
    mainNode = m_Calibrator->systematicDefine(
        mainNode, "parton_hadronic_top_side_NOSYS", hadronicSide,
        {"parton_truth_match_counts_NOSYS"});
    auto roleIndices = [](const std::vector<int>& partonIndices,
                          const std::vector<int>& matchCounts) {
      return CommonVariables::hadronicTopOriginRoleIndices(partonIndices, matchCounts);
    };
    mainNode = m_Calibrator->systematicDefine(
        mainNode, "parton_w_origin_role_indices_NOSYS", roleIndices,
        {truthMatchIndexColumn, "parton_truth_match_counts_NOSYS"});
    const auto defineOriginRole = [&](const std::string& name, int role) {
      mainNode = m_Calibrator->systematicDefine(
          mainNode, name,
          [role](const std::vector<int>& indices) {
            if (role < 0 || static_cast<std::size_t>(role) >= indices.size()) return -1;
            return indices[static_cast<std::size_t>(role)];
          },
          {"parton_w_origin_role_indices_NOSYS"});
    };
    defineOriginRole("parton_truth_down_index_NOSYS", 0);
    defineOriginRole("parton_truth_up_index_NOSYS", 1);
    defineOriginRole("parton_truth_had_b_index_NOSYS", 2);
    defineOriginRole("parton_truth_lep_b_index_NOSYS", 3);
  } else {
    mainNode = m_Calibrator->systematicDefine(
        mainNode, "parton_truth_origin_indices_NOSYS",
        []() { return std::vector<int>(6, -1); }, {});
    mainNode = m_Calibrator->systematicDefine(
        mainNode, "parton_truth_match_counts_NOSYS",
        []() { return std::vector<int>(6, 0); }, {});
    defineMissingInt("parton_truth_down_index_NOSYS");
    defineMissingInt("parton_truth_up_index_NOSYS");
    defineMissingInt("parton_truth_had_b_index_NOSYS");
    defineMissingInt("parton_truth_lep_b_index_NOSYS");
    defineMissingInt("parton_hadronic_top_side_NOSYS");
    mainNode = m_Calibrator->systematicDefine(
        mainNode, "wquality_truth_unavailable_schema3_NOSYS", []() { return 0; }, {});
  }

  // The MCMC ntuples retain the after-FSR truth b kinematics and W daughter
  // PDG IDs.  Define the direct truth leptonic-b coordinates only when the
  // complete schema is present; a partial schema is rejected above.  The
  // truth pT input is in MeV and the analysis output is in GeV.
  if (!isData && hasCompleteTopPairTruthKinematicsInput) {
    mainNode = m_Calibrator->systematicDefine(
        mainNode, "parton_truth_lep_b_side_NOSYS",
        CommonVariables::leptonicTopSideFromWDecayPdgIds,
        {topPairTruthKinematicColumns[4], topPairTruthKinematicColumns[5],
         topPairTruthKinematicColumns[6], topPairTruthKinematicColumns[7]});
    if (hasTruthMatchingInput) {
      mainNode = m_Calibrator->systematicDefine(
          mainNode, "parton_truth_lep_b_match_index_NOSYS",
          CommonVariables::leptonicTopBMatchedJetIndex,
          {"parton_truth_lep_b_side_NOSYS", "parton_truth_origin_indices_NOSYS",
           "parton_truth_match_counts_NOSYS"});
    }
    mainNode = m_Calibrator->systematicDefine(
        mainNode, "parton_truth_lep_b_kinematics_valid_NOSYS",
        [](int side, float topPt, float topEta, float antitopPt, float antitopEta) {
          if (side != 0 && side != 1) return false;
          const float pt = side == 0 ? topPt : antitopPt;
          const float eta = side == 0 ? topEta : antitopEta;
          return std::isfinite(pt) && pt > 0.0f && std::isfinite(eta);
        },
        {"parton_truth_lep_b_side_NOSYS", topPairTruthKinematicColumns[0],
         topPairTruthKinematicColumns[1], topPairTruthKinematicColumns[2],
         topPairTruthKinematicColumns[3]});
    mainNode = m_Calibrator->systematicDefine(
        mainNode, "parton_truth_lep_b_pt_NOSYS",
        [](int side, float topPt, float antitopPt) {
          if (side != 0 && side != 1) return -1.0f;
          const float pt = side == 0 ? topPt : antitopPt;
          if (!std::isfinite(pt) || pt <= 0.0f) return -1.0f;
          return pt / 1000.0f;
        },
        {"parton_truth_lep_b_side_NOSYS", topPairTruthKinematicColumns[0],
         topPairTruthKinematicColumns[2]});
    mainNode = m_Calibrator->systematicDefine(
        mainNode, "parton_truth_lep_b_eta_NOSYS",
        [](int side, float topEta, float antitopEta) {
          if (side != 0 && side != 1) return -999.0f;
          const float eta = side == 0 ? topEta : antitopEta;
          if (!std::isfinite(eta)) return -999.0f;
          return eta;
        },
        {"parton_truth_lep_b_side_NOSYS", topPairTruthKinematicColumns[1],
         topPairTruthKinematicColumns[3]});
  }

  // This is the reconstructed pT of the uniquely truth-matched leptonic-top b
  // jet, kept as a separate coordinate from the direct after-FSR truth pT.
  // Reco jet pT is stored in MeV; convert to GeV as for calibration pT bins.
  mainNode = m_Calibrator->systematicDefine(
      mainNode, "parton_truth_lep_b_matched_jet_pt_NOSYS",
      [](const std::vector<float>& recoJetPt, int lepBIndex) {
        if (lepBIndex < 0) return -1.0f;
        if (static_cast<std::size_t>(lepBIndex) >= recoJetPt.size()) {
          throw std::runtime_error(
              "Uniquely matched leptonic-top b index is outside jet_pt_NOSYS: index="
              + std::to_string(lepBIndex) + " jets="
              + std::to_string(recoJetPt.size()));
        }
        return recoJetPt[static_cast<std::size_t>(lepBIndex)] / 1000.0f;
      },
      {"jet_pt_NOSYS", "parton_truth_lep_b_index_NOSYS"});

  mainNode = m_Calibrator->systematicDefine(
      mainNode, "wprobe_top_side_match_state_NOSYS",
      [hasTruthMatchingInput](const std::vector<int>& matchCounts) {
        return hasTruthMatchingInput
            ? CommonVariables::wProbeTopSideMatchState(matchCounts)
            : -1;
      },
      {"parton_truth_match_counts_NOSYS"});

  mainNode = m_Calibrator->systematicDefine(
      mainNode, "top_reconstruction_mechanism_NOSYS",
      CommonVariables::topReconstructionMechanism,
      {"bHad_indexHyPER_NOSYS", "W1_indexHyPER_NOSYS", "W2_indexHyPER_NOSYS",
       "parton_truth_down_index_NOSYS", "parton_truth_up_index_NOSYS",
       "parton_truth_had_b_index_NOSYS", "parton_truth_lep_b_index_NOSYS",
       "jet_pt_NOSYS"});

  mainNode = m_Calibrator->systematicDefine(
      mainNode, "jet_bLep_top_origin_NOSYS",
      [hasTruthMatchingInput](int bLepIndex,
                              const std::vector<int>& partonIndices,
                              const std::vector<int>& matchCounts,
                              int bLepTruthFlavour,
                              const std::vector<float>& recoJetPt) {
        return CommonVariables::bLepTopOrigin(
            bLepIndex, partonIndices, matchCounts, bLepTruthFlavour,
            static_cast<int>(recoJetPt.size()), hasTruthMatchingInput);
      },
      {"bLep_indexHyPER_NOSYS", "parton_truth_origin_indices_NOSYS",
       "parton_truth_match_counts_NOSYS", "jet_bLep_HyPER_Flavour_NOSYS",
       "jet_pt_NOSYS"});

  mainNode = m_Calibrator->systematicDefine(
      mainNode, "jet_bLep_top_origin_reason_NOSYS",
      [hasTruthMatchingInput](int bLepIndex,
                              const std::vector<int>& partonIndices,
                              const std::vector<int>& matchCounts,
                              int bLepTruthFlavour,
                              const std::vector<float>& recoJetPt) {
        return CommonVariables::bLepTopOriginReason(
            bLepIndex, partonIndices, matchCounts, bLepTruthFlavour,
            static_cast<int>(recoJetPt.size()), hasTruthMatchingInput);
      },
      {"bLep_indexHyPER_NOSYS", "parton_truth_origin_indices_NOSYS",
       "parton_truth_match_counts_NOSYS", "jet_bLep_HyPER_Flavour_NOSYS",
       "jet_pt_NOSYS"});

  LOG(INFO) << "Adding exact W-origin diagnostic variables\n";
  if (hasTruthMatchingInput) {
    mainNode = m_Calibrator->systematicDefine(
        mainNode, "wprobe_nonunique_truth_match_NOSYS",
        CommonVariables::hasNonUniquePartonMatch,
        {"parton_truth_match_counts_NOSYS"});
  } else {
    defineMissingBool("wprobe_nonunique_truth_match_NOSYS");
  }

  auto ambiguityReason = [isData, hasTruthMatchingInput](
      int w1, int w2, int down, int up, int hadB, int lepB,
      int w1Flavour, int w2Flavour,
      bool nonUniqueRecoMatch, int hadronicTopSide) {
    return CommonVariables::wProbeAmbiguityReason(
        w1, w2, down, up, hadB, lepB, w1Flavour, w2Flavour,
        nonUniqueRecoMatch,
        hadronicTopSide, hasTruthMatchingInput,
        hasTruthMatchingInput, isData);
  };
  mainNode = m_Calibrator->systematicDefine(
      mainNode, "wprobe_ambiguity_reason_NOSYS", ambiguityReason,
      {"W1_indexHyPER_NOSYS", "W2_indexHyPER_NOSYS", "parton_truth_down_index_NOSYS",
       "parton_truth_up_index_NOSYS", "parton_truth_had_b_index_NOSYS",
       "parton_truth_lep_b_index_NOSYS", "jet_W1_HyPER_Flavour_NOSYS",
       "jet_W2_HyPER_Flavour_NOSYS", "wprobe_nonunique_truth_match_NOSYS",
       "parton_hadronic_top_side_NOSYS"});
  auto wDaughterMatchCount = [hasTruthMatchingInput](
      int w1, int w2, int down, int up) {
    return hasTruthMatchingInput
        ? CommonVariables::wDaughterMatchCountAllowMissing(w1, w2, down, up)
        : CommonVariables::wDaughterMatchCount(w1, w2, down, up);
  };
  mainNode = m_Calibrator->systematicDefine(
      mainNode, "wprobe_W_daughter_match_count_NOSYS",
      wDaughterMatchCount,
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
      [hasTruthMatchingInput](int w1, int w2, int down, int up, int hadB, int lepB,
                              int f1, int f2){
        if (!hasTruthMatchingInput) return false;
        return CommonVariables::wPairContainsAdditionalFlavour(
            w1, w2, down, up, hadB, lepB, f1, f2, 5);
      },
      {"W1_indexHyPER_NOSYS", "W2_indexHyPER_NOSYS", "parton_truth_down_index_NOSYS",
       "parton_truth_up_index_NOSYS", "parton_truth_had_b_index_NOSYS",
       "parton_truth_lep_b_index_NOSYS", "jet_W1_HyPER_Flavour_NOSYS",
       "jet_W2_HyPER_Flavour_NOSYS"});
  mainNode = m_Calibrator->systematicDefine(
      mainNode, "wprobe_additional_c_in_W_NOSYS",
      [hasTruthMatchingInput](int w1, int w2, int down, int up, int hadB, int lepB,
                              int f1, int f2){
        if (!hasTruthMatchingInput) return false;
        return CommonVariables::wPairContainsAdditionalFlavour(
            w1, w2, down, up, hadB, lepB, f1, f2, 4);
      },
      {"W1_indexHyPER_NOSYS", "W2_indexHyPER_NOSYS", "parton_truth_down_index_NOSYS",
       "parton_truth_up_index_NOSYS", "parton_truth_had_b_index_NOSYS",
       "parton_truth_lep_b_index_NOSYS", "jet_W1_HyPER_Flavour_NOSYS",
       "jet_W2_HyPER_Flavour_NOSYS"});
  mainNode = m_Calibrator->systematicDefine(
      mainNode, "wprobe_primary_origin_NOSYS",
      [hasTruthMatchingInput](int w1, int w2, int down, int up,
                                    int hadB, int lepB, int f1, int f2,
                                    int reason) {
        return CommonVariables::wPairPrimaryOrigin(
            w1, w2, down, up, hadB, lepB, f1, f2, reason,
            hasTruthMatchingInput);
      },
      {"W1_indexHyPER_NOSYS", "W2_indexHyPER_NOSYS", "parton_truth_down_index_NOSYS",
       "parton_truth_up_index_NOSYS", "parton_truth_had_b_index_NOSYS",
       "parton_truth_lep_b_index_NOSYS", "jet_W1_HyPER_Flavour_NOSYS",
       "jet_W2_HyPER_Flavour_NOSYS", "wprobe_ambiguity_reason_NOSYS"});
                                
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////// Define the common selection cuts ////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

  LOG(INFO) << "Adding variable: Common_pass_met_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Common_pass_met_NOSYS",
                                         CommonCuts::met,
                                         {"met_met_NOSYS"});
  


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

  // Compact signal-only truth-transfer source fields. These columns use the
  // same object and selection definitions already consumed by the calibration
  // parents above; downstream code only bins and aggregates them.
  mainNode = mainNode.Define(
      "jet_is_good_fiducial_NOSYS",
      CommonVariables::goodJetFiducialMask,
      {"jet_pt_NOSYS", "jet_eta", "jet_select_baselineJvt_NOSYS"});
  mainNode = mainNode.Define(
      "pass_ttbar_fiducial_NOSYS",
      [](const std::vector<int>& goodJets, bool isMC) {
        return isMC && std::any_of(goodJets.begin(), goodJets.end(),
                                   [](int good) { return good != 0; });
      },
      {"jet_is_good_fiducial_NOSYS", "Common_isMC_NOSYS"});
  mainNode = mainNode.Define(
      "pass_ttbar_calibration_NOSYS",
      [](bool basic, bool mt, bool met, bool pt, bool hyper,
         bool bLepTag, bool bHadTag, bool isMC) {
        return basic && mt && met && pt && hyper && bLepTag && bHadTag && isMC;
      },
      {"Muon_pass_basic_NOSYS", "Muon_pass_transverseMass_NOSYS",
       "Common_pass_met_NOSYS", "Muon_pass_pt_NOSYS",
       "Common_pass_hyper_NOSYS", "Muon_pass_bleptag85_HyPER_NOSYS",
       "Muon_pass_bhadtag77_HyPER_NOSYS", "Common_isMC_NOSYS"});
  mainNode = mainNode.Define(
      "Muon_pass_relaxed_highmult_basic_NOSYS",
      MuonSelection::basicRelaxedHighMult,
      {"pass_mujets_NOSYS", "nMuons_tight_NOSYS", "nJets_good_NOSYS",
       "Muon_pass_triggers_NOSYS", "globalTriggerMatch_bool_NOSYS"});
  mainNode = mainNode.Define(
      "pass_ttbar_relaxed_highmult_NOSYS",
      [](bool basic, bool mt, bool met, bool pt, bool hyper,
         bool bLepTag, bool bHadTag, bool isMC) {
        return basic && mt && met && pt && hyper && bLepTag && bHadTag && isMC;
      },
      {"Muon_pass_relaxed_highmult_basic_NOSYS",
       "Muon_pass_transverseMass_NOSYS", "Common_pass_met_NOSYS",
       "Muon_pass_pt_NOSYS", "Common_pass_hyper_NOSYS",
       "Muon_pass_bleptag85_HyPER_NOSYS", "Muon_pass_bhadtag77_HyPER_NOSYS",
       "Common_isMC_NOSYS"});
  const auto probeFlags = [](std::size_t nJets, bool selected, int first, int second) {
    std::vector<int> flags(nJets, 0);
    if (!selected) return flags;
    for (const int index : {first, second}) {
      if (index >= 0 && static_cast<std::size_t>(index) < nJets) {
        flags[static_cast<std::size_t>(index)] = 1;
      }
    }
    return flags;
  };
  mainNode = mainNode.Define(
      "jet_is_selected_W_probe_NOSYS",
      [probeFlags](const std::vector<float>& pt, bool selected, int w1, int w2) {
        return probeFlags(pt.size(), selected, w1, w2);
      },
      {"jet_pt_NOSYS", "pass_ttbar_calibration_NOSYS",
       "W1_indexHyPER_NOSYS", "W2_indexHyPER_NOSYS"});
  mainNode = mainNode.Define(
      "jet_is_relaxed_W_probe_NOSYS",
      [probeFlags](const std::vector<float>& pt, bool selected, int w1, int w2) {
        return probeFlags(pt.size(), selected, w1, w2);
      },
      {"jet_pt_NOSYS", "pass_ttbar_relaxed_highmult_NOSYS",
       "W1_indexHyPER_NOSYS", "W2_indexHyPER_NOSYS"});
  mainNode = mainNode.Define(
      "jet_hyper_role_mask_NOSYS",
      [](const std::vector<float>& pt, int bLep, int bHad, int w1, int w2) {
        std::vector<int> masks(pt.size(), 0);
        const std::array<int, 4> indices = {{bLep, bHad, w1, w2}};
        for (std::size_t role = 0; role < indices.size(); ++role) {
          const int index = indices[role];
          if (index >= 0 && static_cast<std::size_t>(index) < pt.size()) {
            masks[static_cast<std::size_t>(index)] |= (1 << role);
          }
        }
        return masks;
      },
      {"jet_pt_NOSYS", "bLep_indexHyPER_NOSYS", "bHad_indexHyPER_NOSYS",
       "W1_indexHyPER_NOSYS", "W2_indexHyPER_NOSYS"});
  mainNode = mainNode.Define(
      "jet_is_HyPER_assigned_NOSYS",
      [](const std::vector<int>& masks) {
        std::vector<int> assigned;
        assigned.reserve(masks.size());
        for (const int mask : masks) assigned.push_back(mask != 0);
        return assigned;
      },
      {"jet_hyper_role_mask_NOSYS"});
  mainNode = mainNode.Define(
      "jet_top_role_mask_NOSYS",
      [](const std::vector<int>& indices, const std::vector<float>& pt) {
        return CommonVariables::jetTopRoleMask(indices, pt.size());
      },
      {"parton_truth_origin_indices_NOSYS", "jet_pt_NOSYS"});
  mainNode = mainNode.Define(
      "jet_top_assoc_status_NOSYS",
      [](const std::vector<int>& indices, const std::vector<int>& counts,
         const std::vector<float>& pt, int unavailable) {
        if (unavailable) return std::vector<int>(pt.size(), -1);
        return CommonVariables::jetTopAssociationStatus(indices, counts, pt.size());
      },
      {"parton_truth_origin_indices_NOSYS", "parton_truth_match_counts_NOSYS",
       "jet_pt_NOSYS", "wquality_truth_unavailable_schema3_NOSYS"});
  if (isMC && hasColumn("jet_TruthFlavour")) {
    mainNode = mainNode.Define(
        "jet_truth_flavour_NOSYS",
        [](const std::vector<int>& flavours) { return flavours; },
        {jetTruthFlavour});
  } else {
    mainNode = mainNode.Define(
        "jet_truth_flavour_NOSYS",
        [](const std::vector<float>& pt) { return std::vector<int>(pt.size(), -1); },
        {"jet_pt_NOSYS"});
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
