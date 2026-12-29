#include "Calibrator/WcSoftMuonCalibrationFrame.h"
#include "FastFrames/DefineHelpers.h"
#include "FastFrames/UniqueSampleID.h"
#include "Calibrator/Variables.h"

#include "TFile.h"
#include "TLeaf.h"
#include "TTree.h"

#include <algorithm>
#include <cmath>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

// Tight lepton of the event's channel (0 electron, 1 muon; -1: neither). pT in GeV.
struct WcLepton {
  int channel = -1;
  double pt = 0., eta = 0., phi = 0., charge = 0.;
};

WcLepton tightLepton(char passMuJets, char passEJets,
                     const std::vector<float>& elPt, const std::vector<float>& elEta, const std::vector<float>& elPhi,
                     const std::vector<float>& elCharge, const std::vector<char>& elTight,
                     const std::vector<float>& muPt, const std::vector<float>& muEta, const std::vector<float>& muPhi,
                     const std::vector<float>& muCharge, const std::vector<char>& muTight) {
  if (!passMuJets && !passEJets) return {};
  if (passMuJets && passEJets) throw std::runtime_error("W+c event passes both pass_mujets and pass_ejets");
  const bool muon = passMuJets;
  const std::vector<char>& tight = muon ? muTight : elTight;
  if (std::count_if(tight.begin(), tight.end(), [](char t) { return t != 0; }) != 1) {
    throw std::runtime_error(std::string("W+c ") + (muon ? "pass_mujets" : "pass_ejets")
                             + " event without exactly one tight lepton of that flavour");
  }
  const std::size_t i = std::find_if(tight.begin(), tight.end(), [](char t) { return t != 0; }) - tight.begin();
  return {muon ? 1 : 0, (muon ? muPt : elPt).at(i) / 1e3, (muon ? muEta : elEta).at(i), (muon ? muPhi : elPhi).at(i),
          (muon ? muCharge : elCharge).at(i)};
}

// Leading tight soft muon with pT > 6 GeV within dR < 0.4 of a jet; -1 without one.
int leadingSoftMuonInJet(const std::vector<float>& pt, const std::vector<char>& tight, const std::vector<float>& dR) {
  int leading = -1;
  for (std::size_t i = 0; i < pt.size(); ++i) {
    if (tight.at(i) && pt[i] > 6000.f && dR.at(i) < 0.4f && (leading < 0 || pt[i] > pt[leading])) {
      leading = static_cast<int>(i);
    }
  }
  return leading;
}

float atSoftMuon(const std::vector<float>& values, int index) { return index < 0 ? 0.f : values.at(index); }

using EventList = std::set<std::pair<unsigned int, unsigned long long>>;

// Events of the Z calibration selection (custom option wc_z_veto_file): ROOT file with the tree `events` and the
// branches runNumber/i and eventNumber/l.
std::shared_ptr<const EventList> readZVetoList(const std::string& path) {
  if (path.empty()) throw std::runtime_error("W+c data needs the custom option wc_z_veto_file (Z veto event list)");
  const std::unique_ptr<TFile> file(TFile::Open(path.c_str(), "READ"));
  if (!file || file->IsZombie()) throw std::runtime_error("Cannot open the W+c Z veto list " + path);
  TTree* tree = file->Get<TTree>("events");
  if (!tree) throw std::runtime_error("No tree `events` in the W+c Z veto list " + path);
  for (const auto& [branch, type] : {std::pair{"runNumber", "UInt_t"}, std::pair{"eventNumber", "ULong64_t"}}) {
    const TLeaf* leaf = tree->GetLeaf(branch);
    if (!leaf || std::string(leaf->GetTypeName()) != type) {
      throw std::runtime_error(std::string("W+c Z veto list ") + path + " needs the branch " + branch + " of type " + type);
    }
  }
  UInt_t run = 0;
  ULong64_t event = 0;
  tree->SetBranchAddress("runNumber", &run);
  tree->SetBranchAddress("eventNumber", &event);
  auto events = std::make_shared<EventList>();
  for (Long64_t i = 0; i < tree->GetEntries(); ++i) {
    if (tree->GetEntry(i) <= 0) throw std::runtime_error("Cannot read the W+c Z veto list " + path);
    events->emplace(run, event);
  }
  tree->ResetBranchAddresses();
  if (events->empty()) throw std::runtime_error("Empty W+c Z veto list " + path);
  return events;
}

}  // namespace

ROOT::RDF::RNode WcSoftMuonCalibrationFrame::defineVariables(ROOT::RDF::RNode mainNode,
                                              const std::shared_ptr<Sample>& /*sample*/,
                                              const UniqueSampleID& id) {

  LOG(INFO) << "You are running custom class: WcSoftMuonCalibrationFrame" << std::endl;

  const bool isMC = !id.isData();
  mainNode = mainNode.Define("Common_isMC_NOSYS", [isMC]() { return isMC; });

  mainNode = mainNode.Define("Wc_lepton_NOSYS", tightLepton,
      {"pass_mujets_NOSYS", "pass_ejets_NOSYS",
       "el_pt_NOSYS", "el_eta", "el_phi", "el_charge", "el_select_tight_NOSYS",
       "mu_pt_NOSYS", "mu_eta", "mu_phi", "mu_charge", "mu_select_tight_NOSYS"});
  mainNode = mainNode.Define("Wc_channel_NOSYS", [](const WcLepton& l) { return l.channel; }, {"Wc_lepton_NOSYS"});
  mainNode = mainNode.Define("Wc_lepton_pt_NOSYS", [](const WcLepton& l) { return l.pt; }, {"Wc_lepton_NOSYS"});

  mainNode = mainNode.Define("Wc_softmu_index_NOSYS", leadingSoftMuonInJet,
      {"softmu_pt_NOSYS", "softmu_select_softtight_NOSYS", "softmu_nearestJet_dR_NOSYS"});
  mainNode = mainNode.Define("Wc_softmu_pt_NOSYS",
      [](const std::vector<float>& pt, int i) { return atSoftMuon(pt, i) / 1e3; },
      {"softmu_pt_NOSYS", "Wc_softmu_index_NOSYS"});
  mainNode = mainNode.Define("Wc_probe_index_NOSYS",
      [](const std::vector<int>& jet, int i) { return i < 0 ? -1 : jet.at(i); },
      {"softmu_nearestJet_Index_NOSYS", "Wc_softmu_index_NOSYS"});

  // Lepton, missing momentum and lepton-soft-muon system (massless leptons), GeV.
  mainNode = mainNode.Define("Wc_sign_NOSYS",
      [](const WcLepton& l, const std::vector<float>& charge, int i) {
        return l.charge * atSoftMuon(charge, i) < 0. ? 1 : -1;
      },
      {"Wc_lepton_NOSYS", "softmu_charge", "Wc_softmu_index_NOSYS"});
  mainNode = mainNode.Define("Wc_MET_NOSYS", [](float met) { return met / 1000.f; }, {"met_met_NOSYS"});
  mainNode = mainNode.Define("Wc_mT_NOSYS",
      [](const WcLepton& l, float met, float metPhi) {
        return static_cast<float>(std::sqrt(2. * l.pt * met * (1. - std::cos(l.phi - metPhi))));
      },
      {"Wc_lepton_NOSYS", "Wc_MET_NOSYS", "met_phi_NOSYS"});
  mainNode = mainNode.Define("Wc_pTW_NOSYS",
      [](const WcLepton& l, float met, float metPhi) {
        return std::hypot(l.pt * std::cos(l.phi) + met * std::cos(metPhi),
                          l.pt * std::sin(l.phi) + met * std::sin(metPhi));
      },
      {"Wc_lepton_NOSYS", "Wc_MET_NOSYS", "met_phi_NOSYS"});
  mainNode = mainNode.Define("Wc_mll_NOSYS",
      [](const WcLepton& l, double softPt, const std::vector<float>& eta, const std::vector<float>& phi, int i) {
        return std::sqrt(2. * l.pt * softPt
                         * (std::cosh(l.eta - atSoftMuon(eta, i)) - std::cos(l.phi - atSoftMuon(phi, i))));
      },
      {"Wc_lepton_NOSYS", "Wc_softmu_pt_NOSYS", "softmu_eta", "softmu_phi", "Wc_softmu_index_NOSYS"});

  // Probe jet. PCBT ranks as in the other frames: from the GN2v01 b-discriminant.
  mainNode = mainNode.Define("Wc_jet_GN2v01_b_discriminant_NOSYS", CommonVariables::GN2BDiscriminant,
      {"jet_GN2v01_pu", "jet_GN2v01_pb", "jet_GN2v01_pc", "jet_GN2v01_ptau"});
  mainNode = mainNode.Define("Wc_jet_GN2v01_quantile_NOSYS", CommonVariables::GN2ContinuousQuantile,
      {"Wc_jet_GN2v01_b_discriminant_NOSYS"});
  mainNode = mainNode.Define("Wc_probe_pt_NOSYS",
      [](const std::vector<float>& pt, int i) { return i < 0 ? -1.f : pt.at(i) / 1000.f; },
      {"jet_pt_NOSYS", "Wc_probe_index_NOSYS"});
  mainNode = mainNode.Define("Wc_probe_abs_eta_NOSYS",
      [](const std::vector<float>& eta, int i) { return i < 0 ? -1.f : std::abs(eta.at(i)); },
      {"jet_eta", "Wc_probe_index_NOSYS"});
  mainNode = mainNode.Define("Wc_probe_SV_mass_NOSYS", CommonVariables::svMassFromIndexStoredInColumn(),
      {"jet_SV1_masssvx", "Wc_probe_index_NOSYS"});
  mainNode = mainNode.Define("Wc_probe_GN2_pcbt_rank_NOSYS",
      [](const std::vector<int>& rank, int i) { return i < 0 ? -1 : rank.at(i); },
      {"Wc_jet_GN2v01_quantile_NOSYS", "Wc_probe_index_NOSYS"});
  // Jet multiplicity (the booked value saturates) and the highest PCBT rank among the jets other than the probe:
  // 1-6 as for the probe (rank k means the jet passes the working point of that interval: 3 = 85 %, 5 = 70 %); 0 when
  // no other jet has a defined rank (no other jet, or only jets without a finite discriminant).
  mainNode = mainNode.Define("Wc_njets_NOSYS",
      [](const std::vector<float>& pt) { return static_cast<int>(pt.size()); }, {"jet_pt_NOSYS"});
  mainNode = mainNode.Define("Wc_max_other_rank_NOSYS",
      [](const std::vector<int>& rank, int probe) {
        int highest = 0;
        for (std::size_t i = 0; i < rank.size(); ++i) {
          if (static_cast<int>(i) != probe) highest = std::max(highest, rank[i]);
        }
        return highest;
      },
      {"Wc_jet_GN2v01_quantile_NOSYS", "Wc_probe_index_NOSYS"});
  mainNode = mainNode.Define("Wc_njets_axis_NOSYS", [](int n) { return std::min(n, 4); }, {"Wc_njets_NOSYS"});

  mainNode = mainNode.Define("Wc_softmu_fraction_NOSYS",
      [](double softPt, float probePt) { return probePt > 0.f ? softPt / probePt : -1.; },
      {"Wc_softmu_pt_NOSYS", "Wc_probe_pt_NOSYS"});

  // Z veto: data events selected by the Z calibration are rejected. Simulation has no list (the measured survival is a
  // weight of the Z+jets samples in the FastFrames configuration).
  if (isMC) {
    mainNode = mainNode.Define("Wc_z_vetoed_NOSYS", []() { return false; });
  } else {
    const auto vetoed = readZVetoList(m_zVetoFile);
    LOG(INFO) << "W+c Z veto: " << vetoed->size() << " events from " << m_zVetoFile << std::endl;
    mainNode = mainNode.Define("Wc_z_vetoed_NOSYS",
        [vetoed](unsigned int run, unsigned long long event) { return vetoed->count({run, event}) != 0; },
        {"runNumber", "eventNumber"});
  }

  mainNode = mainNode.Define("Wc_pass_reco_NOSYS",
      [](int channel, int softmu, char match, double leptonPt, float probePt, double fraction, double mll, bool vetoed) {
        const bool resonance = std::abs(mll - 3.1) <= 0.3 || std::abs(mll - 9.8) <= 1.0 || std::abs(mll - 91.) <= 12.;
        return !vetoed && channel >= 0 && softmu >= 0 && match != 0 && leptonPt > 27. && probePt > 0.f && fraction < 0.6
               && !(channel == 1 && resonance);
      },
      {"Wc_channel_NOSYS", "Wc_softmu_index_NOSYS", "globalTriggerMatch_NOSYS", "Wc_lepton_pt_NOSYS",
       "Wc_probe_pt_NOSYS", "Wc_softmu_fraction_NOSYS", "Wc_mll_NOSYS", "Wc_z_vetoed_NOSYS"});

  if (isMC) {
    // Soft-muon efficiency scale factor (reconstruction x TTVA) of the selected soft muon.
    mainNode = mainNode.Define("Wc_softmu_SF_NOSYS",
        [](const std::vector<float>& reco, const std::vector<float>& ttva, int i) {
          return i < 0 ? 1.f : reco.at(i) * ttva.at(i);
        },
        {"softmu_reco_effSF_softtight_NOSYS", "softmu_TTVA_effSF_softtight_NOSYS", "Wc_softmu_index_NOSYS"});
    // Fit flavour of the probe (0 light with tau, 1 charm, 2 bottom), with double charm (charm label and extended
    // label 44: two charm hadrons) as category 3 and a light-labelled jet whose selected soft muon is prompt (IFF
    // class 4) as category 4.
    mainNode = mainNode.Define("Wc_probe_truth_category_NOSYS",
        [](const std::vector<int>& flavour, const std::vector<int>& extended, int i,
           const std::vector<int>& iff, int softmu) {
          if (i < 0) return -1;
          if (flavour.at(i) == 4 && extended.at(i) == 44) return 3;
          const int category = CommonVariables::fitFlavourCategory(flavour.at(i));
          return category == 0 && iff.at(softmu) == 4 ? 4 : category;
        },
        {"jet_TruthFlavour", "jet_TruthFlavourExtended", "Wc_probe_index_NOSYS",
         "softmu_IFFClass", "Wc_softmu_index_NOSYS"});
    // 0 other, 1 charm hadron without bottom ancestor, 2 bottom ancestor.
    mainNode = mainNode.Define("Wc_softmu_origin_NOSYS",
        [](const std::vector<int>& charm, const std::vector<int>& bottom, int i) {
          if (i < 0) return -1;
          if (bottom.at(i) != 0) return 2;
          return charm.at(i) != 0 ? 1 : 0;
        },
        {"softmu_truthCAncestor_pdgId", "softmu_truthBAncestor_pdgId", "Wc_softmu_index_NOSYS"});
  }

  return mainNode;
}

ROOT::RDF::RNode WcSoftMuonCalibrationFrame::defineVariablesNtuple(ROOT::RDF::RNode mainNode,
                                                    const std::shared_ptr<Sample>& sample,
                                                    const UniqueSampleID& id) {
  return this->defineVariables(mainNode, sample, id);
}

ROOT::RDF::RNode WcSoftMuonCalibrationFrame::defineVariablesTruth(ROOT::RDF::RNode node,
                                                   const std::string& /*treeName*/,
                                                   const std::shared_ptr<Sample>& /*sample*/,
                                                   const UniqueSampleID& /*sampleID*/) {
  return node;
}
