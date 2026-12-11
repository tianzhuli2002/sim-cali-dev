#include "BEnhancedSparseAggregator.h"

#include <TAxis.h>
#include <TFile.h>
#include <TNamed.h>
#include <TTree.h>
#include <THnSparse.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr int kSelections = 7;
constexpr int kPtCategories = 5;   // inclusive plus the four configured bins
constexpr int kJetCategories = 3;  // all, 4, 5
constexpr int kPcbtCategories = 7; // inclusive plus PCBT 100..65
constexpr int kTruthGroups = 18;
constexpr int kScoreVariables = 3; // bHad, w_min, w_max
constexpr int kScoreMetrics = 3;   // all, true bLep, true b in W
constexpr int kScoreBins = 65;

constexpr std::array<const char*, 12> kTruthTitles = {
    "p_{T} jet-bLep [GeV]",
    "p_{T} bHad [GeV]",
    "bLep PCBT category",
    "bHad PCBT category",
    "Number of selected jets",
    "bHad GN2 b-discriminant",
    "minimum W GN2 b-discriminant",
    "maximum W GN2 b-discriminant",
    "HadronConeExclTruthLabelID",
    "HadronConeExclTruthLabelID",
    "HadronConeExclTruthLabelID",
    "HadronConeExclTruthLabelID",
};

constexpr std::array<const char*, 8> kRecoTitles = {
    kTruthTitles[0], kTruthTitles[1], kTruthTitles[2], kTruthTitles[3],
    kTruthTitles[4], kTruthTitles[5], kTruthTitles[6], kTruthTitles[7],
};

constexpr std::array<double, 3> kWMaxThresholds = {-1.34, -0.378, 0.844};
constexpr double kBHadThreshold = 6.0;
constexpr double kWMinThreshold = -1.34;

std::string context(const std::string& input, const std::string& parent) {
    return input + ":NOSYS/" + parent;
}

[[noreturn]] void fail(const std::string& message) {
    throw std::runtime_error(message);
}

std::vector<double> parse_edges(const char* text) {
    if (!text || !*text) fail("b-enhanced aggregator received empty pT edges");
    std::vector<double> result;
    std::stringstream stream(text);
    std::string item;
    while (std::getline(stream, item, ',')) {
        if (item.empty()) fail("empty pT edge in aggregator configuration");
        char* end = nullptr;
        const double value = std::strtod(item.c_str(), &end);
        if (!end || *end != '\0' || !std::isfinite(value)) {
            fail("invalid pT edge in aggregator configuration: " + item);
        }
        result.push_back(value);
    }
    if (result.size() < 2 || !std::is_sorted(result.begin(), result.end()) ||
        std::adjacent_find(result.begin(), result.end()) != result.end()) {
        fail("pT edges must be finite and strictly increasing");
    }
    return result;
}

bool same(double left, double right) {
    return left == right;
}

void validate_axis(TAxis* axis, const char* expected_title, int expected_bins,
                   double expected_low, double expected_high,
                   const std::string& where) {
    if (!axis) fail("missing axis in " + where);
    if (std::string(axis->GetTitle()) != expected_title) {
        fail("unexpected axis title in " + where + ": got " + axis->GetTitle() +
             ", expected " + expected_title);
    }
    if (axis->GetNbins() != expected_bins || !same(axis->GetXmin(), expected_low) ||
        !same(axis->GetXmax(), expected_high)) {
        std::ostringstream message;
        message << "unexpected axis binning in " << where << ": bins="
                << axis->GetNbins() << " range=[" << axis->GetXmin() << ","
                << axis->GetXmax() << "] expected bins=" << expected_bins
                << " range=[" << expected_low << "," << expected_high << "]";
        fail(message.str());
    }
}

void validate_parent(THnSparse* parent, const std::string& input,
                     const std::string& parent_name, bool truth,
                     const std::vector<double>& pt_edges) {
    const int dimensions = truth ? 12 : 8;
    if (!parent || parent->GetNdimensions() != dimensions) {
        fail("missing or wrong-dimensional THnSparse in " +
             context(input, parent_name));
    }
    for (int dimension = 0; dimension < dimensions; ++dimension) {
        TAxis* axis = parent->GetAxis(dimension);
        const char* title = truth ? kTruthTitles[dimension] : kRecoTitles[dimension];
        if (dimension == 0) {
            validate_axis(axis, title, 96, 20.0, 500.0,
                          context(input, parent_name));
        } else if (dimension == 1) {
            validate_axis(axis, title, 5, 20.0, 500.0,
                          context(input, parent_name));
        } else if (dimension == 2 && (truth || dimension < 4)) {
            validate_axis(axis, title, 8, -1.5, 6.5,
                          context(input, parent_name));
        } else if (dimension == 3 && truth) {
            validate_axis(axis, title, 8, -1.5, 6.5,
                          context(input, parent_name));
        } else if (dimension == 4 && truth) {
            validate_axis(axis, title, 3, 3.5, 20.5,
                          context(input, parent_name));
        } else if (!truth && dimension == 3) {
            validate_axis(axis, title, 8, -1.5, 6.5,
                          context(input, parent_name));
        } else if (!truth && dimension == 4) {
            validate_axis(axis, title, 3, 3.5, 20.5,
                          context(input, parent_name));
        } else if (dimension >= 5 && dimension <= 7) {
            validate_axis(axis, title, 65, -15.0, 15.0,
                          context(input, parent_name));
        } else if (truth && dimension >= 8) {
            validate_axis(axis, title, 4, -0.5, 15.5,
                          context(input, parent_name));
        }
    }
    for (double edge : pt_edges) {
        const int bin = parent->GetAxis(0)->FindFixBin(edge);
        if (bin < 1 || bin > parent->GetAxis(0)->GetNbins() ||
            parent->GetAxis(0)->GetBinLowEdge(bin) != edge) {
            std::ostringstream message;
            message << "configured pT edge " << std::setprecision(17) << edge
                    << " is not an exact edge in " << context(input, parent_name);
            fail(message.str());
        }
    }
}

std::string truth_parent_name() {
    return "hist_nd_jet_bLep_HyPER_pt_vs_jet_bHad_HyPER_pt_vs_"
           "jet_bLep_HyPER_GN2_quantile_vs_jet_bHad_HyPER_GN2_quantile_vs_"
           "ttbar_b_quality_nJets_vs_jet_bHad_HyPER_GN2_discriminant_vs_"
           "min_W_HyPER_GN2_discriminant_vs_max_W_HyPER_GN2_discriminant_vs_"
           "jet_bLep_HyPER_Flavour_vs_jet_bHad_HyPER_Flavour_vs_"
           "jet_W1_HyPER_Flavour_vs_jet_W2_HyPER_Flavour_"
           "Electron_basic_final_HyPER_BQualityDiagnosticsTruth";
}

std::string reco_parent_name() {
    return "hist_nd_jet_bLep_HyPER_pt_vs_jet_bHad_HyPER_pt_vs_"
           "jet_bLep_HyPER_GN2_quantile_vs_jet_bHad_HyPER_GN2_quantile_vs_"
           "ttbar_b_quality_nJets_vs_jet_bHad_HyPER_GN2_discriminant_vs_"
           "min_W_HyPER_GN2_discriminant_vs_max_W_HyPER_GN2_discriminant_"
           "Electron_basic_final_HyPER_BQualityDiagnosticsReco";
}

int pt_category(TAxis* axis, int bin, const std::vector<double>& edges,
                bool inclusive_only = false) {
    const double low = axis->GetBinLowEdge(bin);
    const double high = axis->GetBinUpEdge(bin);
    if (inclusive_only) return 0;
    for (std::size_t index = 0; index + 1 < edges.size(); ++index) {
        if (low >= edges[index] && high <= edges[index + 1]) {
            return static_cast<int>(index) + 1;
        }
    }
    return -1;
}

int jet_category(double centre) {
    const int value = static_cast<int>(std::llround(centre));
    return value == 4 ? 1 : value == 5 ? 2 : 0;
}

int pcbt_category(double centre) {
    const int value = static_cast<int>(std::llround(centre));
    return value >= 1 && value <= 6 ? value : 0;
}

int flavour_code(double centre) {
    const int value = static_cast<int>(std::llround(centre));
    return value == 5 ? 0 : value == 4 ? 1 : 2;
}

std::array<int, 9> group_indices(int blep, int bhad, int w1, int w2) {
    std::array<int, 9> groups{};
    groups.fill(-1);
    groups[0] = 0; // inclusive
    groups[1] = 1 + blep;
    groups[2] = 4 + bhad;
    if (blep == 0 && bhad == 0) groups[3] = 7;
    if (w1 == 0 || w2 == 0) groups[4] = 8;
    // W-pair labels use the maintained order ll,lc,cl,cc,lb,bl,cb,bc,bb;
    // flavour_code is b,c,l, so spell out the small mapping once.
    constexpr int pair_index[3][3] = {
        {17, 16, 14}, // b,b  b,c  b,l
        {15, 12, 11}, // c,b  c,c  c,l
        {13, 10, 9},  // l,b  l,c  l,l
    };
    groups[5] = pair_index[w1][w2];
    return groups;
}

int named_index(int selection, int pt, int jets, int pcbt, int group) {
    return ((((selection * kPtCategories + pt) * kJetCategories + jets) *
             kPcbtCategories + pcbt) * kTruthGroups + group);
}

int score_index(int pt, int jets, int variable, int metric, int bin) {
    return (((((pt * kJetCategories + jets) * kScoreVariables + variable) *
              kScoreMetrics + metric) * kScoreBins) + bin);
}

long long scan_index(int pt, int jets, int metric, int bhad, int wmin,
                     int wmax) {
    return ((((((static_cast<long long>(pt) * kJetCategories + jets) *
                kScoreMetrics + metric) * kScoreBins + bhad) * kScoreBins +
               wmin) * kScoreBins) + wmax);
}

int overlap_index(int left, int right) {
    return left * kSelections + right;
}

int rank_raw_index(int selection, int pt, int group) {
    return ((selection * kPtCategories + pt) * kTruthGroups + group);
}

bool passes_wmax(TAxis* axis, int bin, double threshold) {
    return axis->GetBinUpEdge(bin) <= threshold;
}

bool passes_wmin(TAxis* axis, int bin, double threshold) {
    return axis->GetBinUpEdge(bin) <= threshold;
}

bool passes_bhad(TAxis* axis, int bin) {
    return axis->GetBinLowEdge(bin) >= kBHadThreshold;
}

std::string parent_path(const char* kind) {
    if (std::string(kind) == "truth") {
        return "NOSYS/Electron_basic_final_HyPER_BQualityDiagnosticsTruth/" +
               truth_parent_name();
    }
    if (std::string(kind) == "reco") {
        return "NOSYS/Electron_basic_final_HyPER_BQualityDiagnosticsReco/" +
               reco_parent_name();
    }
    fail("unknown b-enhanced parent kind: " + std::string(kind));
}

void write_array_tree(TFile& output, const char* name, const char* title,
                      std::vector<double>& sumw, std::vector<double>& sumw2) {
    output.cd();
    TTree tree(name, title);
    const std::string sumw_leaf = "sumw[" + std::to_string(sumw.size()) + "]/D";
    const std::string sumw2_leaf = "sumw2[" + std::to_string(sumw2.size()) + "]/D";
    tree.Branch("sumw", sumw.data(), sumw_leaf.c_str());
    tree.Branch("sumw2", sumw2.data(), sumw2_leaf.c_str());
    tree.Fill();
    tree.Write(name, TObject::kOverwrite);
}

} // namespace

int AggregateBEnhancedSparse(const char* input_path, const char* output_path,
                             const char* parent_kind, const char* pt_edges_csv,
                             const char* source_role, const char* provenance_json,
                             bool full_scan) {
    const auto start = std::chrono::steady_clock::now();
    const std::string input = input_path ? input_path : "";
    const std::string output_name = output_path ? output_path : "";
    if (input.empty() || output_name.empty()) fail("empty input or aggregate output path");
    const bool truth = std::string(parent_kind ? parent_kind : "") == "truth";
    const auto pt_edges = parse_edges(pt_edges_csv);
    const std::string parent_name = truth ? truth_parent_name() : reco_parent_name();
    const std::string key = parent_path(parent_kind);

    TFile input_file(input.c_str(), "READ");
    if (input_file.IsZombie()) fail("cannot open b-enhanced input ROOT file: " + input);
    auto* parent = dynamic_cast<THnSparse*>(input_file.Get(key.c_str()));
    validate_parent(parent, input, parent_name, truth, pt_edges);

    const std::size_t named_size = static_cast<std::size_t>(kSelections) *
        kPtCategories * kJetCategories * kPcbtCategories * kTruthGroups;
    const std::size_t score_size = static_cast<std::size_t>(kPtCategories) *
        kJetCategories * kScoreVariables * kScoreMetrics * kScoreBins;
    const std::size_t overlap_size = static_cast<std::size_t>(kSelections) * kSelections;
    const std::size_t rank_raw_size = static_cast<std::size_t>(kSelections) *
        kPtCategories * kTruthGroups;
    const long long scan_size = static_cast<long long>(kPtCategories) *
        kJetCategories * kScoreMetrics * kScoreBins * kScoreBins * kScoreBins;

    std::vector<double> named_sumw(named_size, 0.0), named_sumw2(named_size, 0.0);
    std::vector<double> score_sumw(score_size, 0.0), score_sumw2(score_size, 0.0);
    std::vector<double> overlap_sumw(overlap_size, 0.0), overlap_sumw2(overlap_size, 0.0);
    std::vector<double> rank_raw_sumw(rank_raw_size, 0.0), rank_raw_sumw2(rank_raw_size, 0.0);
    std::vector<double> scan_sumw, scan_sumw2;
    if (full_scan) {
        scan_sumw.assign(static_cast<std::size_t>(scan_size), 0.0);
        scan_sumw2.assign(static_cast<std::size_t>(scan_size), 0.0);
    }

    Long64_t flow_cells = 0;
    Long64_t processed_cells = 0;
    double flow_sumw = 0.0, flow_sumw2 = 0.0;
    double invalid_sumw = 0.0, invalid_sumw2 = 0.0;
    std::vector<int> coordinates(truth ? 12 : 8, 0);
    const auto report_start = std::chrono::steady_clock::now();
    auto last_report = report_start;
    const Long64_t total_cells = parent->GetNbins();

    for (Long64_t linear = 0; linear < total_cells; ++linear) {
        const double weight = parent->GetBinContent(linear, coordinates.data());
        const double error2 = parent->GetBinError2(linear);
        if (!std::isfinite(weight) || !std::isfinite(error2) || error2 < 0.0) {
            std::ostringstream message;
            message << "invalid Sumw/Sumw2 in sparse cell " << linear << " of "
                    << context(input, parent_name);
            fail(message.str());
        }
        // Keep the raw counterpart for the independent rank parent before
        // the main product rejects any flow coordinate.  The maintained raw
        // equivalence definition rejects pT, bHad-PCBT and w_max flows; flows
        // in score axes not used by WAnti and in truth axes remain harmless
        // and are classified through their axis centres exactly as before.
        if (truth && coordinates[0] > 0 && coordinates[0] <= parent->GetAxis(0)->GetNbins() &&
            coordinates[3] > 0 && coordinates[3] <= parent->GetAxis(3)->GetNbins() &&
            coordinates[7] > 0 && coordinates[7] <= parent->GetAxis(7)->GetNbins() &&
            static_cast<int>(std::llround(parent->GetAxis(3)->GetBinCenter(coordinates[3]))) == 6) {
            const int rank_pt = pt_category(parent->GetAxis(0), coordinates[0], pt_edges);
            if (rank_pt >= 1) {
                int rank_mask = 1;
                if (passes_wmax(parent->GetAxis(7), coordinates[7], kWMaxThresholds[0])) rank_mask |= 1 << 1;
                if (passes_wmax(parent->GetAxis(7), coordinates[7], kWMaxThresholds[1])) rank_mask |= 1 << 2;
                if (passes_wmax(parent->GetAxis(7), coordinates[7], kWMaxThresholds[2])) rank_mask |= 1 << 3;
                const int rank_blep = flavour_code(parent->GetAxis(8)->GetBinCenter(coordinates[8]));
                const int rank_bhad = flavour_code(parent->GetAxis(9)->GetBinCenter(coordinates[9]));
                const int rank_w1 = flavour_code(parent->GetAxis(10)->GetBinCenter(coordinates[10]));
                const int rank_w2 = flavour_code(parent->GetAxis(11)->GetBinCenter(coordinates[11]));
                const auto rank_groups = group_indices(rank_blep, rank_bhad, rank_w1, rank_w2);
                for (int pt : {0, rank_pt}) {
                    for (int selection = 0; selection < kSelections; ++selection) {
                        if ((rank_mask & (1 << selection)) == 0) continue;
                        for (int group : rank_groups) {
                            if (group < 0) continue;
                            const int index = rank_raw_index(selection, pt, group);
                            rank_raw_sumw[index] += weight;
                            rank_raw_sumw2[index] += error2;
                        }
                    }
                }
            }
        }
        bool flow = false;
        for (int dimension = 0; dimension < parent->GetNdimensions(); ++dimension) {
            const int coordinate = coordinates[dimension];
            const int bins = parent->GetAxis(dimension)->GetNbins();
            if (coordinate <= 0 || coordinate > bins) flow = true;
        }
        if (flow) {
            ++flow_cells;
            flow_sumw += weight;
            flow_sumw2 += error2;
            invalid_sumw += weight;
            invalid_sumw2 += error2;
            continue;
        }

        ++processed_cells;
        const int pt_all = 0;
        const int pt_specific = pt_category(parent->GetAxis(0), coordinates[0], pt_edges);
        const int jets = jet_category(parent->GetAxis(4)->GetBinCenter(coordinates[4]));
        const int pcbt = pcbt_category(parent->GetAxis(2)->GetBinCenter(coordinates[2]));
        const int bbin = coordinates[5] - 1;
        const int minbin = coordinates[6] - 1;
        const int maxbin = coordinates[7] - 1;

        int selection_mask = 1; // base
        if (passes_wmax(parent->GetAxis(7), coordinates[7], kWMaxThresholds[0])) selection_mask |= 1 << 1;
        if (passes_wmax(parent->GetAxis(7), coordinates[7], kWMaxThresholds[1])) selection_mask |= 1 << 2;
        if (passes_wmax(parent->GetAxis(7), coordinates[7], kWMaxThresholds[2])) selection_mask |= 1 << 3;
        if (passes_wmin(parent->GetAxis(6), coordinates[6], kWMinThreshold) &&
            passes_wmax(parent->GetAxis(7), coordinates[7], kWMaxThresholds[2])) selection_mask |= 1 << 4;
        if (passes_bhad(parent->GetAxis(5), coordinates[5])) selection_mask |= 1 << 5;
        if (passes_bhad(parent->GetAxis(5), coordinates[5]) &&
            passes_wmin(parent->GetAxis(6), coordinates[6], kWMinThreshold) &&
            passes_wmax(parent->GetAxis(7), coordinates[7], kWMaxThresholds[2])) selection_mask |= 1 << 6;

        int blep = 2, bhad = 2, w1 = 2, w2 = 2;
        std::array<int, 9> groups{};
        groups.fill(-1);
        if (truth) {
            blep = flavour_code(parent->GetAxis(8)->GetBinCenter(coordinates[8]));
            bhad = flavour_code(parent->GetAxis(9)->GetBinCenter(coordinates[9]));
            w1 = flavour_code(parent->GetAxis(10)->GetBinCenter(coordinates[10]));
            w2 = flavour_code(parent->GetAxis(11)->GetBinCenter(coordinates[11]));
            groups = group_indices(blep, bhad, w1, w2);
        } else {
            groups[0] = 0;
        }

        const std::array<int, 2> pt_values = {pt_all, pt_specific};
        for (int pt : pt_values) {
            if (pt < 0) continue;
            for (int jet_slot = 0; jet_slot < (jets == 0 ? 1 : 2); ++jet_slot) {
                const int jet = jet_slot == 0 ? 0 : jets;
                for (int pc_slot = 0; pc_slot < (pcbt == 0 ? 1 : 2); ++pc_slot) {
                    const int pc = pc_slot == 0 ? 0 : pcbt;
                    for (int group : groups) {
                        if (group < 0) continue;
                        for (int selection = 0; selection < kSelections; ++selection) {
                            if ((selection_mask & (1 << selection)) == 0) continue;
                            const int index = named_index(selection, pt, jet, pc, group);
                            named_sumw[index] += weight;
                            named_sumw2[index] += error2;
                        }
                    }
                }
            }
            const std::array<int, 3> metrics = {
                0,
                truth && blep == 0 ? 1 : -1,
                truth && (w1 == 0 || w2 == 0) ? 2 : -1,
            };
            for (int jet_slot = 0; jet_slot < (jets == 0 ? 1 : 2); ++jet_slot) {
                const int jet = jet_slot == 0 ? 0 : jets;
                for (int variable = 0; variable < kScoreVariables; ++variable) {
                    const int bin = variable == 0 ? bbin : variable == 1 ? minbin : maxbin;
                    for (int metric : metrics) {
                        if (metric < 0) continue;
                        const int index = score_index(pt, jet, variable, metric, bin);
                        score_sumw[index] += weight;
                        score_sumw2[index] += error2;
                    }
                }
            }
            if (full_scan) {
                for (int jet_slot = 0; jet_slot < (jets == 0 ? 1 : 2); ++jet_slot) {
                    const int jet = jet_slot == 0 ? 0 : jets;
                    for (int metric : metrics) {
                        if (metric < 0) continue;
                        const long long index = scan_index(pt, jet, metric, bbin, minbin, maxbin);
                        scan_sumw[static_cast<std::size_t>(index)] += weight;
                        scan_sumw2[static_cast<std::size_t>(index)] += error2;
                    }
                }
            }
        }

        for (int left = 0; left < kSelections; ++left) {
            if ((selection_mask & (1 << left)) == 0) continue;
            for (int right = 0; right < kSelections; ++right) {
                if ((selection_mask & (1 << right)) == 0) continue;
                const int index = overlap_index(left, right);
                overlap_sumw[index] += weight;
                overlap_sumw2[index] += error2;
            }
        }

        const auto now = std::chrono::steady_clock::now();
        const auto elapsed = std::chrono::duration_cast<std::chrono::seconds>(now - last_report).count();
        if ((processed_cells % 5000000 == 0) || elapsed >= 30) {
            std::cout << "      processed: " << processed_cells << " / " << total_cells
                      << std::endl;
            last_report = now;
        }
    }
    std::cout << "      processed: " << processed_cells << " / " << total_cells << std::endl;

    TFile output(output_name.c_str(), "RECREATE");
    if (output.IsZombie()) fail("cannot create aggregate ROOT file: " + output_name);
    TNamed provenance("provenance_json", provenance_json ? provenance_json : "{}");
    TNamed format("aggregation_format", full_scan ? "b_enhanced_sparse_v7_full" : "b_enhanced_sparse_v7_named");
    TNamed parent_contract("parent_contract", key.c_str());
    provenance.Write("provenance_json", TObject::kOverwrite);
    format.Write("aggregation_format", TObject::kOverwrite);
    parent_contract.Write("parent_contract", TObject::kOverwrite);

    TTree metadata("metadata", "validated b-enhanced sparse aggregation metadata");
    std::string role = source_role ? source_role : "";
    std::string input_record = input;
    Long64_t filled_cells = total_cells;
    Long64_t retained_cells = processed_cells;
    Long64_t invalid_cells = flow_cells;
    double invalid_weight = invalid_sumw;
    double invalid_error2 = invalid_sumw2;
    double flow_weight = flow_sumw;
    double flow_error2 = flow_sumw2;
    int dimensions = truth ? 12 : 8;
    int scan_enabled = full_scan ? 1 : 0;
    metadata.Branch("source_role", &role);
    metadata.Branch("input_path", &input_record);
    metadata.Branch("filled_cells", &filled_cells);
    metadata.Branch("retained_cells", &retained_cells);
    metadata.Branch("invalid_cells", &invalid_cells);
    metadata.Branch("invalid_sumw", &invalid_weight);
    metadata.Branch("invalid_sumw2", &invalid_error2);
    metadata.Branch("flow_sumw", &flow_weight);
    metadata.Branch("flow_sumw2", &flow_error2);
    metadata.Branch("dimensions", &dimensions);
    metadata.Branch("full_scan", &scan_enabled);
    metadata.Fill();
    metadata.Write("metadata", TObject::kOverwrite);
    write_array_tree(output, "named", "named selections: selection x categories", named_sumw, named_sumw2);
    write_array_tree(output, "scores", "one-dimensional raw score arrays", score_sumw, score_sumw2);
    write_array_tree(output, "overlap", "named-selection intersections", overlap_sumw, overlap_sumw2);
    write_array_tree(output, "rank_raw", "raw counterpart at bHad PCBT65", rank_raw_sumw, rank_raw_sumw2);
    if (full_scan) {
        write_array_tree(output, "scan", "three-dimensional raw score arrays", scan_sumw, scan_sumw2);
    }
    output.Write();
    output.Close();
    input_file.Close();

    const auto elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    std::cout << "      aggregate cells: " << processed_cells << " retained, "
              << flow_cells << " flow/invalid, wall " << std::fixed << std::setprecision(2)
              << elapsed << " s" << std::endl;
    return 0;
}
