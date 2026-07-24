namespace PlotUtils {

FlavourScheme lcbFlavourScheme() {
    return {
        {"l", "c", "b"},
        "l",
        {
            {"l", 46},
            {"c", 38},
            {"b", 41}
        },
        {
            {"l", kSolid},
            {"c", kSolid},
            {"b", kSolid}
        },
        {
            {"l", "light"},
            {"c", "c"},
            {"b", "b"}
        }
    };
}

FlavourScheme muonPairFlavourScheme() {
    return {
        {"ll", "lc", "cl", "cc", "lb", "bl", "cb", "bc", "bb"},
        "ll",
        {
            {"ll", kAzure + 2},
            {"lc", kOrange + 7},
            {"cl", kMagenta + 1},
            {"cc", kTeal + 3},
            {"lb", kRed + 1},
            {"bl", kBlue + 1},
            {"cb", kViolet + 1},
            {"bc", kGreen + 2},
            {"bb", kGray + 2},
            {"W1l", 46},
            {"W1c", 38},
            {"W1b", 41},
            {"W2l", 46},
            {"W2c", 38},
            {"W2b", 41}
        },
        {
            {"ll", kSolid},
            {"lc", kDashed},
            {"cl", kDotted},
            {"cc", 7},
            {"lb", 5},
            {"bl", 6},
            {"cb", 3},
            {"bc", 4},
            {"bb", kSolid},
            {"W1l", kSolid},
            {"W1c", kDashed},
            {"W1b", kDotted},
            {"W2l", kSolid},
            {"W2c", kDashed},
            {"W2b", kDotted}
        },
        {
            {"ll", "ll"},
            {"lc", "lc"},
            {"cl", "cl"},
            {"cc", "cc"},
            {"lb", "lb"},
            {"bl", "bl"},
            {"cb", "cb"},
            {"bc", "bc"},
            {"bb", "bb"},
            {"W1l", "W1l"},
            {"W1c", "W1c"},
            {"W1b", "W1b"},
            {"W2l", "W2l"},
            {"W2c", "W2c"},
            {"W2b", "W2b"}
        }
    };
}

FlavourScheme customFlavourScheme(
    const std::vector<std::string>& flavours,
    const std::string& reference
) {
    FlavourScheme scheme = lcbFlavourScheme();
    const FlavourScheme muonScheme = muonPairFlavourScheme();
    scheme.flavours = flavours;
    scheme.reference = reference;
    scheme.colours.insert(muonScheme.colours.begin(), muonScheme.colours.end());
    scheme.lineStyles.insert(muonScheme.lineStyles.begin(), muonScheme.lineStyles.end());
    scheme.labels.insert(muonScheme.labels.begin(), muonScheme.labels.end());
    for (const std::string& flavour : flavours) {
        if (!scheme.labels.count(flavour)) scheme.labels[flavour] = flavour;
    }
    return scheme;
}

std::string buildHistPath(
    const std::string& systematic,
    const HistogramPathSpec& spec,
    const std::string& flavour
) {
    if (spec.mode == HistogramPathMode::ExplicitHistBaseSuffix) {
        return systematic + spec.regionBase + flavour + "/" + spec.histBase + flavour;
    }

    const std::string flavourRegion = spec.regionBase + "_" + flavour;
    return systematic + flavourRegion + "/" + spec.variableName + "_" + flavourRegion;
}

bool customBinsAreStrictlyIncreasing(
    const std::vector<double>& bins,
    const std::string& context
) {
    for (std::size_t i = 1; i < bins.size(); ++i) {
        if (bins[i] <= bins[i - 1]) {
            std::cerr << "Error: custom bins must be strictly increasing for "
                      << context << std::endl;
            return false;
        }
    }
    return true;
}

std::unique_ptr<TH1D> cloneWithCustomBins(
    const TH1D* source,
    const std::string& name,
    const std::vector<double>& customBins
) {
    auto rebinned = std::unique_ptr<TH1D>(new TH1D(
        name.c_str(),
        source->GetTitle(),
        customBins.size() - 1,
        customBins.data()
    ));
    rebinned->Sumw2();
    rebinned->GetXaxis()->SetTitle(source->GetXaxis()->GetTitle());
    rebinned->GetYaxis()->SetTitle(source->GetYaxis()->GetTitle());

    rebinned->SetBinContent(0, source->GetBinContent(0));
    rebinned->SetBinError(0, source->GetBinError(0));
    rebinned->SetBinContent(
        rebinned->GetNbinsX() + 1,
        source->GetBinContent(source->GetNbinsX() + 1)
    );
    rebinned->SetBinError(
        rebinned->GetNbinsX() + 1,
        source->GetBinError(source->GetNbinsX() + 1)
    );

    for (int bin = 1; bin <= source->GetNbinsX(); ++bin) {
        const int targetBin = rebinned->FindBin(source->GetBinCenter(bin));
        if (targetBin < 1 || targetBin > rebinned->GetNbinsX()) continue;

        const double content = rebinned->GetBinContent(targetBin) + source->GetBinContent(bin);
        const double error2 = std::pow(rebinned->GetBinError(targetBin), 2) +
                              std::pow(source->GetBinError(bin), 2);
        rebinned->SetBinContent(targetBin, content);
        rebinned->SetBinError(targetBin, std::sqrt(error2));
    }

    rebinned->SetDirectory(nullptr);
    return rebinned;
}

std::unique_ptr<TH1D> cloneAndRebin(
    TH1D* source,
    const std::string& name,
    int rebinFactor,
    const std::vector<double>& customBins
) {
    if (!source) return nullptr;

    TH1D* histogram = nullptr;
    if (customBins.size() > 1) {
        return cloneWithCustomBins(source, name, customBins);
    }
    if (rebinFactor > 1) {
        histogram = dynamic_cast<TH1D*>(source->Rebin(rebinFactor, name.c_str(), nullptr));
    } else {
        histogram = dynamic_cast<TH1D*>(source->Clone(name.c_str()));
    }
    if (!histogram) return nullptr;

    histogram->SetDirectory(nullptr);
    return std::unique_ptr<TH1D>(histogram);
}

void normaliseToUnitArea(TH1D* hist, bool widthNormalise = false) {
    if (!hist) return;
    if (widthNormalise) {
        hist->Scale(1.0, "width");
    }
    const double integral = hist->Integral(0, -1);
    if (std::isfinite(integral) && integral != 0.0) {
        hist->Scale(1.0 / integral);
    }
}

int resolveFlavourColour(const std::string& flavour, const FlavourScheme& scheme) {
    auto direct = scheme.colours.find(flavour);
    if (direct != scheme.colours.end()) return direct->second;

    if (!flavour.empty()) {
        const std::string suffix(1, flavour.back());
        auto suffixColour = scheme.colours.find(suffix);
        if (suffixColour != scheme.colours.end()) return suffixColour->second;
    }
    return static_cast<int>(kBlack);
}

int resolveFlavourStyle(const std::string& flavour, const FlavourScheme& scheme) {
    auto direct = scheme.lineStyles.find(flavour);
    if (direct != scheme.lineStyles.end()) return direct->second;
    return static_cast<int>(kSolid);
}

std::string flavourLabel(const std::string& flavour, const FlavourScheme& scheme) {
    auto label = scheme.labels.find(flavour);
    if (label != scheme.labels.end()) return label->second;
    return flavour;
}

void applyFlavourStyle(
    TH1D* hist,
    const std::string& flavour,
    const FlavourScheme& scheme,
    int lineWidth = 3
) {
    if (!hist) return;
    hist->SetDirectory(nullptr);
    hist->SetLineWidth(lineWidth);
    hist->SetLineColor(resolveFlavourColour(flavour, scheme));
    hist->SetLineStyle(resolveFlavourStyle(flavour, scheme));
}

std::unique_ptr<TH1D> makeRatio(
    TH1D* numerator,
    TH1D* denominator,
    const std::string& name
) {
    if (!numerator || !denominator) return nullptr;
    auto ratio = std::unique_ptr<TH1D>(dynamic_cast<TH1D*>(numerator->Clone(name.c_str())));
    if (!ratio) return nullptr;
    ratio->SetDirectory(nullptr);
    ratio->Divide(denominator);
    ratio->SetTitle("");
    return ratio;
}

std::string plotOutputPath(
    const std::string& baseResultsDir,
    const std::string& outputName,
    const std::string& defaultSubdir
) {
    if (!outputName.empty() && outputName[0] == '/') {
        return outputName;
    }

    return outputName;
}

void configureMainPad(TPad* pad, bool logY = true) {
    if (!pad) return;
    pad->SetBottomMargin(0.01);
    pad->SetLeftMargin(0.12);
    if (logY) pad->SetLogy();
}

void configureRatioPad(TPad* pad, bool gridY = false) {
    if (!pad) return;
    pad->SetTopMargin(0.01);
    pad->SetBottomMargin(0.30);
    pad->SetLeftMargin(0.12);
    if (gridY) pad->SetGridy();
}

void configureTopAxis(TH1D* hist) {
    if (!hist) return;
    hist->GetXaxis()->SetLabelSize(0);
    hist->GetXaxis()->SetTitle("");
    hist->GetYaxis()->SetTitle("Density");
    hist->GetYaxis()->SetTitleSize(0.05);
    hist->GetYaxis()->SetTitleOffset(1.0);
    hist->GetYaxis()->SetLabelSize(0.04);
}

void configureRatioAxis(
    TH1D* hist,
    const std::string& xAxisTitle,
    const std::string& yAxisTitle,
    double yMin,
    double yMax
) {
    if (!hist) return;
    hist->GetXaxis()->SetTitle(xAxisTitle.c_str());
    hist->GetXaxis()->SetTitleSize(0.12);
    hist->GetXaxis()->SetTitleOffset(1.0);
    hist->GetXaxis()->SetLabelSize(0.10);
    hist->GetYaxis()->SetTitle(yAxisTitle.c_str());
    hist->GetYaxis()->SetTitleSize(0.10);
    hist->GetYaxis()->SetTitleOffset(1.3);
    hist->GetYaxis()->SetLabelSize(0.08);
    hist->GetYaxis()->SetNdivisions(505);
    hist->GetYaxis()->SetRangeUser(yMin, yMax);
}

double maximumHistogramValue(const std::map<std::string, std::unique_ptr<TH1D>>& histograms) {
    double maximum = 0.0;
    for (const auto& item : histograms) {
        const TH1D* hist = item.second.get();
        if (!hist) continue;
        maximum = std::max(maximum, hist->GetMaximum());
    }
    return maximum;
}

std::unique_ptr<TH1D> cloneReferenceHistogram(
    const std::map<std::string, std::unique_ptr<TH1D>>& histograms,
    const std::string& reference
) {
    auto it = histograms.find(reference);
    if (it == histograms.end() || !it->second) return nullptr;

    auto clone = std::unique_ptr<TH1D>(
        dynamic_cast<TH1D*>(it->second->Clone(Form("%s_reference", reference.c_str())))
    );
    if (clone) clone->SetDirectory(nullptr);
    return clone;
}

std::string ratioTitleForReference(const std::string& reference) {
    if (reference == "l") return "Ratio to light";
    if (reference == "ll") return "Ratio to ll";
    return "Ratio to " + reference;
}

}  // namespace PlotUtils
