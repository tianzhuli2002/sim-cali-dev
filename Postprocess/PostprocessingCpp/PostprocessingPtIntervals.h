#pragma once

#include "TAxis.h"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <string>
#include <vector>

namespace PtIntervals {

struct Selection {
    int firstBin = -1;
    int lastBin = -1;
    bool includeOverflow = false;
    std::string error;

    explicit operator bool() const { return error.empty(); }
};

// Edges enter the C++ splitter through std::vector<float>.  A 1e-6 relative
// tolerance accepts the float representation of configured edges such as 0.8
// while still requiring an actual histogram axis edge.
inline bool closeEdge(double left, double right, double tolerance = 1e-6) {
    return std::abs(left - right) <= tolerance * std::max({1.0, std::abs(left), std::abs(right)});
}

inline int edgeIndex(const TAxis* axis, double value, double tolerance = 1e-6) {
    if (!axis) return -1;
    for (int index = 0; index <= axis->GetNbins(); ++index) {
        const double edge = index == axis->GetNbins()
            ? axis->GetBinUpEdge(axis->GetNbins())
            : axis->GetBinLowEdge(index + 1);
        if (closeEdge(edge, value, tolerance)) return index;
    }
    return -1;
}

inline Selection select(
    const TAxis* axis,
    double low,
    double high,
    bool includeOverflow = false,
    double tolerance = 1e-6
) {
    Selection result;
    if (!axis || axis->GetNbins() <= 0) {
        result.error = "axis has no visible bins";
        return result;
    }
    if (!std::isfinite(low) || !std::isfinite(high) || high <= low) {
        result.error = "interval edges must be finite and satisfy low < high";
        return result;
    }

    const int lowIndex = edgeIndex(axis, low, tolerance);
    if (lowIndex < 0 || lowIndex >= axis->GetNbins()) {
        std::ostringstream message;
        message << "lower edge " << low << " is not a visible axis edge";
        result.error = message.str();
        return result;
    }

    if (includeOverflow) {
        // ``high`` is the configured finite boundary being replaced by
        // infinity. Select [low, +inf), including all remaining regular bins
        // and ROOT overflow, independent of the parent-axis maximum.
        result.firstBin = lowIndex + 1;
        result.lastBin = axis->GetNbins() + 1;
        result.includeOverflow = true;
        return result;
    }

    const int highIndex = edgeIndex(axis, high, tolerance);
    if (highIndex < 0) {
        std::ostringstream message;
        message << "upper edge " << high << " is not an axis edge";
        result.error = message.str();
        return result;
    }
    if (highIndex <= lowIndex) {
        result.error = "interval selects no visible bins";
        return result;
    }
    result.firstBin = lowIndex + 1;
    result.lastBin = highIndex;
    return result;
}

inline bool hasUniformBinWidth(const TAxis* axis, double expectedWidth, double tolerance = 1e-6) {
    if (!axis || axis->GetNbins() <= 0 || !std::isfinite(expectedWidth) || expectedWidth <= 0.0) {
        return false;
    }
    for (int bin = 1; bin <= axis->GetNbins(); ++bin) {
        if (!closeEdge(axis->GetBinWidth(bin), expectedWidth, tolerance)) return false;
    }
    return true;
}

}  // namespace PtIntervals
