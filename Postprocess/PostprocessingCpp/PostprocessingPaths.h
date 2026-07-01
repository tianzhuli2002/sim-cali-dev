#pragma once

#include "TSystem.h"

#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

namespace PostprocessPaths {

inline std::string trim(std::string value) {
    const std::string whitespace = " \t\r\n";
    const std::size_t first = value.find_first_not_of(whitespace);
    if (first == std::string::npos) return "";
    const std::size_t last = value.find_last_not_of(whitespace);
    return value.substr(first, last - first + 1);
}

inline std::string stripQuotes(std::string value) {
    value = trim(value);
    if (value.size() >= 2) {
        const char first = value.front();
        const char last = value.back();
        if ((first == '"' && last == '"') || (first == '\'' && last == '\'')) {
            return value.substr(1, value.size() - 2);
        }
    }
    return value;
}

inline bool endsWith(const std::string& value, const std::string& suffix) {
    return value.size() >= suffix.size() &&
           value.compare(value.size() - suffix.size(), suffix.size(), suffix) == 0;
}

inline bool pathExists(const std::string& path) {
    return !path.empty() && gSystem->AccessPathName(path.c_str()) == kFALSE;
}

inline std::string stripSlashes(std::string value) {
    value = stripQuotes(value);
    while (!value.empty() && value.front() == '/') {
        value.erase(value.begin());
    }
    while (!value.empty() && value.back() == '/') {
        value.pop_back();
    }
    return value;
}

inline std::string envOrDefault(const char* name, const std::string& defaultValue) {
    if (const char* env = std::getenv(name)) {
        const std::string value = stripSlashes(env);
        if (!value.empty()) return value;
    }
    return defaultValue;
}

inline bool envIsSet(const char* name) {
    const char* env = std::getenv(name);
    return env && stripSlashes(env).size() > 0;
}

inline std::string mergedSubdir() {
    return envOrDefault("POSTPROCESS_MERGED_SUBDIR", "all");
}

inline std::string splitSubdir() {
    return envOrDefault("POSTPROCESS_SPLIT_SUBDIR", "splitByPt");
}

inline std::string inputSubdir() {
    return envOrDefault("POSTPROCESS_INPUT_SUBDIR", mergedSubdir());
}

inline std::string outputSubdir(const std::string& defaultValue = "") {
    return envOrDefault(
        "POSTPROCESS_OUTPUT_SUBDIR",
        defaultValue.empty() ? splitSubdir() : defaultValue
    );
}

inline std::string normaliseBaseDir(std::string directory);

inline std::string joinPath(const std::string& base, const std::string& subdir) {
    std::string cleanBase = normaliseBaseDir(base);
    std::string cleanSubdir = stripSlashes(subdir);
    if (cleanSubdir.empty()) return cleanBase;
    return cleanBase + "/" + cleanSubdir;
}

inline std::string inputDirectory(const std::string& baseDir) {
    return joinPath(baseDir, inputSubdir());
}

inline std::string outputDirectory(const std::string& baseDir, const std::string& defaultValue = "") {
    return joinPath(baseDir, outputSubdir(defaultValue));
}

inline std::string inputFilePath(const std::string& baseDir, const std::string& fileName) {
    return inputDirectory(baseDir) + "/" + fileName;
}

inline std::string outputFilePath(
    const std::string& baseDir,
    const std::string& fileName,
    const std::string& defaultValue = ""
) {
    return outputDirectory(baseDir, defaultValue) + "/" + fileName;
}

inline std::string normaliseBaseDir(std::string directory) {
    directory = stripQuotes(directory);
    while (directory.size() > 1 && directory.back() == '/') {
        directory.pop_back();
    }
    const std::string merged = "/" + mergedSubdir();
    if (endsWith(directory, merged)) {
        directory.erase(directory.size() - merged.size());
    }
    while (directory.size() > 1 && directory.back() == '/') {
        directory.pop_back();
    }
    return directory;
}

inline std::string parseInputDirFromSettings(const std::string& settingsPath) {
    std::ifstream settings(settingsPath);
    if (!settings.is_open()) return "";

    std::string line;
    while (std::getline(settings, line)) {
        const std::size_t comment = line.find('#');
        if (comment != std::string::npos) {
            line = line.substr(0, comment);
        }
        if (line.find("input_dir") == std::string::npos) continue;

        const std::size_t pos = line.find('=');
        if (pos == std::string::npos) continue;

        std::string value = normaliseBaseDir(line.substr(pos + 1));
        if (!value.empty()) return value;
    }
    return "";
}

inline std::string resolveResultsDirectory(const char* explicitDirectory = nullptr) {
    std::vector<std::pair<std::string, std::string>> candidates;
    if (explicitDirectory && std::string(explicitDirectory).size() > 0) {
        candidates.push_back({"explicit macro argument", explicitDirectory});
    }
    if (const char* env = std::getenv("POSTPROCESS_RESULTS_DIR")) {
        candidates.push_back({"POSTPROCESS_RESULTS_DIR", env});
    }
    if (const char* env = std::getenv("POSTPROCESS_TARGET_DIR")) {
        candidates.push_back({"POSTPROCESS_TARGET_DIR", env});
    }
    if (const char* env = std::getenv("POSTPROCESS_SOURCE_DIR")) {
        candidates.push_back({"POSTPROCESS_SOURCE_DIR", env});
    }
    if (const char* env = std::getenv("POSTPROCESS_INPUT_DIR")) {
        candidates.push_back({"POSTPROCESS_INPUT_DIR", env});
    }

    if (const char* env = std::getenv("POSTPROCESS_SETTINGS")) {
        const std::string settingsPath = stripQuotes(env);
        const std::string settingsDir = parseInputDirFromSettings(settingsPath);
        if (!settingsDir.empty()) {
            candidates.push_back({"POSTPROCESS_SETTINGS", settingsDir});
        } else {
            std::cerr << "Warning: POSTPROCESS_SETTINGS did not provide an input_dir: "
                      << settingsPath << std::endl;
        }
    }

    candidates.push_back({"default", "/data/leet/FFTutorial/sim_cali_ntuples"});

    for (const auto& [source, rawDirectory] : candidates) {
        const std::string base = normaliseBaseDir(rawDirectory);
        if (base.empty()) continue;
        const std::string mergedDir = joinPath(base, mergedSubdir());
        if (pathExists(mergedDir)) {
            std::cout << "Using postprocess results directory from " << source
                      << ": " << base << std::endl;
            return base;
        }
        std::cerr << "Warning: candidate postprocess directory from " << source
                  << " does not contain " << mergedSubdir() << "/: " << base << std::endl;
    }

    std::cerr << "ERROR: could not resolve a postprocess results directory containing "
              << mergedSubdir() << "/." << std::endl;
    return "";
}

inline void ensureOutputDirectory(const std::string& baseDir, const std::string& subdir) {
    const std::string path = joinPath(baseDir, subdir);
    if (!pathExists(path)) {
        std::cout << "Creating " << path << std::endl;
        gSystem->mkdir(path.c_str(), kTRUE);
    }
}

inline std::vector<std::string> parseCsv(const char* csv) {
    std::vector<std::string> values;
    std::string text = csv ? std::string(csv) : std::string();
    std::size_t start = 0;
    while (start < text.size()) {
        std::size_t end = text.find(',', start);
        if (end == std::string::npos) end = text.size();
        std::string token = stripQuotes(text.substr(start, end - start));
        if (!token.empty()) values.push_back(token);
        start = end + 1;
    }
    return values;
}

inline std::vector<float> parseFloatCsv(const char* csv) {
    std::vector<float> values;
    for (const std::string& token : parseCsv(csv)) {
        values.push_back(std::stof(token));
    }
    return values;
}

inline std::vector<std::string> discoverRootFiles(const std::string& baseDir) {
    std::vector<std::string> files;
    const std::string sourceDir = inputDirectory(baseDir);
    void* directory = gSystem->OpenDirectory(sourceDir.c_str());
    if (!directory) {
        std::cerr << "Warning: could not open " << sourceDir << " to discover ROOT files." << std::endl;
        return files;
    }

    const char* entry = nullptr;
    while ((entry = gSystem->GetDirEntry(directory))) {
        const std::string name = entry;
        if (name.size() > 5 && endsWith(name, ".root")) {
            files.push_back(name);
        }
    }
    gSystem->FreeDirectory(directory);
    std::sort(files.begin(), files.end());
    return files;
}

inline std::vector<std::string> filterExistingRootFiles(
    const std::string& baseDir,
    const std::vector<std::string>& candidates
) {
    std::vector<std::string> files;
    const std::string sourceDir = inputDirectory(baseDir);
    for (const std::string& file : candidates) {
        const std::string path = sourceDir + "/" + file;
        if (pathExists(path)) {
            files.push_back(file);
        } else {
            std::cerr << "Warning: skipping missing ROOT file " << path << std::endl;
        }
    }
    return files;
}

inline std::vector<std::string> rootFiles(
    const std::string& baseDir,
    const std::vector<std::string>& fallbackFiles = {},
    bool discoverWhenCsvUnset = true
) {
    if (const char* csv = std::getenv("POSTPROCESS_ROOTFILES_CSV")) {
        std::vector<std::string> requested = parseCsv(csv);
        return filterExistingRootFiles(baseDir, requested);
    }

    if (discoverWhenCsvUnset) {
        std::vector<std::string> discovered = discoverRootFiles(baseDir);
        if (!discovered.empty()) return discovered;
    }

    return filterExistingRootFiles(baseDir, fallbackFiles);
}

} // namespace PostprocessPaths
