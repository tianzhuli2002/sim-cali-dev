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

inline std::string mergedSubdir() {
    return "all";
}

inline std::string splitSubdir() {
    return "splitByPt";
}

inline std::string inputSubdir() {
    return mergedSubdir();
}

inline std::string outputSubdir(const std::string& defaultValue = "") {
    return defaultValue.empty() ? splitSubdir() : defaultValue;
}

inline std::string normaliseBaseDir(std::string directory);

inline std::string joinPath(const std::string& base, const std::string& subdir) {
    std::string cleanBase = normaliseBaseDir(base);
    std::string cleanSubdir = stripSlashes(subdir);
    if (cleanSubdir.empty()) return cleanBase;
    return cleanBase + "/" + cleanSubdir;
}

inline std::string appendPath(const std::string& base, const std::string& component) {
    std::string cleanBase = stripQuotes(base);
    while (cleanBase.size() > 1 && cleanBase.back() == '/') cleanBase.pop_back();
    const std::string cleanComponent = stripSlashes(component);
    return cleanComponent.empty() ? cleanBase : cleanBase + "/" + cleanComponent;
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

inline std::string resolveResultsDirectory(const char* explicitDirectory = nullptr) {
    const std::string base = explicitDirectory ? normaliseBaseDir(explicitDirectory) : "";
    if (base.empty() || !pathExists(joinPath(base, mergedSubdir()))) {
        std::cerr << "ERROR: an explicit results directory containing " << mergedSubdir()
                  << "/ is required." << std::endl;
        return "";
    }
    return base;
}

inline void ensureOutputDirectory(const std::string& baseDir, const std::string& subdir) {
    const std::string path = joinPath(baseDir, subdir);
    if (!pathExists(path)) {
        std::cout << "Creating " << path << std::endl;
        gSystem->mkdir(path.c_str(), kTRUE);
    }
}

} // namespace PostprocessPaths
