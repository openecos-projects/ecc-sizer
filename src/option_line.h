#pragma once

#include <cstdio>
#include <sstream>
#include <string>

namespace ecc {

struct OptionLine {
    std::string key;
    std::string value;
    bool has_value = false;
};

// Parse one config-file line as "<leading-token> [value]".
// Blank lines and comment lines starting with '#' (with optional leading
// whitespace) return an empty key. Matching only the leading token ensures
// flag-like substrings inside file paths or argument values are never
// misinterpreted as options.
inline OptionLine parseOptionLine(const std::string& line) {
    std::istringstream iss(line);
    OptionLine parsed;
    if (!(iss >> parsed.key) || parsed.key[0] == '#') {
        return {};
    }
    if (iss >> parsed.value) {
        if (!parsed.value.empty() && parsed.value[0] == '#') {
            parsed.value.clear();
        } else {
            parsed.has_value = true;
        }
    }
    return parsed;
}

inline int parseOptionInt(const OptionLine& opt, int fallback = 0) {
    if (!opt.has_value) {
        return fallback;
    }
    int token = fallback;
    if (std::sscanf(opt.value.c_str(), "%d", &token) != 1) {
        return fallback;
    }
    return token;
}

inline float parseOptionFloat(const OptionLine& opt, float fallback = 0.0f) {
    if (!opt.has_value) {
        return fallback;
    }
    float token = fallback;
    if (std::sscanf(opt.value.c_str(), "%f", &token) != 1) {
        return fallback;
    }
    return token;
}

inline double parseOptionDouble(const OptionLine& opt, double fallback = 0.0) {
    if (!opt.has_value) {
        return fallback;
    }
    double token = fallback;
    if (std::sscanf(opt.value.c_str(), "%lf", &token) != 1) {
        return fallback;
    }
    return token;
}

} // namespace ecc
