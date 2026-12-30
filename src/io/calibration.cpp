#include "calibration.hpp"
#include <cmath>
#include <fstream>
#include <stdexcept>

namespace ccr::detail {
namespace {
std::string trim(const std::string& value) {
    const auto first = value.find_first_not_of(" \t\r\n");
    if (first == std::string::npos) return {};
    return value.substr(first, value.find_last_not_of(" \t\r\n") - first + 1);
}

double parse_value(const std::string& text, const std::string& label) {
    std::size_t end = 0;
    double value;
    try { value = std::stod(text, &end); }
    catch (const std::exception&) { throw std::runtime_error("Invalid Calibration Factors value for " + label); }
    if (end != text.size() || !std::isfinite(value))
        throw std::runtime_error("Invalid Calibration Factors value for " + label);
    return value;
}

}

FactorSet read_factors(const std::filesystem::path& path) {
    std::ifstream input(path);
    std::string line;
    if (!std::getline(input, line)) throw std::runtime_error("Cannot read Calibration Factors: " + path.string());
    if (line.rfind("\xef\xbb\xbf", 0) == 0) line.erase(0, 3);
    if (line.rfind("Reformer Factor Set,", 0) != 0)
        throw std::runtime_error("Expected a HYSYS Reformer Factor Set export: " + path.string());

    FactorSet result;
    std::size_t row = 1;
    while (std::getline(input, line)) {
        ++row;
        const auto comma = line.find(',');
        const auto name = comma == std::string::npos ? std::string{} : trim(line.substr(0, comma));
        const auto text = trim(comma == std::string::npos ? line : line.substr(comma + 1));
        if (row <= 10) {
            if (name == "Number Of Beds:") result.beds = parse_value(text, name);
            continue;
        }
        if (text.empty() && name.empty()) continue;
        result.factors.push_back({name, parse_value(text, name.empty() ? "row " + std::to_string(row) : name)});
    }
    if (input.bad() || result.factors.empty())
        throw std::runtime_error("Incomplete Calibration Factors export: " + path.string());
    return result;
}

}
