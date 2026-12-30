#pragma once

#include "network.hpp"

#include <filesystem>
#include <cstddef>
#include <istream>
#include <map>
#include <optional>
#include <ostream>
#include <string>
#include <vector>

namespace ccr {

struct Stream {
    double temperature_C = 0.0;
    double pressure_kPa = 0.0;
    double molar_flow_kmol_h = 0.0;
    std::map<std::string, double> mole_fractions;
};

struct RecycleInitialization {
    std::optional<double> first_bed_pressure_kPa;
    std::optional<double> recycle_molar_flow_kmol_h;
    std::map<std::string, double> mole_fractions;
    std::vector<double> outlet_coke_wt_percent;
};

Stream parse_stream(std::istream& input, const Network& network);
Stream load_stream(const std::filesystem::path& path, const Network& network);
RecycleInitialization load_recycle_initialization(const std::filesystem::path& path, const Network& network);
void write_recycle_initialization(std::ostream&, const RecycleInitialization&);
bool inlet_fractions_close(double sum, std::size_t count);

} // namespace ccr
