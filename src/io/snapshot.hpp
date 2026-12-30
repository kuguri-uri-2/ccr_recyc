#pragma once

#include <filesystem>
#include <istream>
#include <map>
#include <string>

namespace ccr {

struct SnapshotVariable {
    double value = 0.0;
    std::string units;
    bool units_from_reference = false;
};

struct Snapshot {
    std::map<std::string, SnapshotVariable> variables;
    std::string format;
    std::string units_reference;
    std::size_t inherited_unit_count = 0;

    double value(const std::string& name) const;
    double temperature_K(const std::string& name) const;
    double pressure_Pa(const std::string& name) const;
    double density_kg_m3(const std::string& name) const;
};

Snapshot parse_oomf_ascii(std::istream& input, const Snapshot* units_reference = nullptr);
Snapshot load_oomf(const std::filesystem::path& path, const Snapshot* units_reference = nullptr);

} // namespace ccr
