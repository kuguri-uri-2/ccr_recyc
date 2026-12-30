#include "model/psep.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>

namespace ccr {
namespace {

struct ComponentRow {
    std::string name;
    CriticalProperties properties;
    double molecular_weight;
};

std::vector<std::string> csv_fields(const std::string& line) {
    std::vector<std::string> fields;
    for (std::size_t first = 0, end; first <= line.size(); first = end + 1) {
        end = line.find(',', first);
        auto field = line.substr(first, end - first);
        if (!field.empty() && field.back() == '\r') field.pop_back();
        if (field.size() >= 2 && field.front() == '"' && field.back() == '"')
            field = field.substr(1, field.size() - 2);
        fields.push_back(std::move(field));
        if (end == std::string::npos) break;
    }
    return fields;
}

std::vector<ComponentRow> read_components(const std::filesystem::path& path) {
    std::ifstream input(path);
    if (!input) throw std::runtime_error("Cannot open REFSRK components: " + path.string());
    std::string line;
    std::getline(input, line);
    if (line.rfind("\xef\xbb\xbf", 0) == 0) line.erase(0, 3);
    const auto header = csv_fields(line);
    const std::vector<std::string> expected{"Component", "Tc_K", "Pc_kPa", "Acentric", "MW_kg_kmol"};
    if (header.size() < expected.size() || !std::equal(expected.begin(), expected.end(), header.begin()))
        throw std::runtime_error("Expected the REFSRK component CSV with K, kPa and kg/kmol.");
    std::vector<ComponentRow> rows;
    while (std::getline(input, line)) {
        if (line.find_first_not_of(" \t\r") == std::string::npos) continue;
        const auto fields = csv_fields(line);
        if (fields.size() != header.size() || fields[0].empty())
            throw std::runtime_error("Invalid row in the REFSRK component CSV.");
        const auto number = [&](std::size_t column) {
            std::size_t end = 0;
            double result;
            try { result = std::stod(fields[column], &end); }
            catch (const std::exception&) {
                throw std::runtime_error("Invalid REFSRK " + header[column] + " for " + fields[0]);
            }
            if (end != fields[column].size() || !std::isfinite(result))
                throw std::runtime_error("Invalid REFSRK " + header[column] + " for " + fields[0]);
            return result;
        };
        rows.push_back({fields[0], {number(1), 1000 * number(2), number(3)}, number(4)});
    }
    if (input.bad() || rows.empty()) throw std::runtime_error("Cannot read REFSRK components: " + path.string());
    return rows;
}

std::vector<double> read_interactions(const std::filesystem::path& directory,
                                      const std::vector<ComponentRow>& rows) {
    const std::size_t size = rows.size();
    std::vector<double> values(size * size);
    for (int element = 1; element <= srkkij_element_count; ++element) {
        const auto path = srkkij_element_path(directory, element);
        std::ifstream source(path);
        if (!source) throw std::runtime_error("Cannot open " + path.string());
        std::string line;
        for (std::size_t i = 0; i < size; ++i) {
            if (!std::getline(source, line)) throw std::runtime_error("Missing matrix row in " + path.string());
            if (i == 0 && line.rfind("\xef\xbb\xbf", 0) == 0) line.erase(0, 3);
            std::istringstream row(line);
            std::string name, extra;
            if (!(row >> name) || name != rows[i].name)
                throw std::runtime_error("SRKKIJ row order must match the component CSV in " + path.string());
            for (std::size_t j = 0; j < size; ++j) {
                double value;
                if (!(row >> value) || !std::isfinite(value))
                    throw std::runtime_error("Missing or invalid SRKKIJ value for " + name + " in " + path.string());
                if (element == 1) values[i * size + j] = value;
                else if (value != (element == 5 ? 1000 : 0))
                    throw std::runtime_error("This PSEP model supports constant SRKKIJ with default temperature bounds.");
            }
            if (row >> extra) throw std::runtime_error("Extra SRKKIJ value for " + name + " in " + path.string());
        }
        source >> std::ws;
        if (source.bad() || !source.eof()) throw std::runtime_error("Unexpected SRKKIJ rows in " + path.string());
    }
    for (std::size_t i = 0; i < size; ++i) {
        if (values[i * size + i] != 0) throw std::runtime_error("SRKKIJ diagonal must be zero.");
        for (std::size_t j = 0; j < i; ++j)
            if (values[i * size + j] != values[j * size + i])
                throw std::runtime_error("SRKKIJ Element 1 must be symmetric.");
    }
    return values;
}

} // namespace

std::filesystem::path srkkij_element_path(const std::filesystem::path& directory, int element) {
    return directory / ("Element" + std::to_string(element) + ".txt");
}

PsepModel load_psep_model(const Network& net, const std::filesystem::path& components,
                          const std::filesystem::path& interactions_directory) {
    const auto rows = read_components(components);
    const auto full_kij = read_interactions(interactions_directory, rows);
    const auto lump_atoms = nominal_atom_counts(net);
    std::map<std::string, std::size_t> source_indices, detailed_indices;
    for (std::size_t i = 0; i < rows.size(); ++i)
        if (!source_indices.emplace(rows[i].name, i).second)
            throw std::runtime_error("Duplicate REFSRK component: " + rows[i].name);
    PsepModel result{};
    std::vector<std::size_t> selected;
    const auto add = [&](const std::string& name, std::size_t lump, bool olefin = false) {
        const auto it = source_indices.find(name);
        if (it == source_indices.end()) throw std::runtime_error("Missing REFSRK component: " + name);
        const auto& row = rows[it->second];
        if (row.properties.temperature_K <= 0 || !std::isfinite(row.properties.pressure_Pa) ||
            row.properties.pressure_Pa <= 0 || row.molecular_weight <= 0)
            throw std::runtime_error("Invalid REFSRK component properties: " + name);
        const std::size_t index = result.species.size();
        detailed_indices.emplace(name, index);
        result.species.push_back(name);
        result.properties.push_back(row.properties);
        result.molecular_weights.push_back(row.molecular_weight);
        result.recycle_lumps.push_back(lump);
        auto atoms = lump_atoms[lump];
        if (olefin) atoms[1] -= 2;
        result.atoms.push_back(atoms);
        selected.push_back(it->second);
        return index;
    };
    result.hot_outlet_indices.resize(net.species.size(), rows.size());
    for (std::size_t i = 0; i < net.species.size(); ++i) {
        const auto& name = net.species[i];
        if (name == "COKE") continue;
        if (name == "P4" || name == "P5") {
            const std::size_t type = name == "P4" ? 0 : 1;
            const auto normal = add("N" + name, i);
            const auto iso = add("I" + name, i);
            result.hot_outlet_indices[i] = normal;
            result.normal_and_iso[type] = {normal, iso};
        } else {
            result.hot_outlet_indices[i] = add(name, i);
        }
    }
    result.hydrogen = detailed_indices.at("H2");
    result.properties[result.hydrogen].hydrogen_srk_correction = true;
    const char* olefins[] = {"OL2", "O3", "O4", "O5", "O6", "O7", "O8"};
    const char* parents[] = {"P2", "P3", "IP4", "IP5", "SBP6", "SBP7", "SBP8"};
    for (std::size_t i = 0; i < result.normal_and_iso.size(); ++i)
        if (result.normal_and_iso[i][0] == result.normal_and_iso[i][1])
            throw std::runtime_error("REFSRK PSEP requires P4 and P5 lumps.");
    for (std::size_t i = 0; i < std::size(olefins); ++i) {
        const auto parent = detailed_indices.at(parents[i]);
        const auto olefin = add(olefins[i], result.recycle_lumps[parent], true);
        result.olefin_reactions.push_back({parent, olefin, i});
        if (i >= 4) {
            const auto carbon = std::to_string(i + 2);
            result.olefin_reactions.push_back({detailed_indices.at("MBP" + carbon), olefin, i});
            result.olefin_reactions.push_back({detailed_indices.at("NP" + carbon), olefin, i});
        }
    }
    for (auto i : selected)
        for (auto j : selected)
            result.kij.push_back(full_kij[i * rows.size() + j]);
    return result;
}

} // namespace ccr
