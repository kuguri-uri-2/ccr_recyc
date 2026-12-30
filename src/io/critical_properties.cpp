#include "simulation/separator.hpp"
#include "model/srk.hpp"
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>

namespace ccr {
std::vector<CriticalProperties> load_critical_properties(const std::filesystem::path& path, const Network& net) {
    std::ifstream input(path);
    if (!input) throw std::runtime_error("Cannot open separator properties: " + path.string());
    std::map<std::string, CriticalProperties> values;
    std::string line;
    while (std::getline(input, line)) {
        std::istringstream row(line.substr(0, line.find('#')));
        row >> std::ws;
        if (row.eof()) continue;
        std::string name, extra;
        CriticalProperties p{};
        if (!(row >> name >> p.temperature_K >> p.pressure_Pa >> p.acentricity) ||
            (row >> extra) || !detail::valid_critical_properties(p) || !values.emplace(name, p).second)
            throw std::runtime_error("Invalid separator properties row: " + line);
    }
    if (input.bad() || values.size() != net.species.size())
        throw std::runtime_error("Separator properties must cover all mechanism components.");
    std::vector<CriticalProperties> result;
    for (const auto& name : net.species) {
        const auto it = values.find(name);
        if (it == values.end()) throw std::runtime_error("Missing separator properties for " + name);
        result.push_back(it->second);
    }
    return result;
}

}
