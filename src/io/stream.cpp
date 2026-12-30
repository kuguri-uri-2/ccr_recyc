#include "stream.hpp"
#include <limits>

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <set>
#include <stdexcept>

namespace ccr {
namespace {

std::string trim(const std::string& text) {
    const auto first = text.find_first_not_of(" \t\r\n");
    if (first == std::string::npos) return {};
    return text.substr(first, text.find_last_not_of(" \t\r\n") - first + 1);
}

std::string uppercase(std::string text) {
    std::transform(text.begin(), text.end(), text.begin(), [](unsigned char c) {
        return static_cast<char>(std::toupper(c));
    });
    return text;
}

[[noreturn]] void fail(std::size_t line, const std::string& reason) {
    throw std::runtime_error("Input line " + std::to_string(line) + ": " + reason);
}

double parse_number(const std::string& text, std::size_t line) {
    auto normalized = text;
    std::replace(normalized.begin(), normalized.end(), ',', '.');
    std::size_t used = 0;
    double value = 0.0;
    try {
        value = std::stod(normalized, &used);
    } catch (const std::exception&) {
        fail(line, "expected a finite number, got '" + text + "'");
    }
    if (used != text.size() || !std::isfinite(value)) {
        fail(line, "expected a finite number, got '" + text + "'");
    }
    return value;
}

// Non-identity hydrocarbon mappings from the HYSYS Catalytic Reformer FDMAP.
const std::map<std::string, std::string> hysys_feed_lumps = {
    {"OL2", "P2"}, {"O3", "P3"},
    {"IP4", "P4"}, {"NP4", "P4"}, {"O4", "P4"},
    {"IP5", "P5"}, {"NP5", "P5"}, {"O5", "P5"},
    {"22DMC4", "MBP6"}, {"23DMC4", "MBP6"}, {"2MC5", "SBP6"}, {"3MC5", "SBP6"},
    {"O6", "NP6"},
    {"22DMC5", "MBP7"}, {"23DMC5", "MBP7"}, {"24DMC5", "MBP7"},
    {"2MC6", "SBP7"}, {"3MC6", "SBP7"}, {"3EC5", "SBP7"}, {"O7", "NP7"},
    {"DMCP", "5N7"}, {"ECP", "5N7"}, {"O8", "NP8"},
    {"ETHYLBEN", "A8"}, {"O-XYLENE", "A8"}, {"M-XYLENE", "A8"}, {"P-XYLENE", "A8"},
};

const std::set<std::string> hysys_zero_only = {
    "H2O", "H2S", "TH4", "TH5", "TH6", "TH7", "SU3", "SU5", "SU7", "SU8", "NH3",
    "NIT4", "NIT5", "BNIT5", "BNIT6", "DIOL4", "DIOL5", "O9", "O10", "O11",
    "O12", "O2", "N2", "CO", "CO2",
};

constexpr std::array<const char*,3> coke_seed_keys = {
    "bed1_outlet_coke_wt_percent","bed2_outlet_coke_wt_percent","bed3_outlet_coke_wt_percent"
};

struct FlowInput {
    std::map<std::string,double> scalars, mole_fractions;
    bool has_composition=false;
};

FlowInput parse_flow_input(std::istream& input,const Network& network,const std::set<std::string>& scalar_names) {
    FlowInput result;
    for (const auto& species : network.species) {
        result.mole_fractions.emplace(uppercase(species), 0.0);
    }
    if (result.mole_fractions.empty()) throw std::runtime_error("Cannot validate a stream against an empty network.");
    std::set<std::string> composition_keys;
    bool in_composition = false;
    std::string line;
    std::size_t number = 0;
    while (std::getline(input, line)) {
        ++number;
        if (number == 1 && line.rfind("\xef\xbb\xbf", 0) == 0) line.erase(0, 3);
        line = trim(line.substr(0, line.find('#')));
        if (line.empty()) continue;
        if (line.front() == '[') {
            if (line != "[mole_fractions]") fail(number, "unknown section '" + line + "'");
            if (in_composition) fail(number, "duplicate mole_fractions section");
            in_composition = true;
            continue;
        }
        if (in_composition && line.back() == '\\') line.pop_back();
        const auto equal = line.find('=');
        const auto separator = equal == std::string::npos
            ? line.find_first_of(in_composition ? " \t" : "\t") : equal;
        if (separator == std::string::npos)
            fail(number, in_composition ? "expected a component name and mole fraction" : "expected a parameter name and value");
        auto key = trim(line.substr(0, separator));
        const double value = parse_number(trim(line.substr(separator + 1)), number);
        if (in_composition) {
            key = uppercase(key);
            if (!composition_keys.insert(key).second) fail(number, "duplicate component '" + key + "'");
            if (value < 0.0 || value > 1.0) fail(number, "mole fraction must be between 0 and 1");
            auto lump = result.mole_fractions.find(key);
            if (lump == result.mole_fractions.end()) {
                const auto mapping = hysys_feed_lumps.find(key);
                if (mapping != hysys_feed_lumps.end()) lump = result.mole_fractions.find(mapping->second);
            }
            if (lump != result.mole_fractions.end()) {
                lump->second += value;
            } else if (hysys_zero_only.count(key)) {
                if (value != 0.0) fail(number, "nonzero HYSYS component '" + key + "' is outside the reactor feed basis");
            } else {
                fail(number, "unknown component '" + key + "'");
            }
        } else {
            if (!scalar_names.count(key)) fail(number, "unknown parameter '" + key + "'");
            if (!result.scalars.emplace(key,value).second) fail(number, "duplicate parameter '" + key + "'");
        }
    }
    if (input.bad()) throw std::runtime_error("Failed while reading the stream file.");
    result.has_composition=!composition_keys.empty();
    return result;
}

void validate_composition(const FlowInput& result) {
    if (!result.has_composition) throw std::runtime_error("No mole fractions supplied.");
    double sum = 0.0;
    for (const auto& [name, fraction] : result.mole_fractions) {
        (void)name;
        sum += fraction;
    }
    if (!inlet_fractions_close(sum, result.mole_fractions.size())) {
        throw std::runtime_error("Mole fractions must sum to 1 (absolute tolerance 1e-7); sum = "
                                 + std::to_string(sum) + ". No normalization was applied.");
    }
}

} // namespace

Stream parse_stream(std::istream& input, const Network& network) {
    auto fields=parse_flow_input(input,network,{"temperature_C","pressure_kPa","molar_flow_kmol_h"});
    for (const auto& key : {"temperature_C", "pressure_kPa", "molar_flow_kmol_h"}) {
        if (!fields.scalars.count(key)) throw std::runtime_error(std::string("Missing input parameter: ") + key);
    }
    const double temperature=fields.scalars.at("temperature_C"),pressure=fields.scalars.at("pressure_kPa");
    const double flow=fields.scalars.at("molar_flow_kmol_h");
    if (temperature <= -273.15) throw std::runtime_error("Temperature must exceed absolute zero.");
    if (pressure <= 0) throw std::runtime_error("Absolute pressure must be positive.");
    if (flow <= 0) throw std::runtime_error("Total molar flow must be positive.");
    validate_composition(fields);
    return {temperature,pressure,flow,std::move(fields.mole_fractions)};
}

bool inlet_fractions_close(double sum, std::size_t count) {
    constexpr double sum_tolerance = 1e-7;
    const double roundoff = std::numeric_limits<double>::epsilon() * count;
    return std::abs(sum - 1.0) <= sum_tolerance + roundoff;
}

Stream load_stream(const std::filesystem::path& path, const Network& network) {
    std::ifstream file(path);
    if (!file) throw std::runtime_error("Cannot open input stream: " + path.string());
    return parse_stream(file, network);
}

RecycleInitialization load_recycle_initialization(const std::filesystem::path& path,const Network& network) {
    std::ifstream file(path);
    if(!file) throw std::runtime_error("Cannot open recycle initialization file: "+path.string());
    std::set<std::string> keys{"first_bed_pressure_kPa","recycle_molar_flow_kmol_h"};
    for(const auto* key:coke_seed_keys) keys.emplace(key);
    auto fields=parse_flow_input(file,network,keys);
    RecycleInitialization result;
    if(const auto pressure=fields.scalars.find("first_bed_pressure_kPa");pressure!=fields.scalars.end()) {
        if(pressure->second<=0) throw std::runtime_error("Initial first-bed pressure must be positive.");
        result.first_bed_pressure_kPa=pressure->second;
    }
    const auto flow=fields.scalars.find("recycle_molar_flow_kmol_h");
    if((flow!=fields.scalars.end())!=fields.has_composition)
        throw std::runtime_error("Supply recycle_molar_flow_kmol_h together with [mole_fractions].");
    if(flow!=fields.scalars.end()) {
        if(flow->second<=0) throw std::runtime_error("Initial recycle molar flow must be positive.");
        validate_composition(fields);
        result.recycle_molar_flow_kmol_h=flow->second;
        result.mole_fractions=std::move(fields.mole_fractions);
    }
    if(!result.first_bed_pressure_kPa&&!result.recycle_molar_flow_kmol_h)
        throw std::runtime_error("Supply an initial first-bed pressure or a recycle flow and composition.");
    std::size_t bed=0;
    for(const auto* key:coke_seed_keys) {
        if(const auto found=fields.scalars.find(key);found!=fields.scalars.end()) {
            if(found->second<0||result.outlet_coke_wt_percent.size()!=bed)
                throw std::runtime_error("Supply nonnegative initial outlet coke values starting from bed 1.");
            result.outlet_coke_wt_percent.push_back(found->second);
        }
        ++bed;
    }
    return result;
}

void write_recycle_initialization(std::ostream& out,const RecycleInitialization& estimate) {
    if(estimate.outlet_coke_wt_percent.size()>coke_seed_keys.size())
        throw std::invalid_argument("Too many bed outlet coke values in recycle initialization.");
    out<<std::setprecision(std::numeric_limits<double>::max_digits10)
       <<"# Initial estimate from the previous calculation. Pressure is absolute.\n";
    if(estimate.first_bed_pressure_kPa)
        out<<"first_bed_pressure_kPa = "<<*estimate.first_bed_pressure_kPa<<'\n';
    for(std::size_t i=0;i<estimate.outlet_coke_wt_percent.size();++i)
        out<<coke_seed_keys[i]<<" = "<<estimate.outlet_coke_wt_percent[i]<<'\n';
    if(estimate.recycle_molar_flow_kmol_h) {
        out<<"recycle_molar_flow_kmol_h = "<<*estimate.recycle_molar_flow_kmol_h<<"\n\n[mole_fractions]\n";
        for(const auto& [name,fraction]:estimate.mole_fractions)
            out<<name<<'\t'<<fraction<<'\n';
    }
    if(!out) throw std::runtime_error("Failed while writing the recycle initialization.");
}

} // namespace ccr
