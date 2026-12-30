#include "snapshot.hpp"

#include <algorithm>
#include <cctype>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iterator>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace ccr {
namespace {

std::string trim(const std::string& text) {
    const auto start = text.find_first_not_of(" \t\r\n");
    return start == std::string::npos ? std::string{} :
        text.substr(start, text.find_last_not_of(" \t\r\n") - start + 1);
}

std::string upper(std::string text) {
    std::transform(text.begin(), text.end(), text.begin(), [](unsigned char c) {
        return static_cast<char>(std::toupper(c));
    });
    return text;
}

// OOMF uses single quotes around array variable names; ordinary CSV may use double quotes.
std::vector<std::string> fields(const std::string& line) {
    std::vector<std::string> result;
    std::size_t cursor = 0;
    while (true) {
        while (cursor < line.size() && (line[cursor] == ' ' || line[cursor] == '\t')) ++cursor;
        std::string field;
        if (cursor < line.size() && (line[cursor] == '\'' || line[cursor] == '"')) {
            const char quote = line[cursor++];
            bool closed = false;
            while (cursor < line.size()) {
                if (line[cursor] != quote) { field.push_back(line[cursor++]); continue; }
                ++cursor;
                if (cursor < line.size() && line[cursor] == quote) {
                    field.push_back(quote); ++cursor;
                } else { closed = true; break; }
            }
            if (!closed) throw std::runtime_error("Unclosed OOMF field quote.");
            while (cursor < line.size() && std::isspace(static_cast<unsigned char>(line[cursor]))) ++cursor;
            if (cursor < line.size() && line[cursor] != ',') {
                throw std::runtime_error("Unexpected text after an OOMF quoted field.");
            }
        } else {
            const auto end = line.find(',', cursor);
            field = line.substr(cursor, end == std::string::npos ? end : end - cursor);
            cursor = end == std::string::npos ? line.size() : end;
        }
        result.push_back(trim(field));
        if (cursor == line.size()) break;
        ++cursor;
    }
    return result;
}

double number(std::string text) {
    std::replace(text.begin(), text.end(), 'D', 'E');
    std::replace(text.begin(), text.end(), 'd', 'e');
    const char* first=text.data();const char* last=first+text.size();
    // from_chars preserves representable subnormals without treating ERANGE
    // as an exception, and always uses a decimal point regardless of locale.
    // Unlike stod it does not accept a leading '+', so handle that explicitly.
    if(first!=last&&*first=='+') {
        ++first;
        if(first==last||*first=='+'||*first=='-')
            throw std::runtime_error("Invalid OOMF numeric value: '"+text+"'.");
    }
    double value=0;
    const auto parsed=std::from_chars(first,last,value,std::chars_format::general);
    if(parsed.ec==std::errc::result_out_of_range)
        throw std::runtime_error("OOMF numeric value outside representable double range: '"+text+"'.");
    if (parsed.ec!=std::errc{} || parsed.ptr!=last || !std::isfinite(value)) {
        throw std::runtime_error("Expected a finite OOMF numeric value, got '"+text+"'.");
    }
    return value;
}

std::uint32_t uint32_le(const std::vector<unsigned char>& data, std::size_t offset) {
    return std::uint32_t(data.at(offset)) | (std::uint32_t(data.at(offset + 1)) << 8U) |
           (std::uint32_t(data.at(offset + 2)) << 16U) | (std::uint32_t(data.at(offset + 3)) << 24U);
}

Snapshot parse_binary(const std::vector<unsigned char>& data) {
    constexpr std::size_t header = 2048, record_size = 148;
    if (data.size() < header) throw std::runtime_error("Truncated binary OOMF header.");
    const auto count = uint32_le(data, 8);
    if (!count || count > (data.size() - header) / record_size) {
        throw std::runtime_error("Invalid binary OOMF record count.");
    }
    const auto trailer = header + std::size_t(count) * record_size;
    if (trailer + 4 > data.size() || uint32_le(data, trailer) != 0xffffffffU ||
        std::any_of(data.begin() + static_cast<std::ptrdiff_t>(trailer + 4), data.end(),
                    [](unsigned char c) { return c != 0; })) {
        throw std::runtime_error("Unsupported binary OOMF trailer.");
    }
    static_assert(sizeof(double) == 8 && std::numeric_limits<double>::is_iec559,
                  "OOMF requires an IEEE-754 binary64 implementation.");
    Snapshot snapshot;
    snapshot.format = "validated_binary_OOMF_internal_units";
    for (std::uint32_t i = 0; i < count; ++i) {
        const auto offset = header + std::size_t(i) * record_size;
        if (uint32_le(data, offset) != i + 1) throw std::runtime_error("Nonsequential binary OOMF record IDs.");
        std::string name(data.begin() + static_cast<std::ptrdiff_t>(offset + 4),
                         data.begin() + static_cast<std::ptrdiff_t>(offset + 132));
        if (std::any_of(name.begin(), name.end(), [](unsigned char c) { return c < 32 || c > 126; })) {
            throw std::runtime_error("Invalid binary OOMF variable name.");
        }
        name = trim(name);
        if (name.empty()) throw std::runtime_error("Empty binary OOMF variable name.");
        std::uint64_t bits = 0;
        for (unsigned j = 0; j < 8; ++j) bits |= std::uint64_t(data[offset + 140 + j]) << (8U * j);
        double value = 0;
        std::memcpy(&value, &bits, sizeof(value));
        if (!std::isfinite(value)) throw std::runtime_error("Nonfinite binary OOMF value.");
        if (!snapshot.variables.emplace(name, SnapshotVariable{value, {}, false}).second) {
            throw std::runtime_error("Duplicate binary OOMF variable: " + name);
        }
    }
    return snapshot;
}

} // namespace

double Snapshot::value(const std::string& name) const {
    const auto found = variables.find(name);
    if (found == variables.end()) throw std::runtime_error("Missing snapshot variable: " + name);
    return found->second.value;
}

double Snapshot::temperature_K(const std::string& name) const {
    const double t = value(name);
    const auto& unit = variables.at(name).units;
    double result = 0;
    if (format == "validated_binary_OOMF_internal_units" || unit == "K") result = t;
    else if (unit == "C") result = t + 273.15;
    else throw std::runtime_error("No confirmed temperature unit for " + name + "; supply an ASCII units-reference snapshot.");
    if (!(result > 0) || !std::isfinite(result)) throw std::runtime_error("Invalid absolute snapshot temperature.");
    return result;
}

double Snapshot::pressure_Pa(const std::string& name) const {
    const double raw = value(name);
    const auto& unit = variables.at(name).units;
    double pressure = 0;
    if (format == "validated_binary_OOMF_internal_units" || unit == "PA") pressure = raw;
    else if (unit == "KPA") pressure = raw * 1000.0;
    else throw std::runtime_error("No confirmed pressure unit for " + name);
    if (!(pressure > 0) || !std::isfinite(pressure)) throw std::runtime_error("Invalid absolute snapshot pressure.");
    return pressure;
}

double Snapshot::density_kg_m3(const std::string& name) const {
    const double raw = value(name);
    const auto& unit = variables.at(name).units;
    double density = 0;
    if (format == "validated_binary_OOMF_internal_units" || unit == "KG/CUM" || unit == "KG/M3") density = raw;
    else if (unit == "GM/CC" || unit == "G/CM3") density = raw * 1000.0;
    else throw std::runtime_error("No confirmed density unit for " + name);
    if (!(density > 0) || !std::isfinite(density)) throw std::runtime_error("Invalid snapshot density.");
    return density;
}

Snapshot parse_oomf_ascii(std::istream& input, const Snapshot* units_reference) {
    Snapshot snapshot;
    snapshot.format = "ASCII_OOMF_display_units";
    std::string line;
    if (!std::getline(input, line)) throw std::runtime_error("Empty ASCII OOMF file.");
    if (line.rfind("\xef\xbb\xbf", 0) == 0) line.erase(0, 3);
    auto headings = fields(line);
    for (auto& h : headings) h = upper(h);
    const auto column = [&](const std::string& name) {
        const auto it = std::find(headings.begin(), headings.end(), name);
        return it == headings.end() ? headings.size() : static_cast<std::size_t>(it - headings.begin());
    };
    const auto name_column = column("NAME"), value_column = column("VALUE"), unit_column = column("UNITS");
    if (name_column == headings.size() || value_column == headings.size()) {
        throw std::runtime_error("ASCII OOMF requires NAME and VALUE columns.");
    }
    std::size_t line_number = 1;
    while (std::getline(input, line)) {
        ++line_number;
        if (trim(line).empty()) continue;
        try {
            const auto row = fields(line);
            if (row.size() != headings.size()) throw std::runtime_error("Column count differs from the header.");
            const auto& name = row[name_column];
            if (name.empty()) throw std::runtime_error("Empty variable name.");
            SnapshotVariable variable{number(row[value_column]), {}, false};
            if (unit_column < headings.size()) variable.units = upper(row[unit_column]);
            if (variable.units.empty() && units_reference) {
                const auto found = units_reference->variables.find(name);
                if (found != units_reference->variables.end() && !found->second.units.empty()) {
                    variable.units = found->second.units;
                    variable.units_from_reference = true;
                    ++snapshot.inherited_unit_count;
                }
            }
            if (!snapshot.variables.emplace(name, variable).second) throw std::runtime_error("Duplicate variable: " + name);
        } catch (const std::exception& error) {
            throw std::runtime_error("ASCII OOMF line " + std::to_string(line_number) + ": " + error.what());
        }
    }
    if (input.bad() || snapshot.variables.empty()) throw std::runtime_error("Incomplete ASCII OOMF data.");
    return snapshot;
}

Snapshot load_oomf(const std::filesystem::path& path, const Snapshot* units_reference) {
    std::ifstream file(path, std::ios::binary);
    if (!file) throw std::runtime_error("Cannot open OOMF snapshot: " + path.string());
    std::vector<unsigned char> data((std::istreambuf_iterator<char>(file)), std::istreambuf_iterator<char>());
    if (file.bad()) throw std::runtime_error("Cannot read OOMF snapshot: " + path.string());
    if (data.size() >= 4 && data[0] == 0xfe && data[1] == 0xff && data[2] == 0xff && data[3] == 0x7f) {
        return parse_binary(data);
    }
    std::istringstream text(std::string(data.begin(), data.end()));
    return parse_oomf_ascii(text, units_reference);
}

} // namespace ccr
