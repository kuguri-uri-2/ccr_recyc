#include "io/stream.hpp"

#include <cmath>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

namespace {

void require(bool condition, const std::string& reason) {
    if (!condition) throw std::runtime_error(reason);
}

template <class F> void rejected(F operation, const std::string& reason) {
    bool failed = false;
    try { operation(); } catch (const std::exception&) { failed = true; }
    require(failed, reason);
}

} // namespace

int main(int argc, char* argv[]) {
    try {
        if (argc != 3) throw std::runtime_error("Expected mechanism and reference input paths.");
        const auto network = ccr::load_mechanism(argv[1]);
        const auto reference = ccr::load_stream(argv[2], network);
        require(std::abs(reference.temperature_C - 510.0) < 1e-12, "Wrong reference temperature.");
        require(std::abs(reference.pressure_kPa - 420.8354857876632) < 1e-10, "Wrong reference pressure.");
        require(std::abs(reference.molar_flow_kmol_h - 1416.7410848814804) < 1e-9, "Wrong reference flow.");
        require(std::abs(reference.mole_fractions.at("H2") - 0.6460383066720929) < 1e-14,
                "Wrong reference hydrogen fraction.");
        const std::string prefix = "temperature_C = 510\npressure_kPa = 420\nmolar_flow_kmol_h = 1400\n";
        const auto parse = [&](const std::string& text) {
            std::istringstream input(text);
            return ccr::parse_stream(input, network);
        };
        const auto pure = parse(prefix + "[mole_fractions]\nh2 = 1\n");
        require(pure.mole_fractions.at("H2") == 1.0 && pure.mole_fractions.at("P1") == 0.0,
                "Omitted species should be zero.");
        const auto windows_text = parse(std::string("\xef\xbb\xbf") +
            "# UTF-8 BOM and Windows line endings\r\ntemperature_C = 510\r\n"
            "pressure_kPa = 420\r\nmolar_flow_kmol_h = 1.4e3\r\n[mole_fractions]\r\nH2 = 1\r\n");
        require(windows_text.molar_flow_kmol_h == 1400.0 && windows_text.mole_fractions.at("H2") == 1.0,
                "Windows UTF-8 input or scientific notation failed.");
        const auto excel = parse("temperature_C\t105,7\r\npressure_kPa\t800\r\n"
            "molar_flow_kmol_h\t4,6e2\r\n[mole_fractions]\r\nH2\t0,25\r\nP1\t0.75\r\n");
        require(excel.temperature_C == 105.7 && excel.molar_flow_kmol_h == 460.0 &&
                excel.mole_fractions.at("H2") == 0.25 && excel.mole_fractions.at("P1") == 0.75,
                "Excel tab-separated values or decimal commas were not read.");
        rejected([&] { parse(prefix + "[mole_fractions]\nH2\t0,5.0\nP1\t0,5\n"); },
                 "Mixed decimal separators in one number were accepted.");
        const auto hysys = parse(prefix + "[mole_fractions]\r\n"
            "22DMC4\t0.10\r\n23dmc4\t0.20\r\nMBP6 = 0.05\r\n"
            "O6\t0.15\\\r\n2MC6 0.10\r\n3EC5\t0.15\r\nDMCP\t0.15\r\n"
            "P-XYLENE\t0.10\r\nH2O\t0\r\nH2S\t0\r\nCoke\t0\r\n");
        require(std::abs(hysys.mole_fractions.at("MBP6") - 0.35) < 1e-14 &&
                std::abs(hysys.mole_fractions.at("NP6") - 0.15) < 1e-14 &&
                std::abs(hysys.mole_fractions.at("SBP7") - 0.25) < 1e-14 &&
                std::abs(hysys.mole_fractions.at("5N7") - 0.15) < 1e-14 &&
                std::abs(hysys.mole_fractions.at("A8") - 0.10) < 1e-14,
                "HYSYS paste or group totals are incorrect.");
        rejected([&] { parse(prefix + "[mole_fractions]\nP1\t0.9\nH2O\t0.1\n"); },
                 "An unmapped nonzero HYSYS component was accepted.");
        rejected([&] { parse(prefix + "[mole_fractions]\n22DMC4\t0.5\n22dmc4\t0.5\n"); },
                 "A repeated HYSYS component was accepted.");
        rejected([&] { parse(prefix + "[mole_fractions]\nH2 = -0.1\nP1 = 1.1\n"); }, "Negative fraction accepted.");
        rejected([&] { parse(prefix + "[mole_fractions]\nH2 = 0.6\nP1 = 0.3\n"); }, "Unnormalized input accepted.");
        rejected([&] { parse(prefix + "[mole_fractions]\nUNKNOWN = 1\n"); }, "Unknown lump accepted.");
        rejected([&] { parse(prefix + "[mole_fractions]\nH2 = 0.5\nh2 = 0.5\n"); }, "Duplicate lump accepted.");
        rejected([&] { parse("temperature_C = 510\n[mole_fractions]\nH2 = 1\n"); }, "Missing pressure/flow accepted.");
        rejected([&] { parse("temperature_C = -273.15\npressure_kPa = 420\nmolar_flow_kmol_h = 1\n[mole_fractions]\nH2 = 1\n"); }, "Absolute-zero input accepted.");
        rejected([&] { parse("temperature_C = 510\npressure_kPa = -1\nmolar_flow_kmol_h = 1\n[mole_fractions]\nH2 = 1\n"); }, "Negative absolute pressure accepted.");
        rejected([&] { parse("temperature_C = 510\npressure_kPa = 420\nmolar_flow_kmol_h = 0\n[mole_fractions]\nH2 = 1\n"); }, "Zero flow accepted.");
        rejected([&] { parse(prefix + "[mole_fractions]\nH2 = nan\n"); }, "Nonfinite value accepted.");
        rejected([&] { parse(prefix + "[mole_fractions]\nH2 = 1garbage\n"); }, "Trailing numeric garbage accepted.");
        std::cout << "Stream validation tests passed.\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "Test failure: " << error.what() << '\n';
        return 1;
    }
}
