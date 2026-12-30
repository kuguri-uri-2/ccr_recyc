#include "model/kinetics.hpp"
#include "diagnostics/kinetics_audit.hpp"
#include "io/network.hpp"
#include "io/snapshot.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>

namespace {

void require(bool condition, const std::string& reason) {
    if (!condition) throw std::runtime_error(reason);
}

void near(double result, double expected, double tolerance, const std::string& reason) {
    require(std::abs(result - expected) <= tolerance, reason);
}

template <class F> void rejected(F operation, const std::string& reason) {
    bool failed = false;
    try { operation(); } catch (const std::exception&) { failed = true; }
    require(failed, reason);
}

void math_checks() {
    const ccr::ArrheniusParameters reference{22.335031265659538, 20129.0};
    near(ccr::forward_constant(reference, 783.15), 0.034472961605948857, 1e-15,
         "Reference KFWD failed; check ln(A), temperature units and Ea/R scaling.");
    near(ccr::forward_constant({std::log(2.0), 400.0 * std::log(2.0)}, 400.0), 1.0, 1e-15,
         "Simple Arrhenius identity failed.");
    require(ccr::forward_constant(reference, 793.15) > ccr::forward_constant(reference, 773.15),
            "Positive activation energy must increase KFWD with temperature.");
    near(ccr::equilibrium_constant({{3.9, -7250, 0, 0}, 38.585}, 783.15),
         0.12654138200620801, 2e-15, "Reference equilibrium factor scaling failed.");
    near(ccr::equilibrium_constant({{std::log(4.0), 0, 0, 0}, 50.0}, 300.0), 2.0, 1e-14,
         "Equilibrium tuning must scale lnK, not multiply K.");
    near(ccr::equilibrium_constant({{1, 200, 40000, 8000000}, 25.0}, 200.0),
         2.7182818284590452354, 1e-14, "Inverse-temperature polynomial powers failed.");
    rejected([&] { ccr::forward_constant(reference, 0); }, "Zero kinetic temperature accepted.");
    rejected([&] { ccr::forward_constant(reference, -1); }, "Negative kinetic temperature accepted.");
    rejected([&] { ccr::forward_constant(reference, std::numeric_limits<double>::quiet_NaN()); }, "NaN temperature accepted.");
    rejected([&] { ccr::forward_constant({std::numeric_limits<double>::infinity(), 1}, 300); }, "Infinite ln(A) accepted.");
    rejected([&] { ccr::forward_constant({1000, 0}, 300); }, "Exponential overflow accepted.");
    rejected([&] { ccr::equilibrium_constant({{0, 0, 0, std::numeric_limits<double>::quiet_NaN()}, 100}, 300); }, "NaN equilibrium coefficient accepted.");
    require(ccr::forward_constant({-1000, 0}, 300) == 0, "Unexpected empirical rate floor.");
}

void ascii_checks() {
    std::istringstream reference_text("NAME,VALUE,SPEC,UNITS\n'TEMP_[1_1]',520,CALC,C\n'NAME,WITH,COMMAS',1,CALC,'*'\n");
    const auto reference = ccr::parse_oomf_ascii(reference_text);
    near(reference.temperature_K("TEMP_[1_1]"), 793.15, 1e-12, "ASCII Celsius conversion failed.");
    require(reference.value("NAME,WITH,COMMAS") == 1, "Single-quoted OOMF names were not parsed.");
    std::istringstream missing_units("NAME,VALUE,SPEC\n'TEMP_[1_1]',500,CALC\n");
    const auto inherited = ccr::parse_oomf_ascii(missing_units, &reference);
    near(inherited.temperature_K("TEMP_[1_1]"), 773.15, 1e-12, "Companion-unit conversion failed.");
    require(inherited.inherited_unit_count == 1 && inherited.variables.at("TEMP_[1_1]").units_from_reference,
            "Unit inference provenance was lost.");
    std::istringstream explicit_kelvin("NAME,VALUE,UNITS\n'TEMP_[1_1]',780,K\n");
    near(ccr::parse_oomf_ascii(explicit_kelvin, &reference).temperature_K("TEMP_[1_1]"), 780, 1e-12,
         "Explicit units must take precedence over companion units.");
    rejected([] { std::istringstream s("NAME,VALUE\nT,500\n"); ccr::parse_oomf_ascii(s).temperature_K("T"); }, "Missing temperature units silently accepted.");
    rejected([] { std::istringstream s("NAME,VALUE\nA,1\nA,2\n"); ccr::parse_oomf_ascii(s); }, "Duplicate OOMF name accepted.");
    rejected([] { std::istringstream s("NAME,VALUE\nA,nan\n"); ccr::parse_oomf_ascii(s); }, "Nonfinite snapshot value accepted.");
    rejected([] { std::istringstream s("NAME,VALUE\n'UNCLOSED,1\n"); ccr::parse_oomf_ascii(s); }, "Invalid OOMF quote accepted.");
    rejected([] { std::istringstream s("NAME,VALUE\nA,1,2\n"); ccr::parse_oomf_ascii(s); }, "Malformed column count accepted.");
    rejected([] { std::istringstream s("NAME,SPEC\nA,CALC\n"); ccr::parse_oomf_ascii(s); }, "Missing VALUE heading accepted.");
    // Actual mycase2 regression: stod throws ERANGE even though this trace
    // and the minimum subnormal remain representable as IEEE-754 doubles.
    std::istringstream tiny_text("NAME,VALUE\nTRACE,-1.792149020442e-318\nMINIMUM,-4.940656458412e-324\nPLUS,+1.25D-3\nZERO,-0\nMAX,1.7976931348623157e308\n");
    const auto tiny=ccr::parse_oomf_ascii(tiny_text);
    require(tiny.value("TRACE")==std::strtod("-1.792149020442e-318",nullptr)&&
            std::fpclassify(tiny.value("TRACE"))==FP_SUBNORMAL,"Signed subnormal trace was rejected or changed.");
    require(tiny.value("MINIMUM")==-std::numeric_limits<double>::denorm_min(),"Minimum subnormal was rounded to zero.");
    require(tiny.value("PLUS")==.00125,"Leading plus/Fortran D exponent failed.");
    require(tiny.value("ZERO")==0&&std::signbit(tiny.value("ZERO")),"Signed zero was lost.");
    require(tiny.value("MAX")==std::numeric_limits<double>::max(),"Maximum finite double failed.");
    for(const auto* invalid:{"1e309","1e-400","-1e-400","inf","+inf","+-1","1.5tail"})
        rejected([&] {std::istringstream s(std::string("NAME,VALUE\nA,")+invalid+"\n");ccr::parse_oomf_ascii(s);},"Invalid/out-of-range number accepted.");
}

void reference_checks(const ccr::Network& network, const ccr::Snapshot& snapshot, double target_C) {
    require(snapshot.variables.size() == 65533, "Incomplete reference snapshot.");
    for (int bed = 1; bed <= 3; ++bed) {
        near(snapshot.temperature_K("RXR" + std::to_string(bed) + ".RXR.BLK.INLET_TEMP"), target_C + 273.15,
             1e-9, "Wrong reference operating temperature.");
    }
    std::ostringstream report;
    const auto result = ccr::audit_kinetic_snapshot(network, snapshot, report);
    require(result.forward_checks == 336 && result.equilibrium_checks == 147, "Incomplete factor check coverage.");
    require(result.mismatches == 0, "Kinetic factors disagree beyond combined numerical tolerances.");
    require(result.near_zero_differences > 0, "Tiny exported discrepancies should remain visible in the audit.");
    std::cout << target_C << " C: " << result.forward_checks << " KFWD, " << result.equilibrium_checks
              << " KEQ checks; " << result.near_zero_differences << " near-zero differences retained.\n";
}

} // namespace

int main(int argc, char* argv[]) {
    try {
        if (argc != 5) throw std::runtime_error("Expected mechanism, 510C binary, 500C ASCII and 520C ASCII paths.");
        math_checks();
        ascii_checks();
        const auto network = ccr::load_mechanism(argv[1]);
        const auto baseline = ccr::load_oomf(argv[2]);
        const auto high = ccr::load_oomf(argv[4]);
        const auto low = ccr::load_oomf(argv[3], &high);
        require(low.inherited_unit_count > 0, "Missing units were not explicitly inherited.");
        reference_checks(network, baseline, 510);
        reference_checks(network, low, 500);
        reference_checks(network, high, 520);
        near(baseline.temperature_K("RXR3.RXR.BLK.OUTLET_TEMP") - 273.15, 436.5327748967922, 1e-9,
             "Baseline binary temperature interpretation failed.");
        near(low.temperature_K("RXR3.RXR.BLK.OUTLET_TEMP") - 273.15, 426.5364538375, 1e-9,
             "500 C reference outlet interpretation failed.");
        near(high.temperature_K("RXR3.RXR.BLK.OUTLET_TEMP") - 273.15, 448.6021248335, 1e-9,
             "520 C reference outlet interpretation failed.");
        std::cout << "Kinetic math, OOMF import and three-regime factor checks passed.\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "Test failure: " << error.what() << '\n';
        return 1;
    }
}
