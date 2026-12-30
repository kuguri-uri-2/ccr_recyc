#include "io/network.hpp"
#include "io/stream.hpp"
#include "diagnostics/kinetics_audit.hpp"
#include "io/snapshot.hpp"
#include "diagnostics/user1_audit.hpp"
#include "diagnostics/user2_audit.hpp"
#include "diagnostics/user3_audit.hpp"
#include "diagnostics/user4_audit.hpp"
#include "diagnostics/user5_audit.hpp"
#include "diagnostics/user6_audit.hpp"
#include "diagnostics/user7_audit.hpp"
#include "diagnostics/coke_audit.hpp"
#include "model/bed.hpp"
#include "model/thermo.hpp"
#include "simulation/section.hpp"
#include "simulation/recycle.hpp"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <random>
#include <stdexcept>
#include <string>
#include <numeric>

namespace {

// поиск файла настроек 
std::filesystem::path default_recycle_settings(const std::filesystem::path& executable) {
    const std::filesystem::path example = "examples/ccr_recycle_weighted_coke.txt";
    if (std::filesystem::is_regular_file(example)) return example;
    auto directory = std::filesystem::absolute(executable).parent_path();
    while (!directory.empty()) {
        const auto candidate = directory / example;
        if (std::filesystem::is_regular_file(candidate)) return candidate;
        const auto parent = directory.parent_path();
        if (parent == directory) break;
        directory = parent;
    }
    return example;
}

// защита файлов если пути одинаковые или оба файла указывают на одно и то же
void ensure_distinct_paths(const std::filesystem::path& output,
                           const std::filesystem::path& source) {
    if (std::filesystem::weakly_canonical(output) == std::filesystem::weakly_canonical(source)) {
        throw std::runtime_error("Report path must differ from the source path.");
    }
    if (std::filesystem::exists(output) && std::filesystem::exists(source) &&
        std::filesystem::equivalent(output, source)) {
        throw std::runtime_error("Report path refers to the source file.");
    }
}

// создать открыть файл
std::ofstream report_file(const std::filesystem::path& path) {
    if (path.has_parent_path()) std::filesystem::create_directories(path.parent_path());
    std::ofstream output(path);
    if (!output) throw std::runtime_error("Cannot write report: " + path.string());
    output << std::setprecision(16);
    return output;
}

// отправить данные на запись
void finish_report(std::ofstream& report) {
    report.flush();
    if (!report) throw std::runtime_error("Failed while writing the report.");
}

void save_recycle_initialization(const std::filesystem::path& path,const ccr::RecycleInitialization& estimate) {
    if(path.has_parent_path()) std::filesystem::create_directories(path.parent_path());
    auto staging=path;
    staging+=".tmp-"+std::to_string(std::random_device{}());
    if(!std::filesystem::create_directory(staging))
        throw std::runtime_error("Cannot stage recycle initialization: "+path.string());
    const auto staged=staging/"initialization.txt";
    try {
        auto file=report_file(staged);
        ccr::write_recycle_initialization(file,estimate);
        file.close();
        if(!file) throw std::runtime_error("Failed while saving the recycle initialization.");
        std::filesystem::rename(staged,path);
    } catch(...) {
        std::error_code ignored;
        std::filesystem::remove(staged,ignored);
        std::filesystem::remove(staging,ignored);
        throw;
    }
    std::error_code ignored;
    std::filesystem::remove(staging,ignored);
}

int audit(const std::filesystem::path& mechanism, const std::filesystem::path& output) {
    ensure_distinct_paths(output, mechanism);
    const auto network = ccr::load_mechanism(mechanism);
    const auto balances = ccr::audit_elements(network);
    std::size_t reversible = 0, simple = 0, groups = 0, extended = 0;
    std::size_t evaluated = 0, unbalanced = 0, pending = 0;
    std::map<int, std::size_t> classes;
    for (const auto& reaction : network.reactions) {
        reversible += reaction.reversible ? 1 : 0;
        if (reaction.kind == ccr::ReactionKind::simple) ++simple;
        else if (reaction.kind == ccr::ReactionKind::product_groups) ++groups;
        else ++extended;
        ++classes[reaction.user_class];
    }
    for (const auto& balance : balances) {
        if (!balance.evaluable) ++pending;
        else {
            ++evaluated;
            if (std::abs(balance.carbon_residual) > 1e-9 ||
                std::abs(balance.hydrogen_residual) > 1e-9) ++unbalanced;
        }
    }
    auto report = report_file(output);
    report << "CCR NETWORK AUDIT - model development stage\n"
           << "Source: " << mechanism.generic_string() << "\n"
           << "Species: " << network.species.size() << "\n"
           << "Source reactions: " << network.reactions.size() << "\n"
           << "Reversible reactions: " << reversible << "\n"
           << "Simple reactions: " << simple << "\n"
           << "Alternative-product reactions (EXTGRP): " << groups << "\n"
           << "Symbolic extended reactions (EXT1): " << extended << "\n"
           << "Driving force unit declared by source: " << network.driving_force_unit << "\n"
           << "Rate constant time scale declared by source: " << network.rate_constant_time_scale << "\n\n"
           << "C/H channels evaluated: " << evaluated << "\n"
           << "Unbalanced evaluated channels: " << unbalanced << "\n"
           << "Pending symbolic reaction checks: " << pending << "\n"
           << "Formulas: paraffins CnH(2n+2), naphthenes CnH(2n), aromatics CnH(2n-6).\n"
           << "EXTGRP alternatives are checked individually, without assigning product weights.\n"
           << "COKE formula and EXT1 coefficients are not invented or silently substituted.\n"
           << "This report does not evaluate reaction rates or simulate a reactor.\n\n"
           << "USER CLASS COUNTS\n";
    for (const auto& [number, count] : classes) report << "USER" << number << ": " << count << "\n";
    report << "\nREACTIONS\n";
    for (const auto& reaction : network.reactions) {
        report << reaction.index << ". " << reaction.name << " [line " << reaction.source_line
               << ", USER" << reaction.user_class << ", " << ccr::reaction_kind_name(reaction.kind)
               << ", " << (reaction.reversible ? "reversible" : "irreversible") << "]\n"
               << "   " << reaction.source_equation << "\n";
    }
    report << "\nELEMENT CHECK DETAILS\n";
    for (const auto& balance : balances) {
        report << "Reaction " << balance.reaction_index << ", channel " << balance.product_group << ": ";
        if (balance.evaluable) report << "delta C=" << balance.carbon_residual << ", delta H=" << balance.hydrogen_residual;
        else report << "PENDING";
        if (!balance.note.empty()) report << " (" << balance.note << ")";
        report << "\n";
    }
    finish_report(report);
    std::cout << "Loaded " << network.species.size() << " species and " << network.reactions.size()
              << " reactions. Checked " << evaluated << " C/H channels: " << unbalanced
              << " unbalanced; " << pending << " symbolic checks pending.\n"
              << "Report: " << output.generic_string() << "\n";
    return unbalanced ? 1 : 0;
}

int check_input(const std::filesystem::path& mechanism, const std::filesystem::path& input,
                const std::filesystem::path& output) {
    ensure_distinct_paths(output, mechanism);
    ensure_distinct_paths(output, input);
    const auto network = ccr::load_mechanism(mechanism);
    const auto stream = ccr::load_stream(input, network);
    auto report = report_file(output);
    report << "CCR INPUT VALIDATION - no reactor simulation\n"
           << "Source: " << input.generic_string() << "\n"
           << "Status: VALID\n"
           << "Composition basis: mole fraction\n"
           << "Flow basis: total mixture, including hydrogen\n"
           << "Temperature [deg C]: " << stream.temperature_C << "\n"
           << "Absolute pressure [kPa]: " << stream.pressure_kPa << "\n"
           << "Molar flow [kmol/h]: " << stream.molar_flow_kmol_h << "\n\n"
           << "Lump\tMole fraction\tComponent flow [kmol/h]\n";
    double sum = 0.0;
    for (const auto& species : network.species) {
        const auto x = stream.mole_fractions.at(species);
        sum += x;
        report << species << '\t' << x << '\t' << x * stream.molar_flow_kmol_h << '\n';
    }
    report << "\nFraction sum: " << sum << "\n";
    finish_report(report);
    std::cout << "Input valid: " << network.species.size() << " lumps, fraction sum "
              << std::setprecision(16) << sum << ".\nReport: " << output.generic_string() << "\n";
    return 0;
}

int check_kinetics(const std::filesystem::path& mechanism, const std::filesystem::path& input,
                   const std::filesystem::path& output, const std::filesystem::path& units_path = {}) {
    ensure_distinct_paths(output, mechanism);
    ensure_distinct_paths(output, input);
    ccr::Snapshot units;
    if (!units_path.empty()) {
        ensure_distinct_paths(output, units_path);
        units = ccr::load_oomf(units_path);
    }
    auto snapshot = ccr::load_oomf(input, units_path.empty() ? nullptr : &units);
    snapshot.units_reference = units_path.generic_string();
    const auto network = ccr::load_mechanism(mechanism);
    auto report = report_file(output);
    report << "Snapshot: " << input.generic_string() << "\n";
    const auto summary = ccr::audit_kinetic_snapshot(network, snapshot, report);
    finish_report(report);
    std::cout << "Kinetic factors checked: " << summary.forward_checks << " KFWD, "
              << summary.equilibrium_checks << " KEQ; " << summary.mismatches
              << " differences exceed combined tolerances; " << summary.near_zero_differences
              << " near-zero differences retained.\nReport: " << output.generic_string() << "\n";
    return summary.mismatches ? 1 : 0;
}

int check_user1(const std::filesystem::path& mechanism, const std::filesystem::path& input,
                const std::filesystem::path& output, const std::filesystem::path& units_path = {}) {
    ensure_distinct_paths(output, mechanism);
    ensure_distinct_paths(output, input);
    ccr::Snapshot units;
    if (!units_path.empty()) {
        ensure_distinct_paths(output, units_path);
        units = ccr::load_oomf(units_path);
    }
    auto snapshot = ccr::load_oomf(input, units_path.empty() ? nullptr : &units);
    snapshot.units_reference = units_path.generic_string();
    const auto network = ccr::load_mechanism(mechanism);
    auto report = report_file(output);
    report << "Snapshot: " << input.generic_string() << "\n";
    const auto summary = ccr::audit_user1_snapshot(network, snapshot, report);
    finish_report(report);
    std::cout << "USER1 rates checked: " << summary.checks << "; " << summary.mismatches
              << " differences exceed combined tolerances. Max absolute error: "
              << summary.max_absolute_error << ".\nReport: " << output.generic_string() << "\n";
    return summary.mismatches ? 1 : 0;
}

int check_user2(const std::filesystem::path& mechanism, const std::filesystem::path& input,
                const std::filesystem::path& output, const std::filesystem::path& units_path = {}) {
    ensure_distinct_paths(output, mechanism);
    ensure_distinct_paths(output, input);
    ccr::Snapshot units;
    if (!units_path.empty()) {
        ensure_distinct_paths(output, units_path);
        units = ccr::load_oomf(units_path);
    }
    auto snapshot = ccr::load_oomf(input, units_path.empty() ? nullptr : &units);
    snapshot.units_reference = units_path.generic_string();
    const auto network = ccr::load_mechanism(mechanism);
    auto report = report_file(output);
    report << "Snapshot: " << input.generic_string() << "\n";
    const auto summary = ccr::audit_user2_snapshot(network, snapshot, report);
    finish_report(report);
    std::cout << "USER2 rates checked: " << summary.checks << "/" << summary.candidates
              << "; " << summary.excluded_invalid_states << " invalid source states excluded; "
              << summary.mismatches << " differences exceed combined tolerances. Max absolute error: "
              << summary.max_absolute_error << ".\nReport: " << output.generic_string() << "\n";
    return summary.mismatches || summary.excluded_invalid_states ? 1 : 0;
}

int check_user3(const std::filesystem::path& mechanism, const std::filesystem::path& input,
                const std::filesystem::path& output, const std::filesystem::path& units_path = {}) {
    ensure_distinct_paths(output, mechanism);
    ensure_distinct_paths(output, input);
    ccr::Snapshot units;
    if (!units_path.empty()) {
        ensure_distinct_paths(output, units_path);
        units = ccr::load_oomf(units_path);
    }
    auto snapshot = ccr::load_oomf(input, units_path.empty() ? nullptr : &units);
    snapshot.units_reference = units_path.generic_string();
    const auto network = ccr::load_mechanism(mechanism);
    auto report = report_file(output);
    report << "Snapshot: " << input.generic_string() << "\n";
    const auto summary = ccr::audit_user3_snapshot(network, snapshot, report);
    finish_report(report);
    std::cout << "USER3 rates checked: " << summary.checks << "/" << summary.candidates
              << "; " << summary.excluded_invalid_states << " invalid source states excluded; "
              << summary.mismatches << " differences exceed combined tolerances. Max absolute error: "
              << summary.max_absolute_error << ".\nReport: " << output.generic_string() << "\n";
    return summary.mismatches || summary.excluded_invalid_states ? 1 : 0;
}

int check_user4(const std::filesystem::path& mechanism, const std::filesystem::path& input,
                const std::filesystem::path& output, const std::filesystem::path& units_path = {}) {
    ensure_distinct_paths(output, mechanism);
    ensure_distinct_paths(output, input);
    ccr::Snapshot units;
    if (!units_path.empty()) {
        ensure_distinct_paths(output, units_path);
        units = ccr::load_oomf(units_path);
    }
    auto snapshot = ccr::load_oomf(input, units_path.empty() ? nullptr : &units);
    snapshot.units_reference = units_path.generic_string();
    const auto network = ccr::load_mechanism(mechanism);
    auto report = report_file(output);
    report << "Snapshot: " << input.generic_string() << "\n";
    const auto summary = ccr::audit_user4_snapshot(network, snapshot, report);
    finish_report(report);
    std::cout << "USER4 rates checked: " << summary.checks << "/" << summary.candidates
              << "; " << summary.excluded_invalid_states << " invalid source states excluded; "
              << summary.mismatches << " differences exceed combined tolerances. Max absolute error: "
              << summary.max_absolute_error << ".\nReport: " << output.generic_string() << "\n";
    return summary.mismatches || summary.excluded_invalid_states ? 1 : 0;
}

int check_user5(const std::filesystem::path& mechanism, const std::filesystem::path& input,
                const std::filesystem::path& output, const std::filesystem::path& units_path = {}) {
    ensure_distinct_paths(output, mechanism);
    ensure_distinct_paths(output, input);
    ccr::Snapshot units;
    if (!units_path.empty()) {
        ensure_distinct_paths(output, units_path);
        units = ccr::load_oomf(units_path);
    }
    auto snapshot = ccr::load_oomf(input, units_path.empty() ? nullptr : &units);
    snapshot.units_reference = units_path.generic_string();
    const auto network = ccr::load_mechanism(mechanism);
    auto report = report_file(output);
    report << "Snapshot: " << input.generic_string() << "\n";
    const auto summary = ccr::audit_user5_snapshot(network, snapshot, report);
    finish_report(report);
    std::cout << "USER5: " << summary.checks << "/" << summary.candidates << " rate checks, "
              << summary.product_coefficient_checks << " CPC checks; " << summary.mismatches << " rate differences, "
              << summary.product_coefficient_mismatches << " CPC differences, " << summary.excluded_invalid_states << " invalid source states.\n"
              << "Negative reference RATE traces retained: " << summary.negative_reference_rates
              << "; explicit selectivity import max change: " << summary.max_selectivity_import_change
              << ". Active PGRP values are calibration inputs, not predicted outputs.\nReport: " << output.generic_string() << '\n';
    return summary.mismatches || summary.product_coefficient_mismatches || summary.excluded_invalid_states ? 1 : 0;
}

int check_user6(const std::filesystem::path& mechanism, const std::filesystem::path& input,
                const std::filesystem::path& output, const std::filesystem::path& units_path = {}) {
    ensure_distinct_paths(output, mechanism);
    ensure_distinct_paths(output, input);
    ccr::Snapshot units;
    if (!units_path.empty()) {
        ensure_distinct_paths(output, units_path);
        units = ccr::load_oomf(units_path);
    }
    auto snapshot = ccr::load_oomf(input, units_path.empty() ? nullptr : &units);
    snapshot.units_reference = units_path.generic_string();
    const auto network = ccr::load_mechanism(mechanism);
    auto report = report_file(output);
    report << "Snapshot: " << input.generic_string() << "\n";
    const auto summary = ccr::audit_user6_snapshot(network, snapshot, report);
    finish_report(report);
    std::cout << "USER6: " << summary.checks << "/" << summary.candidates << " rate checks, "
              << summary.product_coefficient_checks << " CPC checks; " << summary.mismatches << " rate differences, "
              << summary.product_coefficient_mismatches << " CPC differences, " << summary.excluded_invalid_states << " invalid source states.\n"
              << "Max absolute rate error: " << summary.max_absolute_error << "; explicit selectivity import max change: "
              << summary.max_selectivity_import_change << ". Active PGRP values are calibration inputs.\nReport: " << output.generic_string() << '\n';
    return summary.mismatches || summary.product_coefficient_mismatches || summary.excluded_invalid_states ? 1 : 0;
}

int check_user7(const std::filesystem::path& mechanism, const std::filesystem::path& input,
                const std::filesystem::path& output, const std::filesystem::path& units_path = {}) {
    ensure_distinct_paths(output, mechanism);
    ensure_distinct_paths(output, input);
    ccr::Snapshot units;
    if (!units_path.empty()) {
        ensure_distinct_paths(output, units_path);
        units = ccr::load_oomf(units_path);
    }
    auto snapshot = ccr::load_oomf(input, units_path.empty() ? nullptr : &units);
    snapshot.units_reference = units_path.generic_string();
    const auto network = ccr::load_mechanism(mechanism);
    auto report = report_file(output);
    report << "Snapshot: " << input.generic_string() << '\n';
    const auto summary = ccr::audit_user7_snapshot(network, snapshot, report);
    finish_report(report);
    std::cout << "USER7: " << summary.checks << "/" << summary.candidates << " strict rate/source checks; " << summary.mismatches
              << " differences, " << summary.excluded_invalid_states << " invalid source states.\n"
              << "Max absolute rate error: " << summary.max_absolute_error << "; max net-relative error: " << summary.max_net_relative_error
              << ". USER7 absolute tolerance is 1e-20.\nReport: " << output.generic_string() << '\n';
    return summary.mismatches || summary.excluded_invalid_states ? 1 : 0;
}

void usage(std::ostream& out) {
    out << "CCR model development tools (C++17)\n\n"
        << "Usage:\n"
        << "  ccr_model.exe solve-recycle FRESH_FEED.txt OUTPUT_BASE.txt [RECYCLE_SETTINGS.txt] [--hysys-only]\n"
        << "    --hysys-only writes the HYSYS table without the stream and report.\n"
        << "    Successful runs also save OUTPUT_BASE.txt.initialization.txt by default.\n"
        << "  ccr_model.exe adiabatic-ideal-diagnostic MECHANISM.mch PARAMETERS.var INPUT.txt BED VOLUME_m3 THERMO.txt REPORT.txt [UNITS_REFERENCE.var] [--rtol=1e-5]\n"
        << "  ccr_model.exe sources-check MECHANISM.mch SNAPSHOT.var REPORT.txt [UNITS_REFERENCE.var]\n"
        << "  ccr_model.exe material-diagnostic MECHANISM.mch PARAMETERS.var INPUT.txt BED VOLUME_m3 REPORT.txt [UNITS_REFERENCE.var]\n"
        << "  ccr_model.exe coke-check MECHANISM.mch SNAPSHOT.var REPORT.txt [UNITS_REFERENCE.var]\n"
        << "  ccr_model.exe audit MECHANISM.mch REPORT.txt\n"
        << "  ccr_model.exe check-input MECHANISM.mch INPUT.txt REPORT.txt\n\n"
        << "  ccr_model.exe kinetics-check MECHANISM.mch SNAPSHOT.var REPORT.txt [UNITS_REFERENCE.var]\n\n"
        << "  ccr_model.exe user1-check MECHANISM.mch SNAPSHOT.var REPORT.txt [UNITS_REFERENCE.var]\n\n"
        << "  ccr_model.exe user2-check MECHANISM.mch SNAPSHOT.var REPORT.txt [UNITS_REFERENCE.var]\n\n"
        << "  ccr_model.exe user3-check MECHANISM.mch SNAPSHOT.var REPORT.txt [UNITS_REFERENCE.var]\n\n"
        << "  ccr_model.exe user4-check MECHANISM.mch SNAPSHOT.var REPORT.txt [UNITS_REFERENCE.var]\n\n"
        << "  ccr_model.exe user5-check MECHANISM.mch SNAPSHOT.var REPORT.txt [UNITS_REFERENCE.var]\n\n"
        << "  ccr_model.exe user6-check MECHANISM.mch SNAPSHOT.var REPORT.txt [UNITS_REFERENCE.var]\n\n"
        << "  ccr_model.exe user7-check MECHANISM.mch SNAPSHOT.var REPORT.txt [UNITS_REFERENCE.var]\n\n"
        << "Material diagnostic: fixed input T/P, frozen active parameters, all 112 reactions; no energy balance.\n"
        << "user7-check uses a stricter 1e-20 absolute rate tolerance for very small polymerization rates.\n"
        << "user5-check and user6-check use PGRP as calibration inputs and compare calculated product coefficients with CPC.\n"
        << "Rate checks exit 1 on mismatches or incomplete coverage due to invalid source states. See the report.\n";
}

} // namespace

// выбор режима и настроек
int main(int argc, char* argv[]) {
    try {
        const std::string command = argc > 1 ? argv[1] : "";
        const bool solve_recycle = command == "solve-recycle";
        const bool hysys_only = solve_recycle && argc >= 5 && std::string(argv[argc-1]) == "--hysys-only";
        const int solve_argc = argc - (hysys_only ? 1 : 0);
        if(solve_recycle&&(solve_argc==4||solve_argc==5)) {
            const auto config=solve_argc==5?std::filesystem::path(argv[4]):default_recycle_settings(argv[0]);
            auto files=ccr::load_section_settings(config);
            if (!files.recycle)
                throw std::invalid_argument("solve-recycle requires a [recycle] settings block.");
// защита входных файлов чтобы случайно их не переписать                
            const std::filesystem::path output=argv[3],details=std::string(argv[3])+".report.txt";
            const std::filesystem::path hysys_results=std::string(argv[3])+".hysys.txt";
            const auto initialization_output = files.recycle_initialization_output.empty()
                ? std::filesystem::path(std::string(argv[3])+".initialization.txt")
                : files.recycle_initialization_output;
            std::vector<std::filesystem::path> targets;
            if(!hysys_only) targets={output,details};
            targets.push_back(hysys_results);
            targets.push_back(initialization_output);
            for(std::size_t i=0;i<targets.size();++i) {
                const auto& target=targets[i];
                for(std::size_t j=0;j<i;++j) ensure_distinct_paths(target,targets[j]);
                for(const auto& source:{config,std::filesystem::path(argv[2]),files.mechanism,files.kinetics,files.thermo,files.molecular_weights}) ensure_distinct_paths(target,source);
                if(!files.units_reference.empty()) ensure_distinct_paths(target,files.units_reference);
                ensure_distinct_paths(target,files.separator_properties);
                if(!files.recycle_initialization.empty()&&i+1!=targets.size())
                    ensure_distinct_paths(target,files.recycle_initialization);
                if(!files.refsrk_components.empty()) {
                    ensure_distinct_paths(target,files.refsrk_components);
                    for(int i=1;i<=ccr::srkkij_element_count;++i)
                        ensure_distinct_paths(target,ccr::srkkij_element_path(files.refsrk_interactions_directory,i));
                }
                if(!files.calibration.empty()) {
                    ensure_distinct_paths(target,files.calibration);
                    ensure_distinct_paths(target,files.calibration_reference);
                }
            }
// подготовка данных парсинг пирсинг итд приводим данные в божеский вид     
            const auto net=ccr::load_mechanism(files.mechanism);
            ccr::Snapshot units;
            if(!files.units_reference.empty()) units=ccr::load_oomf(files.units_reference);
            auto parameters=ccr::load_oomf(files.kinetics,files.units_reference.empty()?nullptr:&units);
            ccr::apply_recycle_calibration(files,parameters,net);
            if(!files.changed_external_factors.empty()) {
                std::cout<<"Changes to HYSYS factors outside the explicit-feed flowsheet:\n";
                for(const auto& factor:files.changed_external_factors) std::cout<<"  "<<factor<<'\n';
            }
            const auto thermo=ccr::load_ideal_thermo(files.thermo,net);
            const auto mw=ccr::load_molecular_weights(files.molecular_weights,net);
            const auto inlet=ccr::load_stream(argv[2],net);
            const auto properties=ccr::load_critical_properties(files.separator_properties,net);
            std::optional<ccr::PsepModel> psep;
            if(!files.refsrk_components.empty())
                psep=ccr::load_psep_model(net,files.refsrk_components,files.refsrk_interactions_directory);
            std::optional<ccr::RecycleInitialization> initialization;
            if(!files.recycle_initialization.empty()) {
                initialization=ccr::load_recycle_initialization(files.recycle_initialization,net);
                std::cout<<"Recycle initialization file: "<<files.recycle_initialization.generic_u8string()<<'\n';
            }
// вызов расчёта и логи в консоли проги             
            std::cout<<"Initializing recycle from fresh feed "<<inlet.molar_flow_kmol_h<<" kmol/h."<<std::endl;
            const auto progress=[](std::size_t iteration,const ccr::RecycleIteration& step) {
                std::cout<<"Recycle "<<iteration<<": "<<step.calculated_recycle_kmol_h
                         <<" kmol/h, max component error "<<step.component_residual_kmol_h
                         <<" kmol/h, pressure residual "<<step.pressure_residual_Pa/1000<<" kPa"<<std::endl;
            };
            auto result=ccr::solve_recycle(net,parameters,thermo,mw,properties,files.settings,*files.recycle,inlet,
                                          progress,psep?&*psep:nullptr,initialization?&*initialization:nullptr);
// сохранение результата                                           
            if(!hysys_only) {
                auto report=report_file(details);
                report<<"Fresh feed: "<<std::filesystem::path(argv[2]).generic_u8string()<<"\nSettings: "<<config.generic_u8string()
                      <<"\nKinetic parameters: "<<files.kinetics.generic_u8string()<<'\n';
                if(!files.calibration.empty())report<<"Calibration Factors: "<<files.calibration.generic_u8string()<<'\n';
                if(initialization)report<<"Recycle initialization file: "<<files.recycle_initialization.generic_u8string()<<'\n';
                if(psep)report<<"REFSRK components: "<<files.refsrk_components.generic_u8string()
                              <<"\nSRKKIJ exports: "<<files.refsrk_interactions_directory.generic_u8string()<<'\n';
                ccr::write_recycle_report(report,net,inlet,*files.recycle,result);
                ccr::write_section_report(report,net,mw,files.settings,result.section);
                finish_report(report);
            }
            auto tables=report_file(hysys_results);
            ccr::write_hysys_results(tables,net,mw,properties,files.settings,*files.recycle,result);
            finish_report(tables);
            if(!hysys_only) {
                if (!result.complete) {
                    result.section.complete=false;
                    result.section.stop_reason=result.stop_reason;
                }
                auto stream=report_file(output);
                ccr::write_section_stream(stream,net,result.section);
                finish_report(stream);
            }
            if(result.complete&&result.next_initialization) {
                save_recycle_initialization(initialization_output,*result.next_initialization);
                std::cout<<"Saved recycle initialization: "<<std::filesystem::absolute(initialization_output).generic_u8string()<<'\n';
            }
            std::cout<<"Flowsheet: "<<result.stop_reason<<'\n';
            if(result.stop_reason=="incompatible_compressor_pressures"||
               result.stop_reason=="insufficient_fresh_feed_pressure") {
                std::cout<<"Compressor suction/discharge [kPa absolute]: "<<result.compressor_suction_Pa/1000
                         <<" / "<<result.compressor_discharge_Pa/1000<<'\n';
            }
            if(!hysys_only) std::cout<<"Hot outlet: "<<output.generic_u8string()<<'\n';
            std::cout<<"HYSYS-format tables: "<<hysys_results.generic_u8string()<<'\n';
            if(!hysys_only) std::cout<<"Details: "<<details.generic_u8string()<<'\n';
            return result.complete?0:1;
        }
        if(argc>=9&&argc<=11&&std::string(argv[1])=="adiabatic-ideal-diagnostic") {
            for(int i:{2,3,4,7}) ensure_distinct_paths(argv[8],argv[i]);
            ccr::MaterialOptions options;int arguments=argc;
            const std::string last=argv[argc-1];
            if(last.rfind("--rtol=",0)==0) {
                const auto value=last.substr(7);std::size_t end=0;
                options.relative_tolerance=std::stod(value,&end);
                if(end!=value.size()) throw std::runtime_error("Invalid relative integration tolerance.");
                --arguments;
            }
            if(arguments!=9&&arguments!=10) throw std::runtime_error("Unexpected adiabatic command arguments.");
            ccr::Snapshot units;
            if(arguments==10) {ensure_distinct_paths(argv[8],argv[9]);units=ccr::load_oomf(argv[9]);}
            const auto net=ccr::load_mechanism(argv[2]);
            const auto snapshot=ccr::load_oomf(argv[3],arguments==10?&units:nullptr);
            const auto inlet=ccr::load_stream(argv[4],net);
            std::size_t bed_end=0,volume_end=0;
            const int bed=std::stoi(argv[5],&bed_end);const double volume=std::stod(argv[6],&volume_end);
            if(bed_end!=std::string(argv[5]).size()||volume_end!=std::string(argv[6]).size()) throw std::runtime_error("Invalid bed/volume argument.");
            const ccr::BedKinetics model(net,snapshot,bed);const auto thermo=ccr::load_ideal_thermo(argv[7],net);
            std::vector<double> flows;
            for(const auto& name:net.species) flows.push_back(inlet.mole_fractions.at(name)*inlet.molar_flow_kmol_h/3600);
            const auto result=ccr::integrate_adiabatic_ideal(model,thermo,inlet.temperature_C+273.15,inlet.pressure_kPa*1000,flows,volume,options);
            const auto& material=result.material;auto out=report_file(argv[8]);
            out<<"ADIABATIC IDEAL-GAS DIAGNOSTIC - fixed pressure, frozen activities\n"
               <<"Parameters: "<<argv[3]<<"\nComponent enthalpy table: "<<argv[7]<<'\n'
               <<"h(T) includes formation. H=sum(F_i*h_i) is conserved; no second heat-of-reaction term is added.\n"
               <<"Temperature is calculated from the evolving composition; no reference temperature/output profile is read.\n"
               <<"No SRK departure enthalpy, COC/activity feedback, pressure loss, phase split or interstage chain.\n"
               <<"COKE uses the nominal mechanism and tabulated vapor enthalpy, not a catalyst/solid thermal model.\n"
               <<"complete = "<<(material.complete?"true":"false")<<"\nstop_reason = "<<material.stop_reason
               <<"\nrequested_volume_m3 = "<<volume<<"\nreached_volume_m3 = "<<material.reached_volume_m3
               <<"\ninlet_temperature_C = "<<inlet.temperature_C<<"\nreached_temperature_C = "<<result.temperature_K-273.15
               <<"\npressure_kPa = "<<inlet.pressure_kPa<<"\ninlet_enthalpy_W = "<<result.inlet_enthalpy_W
               <<"\nreached_enthalpy_W = "<<result.reached_enthalpy_W<<"\nenergy_residual_W = "<<result.reached_enthalpy_W-result.inlet_enthalpy_W
               <<"\nrelative_integration_tolerance = "<<options.relative_tolerance
               <<"\naccepted_steps = "<<material.accepted_steps<<"\nrejected_steps = "<<material.rejected_steps<<'\n';
            for(const auto& record:model.selectivity_imports()) out<<"SELECTIVITY_IMPORT\t"<<record.reaction<<'\t'<<record.group<<'\t'<<record.raw<<'\t'<<record.used<<'\t'<<record.used-record.raw<<'\n';
            const double total=std::accumulate(material.component_flows_kmol_s.begin(),material.component_flows_kmol_s.end(),0.0);
            const auto element_in=ccr::elemental_flows(net,flows),element_out=ccr::elemental_flows(net,material.component_flows_kmol_s);
            out<<"C_balance_residual_kmol_atoms_s = "<<element_out[0]-element_in[0]<<"\nH_balance_residual_kmol_atoms_s = "<<element_out[1]-element_in[1]
               <<"\ntotal_mechanism_flow_kmol_h = "<<total*3600<<"\nComponent\tInlet_kmol_h\tReached_state_kmol_h\tReached_state_mole_fraction\n";
            for(std::size_t i=0;i<flows.size();++i) out<<net.species[i]<<'\t'<<flows[i]*3600<<'\t'<<material.component_flows_kmol_s[i]*3600<<'\t'<<material.component_flows_kmol_s[i]/total<<'\n';
            finish_report(out);
            std::cout<<"Ideal-gas adiabatic diagnostic: "<<material.stop_reason<<"; "<<material.reached_volume_m3<<" / "<<volume<<" m3; T="<<result.temperature_K-273.15<<" C. Report: "<<argv[8]<<'\n';
            return material.complete?0:1;
        }
        if((argc==5||argc==6)&&std::string(argv[1])=="sources-check") {
            ensure_distinct_paths(argv[4],argv[2]);ensure_distinct_paths(argv[4],argv[3]);
            ccr::Snapshot units;
            if(argc==6) {ensure_distinct_paths(argv[4],argv[5]);units=ccr::load_oomf(argv[5]);}
            const auto snapshot=ccr::load_oomf(argv[3],argc==6?&units:nullptr);
            auto out=report_file(argv[4]);
            const auto a=ccr::audit_sources(ccr::load_mechanism(argv[2]),snapshot,out);finish_report(out);
            std::cout<<"Sources: "<<a.assembly_checks<<" assembly checks, "<<a.assembly_differences<<" differences; "
                     <<a.predicted_checks<<" predictions, "<<a.predicted_differences<<" differences; "<<a.excluded_nodes<<" excluded nodes.\n";
            return a.assembly_differences||a.predicted_differences||a.excluded_nodes?1:0;
        }
        if((argc==8||argc==9)&&std::string(argv[1])=="material-diagnostic") {
            for(int i:{2,3,4}) ensure_distinct_paths(argv[7],argv[i]);
            ccr::Snapshot units;
            if(argc==9) {ensure_distinct_paths(argv[7],argv[8]);units=ccr::load_oomf(argv[8]);}
            const auto net=ccr::load_mechanism(argv[2]);
            const auto snapshot=ccr::load_oomf(argv[3],argc==9?&units:nullptr);
            const auto inlet=ccr::load_stream(argv[4],net);
            std::size_t bed_end=0,volume_end=0;
            const int bed=std::stoi(argv[5],&bed_end);const double volume=std::stod(argv[6],&volume_end);
            if(bed_end!=std::string(argv[5]).size()||volume_end!=std::string(argv[6]).size()) throw std::runtime_error("Invalid bed/volume argument.");
            const ccr::BedKinetics model(net,snapshot,bed);
            std::vector<double> flows;
            for(const auto& name:net.species) flows.push_back(inlet.mole_fractions.at(name)*inlet.molar_flow_kmol_h/3600);
            const auto result=ccr::integrate_material(model,inlet.temperature_C+273.15,inlet.pressure_kPa*1000,flows,volume);
            auto out=report_file(argv[7]);
            out<<"FIXED T/P MATERIAL DIAGNOSTIC - not an adiabatic CCR outlet\n"
               <<"All mechanism reactions; active parameters frozen from: "<<argv[3]<<"\n"
               <<"No exported RATE/KFWD/KEQ/NGEN or composition/temperature profile is used.\n"
               <<"Coke is accumulated as a separate nominal C35.4H33.9 bookkeeping component.\n"
               <<"Mole fractions use the total 50-component mechanism basis, including accumulated Coke.\n"
               <<"No COC/activity feedback, energy balance, pressure loss or phase separation.\n"
               <<"complete = "<<(result.complete?"true":"false")<<"\nstop_reason = "<<result.stop_reason
               <<"\nrequested_volume_m3 = "<<volume<<"\nreached_volume_m3 = "<<result.reached_volume_m3
               <<"\ntemperature_C = "<<inlet.temperature_C<<"\npressure_kPa = "<<inlet.pressure_kPa
               <<"\naccepted_steps = "<<result.accepted_steps<<"\nrejected_steps = "<<result.rejected_steps<<'\n';
            for(const auto& record:model.selectivity_imports()) out<<"SELECTIVITY_IMPORT\t"<<record.reaction<<'\t'<<record.group<<'\t'<<record.raw<<'\t'<<record.used<<'\t'<<record.used-record.raw<<'\n';
            const double total=std::accumulate(result.component_flows_kmol_s.begin(),result.component_flows_kmol_s.end(),0.0);
            auto y=result.component_flows_kmol_s;for(auto& x:y) x/=total;
            const auto sources=model.sources(inlet.temperature_C+273.15,inlet.pressure_kPa*1000,y);
            const auto initial_elements=ccr::elemental_flows(net,flows),final_elements=ccr::elemental_flows(net,result.component_flows_kmol_s);
            out<<"C_balance_residual_kmol_atoms_s = "<<final_elements[0]-initial_elements[0]
               <<"\nH_balance_residual_kmol_atoms_s = "<<final_elements[1]-initial_elements[1]<<'\n';
            out<<"total_mechanism_flow_kmol_h = "<<total*3600<<"\nComponent\tInlet_kmol_h\tReached_state_kmol_h\tReached_state_mole_fraction\tSource_kmol_m3_s\n";
            for(std::size_t i=0;i<flows.size();++i) out<<net.species[i]<<'\t'<<flows[i]*3600<<'\t'<<result.component_flows_kmol_s[i]*3600<<'\t'<<y[i]<<'\t'<<sources[i]<<'\n';
            finish_report(out);
            std::cout<<"Material diagnostic: "<<result.stop_reason<<"; "<<result.reached_volume_m3<<" / "<<volume<<" m3, "<<result.accepted_steps<<" accepted steps. Report: "<<argv[7]<<'\n';
            return result.complete?0:1;
        }
        if ((argc==5||argc==6)&&std::string(argv[1])=="coke-check") {
            ensure_distinct_paths(argv[4],argv[2]); ensure_distinct_paths(argv[4],argv[3]);
            ccr::Snapshot units;
            if(argc==6) { ensure_distinct_paths(argv[4],argv[5]); units=ccr::load_oomf(argv[5]); }
            const auto snapshot=ccr::load_oomf(argv[3],argc==6?&units:nullptr);
            auto report=report_file(argv[4]);
            const auto result=ccr::audit_coke(ccr::load_mechanism(argv[2]),snapshot,report);
            finish_report(report);
            std::cout<<"Coke: "<<result.checks<<" rate checks; "<<result.excluded<<" excluded; "<<result.activity_differences<<" activity differences. Report: "<<argv[4]<<'\n';
            return result.mismatches||result.excluded?1:0;
        }
        if (argc == 2 && (std::string(argv[1]) == "--help" || std::string(argv[1]) == "-h")) {
            usage(std::cout);
            return 0;
        }
        if (argc == 4 && std::string(argv[1]) == "audit") return audit(argv[2], argv[3]);
        if (argc == 5 && std::string(argv[1]) == "check-input") return check_input(argv[2], argv[3], argv[4]);
        if ((argc == 5 || argc == 6) && std::string(argv[1]) == "kinetics-check") {
            return check_kinetics(argv[2], argv[3], argv[4], argc == 6 ? argv[5] : "");
        }
        if ((argc == 5 || argc == 6) && std::string(argv[1]) == "user1-check") {
            return check_user1(argv[2], argv[3], argv[4], argc == 6 ? argv[5] : "");
        }
        if ((argc == 5 || argc == 6) && std::string(argv[1]) == "user2-check") {
            return check_user2(argv[2], argv[3], argv[4], argc == 6 ? argv[5] : "");
        }
        if ((argc == 5 || argc == 6) && std::string(argv[1]) == "user3-check") {
            return check_user3(argv[2], argv[3], argv[4], argc == 6 ? argv[5] : "");
        }
        if ((argc == 5 || argc == 6) && std::string(argv[1]) == "user4-check") {
            return check_user4(argv[2], argv[3], argv[4], argc == 6 ? argv[5] : "");
        }
        if ((argc == 5 || argc == 6) && std::string(argv[1]) == "user5-check") {
            return check_user5(argv[2], argv[3], argv[4], argc == 6 ? argv[5] : "");
        }
        if ((argc == 5 || argc == 6) && std::string(argv[1]) == "user6-check") {
            return check_user6(argv[2], argv[3], argv[4], argc == 6 ? argv[5] : "");
        }
        if ((argc == 5 || argc == 6) && std::string(argv[1]) == "user7-check") {
            return check_user7(argv[2], argv[3], argv[4], argc == 6 ? argv[5] : "");
        }
        usage(std::cerr);
        return 2;
    } catch (const std::exception& error) {
        std::cerr << "Error: " << error.what() << '\n';
        return 1;
    }
}
