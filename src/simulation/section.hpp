#pragma once
#include "model/thermo.hpp"
#include "io/stream.hpp"
#include "model/outlet.hpp"
#include <functional>
#include <optional>

namespace ccr {
class GasTransport;
enum class PressureModel {fixed,load_dependent};
struct SiteActivityLaw {
    std::array<double,5> acid_coefficients{},metal_coefficients{};
    double acid_base=1,metal_base=1,metal_multiplier=1;
    SiteActivities evaluate(double coke_wt_percent) const;
};
SiteActivityLaw load_site_activity_law(const Snapshot&,int bed);
struct SectionBedSettings {
    double catalyst_weight_kg=0;
    double pressure_drop_Pa=0,upstream_pressure_drop_Pa=0;
    std::optional<double> reheat_temperature_K;
    double upstream_inlet_gap_resistance_per_m4=0;
    std::optional<double> heater_efficiency=std::nullopt;
    double reaction_path_length_m=0,pressure_drop_factor=1;
};
struct SectionSettings {
    double particle_density_kg_m3=560,void_fraction=.6;
    double catalyst_circulation_kg_h=1200,regenerated_coke_wt_percent=0;
    double coc_absolute_tolerance_wt_percent=1e-5,coc_relative_tolerance=1e-5;
    std::size_t coc_max_iterations=12;
    // 0=strict. Positive values opt into signed algebraic continuation of
    // C6+ traces; no clipping, normalization or stoichiometric changes.
    double signed_trace_fraction_limit=0;
    double outlet_trace_cleanup_fraction_limit=0;
    CokeConsumption coke_consumption=CokeConsumption::fixed;
    PressureModel pressure_model=PressureModel::fixed;
    MaterialOptions integration;
    std::vector<SectionBedSettings> beds;
    std::optional<double> particle_diameter_m;
    struct ActivityDistribution {
        double minimum_activity=1,coke_response=0,exponent=1;
        BedActivityProfile at_coke(double coke_wt_percent) const;
    } activity_distribution;
};
struct RecycleSettings {
    double hydrogen_to_feed_ratio=0;
    double first_bed_temperature_K=0, separator_temperature_K=0, separator_pressure_Pa=0;
    double separator_efficiency=1;
    double hot_end_approach_K=0;
    double effluent_resistance_per_m4=0, suction_resistance_per_m4=0, discharge_resistance_per_m4=0;
    double flow_absolute_tolerance_kmol_h=1e-5, flow_relative_tolerance=1e-5, pressure_tolerance_Pa=1;
    std::size_t max_iterations=30;
    struct ProductState { double temperature_K, pressure_Pa; };
    std::optional<ProductState> product;
    struct Isomerization {
        std::array<double, 2> c4_and_c5_intercepts{}, c4_and_c5_slopes{};
        std::array<double, 7> olefin_fractions{};
        bool changed_A8_factors=false;
    };
    std::optional<Isomerization> psep_isomerization;
};
struct SectionFiles {
    std::filesystem::path mechanism,kinetics,thermo,molecular_weights,units_reference;
    SectionSettings settings;
    std::optional<RecycleSettings> recycle;
    std::filesystem::path separator_properties, calibration, calibration_reference;
    std::filesystem::path refsrk_components, refsrk_interactions_directory;
    std::vector<std::string> changed_external_factors;
    std::filesystem::path recycle_initialization;
    std::filesystem::path recycle_initialization_output;
};
SectionFiles load_section_settings(const std::filesystem::path&);
void apply_recycle_calibration(SectionFiles&,Snapshot&,const Network&);
std::vector<double> load_molecular_weights(const std::filesystem::path&,const Network&);
struct CokeIteration {
    double assumed_coc=0,predicted_coc=0,coke_kg_h=0;
    SiteActivities activities;
};
struct SectionBedResult {
    AdiabaticResult state;
    double inlet_temperature_K=0,inlet_pressure_Pa=0,reached_pressure_Pa=0;
    double loaded_volume_m3=0,inlet_coc=0,outlet_coc=0,coke_kg_h=0;
    double heater_duty_W=0,removed_coke_enthalpy_W=0;
    double inlet_mass_kg_s=0,upstream_pressure_drop_Pa=0,upstream_inlet_gap_Pa=0;
    double inlet_molar_flow_kmol_s=0;
    bool coke_converged=false;
    std::vector<CokeIteration> iterations;
    std::vector<SelectivityRecord> selectivity_imports;
};
struct SectionResult {
    bool complete=false;
    std::string stop_reason;
    std::vector<SectionBedResult> beds;
    std::vector<double> inlet_flows_kmol_s,outlet_flows_kmol_s;
    OutletTraceCorrection outlet_trace_correction;
    double outlet_temperature_K=0,outlet_pressure_Pa=0,total_coke_kmol_s=0,total_coke_kg_h=0;
    double carbon_residual_kmol_atoms_s=0,hydrogen_residual_kmol_atoms_s=0;
    double mass_residual_kg_h=0,energy_residual_W=0,total_heater_duty_W=0;
};
using SectionProgress=std::function<void(std::size_t bed,const SectionBedResult&)>;
// Sequential CCR, no interstage feed/recycle. Coke is withdrawn by component
// accounting only; no separator or stabilizer is simulated.
SectionResult solve_section(const Network&,const Snapshot&,const IdealGasThermo&,
    const std::vector<double>& molecular_weights,const SectionSettings&,const Stream&,
    const SectionProgress& = {},const std::vector<double>& initial_outlet_coc = {},
    const GasTransport* = nullptr);
void write_section_stream(std::ostream&,const Network&,const SectionResult&);
void write_section_report(std::ostream&,const Network&,const std::vector<double>& molecular_weights,
                          const SectionSettings&,const SectionResult&);
}
