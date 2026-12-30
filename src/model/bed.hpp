#pragma once
#include "io/network.hpp"
#include "io/snapshot.hpp"
#include <memory>
#include <array>
#include <ostream>
#include <vector>

namespace ccr {
struct SiteActivities {double acid=1,metal=1;};
enum class CokeConsumption { fixed, weighted };
struct SelectivityRecord {
    std::string reaction;
    std::size_t group;
    double raw,used;
};
// Frozen active kinetic parameters for one bed. No local RATE/KFWD/KEQ/NGEN,
// temperature, pressure or composition is imported into this object.
class BedKinetics {
public:
    BedKinetics(const Network&, const Snapshot& active_parameters, int bed);
    // This overload never reads the exported ACID_ACT/METAL_ACT targets.
    BedKinetics(const Network&, const Snapshot&, int bed, SiteActivities);
    BedKinetics with_site_activities(SiteActivities) const;
    BedKinetics with_catalyst(double particle_density_kg_m3,double void_fraction) const;
    std::vector<double> rates(double temperature_K, double pressure_Pa,
                              const std::vector<double>& mole_fractions) const;
    std::vector<double> sources(double temperature_K, double pressure_Pa,
                                const std::vector<double>& mole_fractions) const;
    std::vector<double> sources_with_signed_traces(double temperature_K,double pressure_Pa,
        const std::vector<double>& mole_fractions,double fraction_limit,
        CokeConsumption = CokeConsumption::fixed,double activity_distribution=1) const;
    std::vector<double> rates_with_signed_traces(double temperature_K,double pressure_Pa,
        const std::vector<double>& mole_fractions,double fraction_limit) const;
    // Algebraic reference audit also permits signed exported roundoff traces.
    std::vector<double> assemble(const std::vector<double>& net_rates) const;
    std::size_t selectivity_roundoff_changes() const;
    const std::vector<SelectivityRecord>& selectivity_imports() const;
private:
    struct Impl;
    std::shared_ptr<const Impl> impl_;
    std::vector<double> evaluate_rates(double,double,const std::vector<double>&,double,
        std::vector<double>* weighted_coke_sources = nullptr,double activity_distribution=1) const;
};
struct SourceAudit {
    std::size_t assembly_checks=0, assembly_differences=0;
    std::size_t predicted_checks=0, predicted_differences=0, excluded_nodes=0;
    std::size_t negative_nodes=0, unclosed_nodes=0;
    double max_assembly_error=0, max_predicted_error=0;
};
SourceAudit audit_sources(const Network&, const Snapshot&, std::ostream&);
std::vector<std::array<double,2>> nominal_atom_counts(const Network&);
std::array<double,2> elemental_flows(const Network&,const std::vector<double>& component_flows);

struct MaterialOptions {
    double relative_tolerance=1e-5;
    double absolute_tolerance_kmol_s=1e-12;
    double initial_step_m3=1e-6;
    double minimum_step_m3=1e-13;
    std::size_t max_attempts=20000;
};
struct MaterialResult {
    std::vector<double> component_flows_kmol_s;
    double reached_volume_m3=0;
    std::size_t accepted_steps=0, rejected_steps=0;
    bool complete=false;
    std::string stop_reason;
    double largest_negative_mole_fraction=0;
    std::size_t accepted_signed_states=0;
};
// Diagnostic ONLY: fixed T/P and frozen activities. F includes a separate
// accumulated Coke component. No separator, energy balance or COC feedback.
MaterialResult integrate_material(const BedKinetics&, double temperature_K,
    double pressure_Pa, const std::vector<double>& inlet_flows_kmol_s,
    double loaded_volume_m3, const MaterialOptions& = {});
}
