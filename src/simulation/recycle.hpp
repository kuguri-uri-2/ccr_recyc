#pragma once

#include "model/psep.hpp"

namespace ccr {

struct RecycleIteration {
    double bed_pressure_Pa = 0, pressure_residual_Pa = 0;
    double assumed_recycle_kmol_h = 0, calculated_recycle_kmol_h = 0;
    double component_residual_kmol_h = 0, scaled_component_residual = 0;
    double gas_hydrogen_fraction = 0;
};

struct RecycleResult {
    bool complete = false;
    bool manual_initialization = false;
    std::string stop_reason;
    SectionResult section;
    std::vector<double> fresh_kmol_s, assumed_kmol_s, recycle_kmol_s, net_gas_kmol_s, liquid_kmol_s;
    std::vector<std::string> product_species;
    std::vector<double> separator_inlet_kmol_s;
    std::vector<RecycleIteration> iterations;
    double target_hydrogen_kmol_s = 0;
    double separator_recycle_kmol_s = 0, isomd_hydrogen_kmol_s = 0;
    double preheat_temperature_K = 0, compressor_suction_Pa = 0, compressor_discharge_Pa = 0;
    double carbon_residual_kmol_s = 0, hydrogen_residual_kmol_s = 0, mass_residual_kg_h = 0;
    std::optional<double> first_heater_duty_W;
    std::optional<double> product_vapor_fraction;
    std::optional<RecycleInitialization> next_initialization;
};

using RecycleProgress = std::function<void(std::size_t iteration, const RecycleIteration&)>;

RecycleResult solve_recycle(const Network&, const Snapshot&, const IdealGasThermo&,
                            const std::vector<double>& molecular_weights,
                            const std::vector<CriticalProperties>&, const SectionSettings&,
                            const RecycleSettings&, const Stream& fresh, const RecycleProgress& = {},
                            const PsepModel* psep = nullptr, const RecycleInitialization* initialization = nullptr);
void write_recycle_report(std::ostream&, const Network&, const Stream&, const RecycleSettings&,
                          const RecycleResult&);
void write_hysys_results(std::ostream&, const Network&, const std::vector<double>& molecular_weights,
                         const std::vector<CriticalProperties>&, const SectionSettings&,
                         const RecycleSettings&, const RecycleResult&);

} // namespace ccr
