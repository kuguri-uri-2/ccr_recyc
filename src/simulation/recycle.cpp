#include "recycle.hpp"
#include "model/hydraulics.hpp"
#include "solvers/recycle.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace ccr {
namespace {

bool positive(double x) { return std::isfinite(x) && x > 0; }
bool nonnegative(double x) { return std::isfinite(x) && x >= 0; }

double total(const std::vector<double>& flows) {
    return std::accumulate(flows.begin(), flows.end(), 0.0);
}

void check_settings(const RecycleSettings& spec, const SectionSettings& section, const IdealGasThermo& thermo) {
    if (section.beds.empty() || !nonnegative(spec.hydrogen_to_feed_ratio) ||
        !positive(spec.first_bed_temperature_K) || !positive(spec.separator_temperature_K) ||
        spec.separator_temperature_K >= spec.first_bed_temperature_K || !positive(spec.separator_pressure_Pa) ||
        !positive(spec.separator_efficiency) || spec.separator_efficiency > 1 ||
        !nonnegative(spec.hot_end_approach_K) || !nonnegative(spec.effluent_resistance_per_m4) ||
        !nonnegative(spec.suction_resistance_per_m4) || !nonnegative(spec.discharge_resistance_per_m4) ||
        !positive(spec.flow_absolute_tolerance_kmol_h) || !nonnegative(spec.flow_relative_tolerance) ||
        !positive(spec.pressure_tolerance_Pa) || !spec.max_iterations)
        throw std::invalid_argument("Invalid recycle settings.");
    if (spec.first_bed_temperature_K < thermo.minimum_temperature_K() ||
        spec.first_bed_temperature_K > thermo.maximum_temperature_K())
        throw ThermoRangeError("First heater setpoint is outside the reactor thermo table.");
    if (spec.product && (!positive(spec.product->temperature_K) || !positive(spec.product->pressure_Pa)))
        throw std::invalid_argument("Invalid liquid product temperature or pressure.");
}

} // namespace

RecycleResult solve_recycle(const Network& net, const Snapshot& parameters, const IdealGasThermo& thermo,
                            const std::vector<double>& mw, const std::vector<CriticalProperties>& properties,
                            const SectionSettings& section, const RecycleSettings& spec, const Stream& fresh,
                            const RecycleProgress& progress, const PsepModel* psep,
                            const RecycleInitialization* initialization) {
    check_settings(spec, section, thermo);
    if (mw.size() != net.species.size() || properties.size() != net.species.size())
        throw std::invalid_argument("Recycle component data do not match the mechanism.");
    if ((psep != nullptr) != spec.psep_isomerization.has_value())
        throw std::invalid_argument("REFSRK PSEP requires both component data and isomerization settings.");
    const auto index = [&](const std::string& name) {
        const auto it = std::find(net.species.begin(), net.species.end(), name);
        if (it == net.species.end()) throw std::invalid_argument("Missing component for recycle: " + name);
        return static_cast<std::size_t>(it - net.species.begin());
    };
    const auto h2 = index("H2"), coke = index("COKE");
    std::optional<GasTransport> gas;
    if (section.particle_diameter_m) gas.emplace(properties, mw, coke);
    const auto atoms = nominal_atom_counts(net);
    const auto& separator_atoms = psep ? psep->atoms : atoms;
    const auto& separator_properties = psep ? psep->properties : properties;
    const auto& separator_mw = psep ? psep->molecular_weights : mw;
    const std::vector<double> no_interactions;
    const auto& kij = psep ? psep->kij : no_interactions;
    const auto separator_h2 = psep ? psep->hydrogen : h2;
    if (!positive(fresh.molar_flow_kmol_h) || !positive(fresh.pressure_kPa) || !positive(fresh.temperature_C + 273.15))
        throw std::invalid_argument("Invalid fresh feed conditions.");

    RecycleResult result;
    result.manual_initialization=initialization!=nullptr;
    result.product_species = psep ? psep->species : net.species;
    double sum = 0;
    for (const auto& name : net.species) {
        const double fraction = fresh.mole_fractions.at(name);
        if (!nonnegative(fraction)) throw std::invalid_argument("Invalid fresh feed fraction: " + name);
        sum += fraction;
        result.fresh_kmol_s.push_back(fraction * fresh.molar_flow_kmol_h / 3600);
    }
    if (!inlet_fractions_close(sum, net.species.size()) || result.fresh_kmol_s[coke] != 0)
        throw std::invalid_argument("Fresh feed fractions must close and contain zero COKE.");

    const double fresh_total = total(result.fresh_kmol_s);
    result.target_hydrogen_kmol_s = spec.hydrogen_to_feed_ratio * fresh_total;
    if (!std::isfinite(result.target_hydrogen_kmol_s) ||
        (result.target_hydrogen_kmol_s == 0 && result.fresh_kmol_s[h2] == 0))
        throw std::invalid_argument("A hydrogen-free fresh feed needs a positive recycle hydrogen target.");
    result.assumed_kmol_s.resize(net.species.size());
    if(initialization&&initialization->recycle_molar_flow_kmol_h) {
        const double flow=*initialization->recycle_molar_flow_kmol_h;
        if(!positive(flow)) throw std::invalid_argument("Initial recycle molar flow must be positive.");
        double fraction_sum=0;
        for(const auto& [name,fraction]:initialization->mole_fractions) {
            if(!nonnegative(fraction)) throw std::invalid_argument("Invalid initial recycle fraction: "+name);
            fraction_sum+=fraction;
            result.assumed_kmol_s[index(name)]=fraction*(flow/3600);
        }
        if(!inlet_fractions_close(fraction_sum,net.species.size())||result.assumed_kmol_s[coke]!=0)
            throw std::invalid_argument("Initial recycle fractions must close and contain zero COKE.");
        if(result.assumed_kmol_s[h2]+result.fresh_kmol_s[h2]<=0)
            throw std::invalid_argument("The initial mixed feed must contain hydrogen.");
    } else {
        // Start with H2 and light paraffins for the verified USER7 domain.
        result.assumed_kmol_s[h2] = result.target_hydrogen_kmol_s;
        for (const auto* name : {"P1", "P2", "P3", "P4", "P5"})
            result.assumed_kmol_s[index(name)] = 0.01 * result.target_hydrogen_kmol_s;
    }
    const auto mass = [&](const std::vector<double>& flows) {
        return std::inner_product(flows.begin(), flows.end(), mw.begin(), 0.0);
    };
    double bed_pressure=spec.separator_pressure_Pa;
    if(initialization&&initialization->first_bed_pressure_kPa) {
        bed_pressure=1000*(*initialization->first_bed_pressure_kPa);
        if(!positive(bed_pressure)) throw std::invalid_argument("Initial first-bed pressure must be positive.");
    } else {
        for (const auto& bed : section.beds) bed_pressure += bed.pressure_drop_Pa + bed.upstream_pressure_drop_Pa;
        const double seed_total = fresh_total + total(result.assumed_kmol_s);
        bed_pressure += reactor_inlet_gap_pressure_drop(spec.effluent_resistance_per_m4, seed_total,
            mass(result.fresh_kmol_s) + mass(result.assumed_kmol_s),
            spec.first_bed_temperature_K, bed_pressure);
    }

    std::vector<double> coc_guesses=initialization?initialization->outlet_coke_wt_percent:std::vector<double>{};
    coc_guesses.reserve(section.beds.size());
    const auto remember_start=[&](double pressure,const std::vector<double>& flows) {
        auto& next=result.next_initialization.emplace();
        next.first_bed_pressure_kPa=pressure/1000;
        const double flow=total(flows);
        if(flow>0) {
            next.recycle_molar_flow_kmol_h=3600*flow;
            for(std::size_t i=0;i<flows.size();++i)
                if(flows[i]>0) next.mole_fractions.emplace(net.species[i],flows[i]/flow);
        }
        for(const auto& bed:result.section.beds) next.outlet_coke_wt_percent.push_back(bed.outlet_coc);
    };
// расчёт с пробным давлением     
    const auto evaluate = [&](double pressure) -> std::optional<detail::RecyclePass> {
        auto mixed = result.fresh_kmol_s;
        for (std::size_t i = 0; i < mixed.size(); ++i) mixed[i] += result.assumed_kmol_s[i];
        const double mixed_total = total(mixed);
        Stream heated;
        heated.temperature_C = spec.first_bed_temperature_K - 273.15;
        heated.pressure_kPa = pressure / 1000;
        heated.molar_flow_kmol_h = mixed_total * 3600;
        for (std::size_t i = 0; i < mixed.size(); ++i)
            heated.mole_fractions.emplace(net.species[i], mixed[i] / mixed_total);
        result.section = solve_section(net, parameters, thermo, mw, section, heated, {}, coc_guesses, gas?&*gas:nullptr);
        if (!result.section.complete) {
            result.stop_reason = result.section.stop_reason;
            return std::nullopt;
        }

        const auto& last = result.section.beds.back();
        const double mean_last_bed_K = (last.inlet_temperature_K + last.state.temperature_K) / 2;
        result.separator_inlet_kmol_s = psep
            ? psep->prepare_effluent(result.section.outlet_flows_kmol_s, mean_last_bed_K, *spec.psep_isomerization)
            : result.section.outlet_flows_kmol_s;
        result.isomd_hydrogen_kmol_s =
            result.separator_inlet_kmol_s[separator_h2] - result.section.outlet_flows_kmol_s[h2];
        auto phases = flash_srk(separator_properties, result.separator_inlet_kmol_s,
                                spec.separator_temperature_K, spec.separator_pressure_Pa,
                                spec.separator_efficiency, kij);
// упрощение: все С9+ переводим в жидкую фазу
        for (std::size_t i = 0; i < separator_atoms.size(); ++i) {
            if (separator_atoms[i][0] < 9) continue;
            phases.liquid_kmol_s[i] += phases.vapor_kmol_s[i];
            phases.vapor_kmol_s[i] = 0;
        }
        result.liquid_kmol_s = std::move(phases.liquid_kmol_s);
// деление газа на возврат и товарный поток        
        const double available_h2 = phases.vapor_kmol_s[separator_h2];
        const double gas_total = total(phases.vapor_kmol_s);
        const double return_fraction = result.target_hydrogen_kmol_s == 0 ? 0
            : (available_h2 > result.target_hydrogen_kmol_s ? result.target_hydrogen_kmol_s / available_h2 : 1);
        result.net_gas_kmol_s = std::move(phases.vapor_kmol_s);
        auto recycle_gas = result.net_gas_kmol_s;
        for (std::size_t i = 0; i < recycle_gas.size(); ++i) {
            recycle_gas[i] *= return_fraction;
            result.net_gas_kmol_s[i] -= recycle_gas[i];
        }
        result.separator_recycle_kmol_s = total(recycle_gas);
        result.recycle_kmol_s = psep ? psep->map_recycle(recycle_gas, mw) : std::move(recycle_gas);
// давление кокс и результат одного прохода        
        const double effluent_gap = reactor_inlet_gap_pressure_drop(spec.effluent_resistance_per_m4,
            total(last.state.material.component_flows_kmol_s), last.inlet_mass_kg_s,
            last.state.temperature_K, last.reached_pressure_Pa);
        const double target_pressure = spec.separator_pressure_Pa + (pressure - last.inlet_pressure_Pa) +
            std::max(effluent_gap, last.inlet_pressure_Pa - last.reached_pressure_Pa);
        coc_guesses.clear();
        for (const auto& bed : result.section.beds) coc_guesses.push_back(bed.outlet_coc);
        return detail::RecyclePass{target_pressure, available_h2, gas_total};
    };
// в iterate_recycle всё крутится пока не докрутится до ошибки или результата    
    if (!detail::iterate_recycle(spec, h2, bed_pressure, result, evaluate, progress, remember_start))
        return result;
// предварительный подогрев 
    result.preheat_temperature_K = result.section.outlet_temperature_K - spec.hot_end_approach_K;
    if (!positive(result.preheat_temperature_K) || result.preheat_temperature_K > spec.first_bed_temperature_K) {
        result.stop_reason = "incompatible_preheat_temperature";
        return result;
    }
    result.compressor_discharge_Pa = bed_pressure;
    if (result.target_hydrogen_kmol_s > 0) {
        const double gas_flow = result.separator_recycle_kmol_s;
        result.compressor_suction_Pa = spec.separator_pressure_Pa - reactor_inlet_gap_pressure_drop(
            spec.suction_resistance_per_m4, gas_flow, mass(result.recycle_kmol_s),
            spec.separator_temperature_K, spec.separator_pressure_Pa);
        result.compressor_discharge_Pa += reactor_inlet_gap_pressure_drop(spec.discharge_resistance_per_m4,
            total(result.section.inlet_flows_kmol_s), mass(result.section.inlet_flows_kmol_s),
            result.preheat_temperature_K, bed_pressure);
        if (!positive(result.compressor_suction_Pa) || result.compressor_discharge_Pa < result.compressor_suction_Pa) {
            result.stop_reason = "incompatible_compressor_pressures";
            return result;
        }
    }
    if (result.compressor_discharge_Pa > fresh.pressure_kPa * 1000) {
        result.stop_reason = "insufficient_fresh_feed_pressure";
        return result;
    }
    if (result.preheat_temperature_K >= thermo.minimum_temperature_K())
        result.first_heater_duty_W = thermo.enthalpy_flow(result.section.inlet_flows_kmol_s, spec.first_bed_temperature_K) -
            thermo.enthalpy_flow(result.section.inlet_flows_kmol_s, result.preheat_temperature_K);
// Проверка балансов всей установки 
    auto inventory = result.fresh_kmol_s;
    for (double& value : inventory) value = -value;
    inventory[coke] += result.section.total_coke_kmol_s;
    auto balance = elemental_flows(net, inventory);
    double mass_residual = mass(inventory);
    for (std::size_t i = 0; i < separator_atoms.size(); ++i) {
        const double product = result.net_gas_kmol_s[i] + result.liquid_kmol_s[i];
        balance[0] += product * separator_atoms[i][0];
        balance[1] += product * separator_atoms[i][1];
        mass_residual += product * separator_mw[i];
    }
    result.carbon_residual_kmol_s = balance[0];
    result.hydrogen_residual_kmol_s = balance[1];
    result.mass_residual_kg_h = mass_residual * 3600;
// состояние продукта    
    if (spec.product && total(result.liquid_kmol_s) > 0) {
        const auto product = flash_srk(separator_properties, result.liquid_kmol_s,
                                      spec.product->temperature_K, spec.product->pressure_Pa, 1, kij);
        result.product_vapor_fraction = total(product.vapor_kmol_s) / total(result.liquid_kmol_s);
    }
    result.complete = true;
    return result;
}

} // namespace ccr
