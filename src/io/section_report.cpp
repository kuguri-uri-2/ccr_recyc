#include "simulation/section.hpp"
#include <cmath>
#include <iomanip>
#include <numeric>
#include <stdexcept>

namespace ccr {
void write_section_stream(std::ostream& out,const Network& net,const SectionResult& r) {
    const double total=std::accumulate(r.outlet_flows_kmol_s.begin(),r.outlet_flows_kmol_s.end(),0.0);
    if(!std::isfinite(total)||total<=0) throw std::invalid_argument("Expected positive output flow");
    out<<std::setprecision(17)<<"# CCR reactor section: "<<(r.complete?"COMPLETE OUTLET":"PARTIAL STATE - not full section outlet")
       <<"\n# Model: ideal-gas energy; coupled COC/site activities; see pressure model in report.\n# complete = "<<(r.complete?"true":"false")
       <<"\n# outlet_trace_correction_applied = "<<(r.outlet_trace_correction.applied?"true":"false")
       <<"\n# stop_reason = "<<r.stop_reason<<"\n# beds_reached = "<<r.beds.size()<<"\n# coke_removed_kg_h = "<<r.total_coke_kg_h
       <<"\ntemperature_C = "<<r.outlet_temperature_K-273.15<<"\npressure_kPa = "<<r.outlet_pressure_Pa/1000
       <<"\nmolar_flow_kmol_h = "<<total*3600<<"\n\n[mole_fractions]\n";
    for(std::size_t i=0;i<net.species.size();++i) out<<net.species[i]<<'\t'<<r.outlet_flows_kmol_s[i]/total<<'\n';
    if(!out) throw std::runtime_error("Failed to write section stream.");
}
void write_section_report(std::ostream& out,const Network& net,const std::vector<double>& mw,const SectionSettings& settings,const SectionResult& r) {
    const auto& flows=r.outlet_flows_kmol_s;
    const double outlet_mass_kg_h=3600*std::inner_product(flows.begin(),flows.end(),mw.begin(),0.0);
    out<<std::setprecision(17)<<"CCR SECTION - ideal-gas enthalpy, stationary COC feedback\ncomplete = "<<(r.complete?"true":"false")
       <<"\nstop_reason = "<<r.stop_reason<<"\nSection boundary: hot outlet before product separation. Coke is removed by component bookkeeping after each bed.\n"
       <<"No interstage injections. Small injections in the reference plant are explicitly outside this closed-section configuration.\n"
       <<(settings.particle_diameter_m ? "Bed pressure losses use Ergun with ideal-gas density and Lucas gas viscosity.\n"
                                        : "Bed pressure losses are prescribed; pressure varies linearly inside each bed.\n")
       <<"Load-dependent interstage model uses RXOPER resistance times outlet moles, inlet mass and ideal-gas outlet molar volume.\n"
       <<"ACID_ACT, METAL_ACT and COC targets are not imported: activities are calculated from predicted accumulated coke.\n"
       <<"Signed trace mode permits bounded internal C6+ continuation.\n"
       <<"A successful final stream must be nonnegative even when internal trace continuation is enabled.\n"
       <<"Final trace projection, if enabled and applied, is separate from kinetics and preserves nominal C/H and gas enthalpy.\n"
       <<"Property-MW mass residual is reported independently; no mass normalization is performed.\n"
       <<"pressure_model = "<<(settings.pressure_model==PressureModel::fixed?"fixed":"load_dependent")<<'\n'
       <<"coke_consumption = "<<(settings.coke_consumption==CokeConsumption::weighted?"weighted":"fixed")<<'\n'
       <<"relative_integration_tolerance = "<<settings.integration.relative_tolerance
       <<"\nsigned_trace_fraction_limit = "<<settings.signed_trace_fraction_limit
       <<"\noutlet_trace_cleanup_fraction_limit = "<<settings.outlet_trace_cleanup_fraction_limit
       <<"\ncatalyst_circulation_kg_h = "<<settings.catalyst_circulation_kg_h<<"\nregenerated_coke_wt_percent = "<<settings.regenerated_coke_wt_percent
       <<"\ntotal_coke_kg_h = "<<r.total_coke_kg_h<<"\noutlet_mass_kg_h = "<<outlet_mass_kg_h
       <<"\nmass_residual_kg_h = "<<r.mass_residual_kg_h<<"\nC_residual_kmol_atoms_s = "<<r.carbon_residual_kmol_atoms_s
       <<"\nH_residual_kmol_atoms_s = "<<r.hydrogen_residual_kmol_atoms_s<<"\nenergy_residual_W = "<<r.energy_residual_W
       <<"\ntotal_interstage_heater_duty_W = "<<r.total_heater_duty_W<<'\n';
    if(settings.particle_diameter_m) out<<"particle_diameter_m = "<<*settings.particle_diameter_m<<'\n';
    const auto& correction=r.outlet_trace_correction;
    out<<"outlet_trace_correction_applied = "<<correction.applied
       <<"\noutlet_trace_correction_reason = "<<correction.reason
       <<"\nraw_negative_outlet_fraction = "<<correction.negative_fraction
       <<"\nraw_outlet_temperature_C = "<<correction.raw_temperature_K-273.15
       <<"\ntrace_correction_mole_change_kmol_s = "<<correction.mole_change_kmol_s
       <<"\ntrace_correction_mass_change_kg_h = "<<correction.mass_change_kg_h
       <<"\ntrace_correction_C_residual_kmol_atoms_s = "<<correction.carbon_residual
       <<"\ntrace_correction_H_residual_kmol_atoms_s = "<<correction.hydrogen_residual
       <<"\ntrace_correction_energy_residual_W = "<<correction.energy_residual_W<<'\n';
    for(std::size_t i=0;i<r.beds.size();++i) {
        const auto& bed=r.beds[i];
        out<<"\nBED "<<i+1;
        if(settings.particle_diameter_m)
            out<<"\nreaction_path_length_m = "<<settings.beds[i].reaction_path_length_m
               <<"\npressure_drop_factor = "<<settings.beds[i].pressure_drop_factor;
        out<<"\nmaterial_complete = "<<bed.state.material.complete<<"\ncoc_converged = "<<bed.coke_converged
           <<"\nloaded_volume_m3 = "<<bed.loaded_volume_m3<<"\nreached_volume_m3 = "<<bed.state.material.reached_volume_m3
           <<"\ninlet_temperature_C = "<<bed.inlet_temperature_K-273.15<<"\noutlet_temperature_C = "<<bed.state.temperature_K-273.15
           <<"\ninlet_pressure_kPa = "<<bed.inlet_pressure_Pa/1000<<"\noutlet_pressure_kPa = "<<bed.reached_pressure_Pa/1000
           <<"\nbed_pressure_drop_kPa = "<<(bed.inlet_pressure_Pa-bed.reached_pressure_Pa)/1000
           <<"\ninlet_mass_kg_s = "<<bed.inlet_mass_kg_s
           <<"\nupstream_pressure_drop_kPa = "<<bed.upstream_pressure_drop_Pa/1000
           <<"\nupstream_inlet_gap_kPa = "<<bed.upstream_inlet_gap_Pa/1000
           <<"\nupstream_inlet_gap_resistance_per_m4 = "<<settings.beds[i].upstream_inlet_gap_resistance_per_m4
           <<"\nnew_coke_kg_h = "<<bed.coke_kg_h<<"\ninlet_coc_wt_percent = "<<bed.inlet_coc<<"\noutlet_coc_wt_percent = "<<bed.outlet_coc
           <<"\nheater_duty_W = "<<bed.heater_duty_W<<"\nremoved_coke_enthalpy_W = "<<bed.removed_coke_enthalpy_W
           <<"\nbed_energy_residual_W = "<<bed.state.reached_enthalpy_W-bed.state.inlet_enthalpy_W
           <<"\naccepted_steps = "<<bed.state.material.accepted_steps<<"\nrejected_steps = "<<bed.state.material.rejected_steps
           <<"\nlargest_negative_internal_mole_fraction = "<<bed.state.material.largest_negative_mole_fraction
           <<"\naccepted_signed_states = "<<bed.state.material.accepted_signed_states
           <<"\nIteration\tAssumed_COC\tPredicted_COC\tAcid_activity\tMetal_activity\tCoke_kg_h\n";
        for(std::size_t j=0;j<bed.iterations.size();++j) {const auto& v=bed.iterations[j];out<<j+1<<'\t'<<v.assumed_coc<<'\t'<<v.predicted_coc<<'\t'<<v.activities.acid<<'\t'<<v.activities.metal<<'\t'<<v.coke_kg_h<<'\n';}
        for(const auto& v:bed.selectivity_imports) out<<"SELECTIVITY_IMPORT\t"<<v.reaction<<'\t'<<v.group<<'\t'<<v.raw<<'\t'<<v.used<<'\t'<<v.used-v.raw<<'\n';
    }
    out<<"\nFINAL COMPONENT FLOWS\nComponent\tFlow_kmol_h\tMolecular_weight_kg_kmol\n";
    for(std::size_t i=0;i<net.species.size();++i) out<<net.species[i]<<'\t'<<r.outlet_flows_kmol_s[i]*3600<<'\t'<<mw[i]<<'\n';
    if(!correction.raw_flows_kmol_s.empty()) {
        out<<"\nRAW AND CORRECTED OUTLET (kmol/s)\nComponent\tRaw\tCorrected\tChange\n";
        for(std::size_t i=0;i<net.species.size();++i)out<<net.species[i]<<'\t'<<correction.raw_flows_kmol_s[i]<<'\t'<<correction.flows_kmol_s[i]<<'\t'<<correction.flows_kmol_s[i]-correction.raw_flows_kmol_s[i]<<'\n';
    }
    if(!out) throw std::runtime_error("Failed to write section report.");
}
}
