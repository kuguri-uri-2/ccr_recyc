#include "section.hpp"
#include "model/hydraulics.hpp"
#include "solvers/coke_balance.hpp"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace ccr {
namespace {
void positive(double x,const char* name) {if(!std::isfinite(x)||x<=0) throw std::invalid_argument(std::string("Expected positive ")+name);}
void nonnegative(double x,const char* name) {if(!std::isfinite(x)||x<0) throw std::invalid_argument(std::string("Expected nonnegative ")+name);}
double mass_flow(const std::vector<double>& flows,const std::vector<double>& mw) {
    return 3600*std::inner_product(flows.begin(),flows.end(),mw.begin(),0.0);
}
}
SectionResult solve_section(const Network& net,const Snapshot& parameters,const IdealGasThermo& thermo,
    const std::vector<double>& mw,const SectionSettings& settings,const Stream& inlet,const SectionProgress& progress,
    const std::vector<double>& initial_outlet_coc,const GasTransport* gas) {
    if(settings.beds.empty()||settings.beds.size()>3) throw std::invalid_argument("This section supports one to three beds.");
    if(!initial_outlet_coc.empty()&&initial_outlet_coc.size()!=settings.beds.size())
        throw std::invalid_argument("Initial COC guesses must cover all beds.");
    for(double guess:initial_outlet_coc) nonnegative(guess,"initial COC guess");
    if(mw.size()!=net.species.size()) throw std::invalid_argument("Molecular-weight vector size mismatch.");
    for(double m:mw) positive(m,"component molecular weight");
    positive(settings.particle_density_kg_m3,"particle density");nonnegative(settings.void_fraction,"void fraction");
    if(settings.void_fraction>=1) throw std::invalid_argument("Void fraction must be below one.");
    if(settings.particle_diameter_m&&!gas) throw std::invalid_argument("Automatic bed pressure loss requires gas transport data.");
    positive(settings.catalyst_circulation_kg_h,"catalyst circulation");nonnegative(settings.regenerated_coke_wt_percent,"regenerated coke");
    positive(settings.coc_absolute_tolerance_wt_percent,"COC absolute tolerance");nonnegative(settings.coc_relative_tolerance,"COC relative tolerance");
    if(settings.coc_max_iterations==0) throw std::invalid_argument("Positive COC iteration limit required.");
    if(!std::isfinite(settings.signed_trace_fraction_limit)||settings.signed_trace_fraction_limit<0||settings.signed_trace_fraction_limit>1e-4) throw std::invalid_argument("Invalid signed trace fraction limit.");
    const double trace_limit=settings.signed_trace_fraction_limit;
    if(!std::isfinite(settings.outlet_trace_cleanup_fraction_limit)||settings.outlet_trace_cleanup_fraction_limit<0||settings.outlet_trace_cleanup_fraction_limit>1e-7)
        throw std::invalid_argument("Invalid final outlet trace correction limit (maximum 1e-7).");
    positive(inlet.molar_flow_kmol_h,"inlet molar flow");positive(inlet.pressure_kPa,"inlet pressure");
    const auto found=std::find(net.species.begin(),net.species.end(),"COKE");
    if(found==net.species.end()) throw std::invalid_argument("COKE component required for CCR accounting.");
    const auto coke=static_cast<std::size_t>(found-net.species.begin());
    SectionResult result;
    double sum=0;
    for(const auto& name:net.species) {const double y=inlet.mole_fractions.at(name);nonnegative(y,"inlet fraction");sum+=y;result.inlet_flows_kmol_s.push_back(y*inlet.molar_flow_kmol_h/3600);}
    if(!inlet_fractions_close(sum,net.species.size())) throw std::invalid_argument("Inlet fractions do not close within 1e-7; no normalization is performed.");
    if(result.inlet_flows_kmol_s[coke]!=0) throw std::invalid_argument("Section inlet must have zero COKE; regenerated catalyst COC is a separate setting.");
    auto flows=result.inlet_flows_kmol_s;
    double T=inlet.temperature_C+273.15,P=inlet.pressure_kPa*1000,coc=settings.regenerated_coke_wt_percent;
    const double inlet_energy=thermo.enthalpy_flow(flows,T);
    double coke_energy=0;
    for(std::size_t i=0;i<settings.beds.size();++i) {
        const auto& spec=settings.beds[i];
        positive(spec.catalyst_weight_kg,"bed catalyst weight");nonnegative(spec.pressure_drop_Pa,"bed pressure drop");
        nonnegative(spec.upstream_pressure_drop_Pa,"interstage pressure drop");
        nonnegative(spec.upstream_inlet_gap_resistance_per_m4,"interstage resistance");
        if(i==0&&(spec.reheat_temperature_K||spec.upstream_pressure_drop_Pa!=0||spec.upstream_inlet_gap_resistance_per_m4!=0)) throw std::invalid_argument("First-bed T/P must come from the supplied ready inlet.");
        if((settings.pressure_model==PressureModel::fixed&&spec.upstream_inlet_gap_resistance_per_m4!=0)||
           (settings.pressure_model==PressureModel::load_dependent&&spec.upstream_pressure_drop_Pa!=0))
            throw std::invalid_argument("Conflicting pressure model settings.");
        SectionBedResult bed;
        if(i>0&&settings.pressure_model==PressureModel::load_dependent) {
            const auto& previous=result.beds.back();
            const auto& raw=previous.state.material.component_flows_kmol_s;
            bed.upstream_inlet_gap_Pa=reactor_inlet_gap_pressure_drop(spec.upstream_inlet_gap_resistance_per_m4,
                std::accumulate(raw.begin(),raw.end(),0.0),previous.inlet_mass_kg_s,
                previous.state.temperature_K,previous.reached_pressure_Pa);
            const double next_P=previous.inlet_pressure_Pa-bed.upstream_inlet_gap_Pa;
            bed.upstream_pressure_drop_Pa=P-next_P;
            if(bed.upstream_pressure_drop_Pa<0)throw std::invalid_argument("Inlet-gap resistance implies an interstage pressure gain.");
            P=next_P;
        } else {bed.upstream_pressure_drop_Pa=spec.upstream_pressure_drop_Pa;P-=bed.upstream_pressure_drop_Pa;}
        if(P<=spec.pressure_drop_Pa) throw std::invalid_argument("Section pressure losses exhaust the inlet pressure.");
        bed.inlet_mass_kg_s=mass_flow(flows,mw)/3600;
        bed.inlet_molar_flow_kmol_s=std::accumulate(flows.begin(),flows.end(),0.0);
        if(spec.reheat_temperature_K) {
            bed.heater_duty_W=thermo.enthalpy_flow(flows,*spec.reheat_temperature_K,trace_limit)-thermo.enthalpy_flow(flows,T,trace_limit);
            T=*spec.reheat_temperature_K;
        }
        bed.inlet_temperature_K=T;bed.inlet_pressure_Pa=P;bed.inlet_coc=coc;
        bed.loaded_volume_m3=spec.catalyst_weight_kg/(settings.particle_density_kg_m3*(1-settings.void_fraction));
        std::optional<PackedBedHydraulics> hydraulics;
        if(settings.particle_diameter_m)
            hydraulics.emplace(*gas,bed.loaded_volume_m3,spec.reaction_path_length_m,settings.void_fraction,
                               *settings.particle_diameter_m,spec.pressure_drop_factor);
        const auto law=load_site_activity_law(parameters,static_cast<int>(i+1));
        const auto base=BedKinetics(net,parameters,static_cast<int>(i+1),law.evaluate(coc)).with_catalyst(settings.particle_density_kg_m3,settings.void_fraction);
        bed.selectivity_imports=base.selectivity_imports();
        const double initial_guess=initial_outlet_coc.empty()?coc:std::max(coc,initial_outlet_coc[i]);
        const auto predict_coke=[&](double guess)->std::optional<double> {
            const auto sites=law.evaluate(guess);
            const auto kinetics=base.with_site_activities(sites);
            const auto distribution=settings.activity_distribution.at_coke(guess);
            bed.state=integrate_adiabatic_ideal_pressure_drop(kinetics,thermo,T,P,spec.pressure_drop_Pa,flows,bed.loaded_volume_m3,
                settings.integration,trace_limit,settings.coke_consumption,hydraulics?&*hydraulics:nullptr,distribution);
            bed.coke_kg_h=bed.state.material.component_flows_kmol_s[coke]*3600*mw[coke];
            bed.outlet_coc=coc+100*bed.coke_kg_h/settings.catalyst_circulation_kg_h;
            bed.iterations.push_back({guess,bed.outlet_coc,bed.coke_kg_h,sites});
            if(!bed.state.material.complete) return std::nullopt;
            return bed.outlet_coc;
        };
        bed.coke_converged=detail::solve_coke_balance(initial_guess,settings.coc_absolute_tolerance_wt_percent,
            settings.coc_relative_tolerance,settings.coc_max_iterations,predict_coke);
        flows=bed.state.material.component_flows_kmol_s;
        T=bed.state.temperature_K;
        P=bed.state.outlet_pressure_Pa;
        bed.reached_pressure_Pa=P;
        bed.removed_coke_enthalpy_W=flows[coke]*thermo.enthalpies(T)[coke];
        result.total_coke_kmol_s+=flows[coke];result.total_coke_kg_h+=bed.coke_kg_h;
        coke_energy+=bed.removed_coke_enthalpy_W;result.total_heater_duty_W+=bed.heater_duty_W;
        flows[coke]=0; // explicit withdrawal; accounted in C/H, mass and energy
        coc=bed.outlet_coc;
        result.beds.push_back(std::move(bed));
        const auto& last=result.beds.back();if(progress) progress(i+1,last);
        if(!last.state.material.complete||!last.coke_converged) {
            result.stop_reason="bed_"+std::to_string(i+1)+"_"+(!last.state.material.complete?last.state.material.stop_reason:"coc_iteration_limit");break;
        }
    }
    result.complete=result.beds.size()==settings.beds.size()&&result.beds.back().coke_converged;
    if(result.complete) result.stop_reason="completed";
    if(result.complete) {
        result.outlet_trace_correction=correct_outlet_traces(net,thermo,mw,flows,T,settings.outlet_trace_cleanup_fraction_limit);
        const auto& correction=result.outlet_trace_correction;
        if(!correction.success) {result.complete=false;result.stop_reason="signed_trace_in_final_outlet_"+correction.reason;}
        else if(correction.applied) {
            flows=correction.flows_kmol_s;T=correction.temperature_K;
            result.stop_reason="completed_with_outlet_trace_correction";
        }
    }
    result.outlet_flows_kmol_s=flows;result.outlet_temperature_K=T;result.outlet_pressure_Pa=P;
    auto all_out=flows;all_out[coke]+=result.total_coke_kmol_s;
    const auto input_atoms=elemental_flows(net,result.inlet_flows_kmol_s),output_atoms=elemental_flows(net,all_out);
    result.carbon_residual_kmol_atoms_s=output_atoms[0]-input_atoms[0];result.hydrogen_residual_kmol_atoms_s=output_atoms[1]-input_atoms[1];
    result.mass_residual_kg_h=mass_flow(all_out,mw)-mass_flow(result.inlet_flows_kmol_s,mw);
    result.energy_residual_W=thermo.enthalpy_flow(flows,T,trace_limit)+coke_energy-inlet_energy-result.total_heater_duty_W;
    return result;
}
}
