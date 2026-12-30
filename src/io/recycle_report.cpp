#include "simulation/recycle.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <numeric>
#include <stdexcept>

namespace ccr {
namespace {
double total(const std::vector<double>& flows) {
    return std::accumulate(flows.begin(), flows.end(), 0.0);
}

}

void write_recycle_report(std::ostream& out, const Network& net, const Stream& fresh, const RecycleSettings& spec,
                          const RecycleResult& result) {
    out << std::setprecision(17) << "CCR FLOWSHEET\ncomplete = " << (result.complete ? "true" : "false")
        << "\nstop_reason = " << result.stop_reason
        << "\ninitialization = " << (result.manual_initialization ? "manual starting estimate" :
                                     "recycle H2 target with a light paraffin seed")
        << "\nseparator_model = "
        << (spec.psep_isomerization ? "REFSRK components and constant SRKKIJ, with C4/C5 and olefin distribution"
                                   : "isothermal SRK with zero binary interaction parameters, on kinetic lumps")
        << "\nrecycle_hydrogen_to_fresh_feed_target = " << spec.hydrogen_to_feed_ratio
        << "\nfresh_feed_temperature_C = " << fresh.temperature_C
        << "\nfresh_feed_pressure_kPa = " << fresh.pressure_kPa
        << "\nfresh_feed_kmol_h = " << total(result.fresh_kmol_s) * 3600
        << "\nrecycle_hydrogen_target_kmol_h = " << result.target_hydrogen_kmol_s * 3600
        << "\nseparator_temperature_C = " << spec.separator_temperature_K - 273.15
        << "\nseparator_pressure_kPa = " << spec.separator_pressure_Pa / 1000
        << "\nseparator_murphree_efficiency = " << spec.separator_efficiency
        << "\nrecycle_iterations = " << result.iterations.size()
        << "\nIteration\tBed1_pressure_kPa\tPressure_residual_kPa\tRecycle_in_kmol_h\tRecycle_out_kmol_h"
           "\tMax_component_error_kmol_h\tMax_component_scaled_error\tGas_H2_mole_fraction\n";
    for (std::size_t i = 0; i < result.iterations.size(); ++i) {
        const auto& step = result.iterations[i];
        out << i + 1 << '\t' << step.bed_pressure_Pa / 1000 << '\t' << step.pressure_residual_Pa / 1000
            << '\t' << step.assumed_recycle_kmol_h << '\t' << step.calculated_recycle_kmol_h << '\t'
            << step.component_residual_kmol_h << '\t' << step.scaled_component_residual << '\t' << step.gas_hydrogen_fraction << '\n';
    }
    if (result.complete) {
        out << "\nmixed_feed_kmol_h = " << total(result.section.inlet_flows_kmol_s) * 3600
            << "\nrecycle_kmol_h = " << total(result.recycle_kmol_s) * 3600
            << "\nnet_gas_kmol_h = " << total(result.net_gas_kmol_s) * 3600
            << "\nseparator_liquid_kmol_h = " << total(result.liquid_kmol_s) * 3600
            << "\npreheat_temperature_C = " << result.preheat_temperature_K - 273.15
            << "\nhot_end_approach_C = " << spec.hot_end_approach_K;
        if (spec.psep_isomerization)
            out << "\npsep_feed_kmol_h = " << total(result.separator_inlet_kmol_s) * 3600
                << "\nisomd_generated_hydrogen_kmol_h = " << result.isomd_hydrogen_kmol_s * 3600
                << "\nseparator_recycle_before_flmap_kmol_h = " << result.separator_recycle_kmol_s * 3600;
        if (result.target_hydrogen_kmol_s > 0)
            out << "\ncompressor_suction_kPa = " << result.compressor_suction_Pa / 1000
                << "\ncompressor_discharge_kPa = " << result.compressor_discharge_Pa / 1000;
        out << "\nfirst_heater_duty_W = ";
        if (result.first_heater_duty_W) out << *result.first_heater_duty_W;
        else out << "unavailable (preheat below the reactor enthalpy table)";
        if (result.product_vapor_fraction) {
            out << "\nproduct_temperature_C = " << spec.product->temperature_K - 273.15
                << "\nproduct_pressure_kPa = " << spec.product->pressure_Pa / 1000
                << "\nproduct_vapor_fraction = " << *result.product_vapor_fraction;
        }
        out << "\nflowsheet_C_residual_kmol_atoms_s = " << result.carbon_residual_kmol_s
            << "\nflowsheet_H_residual_kmol_atoms_s = " << result.hydrogen_residual_kmol_s
            << "\nflowsheet_mass_residual_kg_h = " << result.mass_residual_kg_h
            << "\n\nCOMPONENT FLOWS (kmol/h)\nComponent\tFresh_feed\tBed1_inlet\tHot_outlet\tRecycle_to_mixer";
        out << (spec.psep_isomerization ? "\tRecycle_mapped" : "\tRecycle_from_separator\tNet_gas\tSeparator_liquid");
        out << '\n';
        for (std::size_t i = 0; i < net.species.size(); ++i) {
            out << net.species[i] << '\t' << result.fresh_kmol_s[i] * 3600 << '\t'
                << result.section.inlet_flows_kmol_s[i] * 3600 << '\t' << result.section.outlet_flows_kmol_s[i] * 3600
                << '\t' << result.assumed_kmol_s[i] * 3600 << '\t' << result.recycle_kmol_s[i] * 3600;
            if (!spec.psep_isomerization)
                out << '\t' << result.net_gas_kmol_s[i] * 3600 << '\t' << result.liquid_kmol_s[i] * 3600;
            out << '\n';
        }
        if (spec.psep_isomerization) {
            out << "\nPSEP COMPONENT FLOWS (kmol/h)\nComponent\tPsep_feed\tNet_gas\tSeparator_liquid\n";
            for (std::size_t i = 0; i < result.product_species.size(); ++i)
                out << result.product_species[i] << '\t' << result.separator_inlet_kmol_s[i] * 3600 << '\t'
                    << result.net_gas_kmol_s[i] * 3600 << '\t' << result.liquid_kmol_s[i] * 3600 << '\n';
        }
    }
    out << '\n';
    if (!out) throw std::runtime_error("Failed to write recycle report.");
}

void write_hysys_results(std::ostream& out,const Network& net,const std::vector<double>& mw,
        const std::vector<CriticalProperties>& properties,const SectionSettings& section,
        const RecycleSettings& spec,const RecycleResult& result) {
    out<<std::setprecision(16)<<"Status\t"<<result.stop_reason<<'\n';
    const auto value=[&](std::optional<double> x) {
        if(x) out<<*x;
        else out<<"NA";
    };
    if(result.complete) {
        const auto& species=result.product_species.empty()?net.species:result.product_species;
        const double gas_total=total(result.net_gas_kmol_s),liquid_total=total(result.liquid_kmol_s);
        const double liquid_temperature=spec.product?spec.product->temperature_K:spec.separator_temperature_K;
        const double liquid_pressure=spec.product?spec.product->pressure_Pa:spec.separator_pressure_Pa;
        out<<"Stream\tNet H2\tNet Liquid\n"
           <<"Mole [kgmole/h]\t"<<gas_total*3600<<'\t'<<liquid_total*3600<<'\n'
           <<"Temperature [C]\t"<<spec.separator_temperature_K-273.15<<'\t'<<liquid_temperature-273.15<<'\n'
           <<"Pressure [kPa]\t"<<spec.separator_pressure_Pa/1000<<'\t'<<liquid_pressure/1000<<'\n'
           <<"Composition, Mol Frac\t\t\n";
        const auto component=[&](const std::string& label,const std::string& name) {
            out<<label<<'\t';
            const auto found=std::find(species.begin(),species.end(),name);
            if(found==species.end()) {
                out<<"NA\tNA\n";
                return;
            }
            const auto i=static_cast<std::size_t>(found-species.begin());
            value(gas_total>0?std::optional<double>(result.net_gas_kmol_s[i]/gas_total):std::nullopt);
            out<<'\t';
            value(liquid_total>0?std::optional<double>(result.liquid_kmol_s[i]/liquid_total):std::nullopt);
            out<<'\n';
        };
        const std::vector<std::string> hysys_names={
            "H2","P1","P2","OL2","P3","O3","IP4","NP4","O4","IP5","NP5","O5","5N5",
            "MBP6","SBP6","NP6","O6","5N6","A6","6N6","MBP7","SBP7","NP7","O7","5N7","A7","6N7",
            "MBP8","SBP8","NP8","O8","5N8","ETHYLBEN","O-XYLENE","M-XYLENE","P-XYLENE","6N8",
            "IP9","NP9","5N9","A9","6N9","IP10","NP10","5N10","A10","6N10",
            "IP11","NP11","5N11","A11","6N11","P12","N12","A12","P13","N13","A13","P14","N14","A14"
        };
        for(const auto& name:hysys_names) component(name,name);
        for(const auto& name:species)
            if(name!="COKE"&&std::find(hysys_names.begin(),hysys_names.end(),name)==hysys_names.end())
                component(name+" (lump)",name);
        const char* basis=spec.psep_isomerization?"REFSRK components with A8 lump":"Kinetic lumps";
        out<<"Composition basis\t"<<basis<<'\t'<<basis<<'\n';

        std::optional<double> total_absorbed=0,total_fired=0;
        std::vector<std::optional<double>> absorbed,fired;
        for(std::size_t i=0;i<result.section.beds.size();++i) {
            auto duty=i==0?result.first_heater_duty_W:std::optional<double>(result.section.beds[i].heater_duty_W);
            if(duty) *duty*=3600.0/1000;
            absorbed.push_back(duty);
            const auto efficiency=section.beds[i].heater_efficiency;
            fired.push_back(duty&&efficiency?std::optional<double>(*duty / *efficiency):std::nullopt);
            if(duty&&total_absorbed) *total_absorbed+=*duty;
            else total_absorbed.reset();
            if(fired.back()&&total_fired) *total_fired+=*fired.back();
            else total_fired.reset();
        }
        out<<"\nHeater Section\t[kJ/h]\n";
        for(std::size_t i=0;i<fired.size();++i) {
            out<<(i==0?"Charge Heater":"Rx "+std::to_string(i+1)+" Interheater")<<" Fired Duty [kJ/h]\t";
            value(fired[i]);out<<'\n';
        }
        out<<"Total Fired Duty [kJ/h]\t";value(total_fired);out<<'\n';
        for(std::size_t i=0;i<absorbed.size();++i) {
            out<<(i==0?"Charge Heater":"Rx "+std::to_string(i+1)+" Interheater")<<" Absorbed Duty [kJ/h]\t";
            value(absorbed[i]);out<<'\n';
        }
        out<<"Total Absorbed Duty [kJ/h]\t";value(total_absorbed);out<<'\n';

        out<<"\nReactors";
        for(std::size_t i=0;i<result.section.beds.size();++i) out<<"\tRx "<<i+1;
        out<<'\n';
        const auto row=[&](const char* label,const auto& read) {
            out<<label;
            for(const auto& bed:result.section.beds) out<<'\t'<<read(bed);
            out<<'\n';
        };
        row("Inlet Temperature [C]",[](const auto& b){return b.inlet_temperature_K-273.15;});
        row("Outlet Temperature [C]",[](const auto& b){return b.state.temperature_K-273.15;});
        row("Delta T [C]",[](const auto& b){return b.inlet_temperature_K-b.state.temperature_K;});
        row("Inlet Pressure [kPa]",[](const auto& b){return b.inlet_pressure_Pa/1000;});
        row("Outlet Pressure [kPa]",[](const auto& b){return b.reached_pressure_Pa/1000;});
        row("Delta P [kPa]",[](const auto& b){return (b.inlet_pressure_Pa-b.reached_pressure_Pa)/1000;});
        row("Inlet Mole Flow [kgmole/h]",[](const auto& b){return b.inlet_molar_flow_kmol_s*3600;});
        row("Outlet Mole Flow [kgmole/h]",[](const auto& b){return total(b.state.material.component_flows_kmol_s)*3600;});
        row("Residence Time [seconds]",[](const auto& b){return b.state.residence_time_s;});

        const double catalyst_kg=std::accumulate(section.beds.begin(),section.beds.end(),0.0,
            [](double sum,const auto& b){return sum+b.catalyst_weight_kg;});
        const double feed_kg_h=std::inner_product(result.fresh_kmol_s.begin(),result.fresh_kmol_s.end(),mw.begin(),0.0)*3600;
        std::optional<double> lhsv;
        try {
            constexpr double standard_temperature_K=273.15+15.55556;
            constexpr double standard_pressure_Pa=101325;
            lhsv=srk_liquid_volume_flow(properties,result.fresh_kmol_s,standard_temperature_K,standard_pressure_Pa)
                *3600/(catalyst_kg/section.particle_density_kg_m3);
        } catch(const std::runtime_error&) {
            // A missing standard liquid-volume estimate does not affect closure.
        }
        out<<"\nLHSV\t";value(lhsv);out<<"\nWHSV\t"<<feed_kg_h/catalyst_kg
           <<"\nLHSV basis\tSRK liquid at 15.56 C and 101.325 kPa\n"
           <<"Residence time basis\tIntegrated ideal-gas flow through loaded bed volume\n"
           <<"NA\tUnavailable on this model basis or at these conditions\n";
    }
    if(!out) throw std::runtime_error("Failed to write HYSYS-format results.");
}

} // namespace ccr
