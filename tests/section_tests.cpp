#include "simulation/section.hpp"
#include "solvers/flow_solver.hpp"
#include "model/hydraulics.hpp"
#include "simulation/recycle.hpp"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <numeric>
#include <sstream>
void check_impl(bool ok,int line){if(!ok)throw std::runtime_error("Section test failed at line "+std::to_string(line));}
#define check(x) check_impl((x),__LINE__)
template<class F> void rejected(F f){bool bad=false;try{f();}catch(const std::exception&){bad=true;}check(bad);}
int main(int argc,char* argv[]){try{
    check(argc>=3&&argc<=5);const auto files=ccr::load_section_settings(argv[1]);
    const auto net=ccr::load_mechanism(files.mechanism);
    auto parameters=ccr::load_oomf(files.kinetics);
    const auto thermo=ccr::load_ideal_thermo(files.thermo,net);
    const auto mw=ccr::load_molecular_weights(files.molecular_weights,net);
    const auto inlet=ccr::load_stream(argv[2],net);
    check(files.settings.beds.size()==3&&files.settings.catalyst_circulation_kg_h==1200);
    check(std::abs(mw.back()-459.364013671875)<1e-9);
    const auto index=[&](const std::string& s){return static_cast<std::size_t>(std::find(net.species.begin(),net.species.end(),s)-net.species.begin());};
    // Independent pressure-law scaling, not an echo of a held-out outlet.
    const double dp=ccr::reactor_inlet_gap_pressure_drop(188.788461535,.5,15,650,420000);
    check(std::abs(ccr::reactor_inlet_gap_pressure_drop(188.788461535,1,30,650,420000)/dp-4)<1e-14);
    check(std::abs(ccr::reactor_inlet_gap_pressure_drop(188.788461535,.5,15,650,840000)/dp-.5)<1e-14);
    rejected([&]{ccr::reactor_inlet_gap_pressure_drop(1,1,1,650,0);});
    // A final projection must retain raw data, nominal atoms and enthalpy.
    std::vector<double> physical;for(const auto& name:net.species)physical.push_back(inlet.mole_fractions.at(name)*inlet.molar_flow_kmol_h/3600);
    const double T=inlet.temperature_C+273.15;
    const auto clean=ccr::correct_outlet_traces(net,thermo,mw,physical,T,1e-9);
    check(clean.success&&!clean.applied&&clean.flows_kmol_s==physical&&clean.temperature_K==T);
    const auto p13=index("P13"),methane=index("P1"),h2=index("H2");
    auto raw=physical;raw[p13]=-2e-10*std::accumulate(raw.begin(),raw.end(),0.0);
    const auto strict=ccr::correct_outlet_traces(net,thermo,mw,raw,T,0);
    check(!strict.success&&!strict.applied&&strict.flows_kmol_s==raw);
    const auto projected=ccr::correct_outlet_traces(net,thermo,mw,raw,T,1e-9);
    check(projected.success&&projected.applied&&projected.raw_flows_kmol_s==raw);
    check(projected.flows_kmol_s[p13]==0&&projected.flows_kmol_s[methane]<raw[methane]&&projected.flows_kmol_s[h2]>raw[h2]);
    check(std::abs(projected.carbon_residual)<1e-14&&std::abs(projected.hydrogen_residual)<1e-14&&std::abs(projected.energy_residual_W)<1e-6);
    check(std::abs(projected.mass_change_kg_h)<1e-8&&std::abs(projected.mole_change_kmol_s)<1e-16);
    check(std::abs(thermo.enthalpy_flow(projected.flows_kmol_s,projected.temperature_K)-thermo.enthalpy_flow(raw,T,1e-9))<1e-6);
    auto bad=raw;bad[p13]*=100;
    const auto over=ccr::correct_outlet_traces(net,thermo,mw,bad,T,1e-9);
    check(!over.success&&!over.applied&&over.flows_kmol_s==bad);
    bad=raw;bad[methane]=0;
    check(!ccr::correct_outlet_traces(net,thermo,mw,bad,T,1e-9).success);
    bad=physical;bad[h2]=-1e-11;
    check(!ccr::correct_outlet_traces(net,thermo,mw,bad,T,1e-9).success);
    rejected([&]{ccr::correct_outlet_traces(net,thermo,mw,raw,T,2e-7);});
    std::vector<double> y;for(const auto& name:net.species)y.push_back(inlet.mole_fractions.at(name));
    const ccr::BedKinetics ordinary(net,parameters,1);
    check(ordinary.rates(783.15,420835,y)==ordinary.rates_with_signed_traces(783.15,420835,y,1e-6));
    auto negative=y;const auto p14=index("P14"),p1=index("P1");
    negative[p1]+=negative[p14]+1e-8;negative[p14]=-1e-8;
    rejected([&]{ordinary.sources(783.15,420835,negative);});
    const auto signed_sources=ordinary.sources_with_signed_traces(783.15,420835,negative,1e-6);
    const auto atoms=ccr::elemental_flows(net,signed_sources);
    check(std::abs(atoms[0])<1e-10&&std::abs(atoms[1])<1e-10);
    auto zero=negative,plus=negative;zero[p14]=0;zero[p1]-=1e-8;plus[p14]=1e-8;plus[p1]-=2e-8;
    const auto negative_rates=ordinary.rates_with_signed_traces(783.15,420835,negative,1e-6);
    const auto zero_rates=ordinary.rates(783.15,420835,zero),positive_rates=ordinary.rates(783.15,420835,plus);
    bool hydrocrack_checked=false;
    for(std::size_t i=0;i<net.reactions.size();++i) if(net.reactions[i].user_class==6&&net.reactions[i].reactants.front().species=="P14") {
        check(negative_rates[i]<0&&std::abs(negative_rates[i]+positive_rates[i]-2*zero_rates[i])<1e-14);hydrocrack_checked=true;
    }
    check(hydrocrack_checked);
    auto exceeded=negative;exceeded[p14]=-2e-6;exceeded[p1]+=2e-6-1e-8;
    rejected([&]{ordinary.sources_with_signed_traces(783.15,420835,exceeded,1e-6);});
    const auto acid_changed=ordinary.with_site_activities({0,0});
    const auto original=ordinary.rates(783.15,420835,y),changed=acid_changed.rates(783.15,420835,y);
    check(original[0]!=0&&changed[0]==0);
    check(ordinary.rates(783.15,420835,y)==original); // immutable compiled model
    // Remove calculated site activities/COC/output targets entirely. Coupled
    // section calculation must require only the base polynomial parameters.
    for(auto it=parameters.variables.begin();it!=parameters.variables.end();) {
        const auto& key=it->first;
        if(key.find(".ACID_ACT")!=std::string::npos||key.find(".METAL_ACT")!=std::string::npos||
           key.find(".COC1")!=std::string::npos||key.find(".ACIDACTR")!=std::string::npos||key.find(".METALACTR")!=std::string::npos||
           key.find(".RATE_")!=std::string::npos||key.find(".NGEN_")!=std::string::npos||key.find(".KFWD_")!=std::string::npos||key.find(".KEQ_")!=std::string::npos||
           key.find(".OUTLET_")!=std::string::npos||key.find(".INLET_")!=std::string::npos) it=parameters.variables.erase(it);else ++it;
    }
    auto inactive=parameters;
    for(int b=1;b<=3;++b)inactive.variables.at("RXR"+std::to_string(b)+".RXR.BLK.GLOBAL_ACTIVITY").value=0;
    auto settings=files.settings;settings.signed_trace_fraction_limit=0;settings.regenerated_coke_wt_percent=1;
    settings.pressure_model=ccr::PressureModel::fixed;
    for(auto& bed:settings.beds)bed.upstream_inlet_gap_resistance_per_m4=0;
    const auto unchanged=ccr::solve_section(net,inactive,thermo,mw,settings,inlet);
    check(unchanged.complete&&unchanged.total_coke_kg_h==0&&unchanged.outlet_flows_kmol_s==unchanged.inlet_flows_kmol_s);
    double losses=0;for(const auto& bed:settings.beds)losses+=bed.pressure_drop_Pa+bed.upstream_pressure_drop_Pa;
    check(std::abs(unchanged.outlet_pressure_Pa-(inlet.pressure_kPa*1000-losses))<1e-8);
    for(const auto& bed:unchanged.beds)check(bed.iterations.size()==1&&bed.outlet_coc==1);
    // Zero-activity transport with load-dependent gaps: inlet pressure is
    // based on the PREVIOUS inlet, not double-counting its bed drop.
    auto hydraulic=files.settings;hydraulic.signed_trace_fraction_limit=0;
    const auto transported=ccr::solve_section(net,inactive,thermo,mw,hydraulic,inlet);
    check(transported.complete&&transported.outlet_flows_kmol_s==physical);
    const auto& b1=transported.beds[0];const auto& b2=transported.beds[1];
    const double expected_gap=ccr::reactor_inlet_gap_pressure_drop(hydraulic.beds[1].upstream_inlet_gap_resistance_per_m4,
        std::accumulate(physical.begin(),physical.end(),0.0),b1.inlet_mass_kg_s,b1.state.temperature_K,b1.reached_pressure_Pa);
    check(std::abs(b2.inlet_pressure_Pa-(b1.inlet_pressure_Pa-expected_gap))<1e-8);
    check(std::abs(b2.upstream_pressure_drop_Pa-(expected_gap-hydraulic.beds[0].pressure_drop_Pa))<1e-8);
    hydraulic.beds[1].upstream_pressure_drop_Pa=10;
    rejected([&]{ccr::solve_section(net,inactive,thermo,mw,hydraulic,inlet);});
    // Small synthetic network: isomerization + aromatic coke. Coke production
    // fixes COC independently of the exported target; COC changes isomer activity.
    auto small=net;small.reactions={net.reactions.front(),net.reactions.back()};
    settings.beds={{22.4,1,0,std::nullopt},{22.4,2,10,inlet.temperature_C+278.15}};
    const auto coupled_settings=settings;
    const auto coupled=ccr::solve_section(small,parameters,thermo,mw,settings,inlet);
    check(coupled.complete&&coupled.total_coke_kg_h>0&&coupled.beds.size()==2);
    check(std::abs(coupled.mass_residual_kg_h)<1e-3&&std::abs(coupled.energy_residual_W)<1e-4);
    check(std::abs(coupled.carbon_residual_kmol_atoms_s)<1e-10&&std::abs(coupled.hydrogen_residual_kmol_atoms_s)<1e-10);
    check(coupled.outlet_flows_kmol_s[index("COKE")]==0);
    double mass=0;
    for(std::size_t i=0;i<coupled.beds.size();++i) {
        const auto& bed=coupled.beds[i];mass+=bed.coke_kg_h;
        check(bed.coke_converged&&bed.iterations.size()>=2);
        check(std::abs(bed.outlet_coc-(1+100*mass/settings.catalyst_circulation_kg_h))<1e-12);
        const auto sites=ccr::load_site_activity_law(parameters,static_cast<int>(i+1)).evaluate(bed.iterations.back().assumed_coc);
        check(sites.acid==bed.iterations.back().activities.acid&&sites.metal==bed.iterations.back().activities.metal);
    }
    std::ostringstream stream;ccr::write_section_stream(stream,net,coupled);std::istringstream readback(stream.str());
    const auto returned=ccr::parse_stream(readback,net);
    check(returned.mole_fractions.at("COKE")==0&&returned.pressure_kPa>0);
    settings.coc_max_iterations=1;
    const auto incomplete=ccr::solve_section(small,parameters,thermo,mw,settings,inlet);
    check(!incomplete.complete&&incomplete.stop_reason=="bed_1_coc_iteration_limit");
    settings=files.settings;settings.catalyst_circulation_kg_h=0;
    rejected([&]{ccr::solve_section(net,parameters,thermo,mw,settings,inlet);});
    // Nonautonomous ODE checks that prescribed pressure/position is evaluated
    // at each implicit step endpoint, rather than always at the inlet.
    ccr::MaterialOptions options;options.relative_tolerance=1e-6;
    const auto variable=ccr::detail::integrate_flows([](double v,const std::vector<double>& f){return std::vector<double>{-v*f[0],v*f[0]};},{1,0},1,options);
    check(variable.complete&&std::abs(variable.component_flows_kmol_s[0]-std::exp(-.5))<.001);
    std::filesystem::create_directories("output");
    {std::ifstream input(argv[1]);std::ofstream bad("output/invalid_ccr_settings.txt");bad<<input.rdbuf()<<"\nunknown_option = 1\n";}
    rejected([&]{ccr::load_section_settings("output/invalid_ccr_settings.txt");});
    std::ofstream report("output/section_unit_validation.txt");ccr::write_section_report(report,net,mw,coupled_settings,coupled);
    std::cout<<"Section tests passed: trace projection/guards, pressure scaling/transport, no target dependency, stationary COC, C/H/mass/energy and stream readback.\n";
    if(argc>=4) {
        auto recycle_files=ccr::load_section_settings(argv[3]);
        check(recycle_files.recycle.has_value());
        auto compact=ccr::load_oomf(recycle_files.kinetics);
        ccr::apply_recycle_calibration(recycle_files,compact,net);
        check(std::abs(compact.value("RXR1.RXR.BLK.GLOBAL_ACTIVITY")-3.583970039)<1e-12);
        check(std::abs(compact.value("RXR2.RXACT.BLK.METDEACTINTER")-1.0121)<1e-12);
        check(std::abs(recycle_files.recycle->suction_resistance_per_m4-486.76102)<1e-8);
        check(std::abs(recycle_files.recycle->separator_efficiency-0.99)<1e-12);
        check(recycle_files.settings.beds.front().heater_efficiency&&
              std::abs(*recycle_files.settings.beds.front().heater_efficiency-0.65)<1e-12);
        for(int bed=1;bed<=3;++bed) {
            const auto law=ccr::load_site_activity_law(compact,bed);
            const ccr::BedKinetics compiled(net,compact,bed,law.evaluate(0));
            const ccr::BedKinetics original_model(net,parameters,bed,law.evaluate(0));
            const auto compact_rates=compiled.rates(T,420835,y);
            const auto reference_rates=original_model.rates(T,420835,y);
            for(std::size_t i=0;i<compact_rates.size();++i)
                check(std::abs(compact_rates[i]-reference_rates[i])<1e-13+1e-8*std::abs(reference_rates[i]));
        }
        const auto properties=ccr::load_critical_properties(recycle_files.separator_properties,net);
        auto spec=*recycle_files.recycle;
        std::vector<double> binary(net.species.size());
        binary[h2]=0.8;
        binary[index("NP8")]=0.2;
        const auto phase=ccr::flash_srk(properties,binary,301.15,350000);
        check(phase.vapor_kmol_s[h2]>0.79&&phase.liquid_kmol_s[index("NP8")]>0.18);
        for(std::size_t i=0;i<binary.size();++i)
            check(std::abs(phase.vapor_kmol_s[i]+phase.liquid_kmol_s[i]-binary[i])<1e-14);
        const auto murphree=ccr::flash_srk(properties,binary,301.15,350000,spec.separator_efficiency);
        check(murphree.vapor_kmol_s[index("NP8")]>phase.vapor_kmol_s[index("NP8")]);
        for(std::size_t i=0;i<binary.size();++i)
            check(std::abs(murphree.vapor_kmol_s[i]+murphree.liquid_kmol_s[i]-binary[i])<1e-14);
        binary[index("NP8")]=0;
        const auto gas=ccr::flash_srk(properties,binary,301.15,350000);
        check(gas.vapor_kmol_s==binary);
        binary[h2]=0;
        binary[index("NP8")]=0.2;
        const auto liquid=ccr::flash_srk(properties,binary,301.15,350000);
        check(liquid.liquid_kmol_s==binary);

        spec.hydrogen_to_feed_ratio=0.2;
        const auto loop=ccr::solve_recycle(small,parameters,thermo,mw,properties,coupled_settings,spec,inlet);
        check(loop.complete&&loop.iterations.size()>1&&loop.recycle_kmol_s[p1]>0);
        check(loop.section.beds.front().state.residence_time_s>0);
        auto reporting_settings=coupled_settings;
        for(auto& bed:reporting_settings.beds)bed.heater_efficiency=0.65;
        std::ostringstream tables;
        ccr::write_hysys_results(tables,small,mw,properties,reporting_settings,spec,loop);
        const auto formatted=tables.str();
        check(formatted.find("Stream\tNet H2\tNet Liquid")!=std::string::npos);
        check(formatted.find("Total Fired Duty [kJ/h]\tNA")==std::string::npos);
        check(formatted.find("OL2\tNA\tNA")!=std::string::npos);
        check(formatted.find("P4 (lump)\t")!=std::string::npos);
        check(formatted.find("Residence Time [seconds]\t")!=std::string::npos);
        if(spec.product)check(loop.product_vapor_fraction&&*loop.product_vapor_fraction>=0&&*loop.product_vapor_fraction<=1);
        check(loop.first_heater_duty_W&&*loop.first_heater_duty_W>0);
        check(std::abs(loop.recycle_kmol_s[h2]-loop.target_hydrogen_kmol_s)<1e-14);
        check(std::abs(loop.carbon_residual_kmol_s)<1e-4&&std::abs(loop.hydrogen_residual_kmol_s)<1e-4);
        for(std::size_t i=0;i<net.species.size();++i) {
            check(std::abs(loop.section.inlet_flows_kmol_s[i]-physical[i]-loop.assumed_kmol_s[i])<1e-14);
            check(std::abs(loop.section.outlet_flows_kmol_s[i]-loop.recycle_kmol_s[i]-
                           loop.net_gas_kmol_s[i]-loop.liquid_kmol_s[i])<1e-14);
        }
        spec.max_iterations=1;
        const auto one_pass=ccr::solve_recycle(small,parameters,thermo,mw,properties,coupled_settings,spec,inlet);
        check(!one_pass.complete&&one_pass.stop_reason=="recycle_iteration_limit");
        const ccr::RecycleInitialization initialization{450,20,{{"H2",0.5},{"P1",0.5}},{}};
        const auto manual=ccr::solve_recycle(small,parameters,thermo,mw,properties,coupled_settings,spec,inlet,
                                             {},nullptr,&initialization);
        check(manual.manual_initialization&&manual.iterations.size()==1);
        check(std::abs(manual.iterations.front().assumed_recycle_kmol_h-20)<1e-10);
        check(std::abs(manual.iterations.front().bed_pressure_Pa-450000)<1e-10);
        check(manual.target_hydrogen_kmol_s==one_pass.target_hydrogen_kmol_s);
        check(manual.next_initialization&&manual.next_initialization->outlet_coke_wt_percent.size()==coupled_settings.beds.size());
        const auto continued=ccr::solve_recycle(small,parameters,thermo,mw,properties,coupled_settings,spec,inlet,
                                                {},nullptr,&*manual.next_initialization);
        check(continued.iterations.size()==1);
        const auto& first=continued.iterations.front();
        check(std::abs(first.assumed_recycle_kmol_h-manual.iterations.front().calculated_recycle_kmol_h)<1e-10);
        check(std::abs(first.bed_pressure_Pa-manual.iterations.front().bed_pressure_Pa-
                      manual.iterations.front().pressure_residual_Pa)<1e-8);
        spec.max_iterations=30;
        spec.hydrogen_to_feed_ratio=0;
        const auto no_return=ccr::solve_recycle(small,parameters,thermo,mw,properties,coupled_settings,spec,inlet);
        check(no_return.complete&&std::accumulate(no_return.recycle_kmol_s.begin(),no_return.recycle_kmol_s.end(),0.0)==0);
        std::cout<<"Recycle tests passed: phase and component balances, hydrogen target, closed mixer, iteration limit, zero return.\n";
    }
    if(argc==5) {
        auto psep_files=ccr::load_section_settings(argv[4]);
        auto compact=ccr::load_oomf(psep_files.kinetics);
        ccr::apply_recycle_calibration(psep_files,compact,net);
        auto ergun=psep_files.settings;
        ergun.beds.resize(1);
        ergun.signed_trace_fraction_limit=0;
        const auto& bed=ergun.beds.front();
        check(ergun.particle_diameter_m&&*ergun.particle_diameter_m==0.00212);
        check(bed.reaction_path_length_m==0.5&&std::abs(bed.pressure_drop_factor-0.1452296819)<1e-10);
        const auto properties=ccr::load_critical_properties(psep_files.separator_properties,net);
        const ccr::GasTransport transport(properties,mw,index("COKE"));
        const double P=inlet.pressure_kPa*1000;
        const auto gas_at_inlet=transport.evaluate(physical,T,P);
        const double void_fraction=ergun.void_fraction, solid=1-void_fraction;
        const double velocity=gas_at_inlet.volume_flow_m3_s*bed.reaction_path_length_m*
            ergun.particle_density_kg_m3*solid/bed.catalyst_weight_kg;
        const double diameter=*ergun.particle_diameter_m;
        const double drop_at_inlet=bed.pressure_drop_factor*bed.reaction_path_length_m/
            std::pow(void_fraction,3)*(150*gas_at_inlet.viscosity_Pa_s*solid*solid*velocity/(diameter*diameter)+
            1.75*gas_at_inlet.density_kg_m3*solid*velocity*velocity/diameter);
        // Isothermal gas at constant composition has dP/dz proportional to 1/P.
        const double exact_pressure=std::sqrt(P*P-2*P*drop_at_inlet);
        const auto with_ergun=ccr::solve_section(net,inactive,thermo,mw,ergun,inlet,{}, {},&transport);
        check(with_ergun.complete&&with_ergun.outlet_flows_kmol_s==physical);
        check(std::abs(with_ergun.outlet_pressure_Pa-exact_pressure)<0.02);
        ergun.beds.front().reaction_path_length_m*=1.5;
        const auto longer=ccr::solve_section(net,inactive,thermo,mw,ergun,inlet,{}, {},&transport);
        check(longer.complete&&longer.outlet_pressure_Pa<with_ergun.outlet_pressure_Pa);
        const auto model=ccr::load_psep_model(net,psep_files.refsrk_components,psep_files.refsrk_interactions_directory);
        const auto component=[&](const std::string& n) {
            const auto found=std::find(model.species.begin(),model.species.end(),n);
            check(found!=model.species.end());
            return static_cast<std::size_t>(found-model.species.begin());
        };
        check(std::abs(model.kij[model.hydrogen*model.species.size()+component("P1")]+0.0244851)<1e-12);
        const auto& spec=*psep_files.recycle;
        const auto& law=*spec.psep_isomerization;
        std::vector<double> hot(net.species.size());
        hot[h2]=0.5;
        hot[p1]=0.1;
        hot[index("P4")]=0.1;
        hot[index("MBP6")]=0.2;
        hot[index("NP6")]=0.1;
        const auto feed=model.prepare_effluent(hot,776.268971336,law);
        auto changed_aromatics=law;
        changed_aromatics.changed_A8_factors=true;
        check(model.prepare_effluent(hot,776.268971336,changed_aromatics)==feed);
        auto aromatics_feed=hot;
        aromatics_feed[index("A8")]=1e-4;
        rejected([&]{model.prepare_effluent(aromatics_feed,776.268971336,changed_aromatics);});
        const double o6=0.3*law.olefin_fractions[4];
        check(std::abs(feed[component("O6")]-o6)<1e-14);
        check(std::abs(feed[component("NP4")]-0.0504144841)<1e-9);
        check(std::abs(feed[model.hydrogen]-hot[h2]-feed[component("O4")]-o6)<1e-14);
        const auto phases=ccr::flash_srk(model.properties,feed,spec.separator_temperature_K,
                                         spec.separator_pressure_Pa,spec.separator_efficiency,model.kij);
        const auto mapped=model.map_recycle(phases.vapor_kmol_s,mw);
        const double vapor_mass=std::inner_product(model.molecular_weights.begin(),model.molecular_weights.end(),
                                                    phases.vapor_kmol_s.begin(),0.0);
        check(std::abs(std::inner_product(mw.begin(),mw.end(),mapped.begin(),0.0)-vapor_mass)<1e-12);
        for(std::size_t i=0;i<feed.size();++i)
            check(std::abs(phases.vapor_kmol_s[i]+phases.liquid_kmol_s[i]-feed[i])<1e-14);
        std::cout<<"REFSRK PSEP tests passed: SRKKIJ import, isomer and olefin distribution, phase balance and recycle mass.\n";
    }
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
