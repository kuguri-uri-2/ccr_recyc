#include "section.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include "io/calibration.hpp"
#include <map>
#include <numeric>
#include <stdexcept>

namespace ccr {
using detail::FactorSet;
using detail::read_factors;
namespace {

struct KineticFamily {
    const char* energy;
    double energy_scale;
    const char* pathway;
    double base_ln_A;
};

KineticFamily kinetic_family(int user_class,const std::string& name) {
    switch(user_class) {
    case 1:
        if(name.rfind("MBP",0)==0)
            return {"Multi-branch isomerization Activation Energy",1,"Multi-branch isomerization",24.33};
        return {"Single-Branch Isomerization Activation Energy",1,"Single-Branch Isomerization",23.4};
    case 2: return {"Ring Closure Activation Energy",0.501,"Ring Closure",34.265};
    case 3: return {"Ring Expansion Activation Energy",1,"Ring Expansion",28.675};
    case 4: return {"Dehydrogenation Activation Energy",1,"Dehydrogenation",35.654};
    // The exported reactor coefficients confirm this pairing of the two HYSYS fields.
    case 5: return {name.find("HYDROGDE")!=std::string::npos ? "Hydrogenolysis Activation Energy" :
                   "Hydrogenolysis/Dealkylation Activation Energy",1,nullptr,0};
    case 6:
        if(name.find("HYDROCDE")!=std::string::npos) return {"Hydrodealkylation Activation Energy",1,nullptr,0};
        return {"Hydrocracking Activation Energy",0.803,"Hydrocracking",25.965};
    case 7: return {"Polymerization Activation Energy",1,nullptr,0};
    case 8: return {"Paraffin coking Activation Energy",1,nullptr,0};
    case 9: return {"Naphthenic Coking Activation Energy",1,nullptr,0};
    case 10: return {"Aromatic Coking Activation Energy",1,nullptr,0};
    default: throw std::invalid_argument("Unknown reformer reaction class for calibration: "+name);
    }
}

std::pair<std::string,int> carbon_tuning(const Reaction& reaction,const std::string& name,int carbon) {
    const auto C=" C"+std::to_string(carbon);
    switch(reaction.user_class) {
    case 1:
        if(carbon==6||carbon==7)
            return {"C"+std::to_string(carbon)+(name.rfind("MBP",0)==0 ?
                " Multi-branch isomerization" : " Single-branch isomerization"),1};
        break;
    case 2:
        if(reaction.reversible&&carbon>=5&&carbon<=10) return {"RingClosureTuning"+C,0};
        break;
    case 3:
        if(carbon>=6&&carbon<=8) return {"RingExpansionTuning"+C,0};
        break;
    case 4:
        if(carbon==7||carbon==8) return {"DehydrogenationTuning"+C+" Naphthenics",0};
        break;
    case 6:
        if(carbon>=5&&carbon<=11&&name.find("HYDROCDE")==std::string::npos)
            return {"CrackingClosureTuning"+C,0};
        break;
    }
    return {};
}

std::vector<double> light_end_weights(const Reaction& reaction,const std::string& name,int carbon,
                                      const std::array<double,4>& factors) {
    const auto groups=reaction.product_groups.size();
    // The paraffin default uses one cut per carbon bond. For supported
    // ring-bearing dealkylation channels, LTEND uses the alkyl length twice.
    int cuts=carbon-1;
    if(name=="P5HYDROC") cuts=3;
    else if(name.find("HYDROGDE")!=std::string::npos)
        cuts=2*(carbon-(name.rfind("5N",0)==0?5:6));
    else if(name.find("HYDROCDE")!=std::string::npos) cuts=2*(carbon-6);
    if(cuts<=0||groups<2) throw std::runtime_error("Unsupported light-end product groups: "+name);

    const double scale=(std::accumulate(factors.begin(),factors.end(),0.0)+3)/14;
    std::vector<double> weights(groups-1,1);
    std::copy_n(factors.begin(),std::min(factors.size(),weights.size()),weights.begin());
    if(name=="5N9HYDROGDE") weights.at(2)=2*scale;
    const double total=std::accumulate(weights.begin(),weights.end(),0.0);
    // The last group receives the remaining fraction. If the preceding
    // groups consume the whole distribution, renormalize them together.
    const double divisor=std::max(cuts*scale,total);
    for(auto& weight:weights) weight/=divisor;
    weights.push_back((divisor-total)/divisor);
    return weights;
}

} // namespace

void apply_recycle_calibration(SectionFiles& files, Snapshot& parameters, const Network& net) {
    if (files.calibration.empty()) return;
    auto active = read_factors(files.calibration);
    const auto reference = read_factors(files.calibration_reference);
    const auto count = files.settings.beds.size();
    if (active.beds != static_cast<double>(count) || active.beds != reference.beds)
        throw std::runtime_error("The Calibration Factors and reactor configuration must have the same number of beds.");
    if (active.factors.size() != reference.factors.size())
        throw std::runtime_error("Calibration Factors row count differs from the reference set.");
    for (std::size_t i = 0; i < active.factors.size(); ++i)
        if (active.factors[i].name != reference.factors[i].name)
            throw std::runtime_error("Calibration Factors layout differs at row " + std::to_string(i + 11));

    const auto change = [&](const std::string& name, int occurrence = 0) {
        for (std::size_t i=0;i<active.factors.size();++i) {
            auto& row=active.factors[i];
            if (row.name != name) continue;
            if (occurrence-- > 0) continue;
            row.applied = true;
            return std::pair{reference.factors[i].value,row.value};
        }
        throw std::runtime_error("Missing Calibration Factor: " + name);
    };
    const auto factor = [&](const std::string& name,int occurrence=0) {return change(name,occurrence).second;};
    const auto set = [&](const std::string& key, double value) {
        parameters.variables.insert_or_assign(key, SnapshotVariable{value, {}, false});
    };
    const auto add = [&](const std::string& key,double delta) {
        if(delta!=0) parameters.variables.at(key).value=parameters.value(key)+delta;
    };
    auto& distribution=files.settings.activity_distribution;
    distribution={factor("Minimum Activity"),factor("COC Response Factor"),factor("Distribution Factor")};
    if(distribution.minimum_activity<0||distribution.coke_response<0||distribution.exponent<0)
        throw std::runtime_error("Activity distribution factors must be nonnegative.");
    const auto atoms=nominal_atom_counts(net);
    std::map<std::string,int> carbon_numbers;
    for(std::size_t i=0;i<net.species.size();++i)
        carbon_numbers.emplace(net.species[i],static_cast<int>(atoms[i][0]));
    std::array<double,4> light_end_factors{};
    bool light_ends_changed=false;
    for(std::size_t i=0;i<light_end_factors.size();++i) {
        const auto [base,value]=change("LightEndTuning C"+std::to_string(i+1));
        if(value<0) throw std::runtime_error("Negative light-end tuning factor.");
        light_end_factors[i]=value;
        light_ends_changed=light_ends_changed||value!=base;
    }
    for(const auto& reaction:net.reactions) {
        auto name=reaction.name;
        std::transform(name.begin(),name.end(),name.begin(),[](unsigned char c){return std::toupper(c);});
        const auto family=kinetic_family(reaction.user_class,name);
        const auto [base_energy,new_energy]=change(family.energy);
        if(new_energy<0) throw std::runtime_error("Negative activation energy: "+std::string(family.energy));
        double delta_ln_A=0;
        if(family.pathway) {
            const auto [base,new_value]=change("KineticPathwayTuning "+std::string(family.pathway));
            if(new_value<0) throw std::runtime_error("Negative pathway tuning factor: "+std::string(family.pathway));
            delta_ln_A=family.base_ln_A*(new_value-base);
        }
        const int carbon=reaction.reactants.empty()?0:carbon_numbers.at(reaction.reactants.front().species);
        const auto [carbon_factor,occurrence]=carbon_tuning(reaction,name,carbon);
        if(!carbon_factor.empty()) {
            const auto [base,new_value]=change(carbon_factor,occurrence);
            if(new_value<=0||base<=0) throw std::runtime_error("Expected positive carbon tuning factor: "+carbon_factor);
            delta_ln_A+=std::log(new_value)-std::log(base);
        }
        std::optional<double> equilibrium;
        if(reaction.user_class==1&&carbon>=6&&carbon<=8) {
            const auto [base,new_value]=change("C"+std::to_string(carbon)+(name.rfind("MBP",0)==0 ?
                " Multi-branch isomerization" : " Single-branch isomerization"));
            if(new_value<0) throw std::runtime_error("Negative isomerization equilibrium tuning factor.");
            if(new_value!=base) equilibrium=new_value;
        }
        std::vector<double> weights;
        if(light_ends_changed&&reaction.kind==ReactionKind::product_groups) {
            if(reaction.user_class!=5&&reaction.user_class!=6)
                throw std::runtime_error("Unsupported light-end reaction: "+name);
            weights=light_end_weights(reaction,name,carbon,light_end_factors);
        }
        for(std::size_t i=0;i<count;++i) {
            const auto prefix="RXR"+std::to_string(i+1)+".RXR.BLK.";
            add(prefix+"LN_A_"+name,delta_ln_A);
            add(prefix+"EA_OVER_R_"+name,family.energy_scale*(new_energy-base_energy));
            if(equilibrium) set(prefix+"KREV_FACT_"+name,*equilibrium);
            for(std::size_t j=0;j<weights.size();++j)
                set(prefix+name+"_PGRP_"+std::to_string(j+1),weights[j]);
        }
    }
    // The C5 control in REACT_B is disconnected from NP5RINGC in this template.
    if(std::any_of(net.reactions.begin(),net.reactions.end(),[](const auto& r){return r.name=="NP5RINGC";}))
        factor("C5 Cyclization");

    const std::pair<const char*,const char*> reaction_activities[] = {
        {"Overall Catalyst Activity","CATACT_ACT"},{"Single-branch isomerization","SBPISOM_ACT"},
        {"Multi-branch isomerization","MBPISOM_ACT"},{"Iso-paraffin Isomerization","IPISOM_ACT"},
        {"Ring Closure","RINGCL_ACT"},{"Ring expansion","RINGEXP_ACT"},{"Dehydrogenation","DEHYDGEN_ACT"},
        {"Hydrogenolysis","HYDGENOL_ACT"},{"Hydrocracking","HYDCRAC_ACT"},
        {"Hydrogenolysis/Dealkylation","HYDGENOLDE_ACT"},{"Hydrocracking/Dealkylation","HYDCRACDE_ACT"},
        {"Polymerization","POLY_ACT"}
    };
    const double general_coke = factor("General Coke Activity for All Reactors");
    const char* orders[] = {"Intercept", "1st Order Coeff.", "2nd Order Coeff.", "3rd Order Coeff.", "4th Order Coeff."};
    for (std::size_t i = 0; i < count; ++i) {
        const auto bed = std::to_string(i + 1);
        const auto kinetics = "RXR" + bed + ".RXR.BLK.";
        const auto activity = "RXR" + bed + ".RXACT.BLK.";
        const double efficiency = factor("Heater Eff. Reactor " + bed);
        if (efficiency <= 0 || efficiency > 1)
            throw std::runtime_error("Heater efficiency must be in (0, 1] for reactor " + bed);
        files.settings.beds[i].heater_efficiency = efficiency;
        // The RXR1 template connects these activities to each subsequent bed.
        for(const auto& [label,key]:reaction_activities) {
            const auto [base,value]=change("Reactor 1 "+std::string(label));
            if(value<0) throw std::runtime_error("Negative reaction activity: "+std::string(label));
            if(value!=base) set(kinetics+key,value);
        }
        if (files.settings.particle_diameter_m) {
            const double pressure_factor = factor("DP Reactor " + bed);
            if (pressure_factor < 0)
                throw std::runtime_error("Bed pressure-drop factor must be nonnegative for reactor " + bed);
            files.settings.beds[i].pressure_drop_factor = pressure_factor;
        }
        set(kinetics + "GLOBAL_ACTIVITY", factor("Global Activity Reactor " + bed));
        set(kinetics + "GENCOKEACT_ACT", general_coke);
        if (i > 0) {
            set(kinetics + "COKGENRXACT_ACT", factor("Reactor " + bed + " Coke Activity"));
            if (files.settings.pressure_model == PressureModel::load_dependent) {
                const double resistance = factor("DP Reactor " + bed + " Heater");
                if (resistance <= 0) throw std::runtime_error("Heater resistance must be positive for reactor " + bed);
                files.settings.beds[i].upstream_inlet_gap_resistance_per_m4 = resistance;
            }
        }
        for (std::size_t j = 0; j < 5; ++j) {
            const auto term = j == 0 ? std::string("INTER") : "POLY" + std::to_string(j);
            set(activity + "METDEACT" + term, factor(std::string("Metal Deactivation Function - ") + orders[j]));
            set(activity + "ACIDDEACT" + term, factor(std::string("Acid Deactivation Function - ") + orders[j]));
        }
    }
    auto& recycle = files.recycle.value();
    recycle.separator_efficiency = factor("Murphree Efficiency");
    if (recycle.separator_efficiency <= 0 || recycle.separator_efficiency > 1)
        throw std::runtime_error("Murphree efficiency must be in (0, 1].");
    recycle.effluent_resistance_per_m4 = factor("DP Product Separator");
    recycle.suction_resistance_per_m4 = -factor("DP Compressor Suction");
    recycle.discharge_resistance_per_m4 = factor("DP Compressor Discharge");
    if (recycle.psep_isomerization) {
        auto& isomerization = *recycle.psep_isomerization;
        for(const auto* name:{"EthylBenzene Isomerization Factor","MetaXylene Isomerization Factor",
                              "OrthoXylene Isomerization Factor"}) {
            const auto [base,value]=change(name);
            isomerization.changed_A8_factors=isomerization.changed_A8_factors||base!=value;
        }
        const char* isomers[] = {"IC4 Isomerization", "IC5 Isomerization"};
        for (std::size_t i = 0; i < isomerization.c4_and_c5_intercepts.size(); ++i) {
            isomerization.c4_and_c5_intercepts[i] = factor(isomers[i]);
            isomerization.c4_and_c5_slopes[i] = factor(isomers[i], 1);
        }
        const char* olefins[] = {"Ethylene", "Propylene", "Butylene", "Pentene", "Hexene", "Heptene", "Octene"};
        for (std::size_t i = 0; i < isomerization.olefin_fractions.size(); ++i) {
            const auto name = std::string(olefins[i]) + " Isomerization Factor";
            // CCRDMO adds a base percentage of 2 + 0.1 times the carbon number.
            const double fraction = (2.2 + 0.1 * i + factor(name)) / 100;
            if (fraction < 0 || fraction > 1)
                throw std::runtime_error("Olefin conversion must be in [0, 100]% for " + name);
            isomerization.olefin_fractions[i] = fraction;
        }
    }

    // Pinning, octane, and fuel-oil-equivalent densities belong to separate
    // HYSYS result blocks. The stream solver uses component properties for density.
    for(const auto* name:{"PinningCoeff Reactor 1","PinningCoeff Reactor 2","PinningCoeff Reactor 3",
                          "RON Activity C5+ RON","RON Activity C6+ RON",
                          "MON Activity C5+ MON","MON Activity C6+ MON",
                          "FOE Density H2","FOE Density Methane","FOE Density Ethane","FOE Density Ethylene"}) {
        const auto [base,value]=change(name);
        if(base!=value) files.changed_external_factors.emplace_back(name);
    }

    // These unlabeled CSV entries describe distributions within lumps. The
    // explicit-feed flowsheet sums already specified species in FDMAP and
    // carries these five lumps through DMAP and PSEP.
    const auto isomer_ratio_count=std::count_if(active.factors.begin(),active.factors.end(),
        [](const auto& row){return row.name.empty();});
    if(isomer_ratio_count==12) {
        const std::pair<const char*,int> groups[]={{"MBP6",2},{"SBP6",2},{"MBP7",3},{"SBP7",3},{"5N7",2}};
        int occurrence=0;
        for(const auto& [name,size]:groups) {
            bool changed=false;
            for(int i=0;i<size;++i) {
                const auto [base,value]=change("",occurrence++);
                changed=changed||base!=value;
            }
            if(changed) files.changed_external_factors.emplace_back("Isomer Ratios ("+std::string(name)+")");
        }
    }

    // The remaining factors would require HYSYS's transformations or other
    // blocks. Pair the CSV with the exact factor set used for the bundled data.
    for (std::size_t i = 0; i < active.factors.size(); ++i) {
        const auto& row = active.factors[i];
        if (!row.applied && row.value != reference.factors[i].value) {
            const auto label = row.name.empty() ? "unnamed row " + std::to_string(i + 11) : row.name;
            throw std::runtime_error("Calibration change needs a matching active kinetics dataset or model extension: " + label);
        }
    }
}

} // namespace ccr
