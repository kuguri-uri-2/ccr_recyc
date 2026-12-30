#include "coke_audit.hpp"
#include "model/coke.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <regex>
#include <set>
#include <stdexcept>
namespace ccr {
CokeAudit audit_coke(const Network& network,const Snapshot& snapshot,std::ostream& out) {
    CokeAudit total; std::vector<const Reaction*> reactions;
    for(const auto& r:network.reactions) if(r.user_class>=8&&r.user_class<=10) {
        if(r.kind!=ReactionKind::extended_species_set||r.reversible) throw std::runtime_error("Unsupported coke mechanism.");
        reactions.push_back(&r);
    }
    if(reactions.size()!=3) throw std::runtime_error("Expected three coke families.");
    if(network.driving_force_unit!="Pa"||network.rate_constant_time_scale!="H") throw std::runtime_error("Unsupported coke units.");
    out<<std::setprecision(16)<<"COKE / ACTIVITY CHECK\nRate inferred from profiles; original USER8-10 body unavailable.\n"
       <<"Coke formula C35.4H33.9 inferred from exported coefficients and C/H balances. RC must be 1.\n"
       <<"H2/HC uses all C6+; family pools use the listed EXT1 reactants only.\n"
       <<"RATE, product coefficients and site activities are comparison targets only.\n"
       <<"Exported PARSUM/NAPSUM/AROSUM and H2HC are unused: rebuilt from composition.\n"
       <<"COC is an INPUT for constitutive activity validation, not an independently integrated prediction.\n"
       <<"Snapshot format: "<<snapshot.format<<"; inherited unit labels: "<<snapshot.inherited_unit_count<<"\n"
       <<"Uniform activity distribution only. No reactor integration. Rate tolerance 1e-10 OR relative 1e-5.\n"
       <<"Activity absolute tolerance 1e-10; coefficient absolute tolerance 1e-10.\n";
    for(int bed=1;bed<=3;++bed) {
        const auto p="RXR"+std::to_string(bed)+".RXR.BLK.";
        const auto a="RXR"+std::to_string(bed)+".RXACT.BLK.";
        for(const auto* site:{"MET","ACID"}) {
            const std::string s=site; std::array<double,5> coefficients;
            coefficients[0]=snapshot.value(a+s+"DEACTINTER");
            for(int i=1;i<5;++i) coefficients[i]=snapshot.value(a+s+"DEACTPOLY"+std::to_string(i));
            const auto target=s=="MET"?"METAL_ACT":"ACID_ACT";
            const double activity=site_activity(snapshot.value(a+"COC1"),coefficients,snapshot.value(a+(s=="MET"?"METALACT":"ACIDACT")),s=="MET"?snapshot.value(a+"METALMULT"):1);
            const double error=std::abs(activity-snapshot.value(p+target));
            total.max_activity_error=std::max(total.max_activity_error,error); ++total.activity_checks;
            if(error>1e-10) { ++total.mismatches; ++total.activity_differences; }
            out<<"ACTIVITY\t"<<bed<<'\t'<<target<<'\t'<<activity<<'\t'<<snapshot.value(p+target)<<'\t'<<error<<'\n';
        }
        if(snapshot.value(p+"PP_COKE_FACT")!=-1) throw std::runtime_error("Unsupported coke pressure branch.");
        for(const auto* key:{"ADS_AC_H2","ADS_AC_C6M","ADS_AC_PAR","ADS_AC_NAP","ADS_AC_ARO","ADS_ME_PAR","ADS_ME_NAP","ADS_ME_ARO"})
            if(snapshot.value(p+key)!=0) throw std::runtime_error("Nonzero adsorption is unvalidated for this coke implementation.");
        std::set<std::pair<int,int>> nodes;
        const std::regex pattern("^RXR"+std::to_string(bed)+R"(\.RXR\.BLK\.TEMP_\[([0-9]+)_([0-9]+)\]$)");
        for(const auto& item:snapshot.variables) { std::smatch m; if(std::regex_match(item.first,m,pattern)) nodes.emplace(std::stoi(m[1]),std::stoi(m[2])); }
        if(nodes.empty()) throw std::runtime_error("Missing coke nodes.");
        std::set<std::string> coefficient_checked;
        for(const auto& node:nodes) {
            const auto suffix="["+std::to_string(node.first)+"_"+std::to_string(node.second)+"]";
            if(snapshot.value(p+"ACT_DISTN_"+suffix)!=1) throw std::runtime_error("Nonuniform activity distribution unvalidated.");
            CokeState state{snapshot.temperature_K(p+"TEMP_"+suffix),snapshot.pressure_Pa(p+"PRES_"+suffix),0,{}};
            state.hydrogen_mole_fraction=snapshot.value(p+"P_H2_"+suffix)/state.pressure_Pa;
            bool invalid=false;
            for(const auto& name:network.species) {
                if(name=="H2") continue;
                std::smatch m; if(!std::regex_search(name,m,std::regex("([0-9]+)$"))) continue;
                const int carbon=std::stoi(m[1]); if(carbon<6) continue;
                const bool aromatic=name[0]=='A',naph=name.rfind("5N",0)==0||name.rfind("6N",0)==0||(name[0]=='N'&&name[1]!='P');
                const double y=snapshot.value(p+"P_"+name+"_"+suffix)/state.pressure_Pa;
                if(y<0) { invalid=true; out<<"INVALID\t"<<bed<<'\t'<<suffix<<'\t'<<name<<'\t'<<y<<'\n'; }
                state.c6plus.push_back({name,double(carbon),double(2*carbon+(aromatic?-6:naph?0:2)),y,snapshot.value(p+"COKC"+std::to_string(carbon)+"MULT"),false});
            }
            if(invalid) { total.excluded+=3; continue; }
            for(const auto* reaction:reactions) {
                const std::string rx=reaction->user_class==8?"PTOCOKE":reaction->user_class==9?"NTOCOKE":"ATOCOKE";
                const std::string family=reaction->user_class==8?"COKPARAF_ACT":reaction->user_class==9?"COKNAPAF_ACT":"COKAROAF_ACT";
                std::set<std::string> selected(reaction->extended_reactants.begin(),reaction->extended_reactants.end());
                for(auto& c:state.c6plus) { c.consumed=selected.count(c.name)!=0; if(c.consumed&&snapshot.value(p+rx+"_"+c.name+"_RC")!=1) throw std::runtime_error("Unsupported nonunit coke reactant coefficient."); }
                CokeFactors f; f.particle_density=snapshot.density_kg_m3(p+"PARTICLE_DENSITY");f.void_fraction=snapshot.value(p+"VOID_FRACTION");
                f.reference_pressure=snapshot.value(p+"COKE_P_REF");f.base_h2hc=snapshot.value(p+"COKBASEH2HC");
                f.pressure_exponent=snapshot.value(p+"COKPRESCORR");f.hydrogen_exponent=snapshot.value(p+"COKH2HCCORR");
                const std::array<std::string,6> acts={"GLOBAL_ACTIVITY","COKGENRXACT_ACT","COKPRECFACT_ACT","GENCOKEACT_ACT","COKRXMULT_ACT",family};
                for(int i=0;i<6;++i) f.activities[i]=snapshot.value(p+acts[i]);
                const auto result=coke_rate({snapshot.value(p+"LN_A_"+rx),1000*snapshot.value(p+"EA_OVER_R_"+rx)},state,f);
                if(coefficient_checked.insert(rx).second) {
                    for(const auto& pair:std::vector<std::pair<std::string,double>>{{"COKE",result.coke_coefficient},{"H2",result.hydrogen_coefficient}}) {
                        const double error=std::abs(pair.second-snapshot.value(p+rx+"_"+pair.first+"_PC"));
                        ++total.coefficient_checks; if(error>1e-10) ++total.mismatches;
                        out<<"COEFFICIENT\t"<<bed<<'\t'<<rx<<'\t'<<pair.first<<'\t'<<pair.second<<'\t'<<error<<'\n';
                    }
                }
                const double target=snapshot.value(p+"RATE_"+rx+"_"+suffix),error=std::abs(result.rate-target);
                const double relative=error/std::max({result.rate,std::abs(target),1e-300});
                ++total.checks;if(error>1e-10&&relative>1e-5) ++total.mismatches;
                total.max_error=std::max(total.max_error,error);
                out<<"RATE\t"<<bed<<'\t'<<suffix<<'\t'<<rx<<'\t'<<result.rate<<'\t'<<target<<'\t'<<error<<'\t'<<relative;
                for(const auto& source:result.sources) out<<'\t'<<source.first<<'='<<source.second;
                out<<'\n';
            }
        }
    }
    out<<"SUMMARY\nRate checks: "<<total.checks<<"\nExcluded comparisons: "<<total.excluded<<"\nActivity checks: "<<total.activity_checks
       <<"\nCoefficient checks: "<<total.coefficient_checks<<"\nDifferences: "<<total.mismatches<<"\nActivity differences: "<<total.activity_differences<<"\nMax absolute rate error: "<<total.max_error
       <<"\nMax activity error: "<<total.max_activity_error<<'\n';
    if(!out) throw std::runtime_error("Failed to write coke report.");
    return total;
}
}
