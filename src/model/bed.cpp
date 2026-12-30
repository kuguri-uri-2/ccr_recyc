#include "bed.hpp"
#include "coke.hpp"
#include "products.hpp"
#include "user1.hpp"
#include "user2.hpp"
#include "user3.hpp"
#include "user4.hpp"
#include "user5.hpp"
#include "user6.hpp"
#include "user7.hpp"
#include <algorithm>
#include <cctype>
#include <cmath>
#include <numeric>
#include <regex>
#include <set>
#include <stdexcept>

namespace ccr {
namespace {
std::string upper(std::string s) {
    for(auto& c:s) c=static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    return s;
}
std::pair<double,double> formula(const std::string& s) {
    if(s=="H2") return {0,2};
    if(s=="COKE") return {35.4,33.9};
    std::smatch m;
    if(!std::regex_match(s,m,std::regex("(P|NP|IP|SBP|MBP|5N|6N|N|A)([0-9]+)")))
        throw std::runtime_error("Unknown component formula: "+s);
    const double c=std::stod(m[2]); const std::string family=m[1];
    return {c,2*c+(family=="A"?-6:family=="N"||family=="5N"||family=="6N"?0:2)};
}
}

struct BedKinetics::Impl {
    struct Entry {
        int cls=0; bool reversible=false;
        ArrheniusParameters arr; EquilibriumParameters eq;
        std::vector<double> nu;
        std::size_t first=0,second=0;
        User1Factors f1; User2Factors f2; User3Factors f3; User4Factors f4;
        User5Factors f5; User6Factors f6; User7Factors f7;
        CokeFactors fc; std::vector<CokeComponent> coke_components;
        std::vector<std::size_t> coke_indices;
    };
    std::vector<std::string> species;
    std::vector<bool> trace_eligible;
    std::vector<Entry> entries;
    std::vector<SelectivityRecord> imports;
    std::size_t hydrogen=0,coke=0,roundoff_changes=0;
    double density=0,void_fraction=0;
};

BedKinetics::BedKinetics(const Network& net,const Snapshot& s,int bed)
    :BedKinetics(net,s,bed,{s.value("RXR"+std::to_string(bed)+".RXR.BLK.ACID_ACT"),s.value("RXR"+std::to_string(bed)+".RXR.BLK.METAL_ACT")}) {}
BedKinetics::BedKinetics(const Network& net,const Snapshot& s,int bed,SiteActivities sites) {
    if(bed<1||bed>3) throw std::runtime_error("Bed index must be 1..3.");
    if(!std::isfinite(sites.acid)||sites.acid<0||!std::isfinite(sites.metal)||sites.metal<0) throw std::invalid_argument("Invalid site activities.");
    if(net.driving_force_unit!="Pa"||net.rate_constant_time_scale!="H") throw std::runtime_error("Unsupported mechanism units.");
    auto model=std::make_shared<Impl>(); model->species=net.species;
    std::map<std::string,std::size_t> index;
    for(std::size_t i=0;i<net.species.size();++i) {
        if(!index.emplace(net.species[i],i).second) throw std::runtime_error("Duplicate component.");
        model->trace_eligible.push_back(net.species[i]!="COKE"&&formula(net.species[i]).first>=6);
    }
    model->hydrogen=index.at("H2");
    const auto p="RXR"+std::to_string(bed)+".RXR.BLK.";
    const auto v=[&](const std::string& key){return s.value(p+key);};
    for(const auto* key:{"ADS_AC_H2","ADS_AC_C6M","ADS_AC_PAR","ADS_AC_NAP","ADS_AC_ARO","ADS_ME_PAR","ADS_ME_NAP","ADS_ME_ARO"})
        if(v(key)!=0) throw std::runtime_error("Only zero adsorption is implemented: "+std::string(key));
    for(const auto& item:std::vector<std::pair<std::string,double>>{{"PP_ISOM_FACT",-1},{"PP_RINGCL_FACT",-1},{"PP_RINGOP_FACT",-2},
            {"PP_RINGEX_FACT",-1},{"PP_DEH_FACT",-1},{"PP_HYD_FACT",-4},{"PP_HG_FACT",-2},{"PP_HC_FACT",-1},{"PP_POLY_FACT",-1},{"PP_COKE_FACT",-1}})
        if(v(item.first)!=item.second) throw std::runtime_error("Unsupported pressure branch: "+item.first);
    // Freeze only the verified uniform distribution; never freeze a profile.
    bool distribution_found=false;
    for(const auto& item:s.variables) if(item.first.rfind(p+"ACT_DISTN_[",0)==0) {
        distribution_found=true;
        if(item.second.value!=1) throw std::runtime_error("Nonuniform activity distribution is not implemented.");
    }
    if(!distribution_found) throw std::runtime_error("Missing activity distribution declaration.");
    model->density=s.density_kg_m3(p+"PARTICLE_DENSITY"); model->void_fraction=v("VOID_FRACTION");
    const double pref=v("P_REF"),g=v("GLOBAL_ACTIVITY"),cat=v("CATACT_ACT"),acid=sites.acid,metal=sites.metal;
    for(const auto& r:net.reactions) {
        Impl::Entry e; e.cls=r.user_class;e.reversible=r.reversible;e.nu.resize(net.species.size());
        const auto key=upper(r.name);
        e.arr={v("LN_A_"+key),1000*v("EA_OVER_R_"+key)};
        if(r.reversible) {
            e.eq.factor_percent=v("KREV_FACT_"+key);
            for(int j=0;j<4;++j) e.eq.lnK_coefficients[j]=v("KREV_COEF_"+std::to_string(j+1)+"_"+key);
        }
        if(r.kind==ReactionKind::extended_species_set) {
            if(e.cls<8||e.cls>10||r.reversible) throw std::runtime_error("Unsupported EXT1 reaction.");
            std::set<std::string> selected(r.extended_reactants.begin(),r.extended_reactants.end());
            double carbon=0,hydrogen=0;
            for(std::size_t i=0;i<net.species.size();++i) {
                const auto& name=net.species[i]; const auto f=formula(name);
                if(name=="COKE"||f.first<6) continue;
                const bool consumed=selected.count(name)!=0;
                e.coke_components.push_back({name,f.first,f.second,0,v("COKC"+std::to_string(static_cast<int>(f.first))+"MULT"),consumed});
                e.coke_indices.push_back(i);
                if(consumed) {
                    if(v(key+"_"+name+"_RC")!=1) throw std::runtime_error("Nonunit EXT1 RC is unsupported.");
                    e.nu[i]=-1; carbon+=f.first; hydrogen+=f.second;
                    selected.erase(name);
                }
            }
            if(!selected.empty()) throw std::runtime_error("Unsupported EXT1 reactants.");
            model->coke=index.at("COKE");
            e.nu[model->coke]=carbon/35.4;
            e.nu[model->hydrogen]=(hydrogen-carbon/35.4*33.9)/2;
            e.fc.particle_density=model->density; e.fc.void_fraction=model->void_fraction;
            e.fc.reference_pressure=v("COKE_P_REF");e.fc.base_h2hc=v("COKBASEH2HC");
            e.fc.pressure_exponent=v("COKPRESCORR");e.fc.hydrogen_exponent=v("COKH2HCCORR");
            const std::array<std::string,6> acts={"GLOBAL_ACTIVITY","COKGENRXACT_ACT","COKPRECFACT_ACT","GENCOKEACT_ACT","COKRXMULT_ACT",
                e.cls==8?"COKPARAF_ACT":e.cls==9?"COKNAPAF_ACT":"COKAROAF_ACT"};
            for(int j=0;j<6;++j) e.fc.activities[j]=v(acts[j]);
        } else {
            std::vector<double> weights{1};
            if(r.kind==ReactionKind::product_groups) {
                std::vector<double> raw;
                for(std::size_t j=0;j<r.product_groups.size();++j) raw.push_back(v(key+"_PGRP_"+std::to_string(j+1)));
                const auto imported=import_selectivity_roundoff(raw);weights=imported.fractions;
                for(std::size_t j=0;j<raw.size();++j) {
                    model->roundoff_changes+=raw[j]!=weights[j];
                    model->imports.push_back({key,j+1,raw[j],weights[j]});
                }
            }
            // Build signed stoichiometry independently of the rate direction.
            for(const auto& t:r.reactants) e.nu[index.at(t.species)]-=t.coefficient;
            for(std::size_t j=0;j<r.product_groups.size();++j)
                for(const auto& t:r.product_groups[j]) e.nu[index.at(t.species)]+=weights.at(j)*t.coefficient;
            const auto non_h2=[](const std::vector<Term>& terms)->std::string {
                for(const auto& t:terms) if(t.species!="H2") return t.species;
                throw std::runtime_error("Missing hydrocarbon in reaction.");
            };
            if(e.cls==1) {
                e.first=index.at(r.reactants.at(0).species);e.second=index.at(r.product_groups.at(0).at(0).species);
                const auto family=key.rfind("MBP",0)==0?"MBP":key.rfind("SBP",0)==0?"SBP":key.rfind("IP",0)==0?"IP":"";
                if(std::string(family).empty()) throw std::runtime_error("Unknown isomerization family.");
                e.f1={pref,v("P_MULT_EXPON_ISO"),g,cat,acid,v(std::string(family)+"ISOM_ACT"),1};
            } else if(e.cls==2) {
                e.first=index.at(non_h2(r.reversible?r.reactants:r.product_groups.at(0)));
                e.second=index.at(non_h2(r.reversible?r.product_groups.at(0):r.reactants));
                if(!r.reversible&&key!="NP62RINGC") throw std::runtime_error("Unknown ring opening branch.");
                e.f2={pref,v("P_MULT_EXPON_RIN"),g,cat,v("RINGCL_ACT"),1};
            } else if(e.cls==3) {
                e.first=index.at(r.reactants.at(0).species);e.second=index.at(r.product_groups.at(0).at(0).species);
                e.f3={pref,v("P_MULT_EXPON_RIN"),g,cat,v("RINGEXP_ACT"),1};
            } else if(e.cls==4) {
                e.first=index.at(non_h2(r.reactants));e.second=index.at(non_h2(r.product_groups.at(0)));
                e.f4={pref,v("P_MULT_EXPON_DEH"),g,cat,metal,v("DEHYDGEN_ACT"),1};
            } else if(e.cls==5) {
                e.first=index.at(non_h2(r.reactants));
                e.f5={pref,v("P_MULT_EXPON_HG"),g,cat,metal,v(key.find("HYDROGDE")!=std::string::npos?"HYDGENOLDE_ACT":"HYDGENOL_ACT"),1};
            } else if(e.cls==6) {
                e.first=index.at(non_h2(r.reactants));
                e.f6={pref,v("P_MULT_EXPON_HC"),g,cat,acid,v(key.find("HYDROCDE")!=std::string::npos?"HYDCRACDE_ACT":"HYDCRAC_ACT"),1};
            } else if(e.cls==7) {
                for(const auto& t:r.reactants) {
                    if(t.species[0]=='A') e.first=index.at(t.species);else e.second=index.at(t.species);
                }
                e.f7={pref,v("P_MULT_EXPON_RIN"),g,cat,acid,v("POLY_ACT"),1};
            } else throw std::runtime_error("Unknown kinetic class.");
        }
        // Conservation at the actual imported product weights, including EXT1.
        double c=0,h=0;
        for(std::size_t i=0;i<e.nu.size();++i) { const auto f=formula(net.species[i]);c+=e.nu[i]*f.first;h+=e.nu[i]*f.second; }
        if(std::abs(c)>1e-10||std::abs(h)>1e-10) throw std::runtime_error("Unbalanced compiled reaction: "+r.name);
        model->entries.push_back(std::move(e));
    }
    impl_=std::move(model);
}
BedKinetics BedKinetics::with_site_activities(SiteActivities sites) const {
    if(!std::isfinite(sites.acid)||sites.acid<0||!std::isfinite(sites.metal)||sites.metal<0) throw std::invalid_argument("Invalid site activities.");
    auto model=std::make_shared<Impl>(*impl_);
    for(auto& entry:model->entries) {
        entry.f1.acid_activity=sites.acid;entry.f4.metal_activity=sites.metal;
        entry.f5.metal_activity=sites.metal;entry.f6.acid_activity=sites.acid;entry.f7.acid_activity=sites.acid;
    }
    auto result=*this;result.impl_=std::move(model);return result;
}
BedKinetics BedKinetics::with_catalyst(double density,double void_fraction) const {
    if(!std::isfinite(density)||density<=0||!std::isfinite(void_fraction)||void_fraction<0||void_fraction>=1) throw std::invalid_argument("Invalid catalyst density/void fraction.");
    auto model=std::make_shared<Impl>(*impl_);model->density=density;model->void_fraction=void_fraction;
    for(auto& entry:model->entries) {entry.fc.particle_density=density;entry.fc.void_fraction=void_fraction;}
    auto result=*this;result.impl_=std::move(model);return result;
}

std::vector<double> BedKinetics::rates(double T,double P,const std::vector<double>& y) const {
    return evaluate_rates(T,P,y,0);
}
std::vector<double> BedKinetics::rates_with_signed_traces(double T,double P,const std::vector<double>& y,double limit) const {
    return evaluate_rates(T,P,y,limit);
}
std::vector<double> BedKinetics::evaluate_rates(double T,double P,const std::vector<double>& y,double limit,
        std::vector<double>* weighted_coke_sources,double activity_distribution) const {
    const auto& m=*impl_;
    if(!std::isfinite(limit)||limit<0||limit>1e-4) throw std::invalid_argument("Invalid small signed-trace limit.");
    if(y.size()!=m.species.size()) throw std::runtime_error("Composition vector size mismatch.");
    double sum=0,negative=0;
    for(std::size_t i=0;i<y.size();++i) {
        const double f=y[i];
        if(!std::isfinite(f)||f>1||(f<0&&(!m.trace_eligible[i]||limit==0))) throw std::runtime_error("Nonphysical composition in bed kinetics.");
        sum+=f;if(f<0) negative-=f;
    }
    if(negative>limit) throw std::domain_error("Signed heavy-trace budget exceeded.");
    if(std::abs(sum-1)>1e-10) throw std::runtime_error("Bed mole fractions must sum to one.");
    if(!std::isfinite(activity_distribution)||activity_distribution<0)
        throw std::invalid_argument("Invalid bed activity distribution.");
    const double h=y[m.hydrogen],rho=m.density,eps=m.void_fraction;
    std::vector<double> rates; rates.reserve(m.entries.size());
    for(const auto& e:m.entries) {
        const double signed_a=y[e.first],signed_b=y[e.second];
        const double a=std::abs(signed_a),b=std::abs(signed_b);
        const auto net=[&](const RateContributions& rate,bool forward_negative,bool reverse_negative=false) {
            const double sf=forward_negative?-1:1,sr=reverse_negative?-1:1;
            return sf==sr?sf*rate.net_kmol_m3_bed_s:sf*rate.forward_kmol_m3_bed_s-sr*rate.reverse_kmol_m3_bed_s;
        };
        double r=0;
        switch(e.cls) {
        case 1:r=net(user1_zero_adsorption_rate(e.arr,e.eq,{T,P,a,b,rho,eps},e.f1),signed_a<0,signed_b<0);break;
        case 2:
            if(e.reversible) r=net(user2_zero_adsorption_ring_closure_rate(e.arr,e.eq,{T,P,a,b,h,rho,eps},e.f2),signed_a<0,signed_b<0);
            else r=net(user2_zero_adsorption_ring_opening_rate(e.arr,{T,P,a,b,h,rho,eps},e.f2),signed_b<0);
            break;
        case 3:r=net(user3_zero_adsorption_rate(e.arr,e.eq,{T,P,a,b,rho,eps},e.f3),signed_a<0,signed_b<0);break;
        case 4:r=net(user4_zero_adsorption_rate(e.arr,e.eq,{T,P,a,b,h,rho,eps},e.f4),signed_a<0,signed_b<0);break;
        case 5:r=net(user5_zero_adsorption_rate(e.arr,{T,P,a,h,rho,eps},e.f5),signed_a<0);break;
        case 6:r=net(user6_zero_adsorption_rate(e.arr,{T,P,a,h,rho,eps},e.f6),signed_a<0);break;
        case 7:r=net(user7_zero_adsorption_rate(e.arr,{T,P,a,b,rho,eps},e.f7),signed_a<0);break;
        default: {
            CokeState state{T,P,h,e.coke_components};
            for(std::size_t j=0;j<state.c6plus.size();++j) state.c6plus[j].mole_fraction=y[e.coke_indices[j]];
            if(weighted_coke_sources) {
                const auto coke=coke_rate_weighted(e.arr,state,e.fc,limit);
                for(std::size_t j=0;j<state.c6plus.size();++j)
                    if(state.c6plus[j].consumed)
                        (*weighted_coke_sources)[e.coke_indices[j]]+=coke.sources.at(state.c6plus[j].name);
                (*weighted_coke_sources)[m.hydrogen]+=coke.sources.at("H2");
                (*weighted_coke_sources)[m.coke]+=coke.sources.at("Coke");
                // This path assembles coke sources directly, so the fixed
                // stoichiometric vector for this entry gets a zero rate.
            } else {
                r=(limit>0?coke_rate_signed_traces(e.arr,state,e.fc,limit):coke_rate(e.arr,state,e.fc)).rate;
            }
        }}
        if(e.cls<=7) r*=activity_distribution;
        if(!std::isfinite(r)) throw std::runtime_error("Nonfinite calculated rate.");
        rates.push_back(r);
    }
    return rates;
}
std::vector<double> BedKinetics::assemble(const std::vector<double>& rates) const {
    if(rates.size()!=impl_->entries.size()) throw std::runtime_error("Reaction rate vector size mismatch.");
    std::vector<double> result(impl_->species.size());
    for(std::size_t j=0;j<rates.size();++j) {
        if(!std::isfinite(rates[j])) throw std::runtime_error("Nonfinite assembly rate.");
        for(std::size_t i=0;i<result.size();++i) result[i]+=impl_->entries[j].nu[i]*rates[j];
    }
    return result;
}
std::vector<double> BedKinetics::sources(double T,double P,const std::vector<double>& y) const {return assemble(rates(T,P,y));}
std::vector<double> BedKinetics::sources_with_signed_traces(double T,double P,const std::vector<double>& y,double limit,
        CokeConsumption consumption,double activity_distribution) const {
    if(consumption==CokeConsumption::fixed) return assemble(evaluate_rates(T,P,y,limit,nullptr,activity_distribution));
    std::vector<double> coke_sources(impl_->species.size());
    auto sources=assemble(evaluate_rates(T,P,y,limit,&coke_sources,activity_distribution));
    for(std::size_t i=0;i<sources.size();++i) sources[i]+=coke_sources[i];
    return sources;
}
std::size_t BedKinetics::selectivity_roundoff_changes() const {return impl_->roundoff_changes;}
const std::vector<SelectivityRecord>& BedKinetics::selectivity_imports() const {return impl_->imports;}
std::vector<std::array<double,2>> nominal_atom_counts(const Network& net) {
    std::vector<std::array<double,2>> result;
    for(const auto& name:net.species) {const auto f=formula(name);result.push_back({f.first,f.second});}
    return result;
}
std::array<double,2> elemental_flows(const Network& net,const std::vector<double>& flows) {
    if(flows.size()!=net.species.size()) throw std::runtime_error("Elemental flow vector size mismatch.");
    std::array<double,2> result{};
    for(std::size_t i=0;i<flows.size();++i) {
        if(!std::isfinite(flows[i])) throw std::runtime_error("Nonfinite elemental balance input.");
        const auto f=formula(net.species[i]);result[0]+=f.first*flows[i];result[1]+=f.second*flows[i];
    }
    return result;
}

}
