#include "coke.hpp"
#include <algorithm>
#include <cmath>
#include <set>
#include <stdexcept>
namespace ccr {
namespace {
void nonnegative(double x) { if(!std::isfinite(x)||x<0) throw std::invalid_argument("Expected finite nonnegative coke-model input."); }
void positive(double x) { if(!std::isfinite(x)||x<=0) throw std::invalid_argument("Expected finite positive coke-model input."); }
}
namespace {
CokeResult evaluate_coke(const ArrheniusParameters& k,const CokeState& s,const CokeFactors& f,double trace_limit,bool weighted) {
    nonnegative(trace_limit);
    if(trace_limit>1e-4) throw std::invalid_argument("Signed trace limit exceeds the supported small-trace domain.");
    positive(s.pressure_Pa); positive(s.hydrogen_mole_fraction); positive(f.particle_density); positive(f.reference_pressure);
    positive(f.base_h2hc); positive(f.coke_carbon); nonnegative(f.coke_hydrogen); nonnegative(f.void_fraction);
    if(f.void_fraction>=1||!std::isfinite(f.pressure_exponent)||!std::isfinite(f.hydrogen_exponent)) throw std::invalid_argument("Invalid coke pressure/void parameters.");
    CokeResult r; double hc=0,c=0,h=0; std::size_t reactants=0; std::set<std::string> names;
    for(const auto& x:s.c6plus) {
        if(x.name.empty()||!names.insert(x.name).second||x.name=="H2"||x.name=="Coke") throw std::invalid_argument("Invalid C6+ component name.");
        positive(x.carbon); nonnegative(x.hydrogen); nonnegative(x.coking_weight);
        if(!std::isfinite(x.mole_fraction)||x.mole_fraction < -trace_limit) throw std::invalid_argument("Invalid coke-model mole fraction.");
        if(x.carbon<6) throw std::invalid_argument("H2/HC denominator requires C6+ components.");
        hc+=x.mole_fraction;
        if(x.consumed) {
            ++reactants;
            const double weight=(weighted?std::max(x.mole_fraction,0.0):x.mole_fraction)*x.coking_weight;
            r.pool+=weight;
            c+=x.carbon*(weighted?weight:1);
            h+=x.hydrogen*(weighted?weight:1);
            if(weighted)r.sources[x.name]=weight;
        }
    }
    positive(hc); positive(static_cast<double>(reactants)); nonnegative(r.pool);
    if(hc+s.hydrogen_mole_fraction>1+1e-12) throw std::invalid_argument("Coke-model fractions exceed unity.");
    r.h2hc=s.hydrogen_mole_fraction/hc;
    const auto coefficient=[&](double value) {
        return weighted?(r.pool>0?value/r.pool*reactants:0):value;
    };
    r.coke_coefficient=coefficient(c)/f.coke_carbon;
    r.hydrogen_coefficient=(coefficient(h)-r.coke_coefficient*f.coke_hydrogen)/2;
    nonnegative(r.hydrogen_coefficient);
    double logscale=std::log(f.particle_density)+std::log1p(-f.void_fraction)-std::log(3600.0)
        +f.pressure_exponent*(std::log(s.pressure_Pa)-std::log(f.reference_pressure))
        +f.hydrogen_exponent*(std::log(r.h2hc)-std::log(f.base_h2hc));
    bool zero=r.pool==0;
    for(double a:f.activities) { nonnegative(a); if(a==0) zero=true; else logscale+=std::log(a); }
    const double logk=log_forward_constant(k,s.temperature_K);
    if(!zero) r.rate=std::exp(logscale+logk+std::log(r.pool));
    if(!std::isfinite(r.rate)) throw std::overflow_error("Coke rate overflow.");
    for(const auto& x:s.c6plus) if(x.consumed) {
        auto& source=r.sources[x.name];
        source=weighted?-coefficient(source)*r.rate:-r.rate;
    }
    r.sources["Coke"]=r.coke_coefficient*r.rate; r.sources["H2"]=r.hydrogen_coefficient*r.rate;
    for(const auto& item:r.sources) if(!std::isfinite(item.second)) throw std::overflow_error("Coke source overflow.");
    return r;
}
}
CokeResult coke_rate(const ArrheniusParameters& k,const CokeState& s,const CokeFactors& f) {return evaluate_coke(k,s,f,0,false);}
CokeResult coke_rate_signed_traces(const ArrheniusParameters& k,const CokeState& s,const CokeFactors& f,double limit) {return evaluate_coke(k,s,f,limit,false);}
CokeResult coke_rate_weighted(const ArrheniusParameters& k,const CokeState& s,const CokeFactors& f,double limit) {return evaluate_coke(k,s,f,limit,true);}
double site_activity(double coc,const std::array<double,5>& coefficients,double base,double multiplier) {
    nonnegative(coc); nonnegative(base); nonnegative(multiplier);
    double p=0; for(auto i=coefficients.rbegin();i!=coefficients.rend();++i) { if(!std::isfinite(*i)) throw std::invalid_argument("Invalid activity coefficient."); p=p*coc+*i; }
    const double result=p*base*multiplier; nonnegative(result); return result;
}
std::vector<double> steady_coc(const std::vector<double>& mass,double circulation,double initial) {
    positive(circulation); nonnegative(initial); std::vector<double> result;
    double cumulative=initial;
    for(double flow:mass) { nonnegative(flow); cumulative+=100*flow/circulation; nonnegative(cumulative); result.push_back(cumulative); }
    return result;
}
} // namespace ccr
