#include "model/bed.hpp"
#include <algorithm>
#include <cctype>
#include <cmath>
#include <iomanip>
#include <numeric>
#include <set>
#include <stdexcept>

namespace ccr {
namespace {
std::string upper(std::string s) {
    for(auto& c:s) c=static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    return s;
}
double exported_rate(const Snapshot& s,const std::string& p,const std::string& key,const std::string& node) {
    const auto a=p+"RATE_"+key+"_"+node,b=p+"RATE_"+key+node;
    const bool has_a=s.variables.count(a),has_b=s.variables.count(b);
    if(has_a==has_b) throw std::runtime_error("Missing or ambiguous RATE field: "+key);
    return s.value(has_a?a:b);
}
}

SourceAudit audit_sources(const Network& net,const Snapshot& s,std::ostream& out) {
    SourceAudit total;
    out<<std::setprecision(16)<<"COMBINED COMPONENT SOURCES, kmol/(m3 loaded bed*s)\n"
       <<"ASSEMBLY uses exported signed RATE as input and compares with NGEN (stoichiometry only).\n"
       <<"PREDICTED uses active parameters and local T/P/composition; RATE/KFWD/KEQ/NGEN are not prediction inputs.\n"
       <<"Negative or unclosed (abs(sum(y)-1)>1e-10) nodes are excluded without clipping/normalization; assembly still checked.\n"
       <<"Assembly tolerance abs 1e-12 OR relative 1e-10; prediction abs 1e-9 OR relative 1e-5.\n"
       <<"No reactor integration or outlet validation in this audit.\n";
    for(int bed=1;bed<=3;++bed) {
        const BedKinetics model(net,s,bed);const auto p="RXR"+std::to_string(bed)+".RXR.BLK.";
        out<<"Selectivity weights with explicit bounded roundoff import, bed "<<bed<<": "<<model.selectivity_roundoff_changes()<<'\n';
        for(const auto& record:model.selectivity_imports()) out<<"SELECTIVITY_IMPORT\t"<<bed<<'\t'<<record.reaction<<'\t'<<record.group<<'\t'<<record.raw<<'\t'<<record.used<<'\t'<<record.used-record.raw<<'\n';
        std::set<std::string> nodes;
        for(const auto& item:s.variables) if(item.first.rfind(p+"TEMP_[",0)==0) nodes.insert(item.first.substr((p+"TEMP_").size()));
        if(nodes.empty()) throw std::runtime_error("Missing source profile nodes.");
        for(const auto& node:nodes) {
            std::vector<double> rates,y;
            for(const auto& r:net.reactions) rates.push_back(exported_rate(s,p,upper(r.name),node));
            const auto assembled=model.assemble(rates);
            const double P=s.pressure_Pa(p+"PRES_"+node);bool nonnegative=true;
            for(const auto& name:net.species) { const double f=s.value(p+"P_"+upper(name)+"_"+node)/P;y.push_back(f);nonnegative=nonnegative&&f>=0; }
            const double sum=std::accumulate(y.begin(),y.end(),0.0);
            const bool closed=std::abs(sum-1)<=1e-10,valid=nonnegative&&closed;
            total.negative_nodes+=!nonnegative;total.unclosed_nodes+=!closed;
            std::vector<double> predicted;
            if(valid) predicted=model.sources(s.temperature_K(p+"TEMP_"+node),P,y);else ++total.excluded_nodes;
            for(std::size_t i=0;i<net.species.size();++i) {
                const double target=s.value(p+"NGEN_"+upper(net.species[i])+"_"+node);
                const double error=std::abs(assembled[i]-target);
                const bool diff=error>1e-12&&error>1e-10*std::max(std::abs(assembled[i]),std::abs(target));
                ++total.assembly_checks;total.assembly_differences+=diff;
                total.max_assembly_error=std::max(total.max_assembly_error,error);
                out<<"ASSEMBLY\t"<<bed<<'\t'<<node<<'\t'<<net.species[i]<<'\t'<<assembled[i]<<'\t'<<target<<'\t'<<error<<'\t'<<(diff?"difference":"within_tolerance")<<'\n';
                if(valid) {
                    const double e=std::abs(predicted[i]-target);
                    const bool d=e>1e-9&&e>1e-5*std::max(std::abs(predicted[i]),std::abs(target));
                    ++total.predicted_checks;total.predicted_differences+=d;
                    total.max_predicted_error=std::max(total.max_predicted_error,e);
                    out<<"PREDICTED\t"<<bed<<'\t'<<node<<'\t'<<net.species[i]<<'\t'<<predicted[i]<<'\t'<<target<<'\t'<<e<<'\t'<<(d?"difference":"within_tolerance")<<'\n';
                }
            }
            if(!valid) out<<"EXCLUDED_PREDICTION\t"<<bed<<'\t'<<node<<"\tnegative="<<!nonnegative<<"\tunclosed="<<!closed<<"\tsum="<<sum<<'\n';
        }
    }
    out<<"SUMMARY\nAssembly checks: "<<total.assembly_checks<<"\nAssembly differences: "<<total.assembly_differences
       <<"\nMax assembly error: "<<total.max_assembly_error<<"\nPredicted checks: "<<total.predicted_checks
       <<"\nPredicted differences: "<<total.predicted_differences<<"\nMax prediction error: "<<total.max_predicted_error
       <<"\nExcluded prediction nodes: "<<total.excluded_nodes<<"\nNegative nodes: "<<total.negative_nodes<<"\nUnclosed nodes: "<<total.unclosed_nodes<<'\n';
    if(!out) throw std::runtime_error("Failed source report.");
    return total;
}
}
