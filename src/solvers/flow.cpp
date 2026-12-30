#include "flow_solver.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace ccr {
namespace {
using Vector=std::vector<double>;
bool linear_solve(std::vector<Vector> a,Vector b,Vector& solution) {
    const auto n=b.size();
    for(std::size_t j=0;j<n;++j) {
        std::size_t pivot=j;
        for(std::size_t i=j+1;i<n;++i) if(std::abs(a[i][j])>std::abs(a[pivot][j])) pivot=i;
        if(!std::isfinite(a[pivot][j])||std::abs(a[pivot][j])<1e-25) return false;
        std::swap(a[pivot],a[j]);std::swap(b[pivot],b[j]);
        for(std::size_t i=j+1;i<n;++i) {
            const double q=a[i][j]/a[j][j];
            for(std::size_t c=j+1;c<n;++c) a[i][c]-=q*a[j][c];
            b[i]-=q*b[j];
        }
    }
    solution.assign(n,0);
    for(std::size_t i=n;i-->0;) {
        double value=b[i];for(std::size_t j=i+1;j<n;++j) value-=a[i][j]*solution[j];
        solution[i]=value/a[i][i];if(!std::isfinite(solution[i])) return false;
    }
    return true;
}
bool backward_step(const detail::FlowDerivative& rhs_function,const Vector& old,double end_volume,double h,const MaterialOptions& o,const Vector& lower,Vector& x) {
    const auto n=old.size();x=old;
    const auto norm=[&](const Vector& r,const Vector& state) {
        double v=0;
        for(std::size_t i=0;i<n;++i) {
            const double magnitude=std::max(std::abs(old[i]),std::abs(state[i]));
            double scale=o.absolute_tolerance_kmol_s+o.relative_tolerance*magnitude;
            // Absolute integration tolerance must not let Newton accept an
            // unchanged, almost depleted species while its source consumes it.
            // Tighten the residual scale, without flooring/changing any flow.
            if(magnitude>0) scale=std::min(scale,magnitude);
            v=std::max(v,std::abs(r[i])/scale);
        }
        return v;
    };
    const auto residual=[&](const Vector& state,const Vector& d) {
        Vector r(n);for(std::size_t i=0;i<n;++i) r[i]=state[i]-old[i]-h*d[i];return r;
    };
    for(int iteration=0;iteration<18;++iteration) {
        const auto d=rhs_function(end_volume,x),r=residual(x,d);const double error=norm(r,x);
        if(error<1e-4) return true;
        std::vector<Vector> jac(n,Vector(n));
        for(std::size_t j=0;j<n;++j) {
            auto perturbed=x;
            double delta=1e-7*std::max(x[j],1e-5);
            perturbed[j]+=delta;
            Vector shifted;
            try {shifted=rhs_function(end_volume,perturbed);} catch(const std::domain_error&) {
                if(x[j]-lower[j]<delta) return false;
                delta=-delta;perturbed=x;perturbed[j]+=delta;
                try {shifted=rhs_function(end_volume,perturbed);} catch(const std::domain_error&) {return false;}
            }
            for(std::size_t i=0;i<n;++i) jac[i][j]=(i==j?1.0:0.0)-h*(shifted[i]-d[i])/delta;
        }
        Vector rhs=r,dx;for(auto& v:rhs) v=-v;
        if(!linear_solve(std::move(jac),std::move(rhs),dx)) return false;
        double alpha=1;
        for(std::size_t i=0;i<n;++i) if(dx[i]<0) alpha=std::min(alpha,.995*(x[i]-lower[i])/-dx[i]);
        bool accepted=false;
        for(int line=0;line<18&&alpha>1e-14;++line,alpha*=.5) {
            Vector next=x;for(std::size_t i=0;i<n;++i) next[i]+=alpha*dx[i];
            Vector next_d;
            try {next_d=rhs_function(end_volume,next);} catch(const std::domain_error&) {continue;}
            if(norm(residual(next,next_d),next)<error) {x=std::move(next);accepted=true;break;}
        }
        if(!accepted) return false;
    }
    return false;
}
}
MaterialResult detail::integrate_flows(const FlowDerivative& rhs_function,const Vector& inlet,double volume,const MaterialOptions& o,
        const Vector& lower_bounds,const AcceptedFlowStep& accepted_step,std::size_t auxiliary_states) {
    if(!std::isfinite(volume)||volume<0||!std::isfinite(o.relative_tolerance)||o.relative_tolerance<=0||
       !std::isfinite(o.absolute_tolerance_kmol_s)||o.absolute_tolerance_kmol_s<=0||
       !std::isfinite(o.minimum_step_m3)||o.minimum_step_m3<=0||
       !std::isfinite(o.initial_step_m3)||o.initial_step_m3<o.minimum_step_m3||o.max_attempts==0)
        throw std::runtime_error("Invalid material integration controls.");
    if(auxiliary_states>=inlet.size()) throw std::invalid_argument("Invalid number of auxiliary states.");
    Vector lower=lower_bounds;if(lower.empty()) lower.assign(inlet.size(),0);
    if(lower.size()!=inlet.size()) throw std::invalid_argument("Flow-bound vector size mismatch.");
    for(std::size_t i=0;i<lower.size();++i) if(!std::isfinite(lower[i])||lower[i]>0||!std::isfinite(inlet[i])||inlet[i]<lower[i]) throw std::invalid_argument("Invalid flow bound/inlet.");
    const auto initial_sources=rhs_function(0,inlet); // validate inlet domains
    if(initial_sources.size()!=inlet.size()) throw std::invalid_argument("Material derivative vector size mismatch.");
    MaterialResult result;result.component_flows_kmol_s=inlet;
    if(volume>0) for(std::size_t i=0;i<inlet.size();++i) if(inlet[i]==lower[i]&&initial_sources[i]<0) {
        result.stop_reason="outward_source_at_zero_component_"+std::to_string(i);return result;
    }
    double step=std::min(o.initial_step_m3,volume);
    for(std::size_t attempt=0;attempt<o.max_attempts&&result.reached_volume_m3<volume;++attempt) {
        const double remaining=volume-result.reached_volume_m3;
        step=std::min(step,remaining);
        if(step<o.minimum_step_m3||result.reached_volume_m3+step==result.reached_volume_m3) {
            result.stop_reason="minimum_step";return result;
        }
        Vector full,half,two;
        const double end_volume=result.reached_volume_m3+step;
        const bool success=backward_step(rhs_function,result.component_flows_kmol_s,end_volume,step,o,lower,full)&&
            backward_step(rhs_function,result.component_flows_kmol_s,result.reached_volume_m3+step/2,step/2,o,lower,half)&&
            backward_step(rhs_function,half,end_volume,step/2,o,lower,two);
        double error=std::numeric_limits<double>::infinity();
        if(success) {
            error=0;
            for(std::size_t i=0;i<two.size();++i) error=std::max(error,std::abs(two[i]-full[i])/
                (o.absolute_tolerance_kmol_s+o.relative_tolerance*std::max(std::abs(two[i]),std::abs(result.component_flows_kmol_s[i]))));
        }
        if(error<=1) {
            result.component_flows_kmol_s=std::move(two);
            const auto first=result.component_flows_kmol_s.begin();
            const auto last=result.component_flows_kmol_s.end()-auxiliary_states;
            const double total=std::accumulate(first,last,0.0);
            bool signed_state=false;
            for(auto it=first;it!=last;++it) if(*it<0) {signed_state=true;result.largest_negative_mole_fraction=std::max(result.largest_negative_mole_fraction,-*it/total);}
            result.accepted_signed_states+=signed_state;
            result.reached_volume_m3=step==remaining?volume:result.reached_volume_m3+step;
            ++result.accepted_steps;
            if(accepted_step) accepted_step(result.reached_volume_m3,result.component_flows_kmol_s);
        } else ++result.rejected_steps;
        step*=std::isfinite(error)?std::clamp(.85/std::sqrt(std::max(error,1e-20)),.2,2.0):.25;
    }
    result.complete=result.reached_volume_m3==volume;
    result.stop_reason=result.complete?"completed":"attempt_limit";
    return result;
}
}
