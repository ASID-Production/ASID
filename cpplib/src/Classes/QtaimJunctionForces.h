// SPDX-License-Identifier: Apache-2.0
#pragma once
#include <algorithm>
#include <array>
#include <limits>
#include <cmath>
#include <span>
#include "QtaimSurface.h"

namespace cpplib::qtaim {
struct JunctionForceSolution {SurfacePoint position;size_t iterations=0;bool converged=false;};
// |F_j|=distance^2, F_j=distance*(neighbor-x). Minimize sum distance^3/3.
// The neighbors are frozen. Only arithmetic geometry is evaluated here.
inline JunctionForceSolution solveJunctionForces(const SurfacePoint& origin,std::span<const SurfacePoint> neighbors){
    JunctionForceSolution result{origin};double scale=0;
    for(size_t i=0;i<3;++i)if(!std::isfinite(origin[i]))return result;
    for(const auto& q:neighbors){const double distance=(q-origin).r();if(!std::isfinite(distance))return result;scale=std::max(scale,distance);}
    if(neighbors.empty()||scale==0){result.converged=true;return result;}
    if(!std::isfinite(scale))return result;
    if(std::all_of(neighbors.begin(),neighbors.end(),[&](const auto& q){return q==neighbors.front();})){result.position=neighbors.front();result.converged=true;return result;}
    SurfacePoint p;
    auto evaluate=[&](const SurfacePoint& at,SurfacePoint* gradient,std::array<double,9>* hessian){
        double energy=0;if(gradient)*gradient={};if(hessian)hessian->fill(0);
        for(const auto& q:neighbors){const auto d=at-(q-origin)/scale;const double r=d.r();energy+=r*r*r/3;
            if(gradient)*gradient+=d*r;
            if(hessian&&r>0)for(size_t i=0;i<3;++i)for(size_t j=0;j<3;++j)(*hessian)[3*i+j]+=(i==j?r:0)+d[i]*d[j]/r;
        }return energy;
    };
    for(size_t iteration=0;iteration<48;++iteration){
        SurfacePoint g;std::array<double,9> h;const double energy=evaluate(p,&g,&h);result.iterations=iteration;
        if(g.r()<=1e-13*(h[0]+h[4]+h[8])){result.converged=true;break;}
        // Positive-definite analytic Hessian; Cholesky avoids an explicit inverse.
        const double a=std::sqrt(h[0]),b=h[3]/a,c=h[6]/a,d=std::sqrt(h[4]-b*b),e=(h[7]-b*c)/d,f=std::sqrt(h[8]-c*c-e*e);
        if(!(a>0&&d>0&&f>0))break;
        const double y0=g[0]/a,y1=(g[1]-b*y0)/d,y2=(g[2]-c*y0-e*y1)/f;
        SurfacePoint step;step[2]=y2/f;step[1]=(y1-e*step[2])/d;step[0]=(y0-b*step[1]-c*step[2])/a;
        if(!std::isfinite(step.r()))break;
        if(step.r()<=1e-13){result.converged=true;break;}
        const double descent=SurfacePoint::Scalar(g,step);bool accepted=false;double fraction=1;
        for(size_t backtrack=0;backtrack<24;++backtrack){const auto candidate=p-step*fraction;
            const double trial=evaluate(candidate,nullptr,nullptr);
            if(trial<=energy-1e-4*fraction*descent||(step.r()<1e-8&&trial<=energy+16*std::numeric_limits<double>::epsilon()*std::max(1.,energy))){p=candidate;accepted=true;break;}fraction*=.5;}
        if(!accepted)break;
    }
    result.position=origin+p*scale;return result;
}
} // namespace cpplib::qtaim
