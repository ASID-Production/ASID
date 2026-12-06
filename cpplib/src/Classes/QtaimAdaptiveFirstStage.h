// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "QtaimIndependentBasins.h"

namespace cpplib::qtaim {

struct AdaptiveFirstStep {
    double proposed_rms=0.,applied_rms=0.,scale=1.,max_scaled_flux=0.,edge_limited_area_fraction=0.;
    size_t edge_limited=0,confirmation=0,field_evaluations=0;
};

struct AdaptiveFirstShell {
    StableAtomId atom;
    std::vector<AdaptiveFirstStep> steps;
    size_t transition_step=0,field_evaluations=0;
};

namespace adaptive_first_detail {

inline void appendShell(IndependentTopology& out,std::vector<SurfacePoint>& points,
                        const IndependentBasins& source,const IndependentShell& shell) {
    const auto& t=source.topology();
    const auto begin=points.size(),first_triangle=out.triangles.size();
    for(size_t i=shell.first_vertex;i<shell.end_vertex;++i) {
        points.push_back(source.positions()[i]);
        out.origins.push_back(t.origins[i]);
        out.owners.push_back(independent_detail::index(out.shells.size()));
        out.target_spacing.push_back(t.target_spacing[i]);
    }
    for(size_t i=shell.first_triangle;i<shell.end_triangle;++i) {
        auto triangle=t.triangles[i];
        for(auto& v:triangle.vertices)v=independent_detail::index(begin+(v-shell.first_vertex));
        out.triangles.push_back(triangle);
    }
    out.shells.push_back({shell.atom,shell.nucleus,begin,points.size(),first_triangle,out.triangles.size()});
}

inline double stepScale(double rms,double budget) {
    return rms<=budget?1.:budget/rms;
}

inline size_t advanceConfirmation(size_t previous,double proposed_rms,double target_rms) {
    return proposed_rms<=target_rms?previous+1:0;
}

template<class Field>
AdaptiveFirstShell advance(IndependentBasins& shell,const Field& field,double h0,double h1,double budget,
    double target_rms,double mean,size_t limit,const RelaxationOptions& normal,relaxation_detail::Scratch& scratch) {
    using namespace relaxation_detail;
    using namespace independent_detail;
    AdaptiveFirstShell result{shell.topology().shells.front().atom};
    const auto& topology=shell.topology();
    const auto n=shell.positions().size();
    std::vector<SurfacePoint> next(n),delta(n);
    std::vector<double> area(n);
    std::vector<FieldCache> samples(n);
    size_t confirmed=0;
    for(size_t step=1;step<=limit;++step) {
        const auto& p=shell.positions();
        std::fill(area.begin(),area.end(),0.);
        for(const auto& t:topology.triangles) {
            const auto v=t.vertices;
            const auto share=cross(p[v[1]]-p[v[0]],p[v[2]]-p[v[0]]).r()/6.;
            for(const auto i:v)area[i]+=share;
        }
        double weighted=0.,total=0.,limited_area=0.;
        AdaptiveFirstStep report;
        for(size_t i=0;i<n;++i) {
            const auto local=plane(topology,p,i,scratch);
            if(!local.valid)throw std::runtime_error(basinFailure(result.atom,"invalid adaptive normal plane"));
            samples[i]={p[i],field(p[i]),true};
            if(!finite(samples[i].value))throw std::runtime_error(basinFailure(result.atom,"nonfinite adaptive field"));
            delta[i]=cachedNormalStep(samples[i].value,local.normal,h0,local.shortest,normal);
            const auto length=delta[i].r();
            const auto edge_cap=normal.maximum_displacement_fraction*local.shortest;
            if(edge_cap<=normal.step_fraction*h0&&length>=edge_cap*(1.-1e-12)) {
                ++report.edge_limited;
                limited_area+=area[i];
            }
            weighted+=area[i]*length*length;
            total+=area[i];
            report.max_scaled_flux=std::max(report.max_scaled_flux,scaledFlux(samples[i].value.grad,local.normal,normal));
        }
        if(!(total>0.)||!std::isfinite(total+weighted))
            throw std::runtime_error(basinFailure(result.atom,"invalid adaptive surface area or RMS"));
        report.proposed_rms=std::sqrt(weighted/total);
        report.scale=stepScale(report.proposed_rms,budget);
        report.applied_rms=report.proposed_rms*report.scale;
        report.edge_limited_area_fraction=limited_area/total;
        for(size_t i=0;i<n;++i)next[i]=p[i]+delta[i]*report.scale;
        shell.publish(next);
        for(size_t i=0;i<n;++i) {
            const auto local=plane(topology,p,i,scratch);
            if(!local.valid)throw std::runtime_error(basinFailure(result.atom,"invalid adaptive redistribution plane"));
            next[i]=p[i]+centroidMovement(neighborMean(topology,p,i)-p[i],local.normal,0.).total();
        }
        shell.publish(next);
        confirmed=advanceConfirmation(confirmed,report.proposed_rms,target_rms);
        report.confirmation=confirmed;
        result.field_evaluations+=n;
        report.field_evaluations=result.field_evaluations;
        result.steps.push_back(report);
        if(confirmed!=3)continue;
        if(h1<h0) {
            for (size_t i = 0; i < n; ++i) {
                const auto point = shell.positions()[i];
                samples[i] = {point, field(point), true};
                if (!finite(samples[i].value))
                    throw std::runtime_error(basinFailure(result.atom,"nonfinite transition field"));
            }
            result.field_evaluations += n;
            IndependentMeshOptions mesh;
            mesh.rounds=96;
            const IndependentMeshEditor::MidpointDensity midpoint=[&](std::span<const SurfacePoint> positions,std::span<double> rho) {
                for(size_t i=0;i<positions.size();++i)rho[i]=field(positions[i]).val;
                result.field_evaluations+=positions.size();
                return true;
            };
            const auto threshold=IndependentDensityRefinement{mean,h1}.threshold(h1);
            const auto repaired=IndependentMeshEditor::repair(shell,mesh,normal,samples,threshold,{},0.,false,h1,nullptr,&midpoint);
            if(repaired.limited||repaired.remaining_long_edges||repaired.density.deferred||repaired.invalid_field||repaired.field_limited)
                throw std::runtime_error(basinFailure(result.atom,"adaptive transition mesh refinement failed"));
        }
        result.transition_step=step;
        return result;
    }
    return result;
}

} // namespace adaptive_first_detail

template<class Field>
std::vector<AdaptiveFirstShell> runAdaptiveFirstStage(IndependentBasins& state,const Field& field,
    double h0,double h1,double beta,double target_beta,double mean,size_t limit,const RelaxationOptions& normal,
    voronoi::WorkerPool* pool) {
    using namespace adaptive_first_detail;
    using relaxation_detail::Scratch;
    const double budget=beta*h0;
    const double target_rms=target_beta*h1;
    if(!(budget>0.)||!std::isfinite(budget)||!limit)
        throw std::invalid_argument("QTAIM: invalid adaptive first-stage budget or iteration limit");
    if(!(target_rms>0.)||!std::isfinite(target_rms)||target_rms>budget)
        throw std::invalid_argument("QTAIM: adaptive transition RMS must be positive and no larger than the step budget");
    const auto& original=state.topology();
    std::vector<IndependentBasins> shells;
    for(const auto& shell:original.shells) {
        auto topology=std::make_shared<IndependentTopology>();
        topology->frame=original.frame;
        topology->source_generation=original.source_generation;
        topology->generation=original.generation;
        std::vector<SurfacePoint> points;
        appendShell(*topology,points,state,shell);
        independent_detail::adjacency(*topology);
        shells.emplace_back(std::move(topology),std::move(points));
    }
    std::vector<size_t> order(shells.size());
    std::iota(order.begin(),order.end(),0);
    std::stable_sort(order.begin(),order.end(),[&](size_t a,size_t b){
        return shells[a].positions().size()>shells[b].positions().size();
    });
    std::vector<AdaptiveFirstShell> reports(shells.size());
    const auto work=[&](size_t task,Scratch& scratch) {
        const auto i=order[task];
        reports[i]=advance(shells[i],field,h0,h1,budget,target_rms,mean,limit,normal,scratch);
    };
    if(pool)pool->parallel_for<Scratch,true>(order.size(),[](voronoi::WorkerContext& c){return Scratch(c.memory);},
        work,"qtaim.adaptive-first.shells");
    else {Scratch scratch;for(size_t i=0;i<order.size();++i)work(i,scratch);}
    std::string pending;
    for(const auto& report:reports)if(!report.transition_step) {
        const auto& last=report.steps.back();
        pending+=" atom="+std::to_string(report.atom)+" R="+std::to_string(last.proposed_rms)+
            " s="+std::to_string(last.scale)+" confirmation="+std::to_string(last.confirmation);
    }
    if(!pending.empty())throw std::runtime_error("QTAIM: adaptive first-stage iteration limit."+pending);
    auto topology=std::make_shared<IndependentTopology>();
    topology->frame=original.frame;
    topology->source_generation=original.source_generation;
    std::vector<SurfacePoint> points;
    topology->generation=original.generation;
    for(const auto& source:shells) {
        topology->generation=std::max(topology->generation,source.topology().generation);
        appendShell(*topology,points,source,source.topology().shells.front());
    }
    independent_detail::adjacency(*topology);
    state=IndependentBasins(std::move(topology),std::move(points));
    return reports;
}

} // namespace cpplib::qtaim
