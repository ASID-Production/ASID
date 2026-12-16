// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "QtaimFieldProfiles.h"
#include "QtaimRepartition.h"
#include "QtaimSymmetricSharedMotion.h"
#include "QtaimSymmetricProbes.h"
#include "QtaimSymmetricVoronoi.h"
#include "QtaimSpecialSeedVoronoi.h"
#include "QtaimSpecialPositionShells.h"
#include "QtaimAdaptiveFirstStage.h"

namespace cpplib::qtaim {

struct CrystalBasinSite {
    StableAtomId id;
    uint32_t element;
    SurfacePoint fractional;
};

struct CrystalBasinOptions {
    double h0=.5,h1=.3,initial_alpha=.7; // Mesh spacing in angstroms before and after alpha reaches zero.
    size_t zero_steps=5,shared_steps=default_shared_stage_steps;
    FieldTolerances field;
    bool adaptive_first_stage=true;
    double first_stage_beta=.1,first_stage_target_beta=.1; // Fractions of h0 and h1, respectively.
    bool face_qem=false; // Use QEM for faces in the symmetric shared mesh.
    bool junction_qem=false; // Use QEM for junctions in the symmetric shared mesh.
};

struct CrystalBasinIntegral {
    StableAtomId atom;
    double mesh_volume;
    BasinIntegralResult integral;
};

struct CrystalBasinResult {
    SharedStageResult shared;
    RepartitionReport repartition;
    std::vector<CrystalBasinIntegral> integrals;
    size_t independent_steps=0;
    double seed_inset=0.;
    std::vector<AdaptiveFirstShell> adaptive_first_stage;
    bool independent_representatives=false,shared_representatives=false;
};

namespace crystal_pipeline_detail {
inline IndependentBasins symmetrizeSpecialSeedShells(const IndependentBasins& full,IndependentBasins reference,
    const geometry::Cell<double>& cell,std::span<const BasinCenter> centers,const CrystalSymmetryOrbits& orbits,
    voronoi::WorkerPool* pool) {
    std::vector<BasinBoundary> boundaries;
    for(const auto& center:centers)boundaries.push_back(makeBasinBoundary(full,center.atom));
    std::vector<geometry::Matrix<double>> rotations;
    for(const auto& op:orbits.operations)rotations.push_back(cell.fracToCart()*op.mat*cell.cartToFrac());
    auto points=reference.positions();
    for(const auto& shell:reference.topology().shells) {
        const auto representative=std::find_if(centers.begin(),centers.end(),[&](const auto& c){return c.atom==shell.atom;})-centers.begin();
        std::vector<size_t> images;
        for(size_t i=0;i<centers.size();++i)if(orbits.images[i].representative==representative)images.push_back(i);
        relaxation_detail::parallel(pool,shell.end_vertex-shell.first_vertex,[&](size_t k,auto&) {
            const auto v=shell.first_vertex+k;
            const auto radial=points[v]-shell.nucleus;
            const auto direction=radial/radial.r();
            double radius=0.;
            for(const auto image:images)for(const auto op:orbits.stabilizers[representative]) {
                const auto hit=boundaries[image].firstIntersection(orbits.images[image].rotation*(rotations[op]*direction));
                if(hit.status!=BoundaryHitStatus::Hit)
                    throw std::runtime_error(independent_detail::basinFailure(shell.atom,"cannot project symmetric seed ray"));
                radius+=hit.radius;
            }
            points[v]=shell.nucleus+direction*(radius/double(images.size()*orbits.stabilizers[representative].size()));
        },"qtaim.symmetric.seed-projection");
    }
    reference.publish(points);
    return expandSymmetricIndependentBasins(reference,centers,orbits);
}
inline repartition_detail::Tessellation cutRepresentativeSeeds(const IndependentBasins& representatives,
    const geometry::Cell<double>& cell,std::span<const BasinCenter> centers,const CrystalSymmetryOrbits& orbits,
    double inset,voronoi::WorkerPool* pool) {
    using namespace repartition_detail;
    const auto seeds=makeSymmetricVoronoiSeeds(representatives,cell,centers,orbits,inset);
    voronoi::VoronoiPipeline pipeline;
    pipeline.pool=pool;
    for(double cutoff:{1.5,2.5,3.5,4.5}) {
        buildSymmetricVoronoiCells(pipeline,cell,seeds,cutoff);
        bool valid=true;
        double radius2=0.;
        for(size_t i=0;i<seeds.selected.size();++i)if(seeds.selected[i]) {
            const auto& c=pipeline.context.cells[i];
            valid&=c.active&&c.topo.face.size()>0;
            for(size_t f=0;f<c.topo.face.size();++f)valid&=!(c.topo.face.data()[f]._pad&1);
            for(size_t v=0;v<c.topo.vert.size();++v)
                radius2=std::max(radius2,(c.topo.vert.data()[v].pos-c.meta.center).rSq());
        }
        if(!valid||4.*radius2>=cutoff*cutoff)continue;
        std::vector<voronoi::VoronoiCell> cells;
        cells.reserve(seeds.fractional.size());
        for(size_t i=0;i<seeds.fractional.size();++i)
            cells.push_back(symmetricVoronoiCellImage(pipeline.context,cell,seeds,i));
        std::vector<StableAtomId> atoms;
        for(const auto& center:centers)atoms.push_back(center.atom);
        std::vector<size_t> anchors;
        size_t offset=0;
        const auto order=seeds.operations.size();
        for(const auto& shell:representatives.topology().shells) {
            offset+=(shell.end_vertex-shell.first_vertex)*order;
            for(size_t op=0;op<order;++op)anchors.push_back(offset++);
        }
        return partitionPolygons(cells,{seeds.fractional,seeds.wraps,seeds.owners},atoms,cell,cutoff,anchors);
    }
    throw std::runtime_error("QTAIM: symmetric seed Voronoi cannot certify the neighbor range");
}
inline void randomProbes(std::span<SurfacePoint> points,std::mt19937_64& rng) {
    for(auto& p:points)for(size_t k=0;k<3;++k)p[k]=double(rng()>>11)*0x1p-53;
}

inline std::vector<size_t> countMemberships(const IndependentBasins& state,const geometry::Cell<double>& cell,
        std::span<const SurfacePoint> probes,voronoi::WorkerPool* pool) {
    struct Box {size_t basin;SurfacePoint low,high,shift;};
    std::vector<BasinBoundary> boundaries;
    std::vector<uint8_t> inside;
    std::vector<Box> boxes;
    const auto& shells=state.topology().shells;
    for(size_t i=0;i<shells.size();++i) {
        const auto& shell=shells[i];
        boundaries.push_back(makeBasinBoundary(state,shell.atom));
        const auto& boundary=boundaries.back();
        inside.push_back(boundary.locateFromExterior(boundary.nucleus())==BasinPointLocation::Inside);
        SurfacePoint low{INFINITY,INFINITY,INFINITY},high{-INFINITY,-INFINITY,-INFINITY};
        for(size_t v=shell.first_vertex;v<shell.end_vertex;++v) {
            const auto p=cell.cartToFrac()*state.positions()[v];
            for(size_t k=0;k<3;++k) {
                low[k]=std::min(low[k],p[k]);
                high[k]=std::max(high[k],p[k]);
            }
        }
        for(int x=int(std::ceil(-high[0]));x<=int(std::floor(1-low[0]));++x)
            for(int y=int(std::ceil(-high[1]));y<=int(std::floor(1-low[1]));++y)
                for(int z=int(std::ceil(-high[2]));z<=int(std::floor(1-low[2]));++z) {
                    const SurfacePoint shift{double(x),double(y),double(z)};
                    boxes.push_back({i,low+shift,high+shift,cell.fracToCart()*shift});
                }
    }
    std::vector<size_t> counts(probes.size());
    constexpr size_t batch=64;
    integration_detail::parallel(pool,(probes.size()+batch-1)/batch,[&](size_t block) {
        for(size_t i=block*batch;i<std::min(probes.size(),(block+1)*batch);++i) {
            const auto& p=probes[i];
            const auto cart=cell.fracToCart()*p;
            for(const auto& box:boxes) {
                if(p[0]<box.low[0]||p[0]>box.high[0]||p[1]<box.low[1]||p[1]>box.high[1]||
                   p[2]<box.low[2]||p[2]>box.high[2])continue;
                counts[i]+=boundaries[box.basin].locateAlongNucleusSegment(cart-box.shift,inside[box.basin])
                    !=BasinPointLocation::Outside;
            }
        }
    },"qtaim.pipeline.probe-membership");
    return counts;
}

inline double seedInset(const IndependentBasins& original,const geometry::Cell<double>& cell,
                        std::vector<SurfacePoint> active,size_t fresh_count,voronoi::WorkerPool* pool) {
    auto shell=original;
    std::vector<SurfacePoint> positions(original.positions().size());
    const auto& topology=original.topology();
    std::mt19937_64 rng(44);
    const auto retain=[&] {
        const auto counts=countMemberships(shell,cell,active,pool);
        size_t next=0;
        for(size_t i=0;i<counts.size();++i)if(counts[i]>=2)active[next++]=active[i];
        active.resize(next);
    };
    for(size_t step=0;;++step) {
        const double inset=double(step)/20.;
        bool changed=step==0;
        for(size_t i=0;i<positions.size();++i) {
            positions[i]=repartition_detail::insetSeed(topology.shells[topology.owners[i]].nucleus,
                                                       original.positions()[i],inset);
            changed|=(positions[i]-shell.positions()[i]).rSq()>0.;
        }
        if(!changed)throw std::runtime_error("QTAIM: seed radius floor reached with sampled overlaps");
        shell.publish(positions);
        retain();
        if(!active.empty())continue;
        active.resize(fresh_count);
        randomProbes(active,rng);
        retain();
        if(active.empty())return inset;
    }
}
} // namespace crystal_pipeline_detail

// The caller owns the worker pool and the immutable radial profiles. All
// geometric handoffs are in memory. Observers are optional and own any I/O.
template<bool Symmetric=false>
inline CrystalBasinResult calculateCrystalBasinsImpl(const geometry::Cell<double>& cell,
        std::span<const CrystalBasinSite> sites,const std::vector<RadialSpline>& splines,
        const CrystalBasinOptions& options,voronoi::WorkerPool* pool=nullptr,
        const std::function<void(const IndependentIterationReport&,const IndependentBasins&)>& observe_independent={},
        const SharedStageObserver& observe_shared={},const RepartitionObserver& observe_repartition={},
        std::span<const geometry::Symm<double>> operations={}) {
    using namespace crystal_pipeline_detail;
    if(sites.empty()||!options.zero_steps||options.zero_steps>200||options.shared_steps<2)
        throw std::invalid_argument("QTAIM: invalid crystal pipeline options");
    if(!std::isfinite(options.h0)||!std::isfinite(options.h1)||!(options.h1>0.)||options.h1>options.h0)
        throw std::invalid_argument("QTAIM: mesh spacing requires 0 < h1 <= h0");
    std::vector<BasinCenter> centers;
    std::vector<StableAtomId> atoms;
    std::vector<uint32_t> elements;
    std::vector<SurfacePoint> fractional;
    for(const auto& site:sites) {
        const auto f=repartition_detail::wrap(site.fractional).first;
        centers.push_back({site.id,cell.fracToCart()*f});
        atoms.push_back(site.id);
        elements.push_back(site.element);
        fractional.push_back(f);
    }
    const double volume=std::abs(cell.fracToCart().Det());
    const double n_probes=std::ceil(64.*volume);
    if(!(n_probes>=1.)||n_probes>=double(std::vector<SurfacePoint>{}.max_size()))
        throw std::invalid_argument("QTAIM: invalid Monte Carlo probe budget");
    const auto fresh_count=static_cast<size_t>(n_probes);
    const double mean=double(std::accumulate(elements.begin(),elements.end(),uint64_t{}))/volume;
    const auto radii=calibrateFieldRadii(cell,fractional,elements,splines,options.field,pool);
    const TaperedSplineField coarse(cell,fractional,elements,splines,std::vector<double>(splines.size(),4.));
    const TaperedSplineField working(cell,fractional,elements,splines,radii.working);
    std::optional<TaperedSplineField> final;
    if(radii.final!=radii.working)final.emplace(cell,fractional,elements,splines,radii.final);
    const auto& integration_field=final?*final:working;
    SamplingConfig sampling;
    const double initial_spacing=!options.adaptive_first_stage&&options.initial_alpha==0.?options.h1:options.h0;
    sampling.hm=initial_spacing; sampling.he=initial_spacing;
    sampling.geometric_preparation_iterations=0;
    sampling.check_preparation_diagonals=false;
    const voronoi::PairDensityPlanePolicy pair(splines,elements);
    IndependentInitializationOptions initial;
    initial.pair_density=&pair;
    std::conditional_t<Symmetric,CrystalSymmetryOrbits,std::nullptr_t> orbits{};
    auto state=[&] {
        if constexpr(Symmetric) {
            orbits=makeCrystalSymmetryOrbits(cell,fractional,elements,operations);
            if(orbits.hasSpecialPositions()) {
                // Build symmetric topology, then expand for the current
                // independent optimizer, which still moves every vertex.
                const auto representatives=initializeSpecialPositionShells(fractional,cell,atoms,centers,orbits,
                    sampling,pool,initial);
                return expandSymmetricIndependentBasins(representatives,centers,orbits);
            }
            return initializeSymmetricIndependentBasins(fractional,cell,atoms,centers,orbits,sampling,0,pool,initial);
        } else return initializeIndependentBasins(fractional,cell,atoms,centers,sampling,0,pool,initial);
    }();

    IndependentRelaxationOptions relax;
    relax.alpha.initial=options.initial_alpha;
    relax.max_iterations=200;
    relax.stagnation_iterations=201;
    relax.max_evaluations=100000000;
    relax.stop_on_convergence=false;
    relax.normal.minimum_quality=.95;
    for(const auto& t:state.topology().triangles) {
        const auto& v=t.vertices;
        const auto& p=state.positions();
        relax.normal.minimum_quality=std::min(relax.normal.minimum_quality,.95*mesh_detail::quality(p[v[0]],p[v[1]],p[v[2]]));
    }
    relax.density_refinement=IndependentDensityRefinement{mean,initial_spacing};
    if(initial_spacing>options.h1)relax.mesh_spacing_on_first_zero=options.h1;
    relax.active_probes_after_alpha_zero=true;
    relax.track_active_probe_rollback=false;
    std::vector<SurfacePoint> active;
    std::optional<SymmetricActiveProbes> symmetric_probes;
    std::mt19937_64 rng(43);
    bool reduce=false;
    if constexpr(Symmetric)reduce=!orbits.hasSpecialPositions();
    if constexpr(Symmetric) if(reduce) {
        symmetric_probes.emplace(cell,centers,orbits,options.h1,
            1+(fresh_count-1)/orbits.multiplicity,43,pool);
        relax.active_probe_correction=std::ref(*symmetric_probes);
    }
    if(!relax.active_probe_correction)relax.active_probe_correction=[&](const IndependentBasins& current,std::span<SurfacePoint> next,std::span<SurfacePoint>) {
        const size_t previous=active.size();
        active.resize(previous+fresh_count);
        randomProbes(std::span<SurfacePoint>(active).subspan(previous),rng);
        const auto counts=countMemberships(current,cell,active,pool);
        IndependentActiveProbeReport report;
        size_t retained=0;
        for(size_t i=0;i<counts.size();++i) {
            if(counts[i]==1)continue;
            report.void_probes+=counts[i]==0;report.overlap_probes+=counts[i]>1;
            report.retained_probes+=i<previous;
            active[retained++]=active[i];
        }
        active.resize(retained);
        independent_detail::pullTowardActiveProbes(cell,options.h1,current.positions(),active,next,pool,{},{});
        return report;
    };
    size_t step=0,zero=0;
    std::vector<AdaptiveFirstShell> adaptive;
    if(options.adaptive_first_stage) {
        adaptive=runAdaptiveFirstStage(state,coarse,options.h0,options.h1,options.first_stage_beta,options.first_stage_target_beta,mean,
            relax.max_iterations,relax.normal,pool);
        for(const auto& shell:adaptive)step=std::max(step,shell.transition_step);
        relax.alpha.initial=0.;
        relax.density_refinement=IndependentDensityRefinement{mean,options.h1};
        relax.mesh_spacing_on_first_zero.reset();
    }
    IndependentAlpha alpha(relax.alpha);
    relax.iteration_observer=[&](const IndependentIterationReport& r,const IndependentBasins& current) {
        ++step;zero+=r.alpha_used==0.;
        if(observe_independent)observe_independent(r,current);
    };
    relax.stop_after_iteration=[&](const IndependentIterationReport& r,const IndependentBasins&) {
        return r.compensation.changed||zero==options.zero_steps;
    };
    while(zero<options.zero_steps) {
        const bool at_zero=alpha.value()==0.;
        if(at_zero&&relax.mesh_spacing_on_first_zero) {
            relax.density_refinement=IndependentDensityRefinement{mean,options.h1};
            relax.mesh_spacing_on_first_zero.reset();
        }
        const auto solved=relaxSurface(state,at_zero?working:coarse,relax,pool,&alpha);
        if(solved.status!=RelaxationStatus::Stopped)
            throw std::runtime_error("QTAIM: independent optimization stopped at step "+std::to_string(step)+
                                     " with status "+std::to_string(int(solved.status)));
    }
    std::conditional_t<Symmetric,std::optional<IndependentBasins>,std::nullptr_t> representatives{};
    if constexpr(Symmetric)if(reduce) {
        representatives.emplace(std::move(state));
        state=expandSymmetricIndependentBasins(*representatives,centers,orbits);
    }
    if (symmetric_probes) symmetric_probes->appendActiveOrbits(active);
    const auto inset=seedInset(state,cell,std::move(active),fresh_count,pool);
    RepartitionReport report;
    bool symmetric_stage3=false;
    auto shared=[&]() -> SharedStageResult {
        if constexpr(Symmetric) {
            using namespace repartition_detail;
            bool movement_started=false;
            const auto symmetric_handoff=[&](const IndependentBasins& seed_state,double seed_inset) -> SharedStageResult {
                auto mesh=buildValidatedPartition(seed_state,cell,centers,seed_inset,options.h1,pool,observe_repartition,report,
                    [&](double attempt){
                        if(representatives)return cutRepresentativeSeeds(*representatives,cell,centers,orbits,attempt,pool);
                        return cutSpecialSeedOrbits(seed_state,cell,centers,operations,attempt,pool);
                    });
                const auto prepared=prepareSymmetricSharedMesh(mesh,centers,operations,options.h1,options.h1,mean,working,pool,options.face_qem,options.junction_qem);
                report.face_tolerance=options.h1/2.;
                report.face_seconds=prepared.faces.qem_seconds;
                report.junction_seconds=prepared.junctions.qem_seconds;
                report.junctions=prepared.junctions;
                symmetric_shared_detail::SharedMeshSymmetry symmetry(mesh.cell,centers,operations);
                const auto images=symmetry.describe(mesh,pool);
                symmetry.validateTriangles(mesh,images);
                const symmetric_shared_detail::SharedMotionOrbits motion(mesh,images,operations);
                movement_started=true;
                auto moved=shared_stage_detail::advanceSharedBasins(mesh,centers,working,
                    {options.h1,options.shared_steps},pool,final?&*final:nullptr,observe_shared,{},motion);
                moved.steps.front().density_splits=prepared.refinement.splits;
                moved.steps.front().density_samples=prepared.refinement.samples;
                ShortLinkRepairResult geometry{std::move(mesh)};
                // Final repair has a separate topology-changing symmetry work item.
                symmetric_stage3=true;
                return {std::move(geometry),std::move(moved.steps),moved.converged,0.,false,false};
            };
            try {
                if(reduce)return symmetric_handoff(state,inset);
                auto reference=initializeSpecialPositionShells(fractional,cell,atoms,centers,orbits,sampling,pool,initial);
                const auto symmetric_seeds=symmetrizeSpecialSeedShells(state,std::move(reference),cell,centers,orbits,pool);
                const auto symmetric_inset=seedInset(symmetric_seeds,cell,{},fresh_count,pool);
                return symmetric_handoff(symmetric_seeds,symmetric_inset);
            } catch(const std::invalid_argument& error) {
                if(movement_started)throw;
                report.symmetry_rejection=error.what();
                if(observe_repartition)observe_repartition("symmetric_handoff_rejected",0.);
            } catch(const std::runtime_error& error) {
                if(movement_started)throw;
                report.symmetry_rejection=error.what();
                if(observe_repartition)observe_repartition("symmetric_handoff_rejected",0.);
            }
        }
        auto repartition=repartitionSharedBasins(state,cell,centers,inset,options.h1,options.h1,pool,observe_repartition);
        repartition.report.symmetry_rejection=std::move(report.symmetry_rejection);
        report=std::move(repartition.report);
        return optimizeSharedBasins(std::move(repartition.mesh),centers,working,{options.h1,options.shared_steps,false,mean},
            pool,final?&*final:nullptr,observe_shared);
    }();
    const auto surface=makeSharedSurface(shared.repaired.mesh,centers,options.h1);
    std::vector<CrystalBasinIntegral> integrals;
    for(size_t i=0;i<centers.size();++i) {
        const auto& center=centers[i];
        if constexpr(Symmetric)if(symmetric_stage3&&orbits.images[i].representative!=i) {
            auto equivalent=integrals.at(orbits.images[i].representative);
            equivalent.atom=center.atom;
            integrals.push_back(equivalent);
            continue;
        }
        const auto boundary=makeBasinBoundary(surface,center,true);
        if constexpr(Symmetric)if(symmetric_stage3&&
           (!(boundary.signedMeshVolume()>0.)||boundary.locateFromExterior(center.position)!=BasinPointLocation::Inside))
            throw std::invalid_argument(independent_detail::basinFailure(center.atom,"nucleus outside rebuilt shell"));
        const auto prepared=prepareBasinIntegral(boundary,pool);
        integrals.push_back({center.atom,boundary.signedMeshVolume(),
            integrateDensity(prepared,[&](const auto& p){return integration_field.density(p);},default_radial_order,pool)});
    }
    return {std::move(shared),report,std::move(integrals),step,report.accepted_inset,std::move(adaptive),
        reduce,symmetric_stage3};
}

inline CrystalBasinResult calculateCrystalBasins(const geometry::Cell<double>& cell,
    std::span<const CrystalBasinSite> sites,const std::vector<RadialSpline>& splines,
    const CrystalBasinOptions& options,voronoi::WorkerPool* pool=nullptr,
    const std::function<void(const IndependentIterationReport&,const IndependentBasins&)>& observe_independent={},
    const SharedStageObserver& observe_shared={},const RepartitionObserver& observe_repartition={}) {
    return calculateCrystalBasinsImpl(cell,sites,splines,options,pool,observe_independent,observe_shared,observe_repartition);
}

inline CrystalBasinResult calculateSymmetricCrystalBasins(const geometry::Cell<double>& cell,
    std::span<const CrystalBasinSite> sites,const std::vector<RadialSpline>& splines,
    std::span<const geometry::Symm<double>> operations,const CrystalBasinOptions& options,
    voronoi::WorkerPool* pool=nullptr,const SharedStageObserver& observe_shared={}) {
    return calculateCrystalBasinsImpl<true>(cell,sites,splines,options,pool,{},observe_shared,{},operations);
}
} // namespace cpplib::qtaim
