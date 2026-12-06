// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "QtaimIntegrationAdapters.h"
#include "QtaimJunctionQem.h"
#include <functional>
#include <numeric>

namespace cpplib::qtaim {

inline constexpr size_t default_shared_stage_steps=100;

struct SharedStageOptions {
    double spacing;
    size_t max_steps=default_shared_stage_steps;
    bool measure_timing=false;
    double mean_density=0.;
};

struct SharedStageStep {
    double junction_fraction=0.;
    double junction_rms=0.;
    size_t field_evaluations=0;
    size_t invalid_face_planes=0;
    double elapsed_seconds=0.;
    size_t density_splits=0;
    size_t density_samples=0;
};

struct SharedStageResult {
    ShortLinkRepairResult repaired;
    std::vector<SharedStageStep> steps;
    bool converged=false;
    double repair_seconds=0.;
    bool used_closed_repair=false;
    bool repair_performed=true;
};

using SharedStageObserver=std::function<void(size_t,const VertexGeometry&)>;
using SharedStageTopologyObserver=std::function<void(size_t,const SharedRepairMesh&)>;
enum class SharedStageSubstep { FaceNormal, FaceTangential, EdgeTransverse, JunctionRedistribution };
using SharedStageSubstepObserver=std::function<void(size_t,SharedStageSubstep,const VertexGeometry&)>;

inline SurfaceState makeSharedSurface(const SharedRepairMesh& mesh,std::span<const BasinCenter> centers,double spacing) {
    std::vector<StableAtomId> atoms;
    for(const auto& center:centers)atoms.push_back(center.atom);
    SurfaceBuilder builder(atoms);
    for(const auto& point:mesh.positions)builder.addVertex(point,{},spacing);
    builder.setPointBasins(mesh.memberships);
    for(const auto& t:mesh.triangles)
        builder.addTriangle(builder.addInterface(t.interface.a,t.interface.b,t.interface.shift),t.vertices);
    return builder.finish(mesh.cell);
}

namespace shared_stage_detail {
struct DensityRefinementReport {size_t splits=0,samples=0;};

inline SurfaceIndex splitDensityEdge(SharedRepairMesh& mesh,std::span<const short_link_detail::EdgeUse> uses,
                                     std::vector<uint8_t>& used) {
    using namespace short_link_detail;
    const auto edge=uses.front().edge;
    const auto midpoint=static_cast<SurfaceIndex>(mesh.positions.size());
    mesh.positions.push_back((mesh.positions[edge.a]+position(mesh,{edge.b,edge.shift}))*.5);
    auto& owners=mesh.memberships.emplace_back();
    for(const auto use:uses) {
        const auto t=mesh.triangles[use.triangle];
        const auto a=t.vertices[use.side],b=t.vertices[(use.side+1)%3],d=t.vertices[(use.side+2)%3];
        const auto placed=mesh_detail::edge(a,b).second;
        const PeriodicVertexRef mid{midpoint,placed.shift};
        owners.push_back({t.interface.a,subtractShift({},mid.shift)});
        owners.push_back({t.interface.b,subtractShift(t.interface.shift,mid.shift)});
        mesh.triangles[use.triangle]={t.interface,{a,mid,d}};
        mesh.triangles.push_back({t.interface,{mid,b,d}});
        used[use.triangle]=1;
    }
    sortUnique(owners);
    return midpoint;
}

inline void updateSplitContacts(SharedRepairMesh& mesh,std::vector<std::pair<EdgeKey,SurfaceIndex>>& split_edges) {
    using namespace short_link_detail;
    if(mesh.contacts.empty())return;
    std::sort(split_edges.begin(),split_edges.end());
    const auto count=mesh.contacts.size();
    for(size_t i=0;i<count;++i) {
        const auto edge=mesh.contacts[i];
        const auto it=std::lower_bound(split_edges.begin(),split_edges.end(),edge,
            [](const auto& entry,EdgeKey key){return entry.first<key;});
        if(it==split_edges.end()||it->first!=edge)continue;
        const PeriodicVertexRef mid{it->second,{}};
        mesh.contacts[i]=key({edge.a,{}},mid);
        mesh.contacts.push_back(key(mid,{edge.b,edge.shift}));
    }
    sortUnique(mesh.contacts);
}

// Each split creates one point in the canonical edge frame. Every incident
// interface, including all arms of a junction, uses that same periodic point.
template<class Field>
DensityRefinementReport refineDensity(SharedRepairMesh& mesh,const Field& field,
                                      double threshold,voronoi::WorkerPool* pool) {
    using namespace short_link_detail;
    DensityRefinementReport report;
    const IndependentMeshOptions limits;
    std::vector<double> density;
    const auto refresh=[&] {
        const auto first=density.size(), count=mesh.positions.size()-first;
        density.resize(mesh.positions.size());
        relaxation_detail::parallel(pool,count,[&](size_t k,auto&) {
            const auto i=first+k;
            const auto& p=mesh.positions[i];
            const double rho=[&] {
                if constexpr(requires {field.density(p);})return double(field.density(p));
                else return double(field(p).val);
            }();
            if(!std::isfinite(rho))throw std::runtime_error("QTAIM: nonfinite shared-mesh density");
            density[i]=rho;
        },"qtaim.shared-stage.refinement-density");
        report.samples+=count;
    };
    for(size_t round=0;round<limits.rounds;++round) {
        refresh();
        const auto uses=edgeUses(mesh.triangles);
        struct Candidate {size_t begin,end;double score;};
        std::vector<Candidate> candidates;
        for(size_t i=0;i<uses.size();) {
            const auto edge=uses[i].edge;
            size_t end=i+1;
            while(end<uses.size()&&uses[end].edge==edge)++end;
            const double score=edgeLengthSquared(mesh,edge)*std::max(density[edge.a],density[edge.b]);
            if(score>threshold)candidates.push_back({i,end,score});
            i=end;
        }
        std::sort(candidates.begin(),candidates.end(),[](auto a,auto b) {
            return a.score==b.score?a.begin<b.begin:a.score>b.score;
        });
        const auto before=mesh.triangles.size();
        std::vector<uint8_t> used(before);
        std::vector<std::pair<EdgeKey,SurfaceIndex>> split_edges;
        for(auto c:candidates) {
            if(report.splits>=limits.max_operations||mesh.positions.size()>=limits.max_vertices||
               mesh.positions.size()>=invalid_surface_index||mesh.triangles.size()+c.end-c.begin>=invalid_surface_index)break;
            bool busy=false;
            for(size_t i=c.begin;i<c.end;++i)
                busy|=used[uses[i].triangle]!=0||(i>c.begin&&uses[i-1].triangle==uses[i].triangle);
            if(busy)continue;
            const auto edge=uses[c.begin].edge;
            const auto midpoint=splitDensityEdge(mesh,std::span(uses).subspan(c.begin,c.end-c.begin),used);
            split_edges.push_back({edge,midpoint});
            ++report.splits;
        }
        if(split_edges.empty())break;
        updateSplitContacts(mesh,split_edges);
    }
    refresh();
    return report;
}

struct JunctionLink {
    PeriodicVertexRef neighbor;
    std::vector<BasinImage> owners;
};

inline auto junctionLinks(const SurfaceTopology& topology) {
    std::vector<std::vector<JunctionLink>> links(topology.vertices.size());
    for(size_t id=0;id<topology.edges.size();++id) {
        const auto& edge=topology.edges[id];
        std::vector<BasinImage> owners;
        for(auto tid:edge.triangles) {
            const auto& triangle=topology.triangles[tid];
            const auto use=std::find_if(triangle.edges.begin(),triangle.edges.end(),
                                        [id](const auto& item){return item.edge==id;});
            if(use==triangle.edges.end())throw std::logic_error("QTAIM: missing junction edge incidence");
            const auto& interface=topology.surfaces[triangle.surface].key;
            owners.push_back({interface.a,subtractShift({},use->shift)});
            owners.push_back({interface.b,subtractShift(interface.shift,use->shift)});
        }
        short_link_detail::sortUnique(owners);
        if(owners.size()<3)continue;
        const auto& key=edge.key;
        links[key.a].push_back({{key.b,key.shift},owners});
        for(auto& owner:owners)owner.shift=subtractShift(owner.shift,key.shift);
        links[key.b].push_back({{key.a,subtractShift({},key.shift)},std::move(owners)});
    }
    return links;
}

template<class Field>
SurfacePoint transverseEdgeTarget(const Field& field,const SurfacePoint& point,
                                  const SurfacePoint& a,const SurfacePoint& b,
                                  const RelaxationOptions& options,size_t& evaluations) {
    using namespace relaxation_detail;
    const auto chord=b-a;
    if(chord.r()<=options.minimum_step)return point;
    const auto axis=chord/chord.r();
    const auto seed=std::abs(axis[0])<.9?SurfacePoint{1,0,0}:SurfacePoint{0,1,0};
    const auto span=cross(axis,seed);
    const auto first=span/span.r();
    const std::array basis{first,cross(axis,first)};
    const auto base=field(point);
    ++evaluations;
    if(!finite(base))throw std::runtime_error("QTAIM: nonfinite edge field");
    const double bound=.5*std::min((a-point).r(),(b-point).r());
    const TransverseHessian hessian(base,basis);
    const auto gradient=base.grad-axis*dot(base.grad,axis);
    auto delta=hessian.minimum(options)?clipped(hessian.step(base.grad,basis,0,options),bound):
        clipped(-gradient/std::max(hessian.scale,options.curvature_absolute),bound);
    for(size_t trial=1;trial<options.max_point_evaluations&&delta.r()>options.minimum_step;++trial) {
        const auto candidate=field(point+delta);
        ++evaluations;
        if(finite(candidate)&&candidate.val<base.val)return point+delta;
        delta*=.5;
    }
    return point;
}

inline SurfacePoint junctionMeanOffset(const SurfaceState& state,size_t vertex) {
    const auto& topology=*state.topology();
    const auto point=state.geometry().position(vertex);
    SurfacePoint offset{};
    size_t count=0;
    for(auto id:topology.vertices[vertex].edges) {
        const auto& edge=topology.edges[id].key;
        if(edge.a==vertex){offset+=state.position({edge.b,edge.shift})-point;++count;}
        if(edge.b==vertex){offset+=state.position({edge.a,subtractShift({},edge.shift)})-point;++count;}
    }
    return count?offset/double(count):SurfacePoint{};
}

struct MotionResult {
    std::vector<SharedStageStep> steps;
    bool converged=false;
};

// The input is the shared mesh produced by the single Voronoi/QEM handoff.
template<class Field,class Motion=std::nullptr_t,class SubstepObserver=std::nullptr_t>
MotionResult advanceSharedBasins(SharedRepairMesh& mesh,std::span<const BasinCenter> centers,
    const Field& working,const SharedStageOptions& options,voronoi::WorkerPool* pool,const Field* final,
    const SharedStageObserver& observe={},const SharedStageTopologyObserver& observe_topology={},
    const Motion& motion=nullptr,const SubstepObserver& observe_substep=nullptr) {
    using namespace relaxation_detail;
    using Clock=std::chrono::steady_clock;
    constexpr bool symmetric=!std::is_same_v<Motion,std::nullptr_t>;
    if(!(options.spacing>0.)||!std::isfinite(options.spacing)||!options.max_steps)
        throw std::invalid_argument("QTAIM: shared stage requires positive spacing and step count");
    if(mesh.memberships.size()!=mesh.positions.size())
        throw std::invalid_argument("QTAIM: missing shared-stage memberships");
    for(const auto& owners:mesh.memberships)
        if(owners.size()<2||!std::is_sorted(owners.begin(),owners.end())||
           std::adjacent_find(owners.begin(),owners.end())!=owners.end())
            throw std::invalid_argument("QTAIM: invalid shared-stage memberships");

    if(!std::isfinite(options.mean_density)||options.mean_density<0.)
        throw std::invalid_argument("QTAIM: invalid shared-stage mean density");
    if constexpr(symmetric) {
        if(options.mean_density!=0.)
            throw std::invalid_argument("QTAIM: symmetric motion requires a prepared shared mesh");
    }
    const double density_threshold=IndependentDensityRefinement{options.mean_density,options.spacing}.threshold(options.spacing);
    if(options.mean_density>0.&&(!(density_threshold>0.)||!std::isfinite(density_threshold)))
        throw std::invalid_argument("QTAIM: invalid shared density refinement threshold");
    bool converged=false;
    std::vector<SharedStageStep> reports;
    {
        auto shared=makeSharedSurface(mesh,centers,options.spacing);
        auto shells=makeIndependentBasins(shared,centers);
        enum class Kind { Face,Edge,Corner };
        std::vector<Kind> kinds;
        std::vector<std::vector<JunctionLink>> links;
        size_t junction_count=0;
        std::vector<size_t> representative,evaluations,invalid;
        std::vector<SurfacePoint> expanded,next,junction_start;
        std::vector<VertexCorrectionState> correction;
        const auto updateLayout=[&] {
            const auto& top=shells.topology();
            const auto count=mesh.positions.size();
            links=junctionLinks(*shared.topology());
            representative.assign(count,top.origins.size());
            for(size_t i=0;i<top.origins.size();++i) {
                auto& target=representative[top.origins[i].vertex];
                if(target==top.origins.size())target=i;
            }
            kinds.resize(count);
            junction_count=0;
            for(size_t i=0;i<count;++i) {
                const auto& owners=mesh.memberships[i];
                if(owners.size()==2) {
                    if(representative[i]==top.origins.size())
                        throw std::invalid_argument("QTAIM: shared-stage face vertex has no incident triangle");
                    kinds[i]=Kind::Face;
                } else {
                    const auto& line=links[i];
                    kinds[i]=line.size()==2&&line[0].owners==owners&&line[1].owners==owners?Kind::Edge:Kind::Corner;
                    ++junction_count;
                }
            }
            expanded.resize(top.origins.size());
            next.resize(count);
            junction_start.resize(count);
            correction.resize(count);
            evaluations.resize(count);
            invalid.resize(count);
        };
        updateLayout();
        RelaxationOptions relaxation;
        relaxation.use_hessian_predictor=false;
        const auto publish=[&] {
            shared.beginIteration();
            for(size_t i=0;i<next.size();++i)shared.writeTrial(static_cast<SurfaceIndex>(i),next[i]);
            shared.acceptIteration();
        };
        bool finish_with_final_field=false;
        double fraction=.1;
        if(observe_topology)observe_topology(0,mesh);
        if(observe)observe(0,shared.geometry());
        for(size_t step=1;step<=options.max_steps;++step) {
            const auto start=options.measure_timing?Clock::now():Clock::time_point{};
            const bool final_step=step==options.max_steps||finish_with_final_field;
            const auto& field=final_step&&final?*final:working;
            DensityRefinementReport refinement;
            if(!symmetric&&step==1&&density_threshold>0.) {
                refinement=refineDensity(mesh,field,density_threshold,pool);
                if(refinement.splits) {
                    shared=makeSharedSurface(mesh,centers,options.spacing);
                    shells=makeIndependentBasins(shared,centers);
                    updateLayout();
                    if(observe_topology)observe_topology(step,mesh);
                }
            }
            const auto count=mesh.positions.size();
            const auto& top=shells.topology();
            std::fill(evaluations.begin(),evaluations.end(),0);
            std::fill(invalid.begin(),invalid.end(),0);
            for(size_t stage=0;stage<4;++stage) {
                const auto move=[&](size_t i,Scratch& scratch) {
                    const auto point=shared.geometry().position(i);
                    next[i]=point;
                    if(stage==2)junction_start[i]=point;
                    if(kinds[i]==Kind::Face&&stage<2) {
                        const auto copy=representative[i];
                        const auto plane=independent_detail::plane(top,shells.positions(),copy,scratch);
                        if(!plane.valid){++invalid[i];return;}
                        if(stage==0) {
                            const auto value = field(point);
                            if (!relaxation_detail::finite(value)) {
                                ++evaluations[i];
                                ++invalid[i];
                                return;
                            }
                            const FieldCache base{point,value,true};
                            Proposal trial;
                            trial.candidate=base;
                            trial.trust=correction[i].trust;
                            trial.damping=correction[i].damping;
                            const auto proposed=proposeFixedNormal(field,base,plane.normal,options.spacing,
                                .5*plane.shortest,relaxation,relaxation.max_point_evaluations,scratch,trial);
                            correction[i].trust=proposed.trust;
                            correction[i].damping=proposed.damping;
                            evaluations[i]=1+proposed.evaluations;
                            next[i]=proposed.candidate.point;
                        } else {
                            const auto offset=independent_detail::neighborMean(top,shells.positions(),copy)-
                                shells.positions()[copy];
                            next[i]=point+independent_detail::centroidMovement(offset,plane.normal,0.).total();
                        }
                    } else if(kinds[i]==Kind::Edge&&stage>=2) {
                        const auto a=shared.position(links[i][0].neighbor),b=shared.position(links[i][1].neighbor);
                        const auto target=stage==2?transverseEdgeTarget(field,point,a,b,relaxation,evaluations[i]):
                            (a+b)*.5;
                        next[i]=point+(target-point)*fraction;
                    } else if(kinds[i]==Kind::Corner&&stage==3) {
                        next[i]=point+junctionMeanOffset(shared,i)*fraction;
                    }
                };
                if constexpr(symmetric) {
                    parallel(pool,motion.size(),[&](size_t orbit,Scratch& scratch) {
                        const auto i=motion.representative(orbit);
                        move(i,scratch);
                        motion.place(orbit,shared.geometry(),next);
                    },"qtaim.shared-stage");
                } else parallel(pool,count,move,"qtaim.shared-stage");
                publish();
                if constexpr(!std::is_same_v<SubstepObserver,std::nullptr_t>) {
                    if(observe_substep)observe_substep(step,static_cast<SharedStageSubstep>(stage),shared.geometry());
                }
                // Only the two face substeps read the expanded, image-placed geometry.
                if(stage==0||stage==3) {
                    for(size_t i=0;i<expanded.size();++i)expanded[i]=shared.position(top.origins[i]);
                    shells.publish(expanded);
                }
            }
            double squares=0.;
            if constexpr(symmetric) {
                for(size_t orbit=0;orbit<motion.size();++orbit) {
                    const auto i=motion.representative(orbit);
                    if(kinds[i]!=Kind::Face)
                        squares+=double(motion.multiplicity(orbit))*(shared.geometry().position(i)-junction_start[i]).rSq();
                }
            } else {
                for(size_t i=0;i<count;++i)if(kinds[i]!=Kind::Face)
                    squares+=(shared.geometry().position(i)-junction_start[i]).rSq();
            }
            const auto rms=junction_count?std::sqrt(squares/junction_count):0.;
            const double seconds=options.measure_timing?std::chrono::duration<double>(Clock::now()-start).count():0.;
            reports.push_back({fraction,rms,std::accumulate(evaluations.begin(),evaluations.end(),size_t{}),
                                std::accumulate(invalid.begin(),invalid.end(),size_t{}),seconds,refinement.splits,refinement.samples});
            if(observe)observe(step,shared.geometry());
            converged=junction_count&&step>=2&&rms<.02*options.spacing;
            if(step==options.max_steps||(converged&&(!final||final_step)))break;
            if(converged)finish_with_final_field=true;
            fraction=rms>0.?std::min(.5,fraction*(options.spacing/10.)/rms):.5;
        }
        for(size_t i=0;i<mesh.positions.size();++i)mesh.positions[i]=shared.geometry().position(i);
    }
    return {std::move(reports),converged};
}

} // namespace shared_stage_detail

template<class Field>
SharedStageResult optimizeSharedBasins(SharedRepairMesh mesh,std::span<const BasinCenter> centers,
    const Field& working,const SharedStageOptions& options,voronoi::WorkerPool* pool=nullptr,const Field* final=nullptr,
    const SharedStageObserver& observe={},const SharedStageTopologyObserver& observe_topology={}) {
    using Clock=std::chrono::steady_clock;
    if(options.max_steps<2)throw std::invalid_argument("QTAIM: shared stage requires at least two steps");
    auto motion=shared_stage_detail::advanceSharedBasins(mesh,centers,working,options,pool,final,observe,observe_topology);
    const auto repair_start=options.measure_timing?Clock::now():Clock::time_point{};
    ShortLinkRepairOptions repair_options{.01*options.spacing};
    auto repaired=repairShortMeshLinks(mesh,repair_options,centers);
    const auto audit = auditShortLinkMesh(repaired.mesh);
    const bool used_closed_repair = !audit.edges.empty() || !audit.fans.empty();
    if(used_closed_repair) {
        JunctionQemOptions collapse_options{options.spacing};
        collapse_options.short_only=true;
        const auto initial_triangles=mesh.triangles.size();
        std::vector<PeriodicVertexRef> mapping;
        const auto collapse=simplifySharedJunctions(mesh,collapse_options,pool,&mapping);
        const auto collapsed_triangles=initial_triangles-mesh.triangles.size();
        repair_options.collapse_links=false;
        repaired=repairShortMeshLinks(std::move(mesh),repair_options,centers);
        repaired.old_to_new=std::move(mapping);
        repaired.report.merged_vertices=collapse.short_collapses;
        repaired.report.collapsed_triangles=collapsed_triangles;
        repaired.report.merge_seconds=collapse.short_seconds;
        const auto final_audit = auditShortLinkMesh(repaired.mesh);
        if(!final_audit.edges.empty() || !final_audit.fans.empty())
            throw std::runtime_error("QTAIM: closed short-link repair failed");
    }
    const double repair_seconds=options.measure_timing?std::chrono::duration<double>(Clock::now()-repair_start).count():0.;
    return {std::move(repaired),std::move(motion.steps),motion.converged,repair_seconds,used_closed_repair};
}

} // namespace cpplib::qtaim
