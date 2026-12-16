// SPDX-License-Identifier: Apache-2.0
#pragma once

#include <chrono>
#include <functional>
#include <numbers>
#include "QtaimInitialization.h"
#include "QtaimRemeshing.h"
#include "QtaimJunctionForces.h"
#include "Splines.h"

namespace cpplib::qtaim {

enum class RelaxationStatus {
    Converged, IterationLimit, EvaluationLimit, Stalled, NeedsRefinement,
    InvalidGeometry, InvalidField, SingularCorrection, ValidationLimit,
    IntersectionFound, RepairFailed, RestartLimit, TopologyChanged, Stopped
};
enum class IntersectionMode { EveryStep, FinalOnly, RepairAndRestart, EveryIteration };
struct IntersectionContact {SurfaceIndex first,second;LatticeShift shift;};
struct IterationIntersectionReport {
    size_t iteration=0,tested_pairs=0;
    bool limited=false;
    std::vector<IntersectionContact> contacts;
};
enum class RelaxationSubstep { CurveNormal, CurveLongitudinal, Nodes, FaceTangential, FaceNormal };
struct RelaxationResult;
struct RelaxationOptions {
    double maximum_displacement_fraction=.5;
    bool legacy_junction_motion=false; // Diagnostic comparison with the former field-driven edge/node stages.
    // Called once at the boundary before a global iteration; its value is
    // frozen for all five substeps, workers and local Newton retries.
    std::function<double(size_t,const SurfaceState&)> displacement_fraction_for_iteration;
    bool remesh_after_iteration=true;
    MeshAdaptationOptions remeshing;
    std::function<void(size_t,const MeshAdaptationResult&,const SurfaceState&)> remeshing_observer;
    size_t max_iterations=400,max_evaluations=10000000,max_point_evaluations=12;
    size_t max_stagnant_sweeps=12,redistribute_every=4,stagnation_iterations=4,local_substeps=1;
    size_t redistribution_iterations=1;
    size_t intersection_every=4; // Global iterations; input and final output are always checked.
    double flux_absolute=1e-7,flux_relative=2e-3;
    double node_absolute=1e-6,node_relative=2e-3; // Geometric displacement tolerance, in angstroms and local spacing.
    double gap_absolute=1e-12,gap_relative=.02,curvature_absolute=1e-12,curvature_relative=1e-10;
    double maximum_tangential_cosine=.5;
    double step_fraction=.35,tangential_fraction=.08,minimum_quality=.005,redistribute_quality=.08;
    double max_edge_ratio=4,minimum_step=1e-12,stagnation_fraction=1e-5;
    bool redistribute=true,require_closed_partition=true,check_intersections=true;
    IntersectionMode intersection_mode=IntersectionMode::EveryIteration;
    bool use_hessian_predictor=false;
    size_t max_intersection_restarts=8,max_repair_rounds=32;
    std::function<void(RelaxationSubstep,const SurfaceState&)> substep_observer;
    std::function<void(const IterationIntersectionReport&,const SurfaceState&)> iteration_intersection_observer;
    std::function<void(size_t,const RelaxationResult&,const SurfaceState&)> iteration_observer;
    std::function<void(RelaxationSubstep,size_t,const SurfaceState&)> redistribution_observer;
    // Diagnostic only; throwing here rolls the unpublished trial back via IterationGuard.
    std::function<void(size_t,RelaxationSubstep,const SurfaceState&,const VertexGeometry&)> trial_observer;
    void (*pass_observer)(const RelaxationResult&,size_t)=nullptr; // Between full passes only.
    // Diagnostic ablation switches. Defaults retain the production checks.
    // Normals themselves remain part of the solver, even if their validity
    // check is disabled; disabling a check is not a convergence certificate.
    bool check_initial_partition=true,check_volumes=true;
    bool check_triangle_quality=true,check_triangle_orientation=true,check_edge_lengths=true;
    bool check_line_order=true,check_normal_validity=true;
    size_t max_collision_entries=10000000;
    void validate() const {
        if(intersection_mode!=IntersectionMode::EveryStep && intersection_mode!=IntersectionMode::FinalOnly &&
           intersection_mode!=IntersectionMode::RepairAndRestart && intersection_mode!=IntersectionMode::EveryIteration)throw std::invalid_argument("QTAIM: invalid intersection mode");
        for(double v:{maximum_displacement_fraction,flux_absolute,node_absolute,gap_absolute,curvature_absolute,step_fraction,minimum_step,max_edge_ratio})
            if(!std::isfinite(v) || v<=0) throw std::invalid_argument("QTAIM: invalid positive relaxation parameter");
        for(double v:{flux_relative,node_relative,gap_relative,curvature_relative,maximum_tangential_cosine,tangential_fraction,
                      minimum_quality,redistribute_quality,stagnation_fraction})
            if(!std::isfinite(v) || v<0) throw std::invalid_argument("QTAIM: invalid relaxation parameter");
        if(!max_iterations || !max_evaluations || max_point_evaluations<2 || !max_stagnant_sweeps ||
           !stagnation_iterations || !local_substeps || !redistribution_iterations || !intersection_every || !max_collision_entries || step_fraction>.5 || tangential_fraction>.25 ||
           maximum_displacement_fraction>1 || minimum_quality>=1 || redistribute_quality>=1 || maximum_tangential_cosine>1 || stagnation_fraction>=1 || !max_repair_rounds)
            throw std::invalid_argument("QTAIM: invalid relaxation limits");
    }
};
struct RelaxationResult {
    RelaxationStatus status=RelaxationStatus::IterationLimit;
    size_t iterations=0,evaluations=0,element_evaluations=0,rejected_steps=0;
    size_t redistribution_publications=0,redistribution_rejections=0; // element_evaluations is always zero in stage 7.
    size_t hessian_steps=0,mesh_steps=0,joint_steps=0,switches=0,redistributions=0;
    size_t singular_points=0,normal_fallbacks=0,collision_pairs=0;
    size_t point_updates=0,point_rejections=0,two_point_models=0;
    size_t geometry_rejections=0,collision_rejections=0,flux_rejections=0;
    size_t intersection_checks=0,inner_intersection_checks=0,full_passes=0,intersection_restarts=0,repair_checks=0,repaired_vertices=0;
    size_t iteration_intersection_checks=0,iteration_contacts=0,substep_intersection_checks=0;
    size_t last_intersection_iteration=0;
    bool final_intersections_found=false;
    double optimization_seconds=0,intersection_seconds=0,repair_seconds=0;
    std::array<size_t,7> switch_reasons{};
    std::array<size_t,13> pass_statuses{};
    size_t mesh_flips=0,mesh_splits=0,mesh_collapses=0,mesh_rejected_batches=0;
    bool mesh_adaptation_limited=false,metrics_need_refresh=false;
    double max_vertex_flux=0,max_scaled_vertex=0;
    double rms_scaled_vertex=0,minimum_quality=1,max_edge_ratio=0,elapsed_seconds=0;
    bool closed_partition_checked=false,intersections_checked=false,validation_limited=false;
    bool converged() const noexcept {return status==RelaxationStatus::Converged;}
};

namespace relaxation_detail {
using Matrix=geometry::Matrix<double>;
inline double dot(const SurfacePoint& a,const SurfacePoint& b) {return SurfacePoint::Scalar(a,b);}
inline SurfacePoint cross(const SurfacePoint& a,const SurfacePoint& b) {return SurfacePoint::Vector(a,b);}
inline bool exact(const SurfacePoint& a,const SurfacePoint& b) {return a.a==b.a;}
inline double matrixScale(const Matrix& h) {double s=0;for(size_t i=0;i<9;++i)s=std::max(s,std::abs(h[i]));return s;}
inline double matrixScale(const SymmetricHessian& h) {
    double scale = 0;
    for (double value : h.upper) scale = std::max(scale, std::abs(value));
    return scale;
}
inline bool finite(const TripleDouble& f) {
    if(!std::isfinite(f.val)) return false;
    for(size_t i=0;i<3;++i) if(!std::isfinite(f.grad[i])) return false;
    for(double value : f.hess.upper) if(!std::isfinite(value)) return false;
    return true;
}
struct View {
    const VertexGeometry& geometry;const geometry::Cell<double>& cell;
    SurfacePoint position(PeriodicVertexRef r) const {return geometry.position(r.vertex)+mesh_detail::translation(cell,r.shift);}
};
struct StarGroup {
    SurfaceIndex surface;
    LatticeShift placement;
    std::vector<SurfaceIndex> triangles;
    std::vector<PeriodicVertexRef> neighbors;
};
struct Layout {
    const SurfaceTopology* topology;
    std::vector<StarGroup> groups;
    std::vector<size_t> offsets;
    std::vector<SurfaceIndex> owners;
    std::vector<SurfaceIndex> vertices;
    struct LineNeighbors {PeriodicVertexRef previous,next;bool valid=false;};
    std::vector<LineNeighbors> line_neighbors;
    std::vector<std::vector<PeriodicVertexRef>> node_neighbors;
    std::vector<VertexKind> kinds;
    bool geometric_junctions=false;
    explicit Layout(const SurfaceTopology& top,bool unified=false):topology(&top),offsets(top.vertices.size()+1),line_neighbors(top.vertices.size()),node_neighbors(top.vertices.size()) {
        geometric_junctions=unified;for(size_t i=0;i<top.constraints.size();++i){auto kind=top.constraints[i].kind;
            if(!top.point_basins.empty()){if(top.point_basins[i].size()<2)throw std::invalid_argument("QTAIM: unresolved rank below two");kind=top.point_basins[i].size()==2?VertexKind::FaceInterior:VertexKind::JunctionNode;}
            else if(unified&&kind!=VertexKind::FaceInterior)kind=VertexKind::JunctionNode;kinds.push_back(kind);}
        std::vector<std::map<std::pair<SurfaceIndex,LatticeShift>,StarGroup>> by_vertex(top.vertices.size());
        for(size_t t=0;t<top.triangles.size();++t) {
            const auto& triangle=top.triangles[t];
            for(size_t c=0;c<3;++c) {
                const auto ref=triangle.vertices[c];
                if(ref.vertex>=top.vertices.size() || triangle.surface>=top.surfaces.size())
                    throw std::invalid_argument("QTAIM: invalid relaxation triangle");
                auto [it,inserted]=by_vertex[ref.vertex].try_emplace({triangle.surface,ref.shift},StarGroup{triangle.surface,ref.shift,{},{}});
                auto& group=it->second;group.triangles.push_back(static_cast<SurfaceIndex>(t));
                for(size_t k=0;k<3;++k) if(k!=c) {
                    const auto r=triangle.vertices[k];
                    mesh_detail::unique(group.neighbors,PeriodicVertexRef{r.vertex,subtractShift(r.shift,ref.shift)});
                }
            }
        }
        for(size_t i=0;i<by_vertex.size();++i) {
            offsets[i]=groups.size();
            for(auto& [key,g]:by_vertex[i]) {
                if(!top.point_basins.empty()&&kinds[i]==VertexKind::FaceInterior&&top.point_basins[i].size()==2){const auto& labels=top.point_basins[i];
                    const auto c=canonicalInterface(labels[0].atom,labels[1].atom,subtractShift(labels[1].shift,labels[0].shift));const auto origin=c.orientation==Orientation::Forward?labels[0].shift:labels[1].shift;
                    if(top.surfaces[g.surface].key!=c.key||g.placement!=subtractShift({},origin))continue;}
                groups.push_back(std::move(g));owners.push_back(static_cast<SurfaceIndex>(i));}
            if(offsets[i]==groups.size()) throw std::invalid_argument("QTAIM: unused relaxation vertex");
            if(kinds[i]==VertexKind::FaceInterior && groups.size()-offsets[i]!=1)
                throw std::invalid_argument("QTAIM: face vertex has multiple periodic surface placements");
        }
        offsets.back()=groups.size();
        vertices.resize(top.vertices.size());std::iota(vertices.begin(),vertices.end(),SurfaceIndex{0});
        for(const auto& line:top.line_samples) for(size_t i=1;i+1<line.vertices.size();++i) {
            const auto ref=line.vertices[i];
            line_neighbors[ref.vertex]={
                {line.vertices[i-1].vertex,subtractShift(line.vertices[i-1].shift,ref.shift)},
                {line.vertices[i+1].vertex,subtractShift(line.vertices[i+1].shift,ref.shift)},true};
        }
        // Both ends are handled separately, including two images of one periodic node.
        for(const auto& line:top.line_samples)if(line.vertices.size()>=2)for(bool reverse:{false,true}) {
            const auto n=line.vertices.size();
            const auto endpoint=line.vertices[reverse?n-1:0];
            if(kinds[endpoint.vertex]!=VertexKind::JunctionNode)continue;
            const auto a=line.vertices[reverse?n-2:1];
            node_neighbors[endpoint.vertex].push_back({a.vertex,subtractShift(a.shift,endpoint.shift)});
        }
        if(unified){for(auto& neighbors:node_neighbors)neighbors.clear();
            for(const auto& edge:top.edges){const auto& e=edge.key;
                if(kinds[e.a]!=VertexKind::FaceInterior)node_neighbors[e.a].push_back({e.b,e.shift});
                if(kinds[e.b]!=VertexKind::FaceInterior)node_neighbors[e.b].push_back({e.a,subtractShift({},e.shift)});}
            for(auto& neighbors:node_neighbors){std::sort(neighbors.begin(),neighbors.end());neighbors.erase(std::unique(neighbors.begin(),neighbors.end()),neighbors.end());}
        }
    }
};
struct Normal {SurfacePoint direction{};bool valid=false,fallback=false;};
struct TriangleGeometry {SurfacePoint normal{};double quality=0,twice_area=0;};
struct GeometryFrame {
    struct Constraint {
        std::array<SurfacePoint,2> transverse{};
        SurfacePoint origin{},node_target{};
        double node_tolerance=1;
        bool valid=false;
    };
    std::vector<Constraint> constraints;
    std::vector<Normal> normals;
    std::vector<TriangleGeometry> triangles;
    bool valid=true;double quality=1,edge_ratio=0;
};
struct Scratch {
    std::pmr::vector<SurfacePoint> points;
    std::pmr::vector<PeriodicVertexRef> refs;
    explicit Scratch(std::pmr::memory_resource* memory=std::pmr::get_default_resource()):points(memory),refs(memory) {}
};
template<class Fn> void parallel(voronoi::WorkerPool* pool,size_t n,const Fn& fn,std::string_view tag) {
    if(pool) pool->parallel_for<Scratch>(n,[](voronoi::WorkerContext& c){return Scratch(c.memory);},fn,tag);
    else {Scratch scratch;for(size_t i=0;i<n;++i)fn(i,scratch);}
}
inline GeometryFrame geometryFrame(const SurfaceState& state,const View& view,const Layout& layout,
                                  const RelaxationOptions& o,voronoi::WorkerPool* pool,const GeometryFrame* previous=nullptr) {
    const auto& top=*state.topology();GeometryFrame frame;
    frame.triangles.resize(top.triangles.size());frame.normals.resize(layout.groups.size());
    parallel(pool,top.triangles.size(),[&](size_t i,Scratch&) {
        const auto& t=top.triangles[i];const auto a=view.position(t.vertices[0]),b=view.position(t.vertices[1]),c=view.position(t.vertices[2]);
        const auto n=cross(b-a,c-a);const double length=n.r();
        frame.triangles[i]={length>0?n/length:SurfacePoint{},mesh_detail::quality(a,b,c),length};
    },"qtaim.geometry.triangles");
    for(size_t i=0;i<frame.triangles.size();++i) {
        const auto& t=frame.triangles[i];frame.quality=std::min(frame.quality,t.quality);
        if(!std::isfinite(t.quality) || (o.check_triangle_quality && (t.quality<o.minimum_quality || !(t.twice_area>0))) ||
           (o.check_triangle_orientation && previous && dot(t.normal,previous->triangles[i].normal)<=0)) frame.valid=false;
    }
    if(o.check_edge_lengths)for(const auto& e:top.edges) {
        const double length=(view.position({e.key.b,e.key.shift})-view.position({e.key.a,{}})).r();
        const double h=std::min(state.resolution().target_spacing[e.key.a],state.resolution().target_spacing[e.key.b]);
        frame.edge_ratio=std::max(frame.edge_ratio,length/h);
        if(!std::isfinite(length) || length<=o.minimum_step)frame.valid=false;
    }
    parallel(pool,layout.groups.size(),[&](size_t i,Scratch& scratch) {
        const auto& group=layout.groups[i];auto& out=frame.normals[i];
        auto& points=scratch.points;points.clear();SurfacePoint oriented;
        const auto owner=layout.owners[i];const bool face=layout.kinds[owner]==VertexKind::FaceInterior;
        auto& refs=scratch.refs;refs.clear();
        auto append=[&](PeriodicVertexRef ref) {
            if(face && ref.vertex==owner)return;
            if(std::find(refs.begin(),refs.end(),ref)!=refs.end())return;
            refs.push_back(ref);points.push_back(view.position(ref));
        };
        for(const auto ref:group.neighbors)append(ref);
        for(auto t:group.triangles)oriented+=frame.triangles[t].normal*frame.triangles[t].twice_area;
        if(oriented.r()==0 || points.empty())return;
        auto fit=[&]() {
            if(points.size()<3)return false;
            SurfacePoint mean;for(const auto& p:points)mean+=p;mean=mean/double(points.size());Matrix covariance;
            for(const auto& p:points) {
                const auto d=p-mean;for(size_t a=0;a<3;++a)for(size_t b=0;b<3;++b)covariance.El(a,b)+=d[a]*d[b];
            }
            const auto eig=covariance.EigenvaluesAndVectors();
            if(!(eig.values[1]>1e-12*eig.values[0] && eig.values[1]>0))return false;
            out.direction=eig.vectors[2];return true;
        };
        bool fitted=fit();
        if(!fitted && face) {
            // Expand within this placed interface, excluding the owner and all
            // its periodic copies. A trial owner's motion cannot tilt its plane.
            for(const auto ref:group.neighbors) {
                const auto placement=mesh_detail::add(group.placement,ref.shift);
                for(size_t j=layout.offsets[ref.vertex];j<layout.offsets[ref.vertex+1];++j) {
                    const auto& adjacent=layout.groups[j];
                    if(adjacent.surface!=group.surface || adjacent.placement!=placement)continue;
                    for(const auto r:adjacent.neighbors)append({r.vertex,mesh_detail::add(ref.shift,r.shift)});
                }
            }
            out.fallback=true;fitted=fit();
            if(!fitted)return; // Two points do not determine a plane.
        } else if(!fitted) {out.direction=oriented/oriented.r();out.fallback=true;}
        if(dot(out.direction,oriented)<0)out.direction=-out.direction;
        out.valid=std::isfinite(out.direction.r()) && out.direction.r()>.5;
    },"qtaim.geometry.normals");
    frame.constraints.resize(top.vertices.size());
    parallel(pool,top.vertices.size(),[&](size_t i,Scratch& scratch) {
        auto& c=frame.constraints[i];c.origin=view.geometry.position(i);c.node_target=c.origin;
        c.node_tolerance=o.node_absolute+o.node_relative*state.resolution().target_spacing[i];
        if(layout.kinds[i]==VertexKind::FaceInterior) {
            c.transverse[0]=frame.normals[layout.offsets[i]].direction;c.valid=frame.normals[layout.offsets[i]].valid;
        } else if(layout.kinds[i]==VertexKind::JunctionCurve) {
            const auto& refs=layout.line_neighbors[i];if(!refs.valid)return;
            auto tangent=view.position(refs.next)-view.position(refs.previous);
            if(!(tangent.r()>o.minimum_step))return;tangent=tangent/tangent.r();
            size_t axis=0;for(size_t k=1;k<3;++k)if(std::abs(tangent[k])<std::abs(tangent[axis]))axis=k;
            SurfacePoint seed;seed[axis]=1;auto u=cross(tangent,seed);u=u/u.r();
            c.transverse={u,cross(tangent,u)};c.valid=true;
        } else {
            // A node follows accepted edge displacements in the current cycle.
            // Geometry alone supplies no absolute fitting target.
            if(layout.geometric_junctions){auto& points=scratch.points;points.clear();for(auto r:layout.node_neighbors[i])points.push_back(view.position(r));
                const auto solution=solveJunctionForces(c.origin,std::span<const SurfacePoint>(points.data(),points.size()));c.node_target=solution.position;c.valid=solution.converged;}
            else {if(layout.node_neighbors[i].size()<3)return;c.node_target=view.geometry.position(i);c.valid=true;}
        }
    },"qtaim.geometry.constraints");
    for(const auto& c:frame.constraints)if(!c.valid)frame.valid=false;
    if(o.check_normal_validity)for(const auto& n:frame.normals)if(!n.valid)frame.valid=false;
    return frame;
}
inline bool positiveVolumes(const SurfaceState& state,const View& view,std::vector<SurfaceIndex>* invalid=nullptr) {
    const auto& top=*state.topology();double sum=0;
    for(const auto& b:top.basins) {
        double volume=0;SurfacePoint origin;bool first=true;
        for(const auto& use:b.surfaces)for(auto id:top.surfaces[use.surface].triangles) {
            const auto& t=top.triangles[id];const auto shift=mesh_detail::translation(state.cell(),use.shift);
            const auto a=view.position(t.vertices[0])+shift,bb=view.position(t.vertices[1])+shift,c=view.position(t.vertices[2])+shift;
            if(first){origin=a;first=false;}
            volume+=int(use.orientation)*dot(a-origin,cross(bb-origin,c-origin))/6.;
        }
        if(!std::isfinite(volume) || volume<=0) {
            if(!invalid)return false;
            for(const auto& use:b.surfaces)for(auto id:top.surfaces[use.surface].triangles)
                for(auto ref:top.triangles[id].vertices)mesh_detail::unique(*invalid,ref.vertex);
        }
        sum+=volume;
    }
    return (!invalid || invalid->empty()) && std::abs(sum-std::abs(state.cell().fracToCart().Det()))<=1e-7*std::max(1.,std::abs(state.cell().fracToCart().Det()));
}
struct FieldCache {SurfacePoint point{};TripleDouble value{};bool valid=false;};
inline double scaledFlux(const SurfacePoint& g,const SurfacePoint& n,const RelaxationOptions& o) {
    return std::abs(dot(g,n))/(o.flux_absolute+o.flux_relative*g.r());
}
inline bool junctionSpectrum(const TripleDouble& value,const RelaxationOptions& o) {
    const auto eig=value.hess.EigenvaluesAndVectors();
    const double scale=std::max({std::abs(eig.values[0]),std::abs(eig.values[1]),std::abs(eig.values[2])});
    return eig.values[1]>o.curvature_absolute+o.curvature_relative*scale;
}
struct TransverseHessian {
    double a,b,c,smallest,scale;
    TransverseHessian(const TripleDouble& f,const std::array<SurfacePoint,2>& basis) {
        a=dot(basis[0],f.hess*basis[0]);b=dot(basis[0],f.hess*basis[1]);c=dot(basis[1],f.hess*basis[1]);
        smallest=.5*(a+c-std::hypot(a-c,2*b));scale=std::max({std::abs(a),std::abs(b),std::abs(c)});
    }
    bool minimum(const RelaxationOptions& o) const {return smallest>o.curvature_absolute+o.curvature_relative*scale;}
    SurfacePoint step(const SurfacePoint& g,const std::array<SurfacePoint,2>& basis,double damping,const RelaxationOptions& o) const {
        const double floor=o.curvature_absolute+o.curvature_relative*scale;
        const double shift=std::max(0.,floor-smallest)+damping*std::max(scale,floor);
        const double aa=a+shift,cc=c+shift,det=aa*cc-b*b;
        if(!(det>0))return {};
        const double x=dot(g,basis[0]),y=dot(g,basis[1]);
        return basis[0]*((-cc*x+b*y)/det)+basis[1]*((b*x-aa*y)/det);
    }
};
inline double vertexResidual(size_t vertex,const TripleDouble& value,const Layout& layout,const GeometryFrame& geo,
                             const RelaxationOptions& o,bool scaled=true,const SurfacePoint* point=nullptr) {
    const auto kind=layout.kinds[vertex];const auto& c=geo.constraints[vertex];double r=0;
    if(kind==VertexKind::JunctionNode) {
        r=(c.node_target-(point?*point:c.origin)).r();if(scaled)r/=c.node_tolerance;
    } else for(size_t k=0;k<(kind==VertexKind::JunctionCurve?2u:1u);++k)
        r=std::max(r,scaled?scaledFlux(value.grad,c.transverse[k],o):std::abs(dot(value.grad,c.transverse[k])));
    // An initially inadmissible seed may move, but cannot certify convergence.
    if(scaled && kind==VertexKind::JunctionCurve && !TransverseHessian(value,c.transverse).minimum(o))r=std::max(r,2.);
    if(scaled && kind==VertexKind::JunctionNode && !layout.geometric_junctions && !junctionSpectrum(value,o))r=std::max(r,2.);
    return r;
}
inline void vertexMetrics(const std::vector<FieldCache>& cache,const Layout& layout,const GeometryFrame& geo,
                          const RelaxationOptions& o,RelaxationResult& result) {
    double sum=0;result.max_vertex_flux=result.max_scaled_vertex=0;result.normal_fallbacks=0;
    for(size_t i=0;i<cache.size();++i) {
        const auto r=vertexResidual(i,cache[i].value,layout,geo,o,true,&cache[i].point);
        result.max_scaled_vertex=std::max(result.max_scaled_vertex,r);sum+=r*r;
        if(layout.kinds[i]!=VertexKind::JunctionNode)
            result.max_vertex_flux=std::max(result.max_vertex_flux,vertexResidual(i,cache[i].value,layout,geo,o,false,&cache[i].point));
    }
    for(const auto& n:geo.normals) result.normal_fallbacks+=n.fallback;
    result.rms_scaled_vertex=std::sqrt(sum/cache.size());result.minimum_quality=geo.quality;result.max_edge_ratio=geo.edge_ratio;
}

inline void updateLineResolution(SurfaceState& state) {
    const auto& r=state.resolution();if(!(r.bulk_spacing>0))return;
    auto spacing=r.target_spacing;const double beta=r.endpoint_bias;const double he=r.edge_spacing>0?r.edge_spacing:r.bulk_spacing;
    const double max_d=1-beta+beta*std::numbers::pi/2;
    for(const auto& line:state.topology()->line_samples) {
        std::vector<double> arc(line.vertices.size());
        for(size_t i=1;i<arc.size();++i)arc[i]=arc[i-1]+(state.position(line.vertices[i])-state.position(line.vertices[i-1])).r();
        if(arc.empty() || !(arc.back()>0))continue;
        for(size_t i=0;i<arc.size();++i) {
            const double xi=arc[i]/arc.back();double lo=0,hi=1;
            for(size_t k=0;k<40;++k) {const double u=(lo+hi)/2,t=(1-beta)*u+.5*beta*(1-std::cos(std::numbers::pi*u));if(t<xi)lo=u;else hi=u;}
            const double u=(lo+hi)/2;
            spacing[line.vertices[i].vertex]=std::max(r.min_spacing,he*(1-beta+beta*std::numbers::pi/2*std::sin(std::numbers::pi*u))/max_d);
        }
    }
    state.updateResolution(std::move(spacing));
}

inline bool intersects(const std::array<SurfacePoint,3>& a,const std::array<SurfacePoint,3>& b,
                       std::span<const SurfacePoint> shared={}) {
    constexpr double eps=1e-9;
    for(size_t k=0;k<3;++k) {
        const double amin=std::min({a[0][k],a[1][k],a[2][k]}),amax=std::max({a[0][k],a[1][k],a[2][k]});
        const double bmin=std::min({b[0][k],b[1][k],b[2][k]}),bmax=std::max({b[0][k],b[1][k],b[2][k]});
        if(amax<bmin-eps || bmax<amin-eps)return false;
    }
    auto na=cross(a[1]-a[0],a[2]-a[0]),nb=cross(b[1]-b[0],b[2]-b[0]);
    if(na.r()==0 || nb.r()==0)return true;na=na/na.r();nb=nb/nb.r();
    std::array<double,3> da,db;
    for(size_t i=0;i<3;++i){da[i]=dot(a[i]-b[0],nb);db[i]=dot(b[i]-a[0],na);}
    auto separated=[&](const auto& d){return *std::min_element(d.begin(),d.end())>eps || *std::max_element(d.begin(),d.end())<-eps;};
    if(separated(da) || separated(db))return false;
    if(std::max({std::abs(da[0]),std::abs(da[1]),std::abs(da[2])})<=eps &&
       std::max({std::abs(db[0]),std::abs(db[1]),std::abs(db[2])})<=eps) {
        size_t drop=0;for(size_t k=1;k<3;++k)if(std::abs(na[k])>std::abs(na[drop]))drop=k;
        const size_t x=(drop+1)%3,y=(drop+2)%3;
        auto orient=[&](const SurfacePoint& p,const SurfacePoint& q,const SurfacePoint& r){return (q[x]-p[x])*(r[y]-p[y])-(q[y]-p[y])*(r[x]-p[x]);};
        auto inside=[&](const SurfacePoint& p,const auto& t) {
            const double u=orient(t[0],t[1],p),v=orient(t[1],t[2],p),w=orient(t[2],t[0],p);
            return (u>eps && v>eps && w>eps)||(u<-eps && v<-eps && w<-eps);
        };
        for(const auto& p:a)if(inside(p,b))return true;
        for(const auto& p:b)if(inside(p,a))return true;
        if(inside((a[0]+a[1]+a[2])/3.,b) || inside((b[0]+b[1]+b[2])/3.,a))return true;
        for(size_t i=0;i<3;++i)for(size_t j=0;j<3;++j) {
            const auto& p=a[i];const auto& q=a[(i+1)%3];const auto& r=b[j];const auto& t=b[(j+1)%3];
            if(orient(p,q,r)*orient(p,q,t)<-eps*eps && orient(r,t,p)*orient(r,t,q)<-eps*eps)return true;
        }
        return false;
    }
    auto inside3=[&](const SurfacePoint& p,const auto& t,const SurfacePoint& n) {
        for(size_t i=0;i<3;++i)if(dot(cross(t[(i+1)%3]-t[i],p-t[i]),n)<-eps)return false;
        return true;
    };
    const auto outside_shared = [&](const SurfacePoint& p) {
        if (shared.empty()) return true;
        if (shared.size() == 1) return (p-shared.front()).rSq() > eps*eps;
        const auto edge = shared[1]-shared[0];
        const auto d = p-shared[0];
        const double length_sq = edge.rSq();
        if (length_sq == 0.) return d.rSq() > eps*eps;
        const double along = std::clamp(dot(d,edge)/length_sq, 0., 1.);
        return (d-edge*along).rSq() > eps*eps;
    };
    for(size_t i=0;i<3;++i) {
        const size_t j=(i+1)%3;
        if(std::abs(da[i]-da[j])>eps) {
            const double t=da[i]/(da[i]-da[j]);
            const auto p=a[i]+(a[j]-a[i])*t;
            if(t>=-eps && t<=1+eps && inside3(p,b,nb) && outside_shared(p))return true;
        }
        if(std::abs(db[i]-db[j])>eps) {
            const double t=db[i]/(db[i]-db[j]);
            const auto p=b[i]+(b[j]-b[i])*t;
            if(t>=-eps && t<=1+eps && inside3(p,a,na) && outside_shared(p))return true;
        }
    }
    return false;
}
// Broad phase in fractional periodic buckets. Only the expected contact on
// the shared placed vertex or edge is excluded from the intersection test.
using IntersectionContact=cpplib::qtaim::IntersectionContact;
inline bool remoteIntersections(const SurfaceState& state,const View& view,const GeometryFrame& geo,
                               const RelaxationOptions& o,size_t& pairs,bool& budget,std::vector<SurfaceIndex>* colliding=nullptr,
                               bool collect_all=false,std::vector<IntersectionContact>* contacts=nullptr) {
    if(!o.check_intersections)return false;
    using Bucket=std::array<int64_t,3>;
    struct Entry {SurfaceIndex triangle;LatticeShift placement;};
    // TODO(final): set/map, including unordered variants, are prohibited.
    // Replace buckets and pair deduplication with contiguous indexed buffers.
    std::map<Bucket,std::vector<Entry>> buckets;
    const auto& top=*state.topology();const auto inv=state.cell().cartToFrac();
    double edge=0;
    for(const auto& e:top.edges)edge=std::max(edge,(view.position({e.key.a,{}})-view.position({e.key.b,e.key.shift})).r());
    Bucket count;
    for(size_t k=0;k<3;++k) {
        double row=0;for(size_t j=0;j<3;++j)row+=inv[k*3+j]*inv[k*3+j];
        count[k]=static_cast<int64_t>(std::clamp(std::floor(1/(edge*std::sqrt(row))),1.,512.));
    }
    size_t entries=0;
    for(size_t t=0;t<top.triangles.size();++t) {
        Bucket lo,hi;const auto& triangle=top.triangles[t];std::array<SurfacePoint,3> f;
        for(size_t k=0;k<3;++k)f[k]=inv*view.position(triangle.vertices[k]);
        for(size_t k=0;k<3;++k) {
            const double a=std::floor(std::min({f[0][k],f[1][k],f[2][k]})*count[k]-1e-10);
            const double b=std::floor(std::max({f[0][k],f[1][k],f[2][k]})*count[k]+1e-10);
            if(!std::isfinite(a) || !std::isfinite(b) || std::abs(a)>1e9 || std::abs(b)>1e9 || b-a>4) {budget=true;return false;}
            lo[k]=static_cast<int64_t>(a);hi[k]=static_cast<int64_t>(b);
        }
        for(int64_t x=lo[0];x<=hi[0];++x)for(int64_t y=lo[1];y<=hi[1];++y)for(int64_t z=lo[2];z<=hi[2];++z) {
            if(++entries>o.max_collision_entries){budget=true;return false;}
            const Bucket index{x,y,z};Bucket key;LatticeShift shift;
            for(size_t k=0;k<3;++k) {
                const int64_t image=static_cast<int64_t>(std::floor(double(index[k])/count[k]));
                key[k]=index[k]-image*count[k];shift[k]=static_cast<int32_t>(-image);
            }
            buckets[key].push_back({static_cast<SurfaceIndex>(t),shift});
        }
    }
    bool found=false;
    std::set<std::tuple<SurfaceIndex,SurfaceIndex,LatticeShift>> tested;
    for(const auto& [key,list]:buckets)for(size_t i=0;i<list.size();++i)for(size_t j=i+1;j<list.size();++j) {
        auto a=list[i],b=list[j];if(a.triangle>b.triangle)std::swap(a,b);
        const auto delta=subtractShift(b.placement,a.placement);
        if(a.triangle==b.triangle && delta==LatticeShift{})continue;
        if(!tested.emplace(a.triangle,b.triangle,delta).second)continue;
        if(tested.size()>o.max_collision_entries){budget=true;return false;}
        const auto& ta=top.triangles[a.triangle];const auto& tb=top.triangles[b.triangle];
        std::array<SurfacePoint,3> shared;
        size_t shared_count=0;
        for(const auto& va:ta.vertices)
            if(std::any_of(tb.vertices.begin(),tb.vertices.end(),[&](const auto& vb) {
                return va.vertex==vb.vertex && va.shift==mesh_detail::add(vb.shift,delta);
            })) shared[shared_count++]=view.position(va);
        std::array<SurfacePoint,3> pa,pb;
        for(size_t k=0;k<3;++k){pa[k]=view.position(ta.vertices[k]);pb[k]=view.position(tb.vertices[k])+mesh_detail::translation(state.cell(),delta);}
        ++pairs;if(intersects(pa,pb,std::span(shared).first(shared_count))) {
            if(contacts)contacts->push_back({a.triangle,b.triangle,delta});
            if(colliding){for(auto r:ta.vertices)mesh_detail::unique(*colliding,r.vertex);for(auto r:tb.vertices)mesh_detail::unique(*colliding,r.vertex);}
            found=true;if(!collect_all)return true;
        }
    }
    return found;
}

inline SurfacePoint clipped(SurfacePoint d,double maximum) {const auto length=d.r();if(length>maximum)d=d*(maximum/length);return d;}

// A per-substep bound from the frozen mesh adjacency, including placed PBC neighbours.
inline double adjacentStepLimit(size_t vertex,const View& view,const Layout& layout,double fraction=.5) {
    double shortest=INFINITY;
    for(size_t k=layout.offsets[vertex];k<layout.offsets[vertex+1];++k)for(auto id:layout.groups[k].triangles){
        const auto& t=layout.topology->triangles[id];
        for(size_t j=0;j<3;++j)if(t.vertices[j].vertex==vertex)
            for(size_t k=0;k<3;++k)if(k!=j)shortest=std::min(shortest,(view.position(t.vertices[j])-view.position(t.vertices[k])).r());}
    return fraction*shortest;
}

inline SurfacePoint tangential(size_t vertex,const SurfaceState& state,const View& view,const Layout& layout,
                               const GeometryFrame& geo,const RelaxationOptions& o,const SurfacePoint* current=nullptr) {
    const auto kind=state.topology()->constraints[vertex].kind;
    // Only this point sees its normal correction; all neighbours remain in view.
    const auto p=current?*current:view.geometry.position(vertex);const double h=state.resolution().target_spacing[vertex];
    if(kind==VertexKind::JunctionNode)return {};
    if(kind==VertexKind::JunctionCurve) {
        const auto& refs=layout.line_neighbors[vertex];if(!refs.valid)return {};
        const auto a=view.position(refs.previous),b=view.position(refs.next);
        const double la=(a-p).r(),lb=(b-p).r();const auto tangent=b-a;
        if(la==0 || lb==0 || tangent.r()==0)return {};
        const double ha=(h+state.resolution().target_spacing[refs.previous.vertex])/2;
        const double hb=(h+state.resolution().target_spacing[refs.next.vertex])/2;
        const double move=o.tangential_fraction*h*(lb/hb-la/ha);
        return tangent/tangent.r()*std::clamp(move,-std::min(.25*la,o.tangential_fraction*h),std::min(.25*lb,o.tangential_fraction*h));
    }
    SurfacePoint mean;size_t count=0;const auto& neighbors=layout.groups[layout.offsets[vertex]].neighbors;
    for(const auto r:neighbors)if(r.vertex!=vertex||r.shift!=LatticeShift{}){mean+=view.position(r);++count;}
    if(!count)return {};
    const auto toward=mean/double(count)-p,n=geo.normals[layout.offsets[vertex]].direction;
    return toward-n*dot(toward,n);
}


inline bool lineOrdering(const SurfaceState& state,const View& old,const View& trial,const RelaxationOptions& o) {
    for(const auto& line:state.topology()->line_samples)for(size_t i=1;i<line.vertices.size();++i) {
        const auto a=old.position(line.vertices[i])-old.position(line.vertices[i-1]);
        const auto b=trial.position(line.vertices[i])-trial.position(line.vertices[i-1]);
        if(b.r()<=o.minimum_step || dot(a,b)<=0)return false;
    }
    return true;
}
struct IterationGuard {
    SurfaceState& state;
    explicit IterationGuard(SurfaceState& s):state(s){state.beginIteration();}
    ~IterationGuard(){if(state.iterationOpen())state.rejectIteration();}
};

struct LocalModel {
    struct Row {SurfacePoint direction;double residual,weight;std::array<double,3> jacobian{};};
    const FieldCache& base;std::pmr::vector<Row> rows;
    std::array<SurfacePoint,3> basis{};size_t dimensions=1;double initial=0;
    LocalModel(const SurfaceState& s,const View& v,const Layout& l,const GeometryFrame& g,
        const FieldCache& c,SurfaceIndex i,const RelaxationOptions& o,Scratch& scratch)
        :base(c),rows(scratch.points.get_allocator().resource()) {
        const size_t count=l.kinds[i]==VertexKind::JunctionCurve?2:1;
        for(size_t k=0;k<count;++k) {
            const auto& f=c.value;const auto direction=g.constraints[i].transverse[k];
            const double weight=1/(o.flux_absolute+o.flux_relative*f.grad.r())/
                std::sqrt(double(count));
            const double residual=dot(f.grad,direction)*weight;
            rows.push_back({direction,residual,weight,{}});initial+=residual*residual;
        }
    }
    LocalModel(const FieldCache& c,const SurfacePoint& normal,const RelaxationOptions& o,Scratch& scratch)
        :base(c),rows(scratch.points.get_allocator().resource()) {
        const double weight=1/(o.flux_absolute+o.flux_relative*c.value.grad.r());
        const double residual=dot(c.value.grad,normal)*weight;
        rows.push_back({normal,residual,weight,{}});initial=residual*residual;
    }
    void linearize(const std::array<SurfacePoint,3>& directions,size_t n,Scratch&) {
        basis=directions;dimensions=n;
        for(auto& row:rows)for(size_t b=0;b<n;++b)
            row.jacobian[b]=dot(row.direction,base.value.hess*directions[b])*row.weight;
    }
    SurfacePoint step(double damping,bool& singular) const {
        Matrix gram;SurfacePoint rhs;
        for(const auto& row:rows)for(size_t i=0;i<dimensions;++i) {
            rhs[i]-=row.jacobian[i]*row.residual;
            for(size_t j=0;j<dimensions;++j)gram.El(i,j)+=row.jacobian[i]*row.jacobian[j];
        }
        if(dimensions==1) {
            const double curvature=gram.El(0,0);
            if(!(curvature>1e-40)){singular=true;return {};}
            return basis[0]*(rhs[0]/(curvature*(1+damping)));
        }
        const double scale=matrixScale(gram);if(!(scale>1e-40)){singular=true;return {};}
        for(size_t i=0;i<dimensions;++i)gram.El(i,i)+=damping*std::max(gram.El(i,i),scale*1e-8);
        if(dimensions==2) {
            const double a=gram.El(0,0)/scale,b=gram.El(0,1)/scale,c=gram.El(1,1)/scale,det=a*c-b*b;
            if(!(det>1e-14*std::max(a*c,1e-30))){singular=true;return {};}
            return basis[0]*((c*rhs[0]-b*rhs[1])/(scale*det))+
                   basis[1]*((a*rhs[1]-b*rhs[0])/(scale*det));
        }
        const auto eig=gram.EigenvaluesAndVectors();SurfacePoint coordinates;
        for(size_t i=0;i<3;++i)if(eig.values[i]>1e-12*eig.values[0] && eig.values[i]>0)
            coordinates+=eig.vectors[i]*(dot(eig.vectors[i],rhs)/eig.values[i]);
        SurfacePoint d;for(size_t i=0;i<dimensions;++i)d+=basis[i]*coordinates[i];return d;
    }
    double predicted(const SurfacePoint& delta) const {
        double cost=0;
        for(const auto& row:rows){double f=row.residual;for(size_t j=0;j<dimensions;++j)f+=row.jacobian[j]*dot(delta,basis[j]);cost+=f*f;}
        return cost;
    }
    double actual(const SurfacePoint& gradient,const SurfacePoint&,Scratch&,double* own=nullptr) const {
        double cost=0;if(own)*own=0;
        for(const auto& row:rows) {
            const double f=dot(gradient,row.direction);
            cost+=(f*row.weight)*(f*row.weight);
            if(own)*own=std::max(*own,std::abs(f));
        }
        return cost;
    }
};
inline bool localGeometry(SurfaceIndex vertex,const SurfacePoint& delta,const SurfaceState& state,
    const View& view,const Layout& layout,const GeometryFrame& geometry,const RelaxationOptions& o) {
    auto point=[&](PeriodicVertexRef r){return view.position(r)+(r.vertex==vertex?delta:SurfacePoint{});};
    for(size_t k=layout.offsets[vertex];k<layout.offsets[vertex+1];++k)for(auto id:layout.groups[k].triangles) {
        const auto& t=state.topology()->triangles[id];const auto a=point(t.vertices[0]),b=point(t.vertices[1]),c=point(t.vertices[2]);
        if((o.check_triangle_quality && mesh_detail::quality(a,b,c)<o.minimum_quality) ||
           (o.check_triangle_orientation && dot(cross(b-a,c-a),geometry.triangles[id].normal)<=0))return false;
        if(o.check_edge_lengths)for(size_t j=0;j<3;++j) {
            const auto u=t.vertices[j],v=t.vertices[(j+1)%3];
            const double length=(point(u)-point(v)).r(),h=std::min(state.resolution().target_spacing[u.vertex],state.resolution().target_spacing[v.vertex]);
            if(length<=o.minimum_step || length>o.max_edge_ratio*h)return false;
        }
    }
    return true;
}
// Six endpoint data define the quintic density along a fixed trial line.
// The vector Hermite gradient also retains transverse components for junctions.
inline SurfacePoint twoPointGradient(const FieldCache& base,const FieldCache& trial,double t) {
    const auto d=trial.point-base.point;const double dd=d.rSq();if(dd==0)return base.value.grad;
    const auto a=base.value.hess*d,b=trial.value.hess*d,dg=trial.value.grad-base.value.grad;
    auto g=base.value.grad+a*t+(dg*3-a*2-b)*(t*t)+(dg*(-2)+a+b)*(t*t*t);
    // Density differences may be lost to cancellation while derivatives are
    // still accurate. In that case keep the cubic gradient Hermite model.
    if(std::abs(trial.value.val-base.value.val)<=64*std::numeric_limits<double>::epsilon()*
       (std::abs(base.value.val)+std::abs(trial.value.val)))return g;
    const double c0=base.value.val,c1=dot(base.value.grad,d),c2=.5*dot(d,a);
    const double A=trial.value.val-c0-c1-c2,B=dot(trial.value.grad,d)-c1-2*c2,C=dot(d,b)-2*c2;
    const double c3=10*A-4*B+.5*C,c4=-15*A+7*B-C,c5=6*A-3*B+.5*C;
    const double derivative=c1+t*(2*c2+t*(3*c3+t*(4*c4+5*c5*t)));
    g+=d*((derivative-dot(g,d))/dd);return g;
}
inline double twoPointFraction(const LocalModel& model,const FieldCache& base,const FieldCache& trial,Scratch& scratch) {
    const auto d=trial.point-base.point;double best=.5,cost=model.initial;
    for(size_t i=1;i<16;++i) {
        const double t=double(i)/16,value=model.actual(twoPointGradient(base,trial,t),d*t,scratch);
        if(value<cost){best=t;cost=value;}
    }
    return std::clamp(best,.05,.9);
}
struct Proposal {
    FieldCache candidate;SurfacePoint displacement{};
    FieldCache normal_candidate;SurfacePoint normal_displacement{},tangential_displacement{};
    bool lateral_attempted=false,longitudinal=false;
    double trust=1,damping=0,eta=0;
    size_t evaluations=0,rejections=0,hessian_steps=0,mesh_steps=0,joint_steps=0,two_point_models=0;
    SwitchReason reason=SwitchReason::None;
    bool switched=false,singular=false,limited=false;
};
inline void adapt(Proposal& p,bool accepted,double ratio,double length,double bound) {
    if(!accepted || ratio<.25){p.trust=std::max(1e-6,p.trust*.5);p.damping=std::min(1e12,std::max(1e-12,(p.damping>0?p.damping*4:1e-3)));}
    else if(ratio>.75){if(length>=.8*bound)p.trust=std::min(1.,p.trust*1.5);p.damping=std::max(1e-12,p.damping*.25);}
}
// Shared fixed-normal scalar Newton kernel. Geometry is frozen by the caller;
// the analytic density Hessian supplies only the directional derivative here.
template<class Field> Proposal proposeFixedNormal(const Field& field,const FieldCache& base,
    const SurfacePoint& normal,double h,double movement_limit,const RelaxationOptions& o,
    size_t allowance,Scratch& scratch,Proposal out) {
    if(scaledFlux(base.value.grad,normal,o)<=1)return out;
    LocalModel model(base,normal,o,scratch);
    auto evaluate=[&](const SurfacePoint& d,FieldCache& f) {
        const auto point=base.point+d;
        if(exact(point,base.point))return false;
        if(out.evaluations>=allowance){out.limited=true;return false;}
        f={point,field(point),true};++out.evaluations;return finite(f.value);
    };
    auto acceptable=[&](const SurfacePoint& d,const FieldCache& trial,bool) {
        const double actual=model.actual(trial.value.grad,d,scratch),predicted=model.predicted(d);
        const double noise=128*std::numeric_limits<double>::epsilon()*std::max(model.initial,actual);
        const double reduction=model.initial-actual,prediction=model.initial-predicted;
        out.eta=prediction>noise?reduction/prediction:0;
        return reduction>noise;
    };
    const double curvature=std::abs(dot(normal,base.value.hess*normal));
    if(curvature>o.curvature_absolute && cross(normal,base.value.hess*normal).r()>1e-10*matrixScale(base.value.hess)) {
        const double coupling=(base.value.grad-normal*dot(base.value.grad,normal)).r()/(h*curvature);
        out.damping=std::max(out.damping,2*coupling*coupling);
    }
    model.linearize({normal,{},{}},1,scratch);
    std::optional<SurfacePoint> refined;
    while(out.evaluations<allowance) {
        const double bound=std::min(movement_limit,out.trust*o.step_fraction*h);bool singular=false;
        auto d=refined?clipped(*refined,bound):clipped(model.step(out.damping,singular),bound);refined.reset();
        if(!singular && d.r()<o.minimum_step && out.damping>0) {
            // Excessive LM regularization is not convergence. Keep the local
            // trust bound but recover a resolvable direction for this point.
            d=clipped(model.step(0,singular),bound);out.damping*=.01;
        }
        if(singular || d.r()<o.minimum_step) {
            out.singular=singular;
            bool found=false;
            for(double sign:{-1.,1.}) {
                const auto probe=normal*(sign*bound);FieldCache trial;
                if(evaluate(probe,trial)) {
                    if(acceptable(probe,trial,false)) {out.candidate=trial;out.displacement=probe;++out.mesh_steps;adapt(out,true,out.eta,probe.r(),bound);return out;}
                    if(dot(base.value.grad,normal)*dot(trial.value.grad,normal)<0) {
                        d=probe*twoPointFraction(model,base,trial,scratch);++out.two_point_models;found=true;break;
                    }
                }
                ++out.rejections;adapt(out,false,out.eta,probe.r(),bound);
                if(out.limited)break;
            }
            if(!found)break;out.singular=false;
        }
        FieldCache trial;
        if(evaluate(d,trial)) {
            if(acceptable(d,trial,false)) {
                out.candidate=trial;out.displacement=d;++out.mesh_steps;
                adapt(out,true,out.eta,d.r(),bound);return out;
            }
            // The rejected field is used, not discarded. A changed direction
            // is never misinterpreted as another point on the old trial line.
            refined=d*twoPointFraction(model,base,trial,scratch);++out.two_point_models;
        }
        ++out.rejections;adapt(out,false,out.eta,d.r(),bound);
        if(out.limited || bound<o.minimum_step)break;
    }
    out.limited=out.evaluations>=allowance;return out;
}
template<class Field> Proposal proposeLocal(const SurfaceState& state,SurfaceIndex vertex,const Field& field,
    const View& view,const Layout& layout,const GeometryFrame& geometry,const std::vector<FieldCache>& cache,
    const RelaxationOptions& o,size_t allowance,Scratch& scratch,const FieldCache* current=nullptr,
    const VertexCorrectionState* progress=nullptr,double movement_limit=std::numeric_limits<double>::infinity()) {
    const auto& correction=progress?*progress:state.correction()[vertex];
    Proposal out;const auto& base=current?*current:cache[vertex];out.candidate=base;
    out.trust=correction.trust;out.damping=correction.damping;
    if(layout.kinds[vertex]==VertexKind::JunctionCurve) {
        const auto& basis=geometry.constraints[vertex].transverse;
        const TransverseHessian hessian(base.value,basis);
        if(vertexResidual(vertex,base.value,layout,geometry,o,true,&base.point)<=1)return out;
        const double initial=std::hypot(dot(base.value.grad,basis[0]),dot(base.value.grad,basis[1]));
        const auto& neighbors=layout.line_neighbors[vertex];
        const double span=(view.position(neighbors.next)-view.position(neighbors.previous)).r();
        if(hessian.minimum(o) && span>o.minimum_step) {
            const double coupling=2*std::abs(dot(base.value.grad,cross(basis[0],basis[1])))/(span*hessian.smallest);
            // Frozen-neighbour Jacobi updates contain a tangential transport
            // term. A local damping floor controls that coupling without a
            // second field acceptance or observing trial neighbours.
            out.damping=std::max(out.damping,2*coupling*coupling);
        }
        while(out.evaluations<allowance) {
            const double bound=std::min({movement_limit,adjacentStepLimit(vertex,view,layout,o.maximum_displacement_fraction),
                out.trust*o.step_fraction*state.resolution().target_spacing[vertex]});
            auto d=clipped(hessian.step(base.value.grad,basis,out.damping,o),bound);
            if(d.r()<=o.minimum_step && hessian.smallest<-(o.curvature_absolute+o.curvature_relative*hessian.scale)) {
                // A stationary transverse saddle is not the requested minimum.
                // Escape along its negative curvature without leaving this plane.
                SurfacePoint direction;
                if(std::abs(hessian.b)>o.curvature_absolute)
                    direction=basis[0]*(-hessian.b)+basis[1]*(hessian.a-hessian.smallest);
                else direction=basis[hessian.a<=hessian.c?0:1];
                if(direction.r()>0) {
                    direction=direction/direction.r();if(dot(direction,base.value.grad)>0)direction=-direction;
                    d=direction*bound;
                }
            }
            if(d.r()<=o.minimum_step){out.singular=true;break;}
            const auto point=base.point+d;const auto value=field(point);++out.evaluations;
            if(finite(value)) {
                const TransverseHessian next(value,basis);
                const double prediction=-dot(base.value.grad,d)-.5*dot(d,base.value.hess*d);
                const double gain=base.value.val-value.val;
                const double noise=64*std::numeric_limits<double>::epsilon()*std::max(std::abs(base.value.val),std::abs(value.val));
                const double residual=std::hypot(dot(value.grad,basis[0]),dot(value.grad,basis[1]));
                // Near a minimum the density difference can round to zero.
                // Analytic derivatives then resolve improvement without another field call.
                const bool resolved=gain>noise;
                const bool derivative_gain=std::abs(gain)<=noise && next.minimum(o) && residual<initial*(1-128*std::numeric_limits<double>::epsilon());
                if(prediction>0 && (resolved || derivative_gain) && (!hessian.minimum(o) || next.minimum(o))) {
                    out.eta=resolved?gain/prediction:1;
                    out.candidate={point,value,true};out.displacement=d;++out.joint_steps;
                    const double previous=out.trust;adapt(out,true,out.eta,d.r(),bound);
                    if(out.eta>.75)out.trust=std::min(1.,std::max(out.trust,previous*1.15));return out;
                }
            }
            ++out.rejections;adapt(out,false,0,d.r(),bound);
        }
        out.limited=out.evaluations>=allowance;return out;
    }
    const double own0=vertexResidual(vertex,base.value,layout,geometry,o,false,&base.point);
    if(vertexResidual(vertex,base.value,layout,geometry,o,true,&base.point)<=1)return out;
    if(correction.mode!=CorrectionMode::HessianPredictor)
        return proposeFixedNormal(field,base,geometry.constraints[vertex].transverse[0],state.resolution().target_spacing[vertex],
            std::min(movement_limit,adjacentStepLimit(vertex,view,layout,o.maximum_displacement_fraction)),
            o,allowance,scratch,out);
    LocalModel model(state,view,layout,geometry,base,vertex,o,scratch);
    const double h=state.resolution().target_spacing[vertex];
    auto latch=[&](SwitchReason reason){if(!out.switched){out.switched=true;out.reason=reason;}};
    auto evaluate=[&](const SurfacePoint& d,FieldCache& f) {
        const auto point=base.point+d;
        if(exact(point,base.point))return false;
        if(out.evaluations>=allowance){out.limited=true;return false;}
        f={point,field(point),true};++out.evaluations;return finite(f.value);
    };
    auto acceptable=[&](const SurfacePoint& d,const FieldCache& trial,bool predictor) {
        double own;const double actual=model.actual(trial.value.grad,d,scratch,&own),predicted=model.predicted(d);
        const double noise=128*std::numeric_limits<double>::epsilon()*std::max(model.initial,actual);
        const double reduction=model.initial-actual,prediction=model.initial-predicted;
        out.eta=prediction>noise?reduction/prediction:0;
        const bool accuracy=!predictor || own<own0 || own<=o.flux_absolute+o.flux_relative*trial.value.grad.r();
        return accuracy && reduction>noise;
    };
    bool predictor=correction.mode==CorrectionMode::HessianPredictor;
    if(predictor) {
        const auto eig=base.value.hess.EigenvaluesAndVectors();const auto scale=std::max({std::abs(eig.values[0]),std::abs(eig.values[1]),std::abs(eig.values[2])});
        if(eig.values[0]-eig.values[1]<=o.gap_absolute+o.gap_relative*scale)latch(SwitchReason::SpectralGap);
        else if(eig.values[0]<=o.curvature_absolute+o.curvature_relative*scale)latch(SwitchReason::Curvature);
        else if(correction.last_tangential.r()>o.minimum_step &&
                std::abs(dot(eig.vectors[0],correction.last_tangential))>
                    o.maximum_tangential_cosine*correction.last_tangential.r())
            latch(SwitchReason::InvalidDirection);
        else {
            const auto v=eig.vectors[0];model.linearize({v,{},{}},1,scratch);
            const double bound=std::min({movement_limit,adjacentStepLimit(vertex,view,layout,o.maximum_displacement_fraction),out.trust*o.step_fraction*h});
            const auto d=clipped(v*(-dot(base.value.grad,v)/eig.values[0]),bound);FieldCache trial;
            if(d.r()<o.minimum_step)latch(SwitchReason::LostAccuracy);
            else if(evaluate(d,trial) && acceptable(d,trial,true)) {
                out.candidate=trial;out.displacement=d;++out.hessian_steps;adapt(out,true,out.eta,d.r(),bound);return out;
            } else {++out.rejections;latch(SwitchReason::RejectedStep);}
        }
    }
    return proposeFixedNormal(field,base,geometry.constraints[vertex].transverse[0],h,
        std::min(movement_limit,adjacentStepLimit(vertex,view,layout,o.maximum_displacement_fraction)),
        o,allowance,scratch,out);
}

template<class Field> Proposal proposeChain(const SurfaceState& state,SurfaceIndex vertex,const Field& field,
    const View& view,const Layout& layout,const GeometryFrame& geometry,const std::vector<FieldCache>& cache,
    const RelaxationOptions& o,size_t allowance,Scratch& scratch) {
    Proposal total;total.candidate=cache[vertex];auto correction=state.correction()[vertex];
    total.trust=correction.trust;total.damping=correction.damping;double travelled=0;
    const double maximum=std::min(adjacentStepLimit(vertex,view,layout,o.maximum_displacement_fraction),state.resolution().target_spacing[vertex]);
    for(size_t step=0;step<o.local_substeps && total.evaluations<allowance && travelled<maximum;++step) {
        const auto p=proposeLocal(state,vertex,field,view,layout,geometry,cache,o,allowance-total.evaluations,
            scratch,&total.candidate,&correction,maximum-travelled);
        total.evaluations+=p.evaluations;total.rejections+=p.rejections;total.two_point_models+=p.two_point_models;
        total.trust=p.trust;total.damping=p.damping;total.eta=p.eta;total.singular=p.singular;total.limited=p.limited;
        correction.trust=p.trust;correction.damping=p.damping;
        if(p.switched) {
            if(!total.switched){total.switched=true;total.reason=p.reason;}
            correction.mode=CorrectionMode::MeshNormal;correction.reason=p.reason;
        }
        if(p.displacement.r()==0)break;
        travelled+=p.displacement.r();total.candidate=p.candidate;
        total.hessian_steps+=p.hessian_steps;total.mesh_steps+=p.mesh_steps;total.joint_steps+=p.joint_steps;
        if(vertexResidual(vertex,total.candidate.value,layout,geometry,o,true,&total.candidate.point)<=1)break;
    }
    total.displacement=total.candidate.point-cache[vertex].point;return total;
}
// Every substep uses an immutable neighbour view. Geometric objectives below
// are evaluated without observing any other worker's unpublished candidate.
inline double nodeCost(SurfaceIndex vertex,const SurfacePoint& point,const SurfaceState& state,
    const View& view,const Layout& layout,const SurfacePoint* prediction=nullptr) {
    double cost=0;
    for(const auto ref:layout.node_neighbors[vertex]) {
        const auto d=point-view.position(ref);
        const double target=.5*(state.resolution().target_spacing[vertex]+state.resolution().target_spacing[ref.vertex]);
        const auto delta=prediction?*prediction:SurfacePoint{};
        cost+=(d+delta).rSq()/target;
    }
    return cost;
}
inline SurfacePoint meanAdjacentEdgeDisplacement(size_t vertex,const VertexGeometry& current,const std::vector<SurfacePoint>& start,const Layout& layout){
    SurfacePoint delta;size_t arms=0;
    for(auto ref:layout.node_neighbors[vertex])if(layout.kinds[ref.vertex]==VertexKind::JunctionCurve){delta+=current.position(ref.vertex)-start[ref.vertex];++arms;}
    return arms?delta/double(arms):SurfacePoint{};
}
template<class Field> Proposal proposeNode(const SurfaceState& state,SurfaceIndex vertex,const Field& field,
    const View& view,const Layout& layout,const GeometryFrame& geometry,const std::vector<FieldCache>& cache,const RelaxationOptions& o,size_t allowance) {
    Proposal out;out.candidate=cache[vertex];const auto& correction=state.correction()[vertex];
    out.trust=correction.trust;out.damping=correction.damping;
    const auto& c=geometry.constraints[vertex];const auto offset=c.node_target-cache[vertex].point;
    if(offset.r()<=c.node_tolerance)return out;
    const bool admissible=junctionSpectrum(cache[vertex].value,o);
    const double initial=offset.rSq();
    while(out.evaluations<allowance) {
        const double bound=std::min(adjacentStepLimit(vertex,view,layout,o.maximum_displacement_fraction),out.trust*o.step_fraction*state.resolution().target_spacing[vertex]);
        const auto d=clipped(offset/(1+out.damping),bound);if(d.r()<=o.minimum_step)break;
        const auto point=cache[vertex].point+d;const auto value=field(point);++out.evaluations;
        // Spectrum selects a branch; it is never a residual to minimize. Seeds
        // outside that branch may move, but cannot pass the final certificate.
        const double actual=(point-c.node_target).rSq();
        const double prediction=initial-(offset-d).rSq();
        const double gain=initial-actual,noise=128*std::numeric_limits<double>::epsilon()*std::max(initial,actual);
        if(finite(value) && gain>noise && prediction>0 && (!admissible || junctionSpectrum(value,o))) {
            out.candidate={point,value,true};out.displacement=d;++out.joint_steps;
            out.eta=gain/prediction;adapt(out,true,out.eta,d.r(),bound);return out;
        }
        ++out.rejections;adapt(out,false,0,d.r(),bound);
    }
    out.limited=out.evaluations>=allowance;return out;
}
inline double longitudinalCost(SurfaceIndex vertex,const SurfacePoint& p,const SurfaceState& state,
    const View& view,const Layout& layout,const SurfacePoint* prediction=nullptr) {
    const auto& refs=layout.line_neighbors[vertex];const double h=state.resolution().target_spacing[vertex];
    const double ha=.5*(h+state.resolution().target_spacing[refs.previous.vertex]);
    const double hb=.5*(h+state.resolution().target_spacing[refs.next.vertex]);
    const auto a=p-view.position(refs.previous),b=p-view.position(refs.next);
    double imbalance=a.r()/ha-b.r()/hb;
    if(prediction && a.r()>0 && b.r()>0)imbalance+=dot(a,*prediction)/(a.r()*ha)-dot(b,*prediction)/(b.r()*hb);
    return imbalance*imbalance;
}
template<class Field> Proposal proposeLateral(const SurfaceState& state,SurfaceIndex vertex,const Field& field,
    const View& view,const Layout& layout,const GeometryFrame& geometry,const std::vector<FieldCache>& cache,
    const RelaxationOptions& o,size_t allowance) {
    Proposal out;out.candidate=cache[vertex];out.lateral_attempted=true;
    const bool curve=layout.kinds[vertex]==VertexKind::JunctionCurve;out.longitudinal=curve;
    const auto& c=state.correction()[vertex];out.trust=curve?c.longitudinal_trust:c.trust;
    out.damping=curve?c.longitudinal_damping:c.damping;
    const auto raw=tangential(vertex,state,view,layout,geometry,o);
    while(out.evaluations<allowance) {
        const double bound=adjacentStepLimit(vertex,view,layout,o.maximum_displacement_fraction);
        const auto d=clipped(raw*(curve?out.trust/(1+out.damping):1.),bound);
        if(d.r()<=o.minimum_step)break;
        bool improving=true;double ratio=1;
        if(curve) {
            const double initial=longitudinalCost(vertex,out.candidate.point,state,view,layout);
            const double actual=longitudinalCost(vertex,out.candidate.point+d,state,view,layout);
            // Exact geometric objective; no field calls are required to reject an uphill redistribution.
            improving=actual<initial-128*std::numeric_limits<double>::epsilon()*std::max(initial,actual);
            const double predicted=initial-longitudinalCost(vertex,out.candidate.point,state,view,layout,&d);
            ratio=predicted>0?(initial-actual)/predicted:0;
        }
        if(improving && localGeometry(vertex,d,state,view,layout,geometry,o)) {
            const auto point=cache[vertex].point+d;const auto value=field(point);++out.evaluations;
            if(finite(value)) {
                out.candidate={point,value,true};out.displacement=d;out.tangential_displacement=d;
                if(curve) {
                    const double previous=out.trust;adapt(out,true,ratio,d.r(),bound);
                    if(ratio>.75)out.trust=std::min(1.,std::max(out.trust,previous*1.15));
                }
                return out;
            }
        }
        ++out.rejections;
        if(!curve)break;
        adapt(out,false,0,d.r(),bound);
        // Geometric retries are bounded too, even when no field call was made.
        if(out.rejections>=allowance)break;
    }
    return out;
}
} // namespace relaxation_detail


// All field calls are at actual mesh vertices or proposed positions of those
// vertices. Centroid-based resolution estimation belongs to stage 8.
namespace relaxation_detail {
template<class Field>
RelaxationResult relaxSurfacePass(SurfaceState& state,const Field& field,const RelaxationOptions& input_options,voronoi::WorkerPool* pool,size_t iteration_offset=0,bool scan_input=true) {
    using namespace relaxation_detail;
    auto o=input_options;o.validate();const auto started=std::chrono::steady_clock::now();RelaxationResult result;
    auto finish=[&](RelaxationStatus status){result.status=status;result.elapsed_seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();return result;};
    if(state.iterationOpen())throw std::logic_error("QTAIM: cannot relax an unfinished iteration");
    const auto& top=*state.topology();const size_t count=top.vertices.size();
    if(!count || !top.skeleton || top.constraints.size()!=count || state.correction().size()!=count)
        throw std::invalid_argument("QTAIM: relaxation requires initialized skeleton and constraints");
    for(const auto& c:top.constraints) {
        const auto size=c.kind==VertexKind::FaceInterior?top.skeleton->patches.size():c.kind==VertexKind::JunctionCurve?top.skeleton->lines.size():top.skeleton->nodes.size();
        if(c.owner>=size)throw std::invalid_argument("QTAIM: invalid relaxation constraint owner");
    }
    if(o.require_closed_partition && o.check_initial_partition){result.closed_partition_checked=true;if(!validateInitialMesh(state).ok())return finish(RelaxationStatus::InvalidGeometry);}
    const Layout layout(top,!o.legacy_junction_motion);std::vector<FieldCache> cache(count);
    std::vector<double> last(count,std::numeric_limits<double>::infinity());std::vector<size_t> stagnant(count);
    auto latch=[&](SurfaceIndex vertex,SwitchReason reason){if(state.useMeshNormal(vertex,reason)){++result.switches;++result.switch_reasons[static_cast<size_t>(reason)];}};
    if(!o.use_hessian_predictor)for(SurfaceIndex i=0;i<count;++i)
        if(layout.kinds[i]==VertexKind::FaceInterior)latch(i,SwitchReason::Disabled);
    auto geometry=[&](){return geometryFrame(state,View{state.geometry(),state.cell()},layout,o,pool);};
    auto initial=geometry();if(!initial.valid)return finish(RelaxationStatus::InvalidGeometry);
    if(o.check_edge_lengths && initial.edge_ratio>o.max_edge_ratio)return finish(RelaxationStatus::NeedsRefinement);
    if(o.check_intersections&&scan_input){++result.intersection_checks;bool budget=false;
        const bool crossed=remoteIntersections(state,View{state.geometry(),state.cell()},initial,o,result.collision_pairs,budget);
        result.final_intersections_found=crossed;result.intersections_checked=!budget;
        if(budget){result.validation_limited=true;return finish(RelaxationStatus::ValidationLimit);}
        if(crossed)return finish(o.intersection_mode==IntersectionMode::EveryIteration?RelaxationStatus::IntersectionFound:RelaxationStatus::InvalidGeometry);}
    const size_t n=std::min(count,o.max_evaluations);
    parallel(pool,n,[&](size_t i,Scratch&){const auto p=state.geometry().position(i);cache[i]={p,field(p),true};},"qtaim.field");result.evaluations=n;
    for(size_t i=0;i<n;++i)if(!finite(cache[i].value))return finish(RelaxationStatus::InvalidField);
    if(n<count)return finish(RelaxationStatus::EvaluationLimit);

    // Validate a parallel Jacobi batch. Local failures only roll back their
    // movers; unrelated candidates remain eligible for commit.
    std::vector<size_t> slot(count,std::numeric_limits<size_t>::max());
    size_t accepted_lateral=0;
    auto storeDamping=[&](SurfaceIndex i,const Proposal& p) {
        if(p.longitudinal)state.updateLongitudinalDamping(i,p.trust,p.damping);
        else state.updateDamping(i,p.trust,p.damping);
    };
    auto publish=[&](std::span<const SurfaceIndex> active,std::vector<Proposal>& proposals,GeometryFrame& frame,RelaxationSubstep stage,size_t cycle) {
        const auto& before=frame;
        std::vector<uint8_t> keep(active.size(),1);bool any=false;
        for(size_t k=0;k<active.size();++k) {
            const auto i=active[k];auto& p=proposals[k];result.evaluations+=p.evaluations;result.rejected_steps+=p.rejections;result.two_point_models+=p.two_point_models;
            if(p.switched)latch(i,p.reason);
            storeDamping(i,p);keep[k]=p.displacement.r()>0;any=any || keep[k];
            if(!keep[k] && p.rejections)++result.point_rejections;
        }
        if(!any)return size_t{0};
        const View old{state.geometry(),state.cell()};
        for(size_t pass=0;pass<=active.size();++pass) {
            IterationGuard guard(state);
            std::fill(slot.begin(),slot.end(),std::numeric_limits<size_t>::max());
            for(size_t k=0;k<active.size();++k)if(keep[k])slot[active[k]]=k;
            parallel(pool,count,[&](size_t i,Scratch&){const auto k=slot[i];state.writeTrial(static_cast<SurfaceIndex>(i),k<active.size()?proposals[k].candidate.point:state.geometry().position(i));},"qtaim.publish.trial");
            if(o.trial_observer)o.trial_observer(cycle,stage,state,state.trialGeometry());
            const View trial{state.trialGeometry(),state.cell()};auto next=geometryFrame(state,trial,layout,o,pool,&before);
            std::vector<uint8_t> bad(count);bool structural=false;
            auto mark=[&](SurfaceIndex i){if(slot[i]<active.size())bad[i]=1;};
            if(o.check_triangle_quality || o.check_triangle_orientation)for(size_t t=0;t<top.triangles.size();++t) {
                const auto& g=next.triangles[t];
                if((o.check_triangle_quality && (!std::isfinite(g.quality) || g.quality<o.minimum_quality || g.twice_area<=0)) ||
                   (o.check_triangle_orientation && dot(g.normal,before.triangles[t].normal)<=0))
                    for(auto ref:top.triangles[t].vertices)mark(ref.vertex);
            }
            if(o.check_normal_validity)for(size_t k=0;k<next.normals.size();++k)if(!next.normals[k].valid){mark(layout.owners[k]);for(auto ref:layout.groups[k].neighbors)mark(ref.vertex);}
            if(o.check_edge_lengths)for(const auto& e:top.edges) {
                const double length=(trial.position({e.key.a,{}})-trial.position({e.key.b,e.key.shift})).r();
                const double target=std::min(state.resolution().target_spacing[e.key.a],state.resolution().target_spacing[e.key.b]);
                if(!std::isfinite(length) || length<=o.minimum_step || length>target*o.max_edge_ratio){mark(e.key.a);mark(e.key.b);}
            }
            if(o.check_line_order)for(const auto& line:top.line_samples)for(size_t k=1;k<line.vertices.size();++k) {
                const auto a=line.vertices[k-1],b=line.vertices[k];
                if(dot(old.position(b)-old.position(a),trial.position(b)-trial.position(a))<=0){mark(a.vertex);mark(b.vertex);}
            }
            if(o.require_closed_partition && o.check_volumes && !positiveVolumes(state,trial)) {
                std::vector<SurfaceIndex> invalid;
                positiveVolumes(state,trial,&invalid);
                for(auto i:invalid)mark(i);
                structural=invalid.empty();
            }
            bool budget=false;std::vector<SurfaceIndex> collisions;
            if(next.valid && o.check_intersections && o.intersection_mode==IntersectionMode::EveryStep){++result.intersection_checks;++result.substep_intersection_checks;}
            if(next.valid && o.check_intersections && o.intersection_mode==IntersectionMode::EveryStep && remoteIntersections(state,trial,next,o,result.collision_pairs,budget,&collisions)) {
                for(auto i:collisions)mark(i);++result.collision_rejections;
            }
            // Field acceptance and LM adaptation belong to the frozen local
            // problem. Rebuilding a publication mask is not another trial.
            bool rejected=false;
            for(size_t k=0;k<active.size();++k)if(keep[k] && bad[active[k]]) {
                keep[k]=0;rejected=true;auto& p=proposals[k];adapt(p,false,0,p.displacement.r(),o.step_fraction*state.resolution().target_spacing[active[k]]);
                storeDamping(active[k],p);if(!p.lateral_attempted)latch(active[k],SwitchReason::RejectedStep);++result.geometry_rejections;++result.point_rejections;
            }
            if(rejected)continue;
            if(budget)result.validation_limited=true;
            if(structural || !next.valid || budget) return std::numeric_limits<size_t>::max();
            size_t updates=0;
            for(size_t k=0;k<active.size();++k)if(keep[k]) {
                const auto i=active[k];const auto& p=proposals[k];cache[i]=p.candidate;++updates;
                result.hessian_steps+=p.hessian_steps;result.mesh_steps+=p.mesh_steps;result.joint_steps+=p.joint_steps;
                if(p.lateral_attempted)state.setLastTangential(i,p.tangential_displacement);
                if(p.tangential_displacement.r()>0)++accepted_lateral;
            }
            parallel(pool,count,[&](size_t i,Scratch&){
                state.setGeometryNormal(static_cast<SurfaceIndex>(i),layout.kinds[i]==VertexKind::FaceInterior?
                    next.normals[layout.offsets[i]].direction:SurfacePoint{},true);
            },"qtaim.publish.normals");
            state.acceptIteration();frame=std::move(next);result.point_updates+=updates;
            if(o.check_intersections && o.intersection_mode==IntersectionMode::EveryIteration)result.intersections_checked=false;
            return updates;
        }
        return std::numeric_limits<size_t>::max();
    };
    size_t empty_sweeps=0,since_smoothing=0;bool smoothed=false;
    std::vector<SurfacePoint> edge_start(count);
    for(size_t sweep=0;sweep<o.max_iterations;++sweep) {
        if(o.displacement_fraction_for_iteration){o.maximum_displacement_fraction=o.displacement_fraction_for_iteration(iteration_offset+sweep+1,state);o.validate();}
        for(size_t i=0;i<count;++i)if(layout.kinds[i]==VertexKind::JunctionCurve)edge_start[i]=state.geometry().position(i);
        auto frame=geometry();vertexMetrics(cache,layout,frame,o,result);
        if(!frame.valid)return finish(RelaxationStatus::InvalidGeometry);
        parallel(pool,count,[&](size_t i,Scratch&){state.setGeometryNormal(static_cast<SurfaceIndex>(i),
            layout.kinds[i]==VertexKind::FaceInterior?frame.normals[layout.offsets[i]].direction:SurfacePoint{});
        },"qtaim.publish.normals");
        if(o.check_edge_lengths && frame.edge_ratio>o.max_edge_ratio)return finish(RelaxationStatus::NeedsRefinement);
        const bool smooth=o.redistribute && o.tangential_fraction>0;
        if(result.max_scaled_vertex<=1 && (!smooth||smoothed))return finish(RelaxationStatus::Converged);
        size_t updates=0,singular=0;
        // Each substep reads its own immutable accepted snapshot and publishes
        // once before the next substep. No worker sees a partial publication.
        constexpr std::array old_stages{RelaxationSubstep::CurveNormal,RelaxationSubstep::CurveLongitudinal,RelaxationSubstep::Nodes,RelaxationSubstep::FaceTangential,RelaxationSubstep::FaceNormal};
        constexpr std::array new_stages{RelaxationSubstep::Nodes,RelaxationSubstep::FaceTangential,RelaxationSubstep::FaceNormal};
        const auto stages=o.legacy_junction_motion?std::span<const RelaxationSubstep>(old_stages):std::span<const RelaxationSubstep>(new_stages);
        for(const auto stage:stages) {
            const bool lateral=stage==RelaxationSubstep::CurveLongitudinal || stage==RelaxationSubstep::FaceTangential;
            const auto kind=stage==RelaxationSubstep::Nodes?VertexKind::JunctionNode:
                (stage==RelaxationSubstep::CurveNormal || stage==RelaxationSubstep::CurveLongitudinal)?VertexKind::JunctionCurve:VertexKind::FaceInterior;
            if(lateral){
                if(smooth){
                    size_t potential=0;for(auto k:layout.kinds)potential+=k==kind;
                    // Reserve one refresh per potentially moved vertex, not one
                    // field evaluation for each geometric publication.
                    if(potential>o.max_evaluations-result.evaluations)return finish(RelaxationStatus::EvaluationLimit);
                    GeometryRedistributionOptions redistribution;redistribution.iterations=o.redistribution_iterations;
                    redistribution.step_fraction=o.maximum_displacement_fraction;redistribution.strength=o.tangential_fraction;redistribution.minimum_quality=o.minimum_quality;
                    redistribution.move_curves=kind==VertexKind::JunctionCurve;redistribution.move_faces=kind==VertexKind::FaceInterior;
                    redistribution.maximum_target_ratio=o.max_edge_ratio;
                    redistribution.check_quality=o.check_triangle_quality;redistribution.check_orientation=o.check_triangle_orientation;
                    redistribution.check_edges=o.check_edge_lengths;redistribution.check_line_order=o.check_line_order;
                    redistribution.check_volumes=o.require_closed_partition&&o.check_volumes;
                    redistribution.observer=[&](size_t micro,const SurfaceState& current){
                        if(o.check_intersections && o.intersection_mode==IntersectionMode::EveryIteration)result.intersections_checked=false;
                        if(o.redistribution_observer)o.redistribution_observer(stage,micro,current);
                    };
                    if(o.trial_observer || (o.check_intersections && o.intersection_mode==IntersectionMode::EveryStep))redistribution.validate_trial=
                        [&](size_t,const SurfaceState& current,const VertexGeometry& trial,std::vector<uint8_t>& bad){
                            if(o.trial_observer)o.trial_observer(sweep+1,stage,current,trial);
                            if(o.check_intersections && o.intersection_mode==IntersectionMode::EveryStep){
                                ++result.intersection_checks;++result.substep_intersection_checks;bool budget=false;std::vector<SurfaceIndex> colliding;
                                if(remoteIntersections(current,View{trial,current.cell()},{},o,result.collision_pairs,budget,&colliding)){
                                    ++result.collision_rejections;for(auto i:colliding)bad[i]=1;}
                                if(budget)return false;
                            }return true;
                        };
                    const auto redistributed=redistributeGeometry(state,redistribution,pool);
                    if(redistributed.validation_limited){result.validation_limited=true;return finish(RelaxationStatus::ValidationLimit);}
                    result.redistribution_publications+=redistributed.publications;result.redistribution_rejections+=redistributed.rejected;
                    result.point_updates+=redistributed.updates;updates+=redistributed.updates;accepted_lateral+=redistributed.updates;
                    size_t refreshed=0;for(auto changed:redistributed.moved)refreshed+=changed!=0;
                    parallel(pool,count,[&](size_t i,Scratch&){if(redistributed.moved[i]){const auto p=state.geometry().position(i);cache[i]={p,field(p),true};}},"qtaim.redistribute.field_refresh");
                    result.evaluations+=refreshed;
                    for(size_t i=0;i<count;++i)if(redistributed.moved[i]){if(!finite(cache[i].value))return finish(RelaxationStatus::InvalidField);state.setLastTangential(SurfaceIndex(i),redistributed.displacement[i]);}
                    frame=geometry();if(!frame.valid)return finish(RelaxationStatus::InvalidGeometry);
                    parallel(pool,count,[&](size_t i,Scratch&){state.setGeometryNormal(SurfaceIndex(i),layout.kinds[i]==VertexKind::FaceInterior?frame.normals[layout.offsets[i]].direction:SurfacePoint{});},"qtaim.publish.normals");
                }
                if(o.substep_observer)o.substep_observer(stage,state);
                continue;
            }
            if(stage==RelaxationSubstep::Nodes && o.legacy_junction_motion)for(size_t i=0;i<count;++i)if(layout.kinds[i]==VertexKind::JunctionNode){
                frame.constraints[i].node_target=state.geometry().position(i)+meanAdjacentEdgeDisplacement(i,state.geometry(),edge_start,layout);
            }
            const View view{state.geometry(),state.cell()};std::vector<SurfaceIndex> active;
            if(!lateral || smooth)for(auto i:layout.vertices)if(layout.kinds[i]==kind) {
                const double r=vertexResidual(i,cache[i].value,layout,frame,o);
                if(lateral || r>1)active.push_back(i);
                if(!lateral && state.correction()[i].mode==CorrectionMode::HessianPredictor && r>1) {
                    stagnant[i]=r>=last[i]*(1-o.stagnation_fraction)?stagnant[i]+1:0;
                    if(stagnant[i]>=o.stagnation_iterations)latch(i,SwitchReason::LostAccuracy);
                }
                if(!lateral)last[i]=r;
            }
            if(!active.empty()) {
                const size_t allowance=std::min(o.max_point_evaluations,(o.max_evaluations-result.evaluations)/active.size());
                if(!allowance)return finish(RelaxationStatus::EvaluationLimit);
                std::vector<Proposal> proposals(active.size());
                parallel(pool,active.size(),[&](size_t k,Scratch& scratch) {
                    const auto i=active[k];
                    if(lateral)proposals[k]=proposeLateral(state,i,field,view,layout,frame,cache,o,allowance);
                    else if(kind==VertexKind::JunctionNode && layout.geometric_junctions){
                        auto& p=proposals[k];p.candidate=cache[i];p.trust=state.correction()[i].trust;p.damping=state.correction()[i].damping;
                        p.displacement=clipped(frame.constraints[i].node_target-view.geometry.position(i),
                            adjacentStepLimit(i,view,layout,o.maximum_displacement_fraction));
                        if(p.displacement.r()>o.minimum_step){p.candidate={view.geometry.position(i)+p.displacement,{},true};p.candidate.value=field(p.candidate.point);p.evaluations=1;p.joint_steps=1;}
                        else p.displacement={};
                    }
                    else if(kind==VertexKind::JunctionNode)proposals[k]=proposeNode(state,i,field,view,layout,frame,cache,o,allowance);
                    else proposals[k]=proposeChain(state,i,field,view,layout,frame,cache,o,allowance,scratch);
                },stage==RelaxationSubstep::CurveNormal?"qtaim.correct.curves":stage==RelaxationSubstep::CurveLongitudinal?"qtaim.redistribute.curves":
                  stage==RelaxationSubstep::Nodes?"qtaim.correct.nodes":stage==RelaxationSubstep::FaceTangential?"qtaim.redistribute.faces":"qtaim.correct.faces");
                for(const auto& candidate:proposals){if(!finite(candidate.candidate.value))return finish(RelaxationStatus::InvalidField);singular+=candidate.singular;}
                const auto committed=publish(active,proposals,frame,stage,sweep+1);
                if(committed==std::numeric_limits<size_t>::max())return finish(result.validation_limited?RelaxationStatus::ValidationLimit:RelaxationStatus::InvalidGeometry);
                updates+=committed;

            }
            if(o.substep_observer)o.substep_observer(stage,state);
        }
        if(smooth){if(accepted_lateral)++result.redistributions;accepted_lateral=0;smoothed=true;since_smoothing=0;}
        else ++since_smoothing;
        ++result.iterations;result.singular_points=singular;updateLineResolution(state);
        if(o.remesh_after_iteration){
            auto options=o.remeshing;options.require_closed_partition=o.require_closed_partition;options.maximum_displacement_fraction=o.maximum_displacement_fraction;
            options.minimum_quality=std::max(options.minimum_quality,o.minimum_quality);
            const auto adapted=remeshSurface(state,options);
            result.mesh_flips+=adapted.flips;result.mesh_splits+=adapted.splits;result.mesh_collapses+=adapted.collapses;
            result.mesh_rejected_batches+=adapted.rejected_batches;result.mesh_adaptation_limited|=adapted.limited;
            if(o.remeshing_observer)o.remeshing_observer(result.iterations,adapted,state);
            // Immutable layout and field cache belong to the old generation.
            // Destroy them on return; the outer driver rebuilds them only when
            // topology actually changed. Never retain dangling top references.
            if(adapted.changed()){
                result.metrics_need_refresh=true;result.intersections_checked=false;
                if(o.iteration_observer)o.iteration_observer(result.iterations,result,state);
                return finish(RelaxationStatus::TopologyChanged);
            }
        }
        if(o.iteration_observer){vertexMetrics(cache,layout,frame,o,result);o.iteration_observer(result.iterations,result,state);}
        if(o.check_intersections && o.intersection_mode==IntersectionMode::EveryIteration &&
           ((iteration_offset+result.iterations)%o.intersection_every==0 || result.iterations==o.max_iterations)){
            const auto scan_started=std::chrono::steady_clock::now();IterationIntersectionReport report;report.iteration=result.iterations;
            ++result.intersection_checks;++result.iteration_intersection_checks;
            const bool crossed=remoteIntersections(state,View{state.geometry(),state.cell()},frame,o,report.tested_pairs,report.limited,nullptr,true,&report.contacts);
            result.intersection_seconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-scan_started).count();
            result.collision_pairs+=report.tested_pairs;result.iteration_contacts+=report.contacts.size();
            result.final_intersections_found=crossed;result.intersections_checked=!report.limited;result.validation_limited|=report.limited;
            if(crossed)result.last_intersection_iteration=result.iterations;
            if(o.iteration_intersection_observer)o.iteration_intersection_observer(report,state);
            if(report.limited)return finish(RelaxationStatus::ValidationLimit);
            if(crossed){vertexMetrics(cache,layout,frame,o,result);return finish(RelaxationStatus::IntersectionFound);}
        }
        if(!updates){if(++empty_sweeps>=o.max_stagnant_sweeps)return finish(singular?RelaxationStatus::SingularCorrection:RelaxationStatus::Stalled);}
        else empty_sweeps=0;
    }
    const auto frame=geometry();vertexMetrics(cache,layout,frame,o,result);
    return finish(frame.valid && result.max_scaled_vertex<=1?RelaxationStatus::Converged:RelaxationStatus::IterationLimit);
}
} // namespace relaxation_detail

namespace relaxation_detail {
struct IntersectionRepairResult {bool success=false,limited=false;size_t checks=0,pairs=0,vertices=0,switches=0;};
// Repair is a separate phase. Only offending vertices (and any additional
// vertices needed to keep the local mesh valid) retract to a known clean
// reference. Correction modes are never rolled back with coordinates.
inline IntersectionRepairResult repairIntersections(SurfaceState& state,const VertexGeometry& reference,
    const RelaxationOptions& o,voronoi::WorkerPool* pool) {
    IntersectionRepairResult result;
    if(reference.size()!=state.geometry().size())throw std::invalid_argument("QTAIM: repair reference size");
    const Layout layout(*state.topology(),!o.legacy_junction_motion);auto checks=o;checks.check_intersections=true;
    const View reference_view{reference,state.cell()};
    const auto reference_frame=geometryFrame(state,reference_view,layout,checks,pool);
    if(!reference_frame.valid || (o.check_edge_lengths && reference_frame.edge_ratio>o.max_edge_ratio) ||
       (o.require_closed_partition && !positiveVolumes(state,reference_view)))return result;
    ++result.checks;
    if(remoteIntersections(state,reference_view,reference_frame,checks,result.pairs,result.limited) || result.limited)return result;
    const VertexGeometry current=state.geometry();const View current_view{current,state.cell()};
    std::vector<SurfaceIndex> collisions;bool budget=false;++result.checks;
    const bool found=remoteIntersections(state,current_view,{},checks,result.pairs,budget,&collisions,true);
    if(budget){result.limited=true;return result;}
    if(!found){result.success=true;return result;}
    std::vector<uint8_t> mask(current.size());for(auto i:collisions)mask[i]=1;
    VertexGeometry trial(current.size());
    for(size_t round=0;round<o.max_repair_rounds;++round) {
        // Include a final exact retraction, even with a small configured limit.
        const double alpha=round+1==o.max_repair_rounds || round>=16 ? 0. : std::ldexp(1.,-int(round+1));
        for(size_t i=0;i<current.size();++i)trial.set(i,mask[i]?
            reference.position(i)+(current.position(i)-reference.position(i))*alpha:current.position(i));
        const View view{trial,state.cell()};const auto frame=geometryFrame(state,view,layout,checks,pool);
        bool valid=frame.valid && (!o.check_edge_lengths || frame.edge_ratio<=o.max_edge_ratio);
        auto mark=[&](SurfaceIndex i){mask[i]=1;};
        if(!valid) {
            for(size_t t=0;t<frame.triangles.size();++t)if(frame.triangles[t].quality<o.minimum_quality || frame.triangles[t].twice_area<=0)
                for(auto ref:state.topology()->triangles[t].vertices)mark(ref.vertex);
            for(size_t k=0;k<frame.normals.size();++k)if(!frame.normals[k].valid){mark(layout.owners[k]);for(auto ref:layout.groups[k].neighbors)mark(ref.vertex);}
            for(const auto& edge:state.topology()->edges) {
                const double length=(view.position({edge.key.a,{}})-view.position({edge.key.b,edge.key.shift})).r();
                const double h=std::min(state.resolution().target_spacing[edge.key.a],state.resolution().target_spacing[edge.key.b]);
                if(length<=o.minimum_step || length>o.max_edge_ratio*h){mark(edge.key.a);mark(edge.key.b);}
            }
        }
        if(o.require_closed_partition) {
            std::vector<SurfaceIndex> invalid;
            if(!positiveVolumes(state,view,&invalid)){valid=false;for(auto i:invalid)mark(i);if(invalid.empty())return result;}
        }
        if(o.check_line_order && !lineOrdering(state,reference_view,view,o)) {
            valid=false;
            for(const auto& line:state.topology()->line_samples)for(size_t k=1;k<line.vertices.size();++k) {
                const auto a=line.vertices[k-1],b=line.vertices[k];
                if(dot(reference_view.position(b)-reference_view.position(a),view.position(b)-view.position(a))<=0){mark(a.vertex);mark(b.vertex);}
            }
        }
        if(!valid)continue;
        collisions.clear();budget=false;++result.checks;
        const bool crossed=remoteIntersections(state,view,frame,checks,result.pairs,budget,&collisions,true);
        if(budget){result.limited=true;return result;}
        if(crossed){for(auto i:collisions)mark(i);continue;}
        IterationGuard guard(state);
        for(size_t i=0;i<current.size();++i)state.writeTrial(static_cast<SurfaceIndex>(i),trial.position(i),
            state.topology()->constraints[i].kind==VertexKind::FaceInterior?frame.normals[layout.offsets[i]].direction:SurfacePoint{});
        state.acceptIteration();
        for(size_t i=0;i<current.size();++i)if(!exact(current.position(i),trial.position(i))) {
            ++result.vertices;const auto& correction=state.correction()[i];
            state.updateDamping(static_cast<SurfaceIndex>(i),std::max(1e-6,correction.trust*.5),std::max(1e-3,correction.damping));
            result.switches+=state.useMeshNormal(static_cast<SurfaceIndex>(i),SwitchReason::RejectedStep);
            state.setLastTangential(static_cast<SurfaceIndex>(i),{});
        }
        updateLineResolution(state);result.success=true;return result;
    }
    return result;
}
inline void mergePass(RelaxationResult& total,const RelaxationResult& pass) {
    total.mesh_flips+=pass.mesh_flips;total.mesh_splits+=pass.mesh_splits;total.mesh_collapses+=pass.mesh_collapses;
    total.mesh_rejected_batches+=pass.mesh_rejected_batches;total.mesh_adaptation_limited|=pass.mesh_adaptation_limited;
    total.metrics_need_refresh=pass.metrics_need_refresh;
    total.redistribution_publications+=pass.redistribution_publications;total.redistribution_rejections+=pass.redistribution_rejections;
    total.iterations+=pass.iterations;total.evaluations+=pass.evaluations;total.rejected_steps+=pass.rejected_steps;
    total.hessian_steps+=pass.hessian_steps;total.mesh_steps+=pass.mesh_steps;total.joint_steps+=pass.joint_steps;
    total.switches+=pass.switches;total.redistributions+=pass.redistributions;total.point_updates+=pass.point_updates;
    total.point_rejections+=pass.point_rejections;total.two_point_models+=pass.two_point_models;
    total.geometry_rejections+=pass.geometry_rejections;total.collision_rejections+=pass.collision_rejections;
    total.flux_rejections+=pass.flux_rejections;total.collision_pairs+=pass.collision_pairs;
    total.intersection_checks+=pass.intersection_checks;total.inner_intersection_checks+=pass.intersection_checks;
    total.iteration_intersection_checks+=pass.iteration_intersection_checks;total.iteration_contacts+=pass.iteration_contacts;
    total.substep_intersection_checks+=pass.substep_intersection_checks;total.intersection_seconds+=pass.intersection_seconds;
    if(pass.last_intersection_iteration)total.last_intersection_iteration=total.iterations-pass.iterations+pass.last_intersection_iteration;
    total.final_intersections_found=pass.final_intersections_found;
    for(size_t i=0;i<total.switch_reasons.size();++i)total.switch_reasons[i]+=pass.switch_reasons[i];
    total.singular_points=pass.singular_points;total.normal_fallbacks=pass.normal_fallbacks;
    total.max_vertex_flux=pass.max_vertex_flux;total.max_scaled_vertex=pass.max_scaled_vertex;
    total.rms_scaled_vertex=pass.rms_scaled_vertex;total.minimum_quality=pass.minimum_quality;
    total.max_edge_ratio=pass.max_edge_ratio;total.closed_partition_checked|=pass.closed_partition_checked;
    total.validation_limited|=pass.validation_limited;
}
} // namespace relaxation_detail

// FinalOnly is diagnostic: it never reports Converged for a crossing mesh.
// RepairAndRestart also retries iteration-limited or stalled passes when they
// have crossings. These stops are counted separately, never as convergence.
// A crossing INPUT can be repaired if the caller supplies a clean reference.
template<class Field>
RelaxationResult relaxSurface(SurfaceState& state,const Field& field,const RelaxationOptions& o={},
    voronoi::WorkerPool* pool=nullptr,const VertexGeometry* clean_reference=nullptr) {
    using namespace relaxation_detail;
    o.validate();const auto started=std::chrono::steady_clock::now();RelaxationResult total;
    auto finish=[&](RelaxationStatus status){total.status=status;total.elapsed_seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();return total;};
    if(state.iterationOpen())throw std::logic_error("QTAIM: cannot relax an unfinished iteration");
    auto scan=[&](size_t iteration=0) {
        const auto begin=std::chrono::steady_clock::now();bool budget=false;auto check=o;check.check_intersections=true;
        ++total.intersection_checks;
        IterationIntersectionReport report;report.iteration=iteration;
        const bool collect=iteration&&o.intersection_mode==IntersectionMode::EveryIteration;
        const bool crossed=remoteIntersections(state,View{state.geometry(),state.cell()},{},check,report.tested_pairs,budget,nullptr,collect,collect?&report.contacts:nullptr);
        total.collision_pairs+=report.tested_pairs;
        total.intersection_seconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();
        total.final_intersections_found=crossed;total.validation_limited|=budget;
        total.intersections_checked=!budget;
        if(collect){++total.iteration_intersection_checks;total.iteration_contacts+=report.contacts.size();report.limited=budget;
            if(crossed)total.last_intersection_iteration=iteration;
            if(o.iteration_intersection_observer)o.iteration_intersection_observer(report,state);}
        return crossed;
    };
    auto repair=[&](const VertexGeometry& reference) {
        const auto begin=std::chrono::steady_clock::now();const auto r=repairIntersections(state,reference,o,pool);
        total.repair_seconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();
        total.repair_checks+=r.checks;total.intersection_checks+=r.checks;total.collision_pairs+=r.pairs;
        total.repaired_vertices+=r.vertices;total.validation_limited|=r.limited;
        total.switches+=r.switches;total.switch_reasons[size_t(SwitchReason::RejectedStep)]+=r.switches;
        if(r.success)total.final_intersections_found=false;return r.success;
    };
    const bool deferred=o.check_intersections && (o.intersection_mode==IntersectionMode::FinalOnly || o.intersection_mode==IntersectionMode::RepairAndRestart);
    if(deferred && scan()) {
        if(o.intersection_mode!=IntersectionMode::RepairAndRestart || !clean_reference)return finish(RelaxationStatus::IntersectionFound);
        if(!repair(*clean_reference))return finish(total.validation_limited?RelaxationStatus::ValidationLimit:RelaxationStatus::RepairFailed);
    }
    if(total.validation_limited)return finish(RelaxationStatus::ValidationLimit);
    VertexGeometry reference=deferred?state.geometry():VertexGeometry{};
    size_t cycle_iterations=0;
    for(;;) {
        auto pass_options=o;pass_options.check_intersections=o.check_intersections && !deferred;
        // Legacy repair keeps a coordinate-only reference and cannot remap it
        // across topology generations. Its explicit diagnostic mode stays fixed.
        pass_options.remesh_after_iteration=o.remesh_after_iteration&&!deferred;
        if(cycle_iterations>=o.max_iterations)return finish(RelaxationStatus::IterationLimit);
        pass_options.max_iterations=o.max_iterations-cycle_iterations;
        const auto offset=total.iterations;
        if(o.iteration_observer)pass_options.iteration_observer=[&](size_t iteration,const RelaxationResult& r,const SurfaceState& s){o.iteration_observer(offset+iteration,r,s);};
        if(o.remeshing_observer)pass_options.remeshing_observer=[&](size_t iteration,const MeshAdaptationResult& r,const SurfaceState& s){o.remeshing_observer(offset+iteration,r,s);};
        if(o.iteration_intersection_observer)pass_options.iteration_intersection_observer=[&](const IterationIntersectionReport& r,const SurfaceState& s){auto report=r;report.iteration+=offset;o.iteration_intersection_observer(report,s);};
        pass_options.max_evaluations=o.max_evaluations-total.evaluations;
        if(!pass_options.max_evaluations) {
            if(o.check_intersections && !total.intersections_checked)scan(total.iterations);
            return finish(total.validation_limited?RelaxationStatus::ValidationLimit:
                total.final_intersections_found?RelaxationStatus::IntersectionFound:RelaxationStatus::EvaluationLimit);
        }
        const auto begin=std::chrono::steady_clock::now();
        const auto pass=relaxSurfacePass(state,field,pass_options,pool,offset,total.full_passes==0);++total.full_passes;
        total.optimization_seconds+=std::max(0.,std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count()-pass.intersection_seconds);
        mergePass(total,pass);
        cycle_iterations+=pass.iterations;
        ++total.pass_statuses[size_t(pass.status)];
        if(pass.status==RelaxationStatus::TopologyChanged){
            total.intersections_checked=false;
            const bool due=o.intersection_mode!=IntersectionMode::EveryIteration||total.iterations%o.intersection_every==0||cycle_iterations>=o.max_iterations;
            if(o.check_intersections&&due&&scan(total.iterations))return finish(RelaxationStatus::IntersectionFound);
            if(total.validation_limited)return finish(RelaxationStatus::ValidationLimit);
            continue;
        }
        if(o.intersection_mode==IntersectionMode::EveryIteration){
            total.intersections_checked=pass.intersections_checked;
            // A budget/field stop may interrupt a later cycle after publication.
            // Check that partial result once, without repairing or retracting it.
            if(o.check_intersections && !pass.intersections_checked && !pass.validation_limited)scan(total.iterations);
            const auto status=total.validation_limited?RelaxationStatus::ValidationLimit:
                total.final_intersections_found?RelaxationStatus::IntersectionFound:pass.status;
            total.status=status;
            if(o.pass_observer)o.pass_observer(total,total.full_passes);
            return finish(status);
        }
        bool crossed=false;if(o.check_intersections)crossed=scan();
        if(total.validation_limited)return finish(RelaxationStatus::ValidationLimit);
        total.status=pass.status;total.elapsed_seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();
        if(o.pass_observer)o.pass_observer(total,total.full_passes);
        if(!crossed)return finish(pass.status);
        if(o.intersection_mode!=IntersectionMode::RepairAndRestart)
            return finish(pass.converged()?RelaxationStatus::IntersectionFound:pass.status);
        if(!pass.converged() && pass.status!=RelaxationStatus::IterationLimit && pass.status!=RelaxationStatus::Stalled &&
           pass.status!=RelaxationStatus::SingularCorrection)return finish(pass.status);
        if(total.intersection_restarts>=o.max_intersection_restarts)return finish(RelaxationStatus::RestartLimit);
        if(!repair(reference))return finish(total.validation_limited?RelaxationStatus::ValidationLimit:RelaxationStatus::RepairFailed);
        reference=state.geometry();++total.intersection_restarts;cycle_iterations=0;
    }
}
} // namespace cpplib::qtaim
