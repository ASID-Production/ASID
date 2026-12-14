// SPDX-License-Identifier: Apache-2.0
#pragma once
#include <atomic>
#include <iterator>
#include <optional>
#include <queue>
#include <span>
#include "QtaimRelaxation.h"
#include "QtaimIntegration.h"
#include "VoronoiPolicies.h"
#include <random>

namespace cpplib::qtaim {

inline constexpr std::array<double,8> independent_alpha_levels{.95,.85,.70,.50,.35,.20,.10,0.};

struct IndependentAlphaOptions {
    double initial=.70,compensation_threshold=.8,minimum_amplitude=1e-8;
    size_t confirmation_iterations=3,minimum_eligible_points=1;
    void validate() const {
        if(std::find(independent_alpha_levels.begin(),independent_alpha_levels.end(),initial)==independent_alpha_levels.end() ||
           !std::isfinite(compensation_threshold) || compensation_threshold<0 || compensation_threshold>1 ||
           !std::isfinite(minimum_amplitude) || minimum_amplitude<0 || !confirmation_iterations || !minimum_eligible_points)
            throw std::invalid_argument("QTAIM: invalid independent alpha options");
    }
};
struct CompensationReport {double value=0,amplitude=0;size_t eligible=0;bool valid=false,changed=false;};
class IndependentAlpha {
    IndependentAlphaOptions options_;size_t level_=2,confirmed_=0;
public:
    explicit IndependentAlpha(IndependentAlphaOptions options={}):options_(options) {
        options_.validate();level_=std::find(independent_alpha_levels.begin(),independent_alpha_levels.end(),options.initial)-independent_alpha_levels.begin();
    }
    double value() const noexcept {return independent_alpha_levels[level_];}
    void resetHistory() noexcept {confirmed_=0;}
    CompensationReport update(std::span<const SurfacePoint> alpha_movement,std::span<const SurfacePoint> normal,
        std::span<const uint8_t> excluded={}) {
        const auto n=normal.size();
        if(alpha_movement.size()!=n || (!excluded.empty()&&excluded.size()!=n))
            throw std::invalid_argument("QTAIM: compensation size mismatch");
        CompensationReport r;double numerator=0,denominator=0;
        for(size_t i=0;i<n;++i)if(excluded.empty()||!excluded[i]) {
            numerator+=(alpha_movement[i]+normal[i]).r();denominator+=alpha_movement[i].r()+normal[i].r();++r.eligible;
        }
        r.amplitude=r.eligible?denominator/double(r.eligible):0;
        r.valid=r.eligible>=options_.minimum_eligible_points && denominator>0 && r.amplitude>options_.minimum_amplitude;
        if(r.valid)r.value=std::clamp(1-numerator/denominator,0.,1.);
        if(r.valid && r.value>=options_.compensation_threshold) {
            if(confirmed_<options_.confirmation_iterations)++confirmed_;
            if(confirmed_>=options_.confirmation_iterations && level_+1<independent_alpha_levels.size()) {++level_;r.changed=true;}
        } else confirmed_=0;
        return r;
    }
};

struct IndependentShell {StableAtomId atom;SurfacePoint nucleus;size_t first_vertex=0,end_vertex=0,first_triangle=0,end_triangle=0;};
struct IndependentTriangle {std::array<SurfaceIndex,3> vertices;SurfaceIndex source_triangle;};
struct IndependentTopology {
    uint64_t source_generation=0,frame=0,generation=1;
    std::vector<IndependentShell> shells;
    std::vector<IndependentTriangle> triangles;
    std::vector<PeriodicVertexRef> origins;
    std::vector<SurfaceIndex> owners,neighbors,incident_triangles;
    std::vector<size_t> neighbor_offsets,triangle_offsets;
    std::vector<double> target_spacing;
};
class IndependentBasins {
    friend class IndependentMeshEditor;
    std::shared_ptr<const IndependentTopology> topology_;
    std::vector<SurfacePoint> positions_,next_;
public:
    IndependentBasins(std::shared_ptr<const IndependentTopology> top,std::vector<SurfacePoint> positions);
    const IndependentTopology& topology() const noexcept {return *topology_;}
    const std::vector<SurfacePoint>& positions() const noexcept {return positions_;}
    // Caller produces the entire frozen-neighbour stage before this publication.
    void publish(std::span<const SurfacePoint> positions) {
        if(positions.size()!=positions_.size())throw std::invalid_argument("QTAIM: incomplete independent publication");
        for(const auto& p:positions)for(size_t k=0;k<3;++k)if(!std::isfinite(p[k]))throw std::invalid_argument("QTAIM: nonfinite independent position");
        std::copy(positions.begin(),positions.end(),next_.begin());positions_.swap(next_);
    }
};

namespace independent_detail {
using relaxation_detail::dot;using relaxation_detail::cross;
inline SurfaceIndex index(size_t i) {
    if(i>=invalid_surface_index)throw std::length_error("QTAIM: independent mesh index overflow");return SurfaceIndex(i);
}
inline void adjacency(IndependentTopology& top) {
    const auto n=top.origins.size();top.neighbor_offsets.assign(n+1,0);top.triangle_offsets.assign(n+1,0);top.neighbors.clear();top.incident_triangles.clear();
    struct Link {SurfaceIndex a,b;auto operator<=>(const Link&)const=default;};
    std::vector<Link> links,incidents;
    for(size_t t=0;t<top.triangles.size();++t)for(size_t j=0;j<3;++j) {
        const auto v=top.triangles[t].vertices[j];incidents.push_back({v,index(t)});
        for(size_t k=0;k<3;++k)if(j!=k)links.push_back({v,top.triangles[t].vertices[k]});
    }
    std::sort(links.begin(),links.end());links.erase(std::unique(links.begin(),links.end()),links.end());std::sort(incidents.begin(),incidents.end());
    for(auto l:links){++top.neighbor_offsets[l.a+1];top.neighbors.push_back(l.b);}
    for(auto l:incidents){++top.triangle_offsets[l.a+1];top.incident_triangles.push_back(l.b);}
    std::partial_sum(top.neighbor_offsets.begin(),top.neighbor_offsets.end(),top.neighbor_offsets.begin());
    std::partial_sum(top.triangle_offsets.begin(),top.triangle_offsets.end(),top.triangle_offsets.begin());
}
inline const char* shellTopologyIssue(const IndependentTopology& top,const IndependentShell& shell) {
    struct Edge {SurfaceIndex a,b;int direction;};std::vector<Edge> edges;
    for(size_t t=shell.first_triangle;t<shell.end_triangle;++t)for(size_t k=0;k<3;++k){const auto& v=top.triangles[t].vertices;auto a=v[k],b=v[(k+1)%3];
        if(a==b)return "degenerate triangle edge";edges.push_back({std::min(a,b),std::max(a,b),a<b?1:-1});}
    std::sort(edges.begin(),edges.end(),[](auto a,auto b){return std::tie(a.a,a.b)<std::tie(b.a,b.b);});
    for(size_t i=0;i<edges.size();) {size_t j=i+1;while(j<edges.size()&&edges[j].a==edges[i].a&&edges[j].b==edges[i].b)++j;
        if(j-i!=2)return "shell is not closed (edge incidence)";
        if(edges[i].direction+edges[i+1].direction!=0)return "inconsistent triangle orientation";
        i=j;}
    // Each vertex link must be a single cycle, excluding pinched closed shells.
    std::vector<std::pair<SurfaceIndex,SurfaceIndex>> link;std::vector<SurfaceIndex> cycle;
    for(size_t v=shell.first_vertex;v<shell.end_vertex;++v){link.clear();cycle.clear();
        for(size_t j=top.triangle_offsets[v];j<top.triangle_offsets[v+1];++j){const auto& tri=top.triangles[top.incident_triangles[j]].vertices;
            for(size_t k=0;k<3;++k)if(tri[k]==v)link.emplace_back(tri[(k+1)%3],tri[(k+2)%3]);}
        if(link.size()<3)return "vertex link is not a single cycle";auto current=link[0].first;
        for(size_t j=0;j<link.size();++j){if(std::find(cycle.begin(),cycle.end(),current)!=cycle.end())return "vertex link is not a single cycle";cycle.push_back(current);
            auto found=std::find_if(link.begin(),link.end(),[&](auto e){return e.first==current;});if(found==link.end())return "vertex link is not a single cycle";current=found->second;}
        if(current!=cycle.front())return "vertex link is not a single cycle";
    }
    if(shell.first_vertex==shell.end_vertex)return "empty shell";
    cycle.assign(1,index(shell.first_vertex));std::vector<uint8_t> seen(shell.end_vertex-shell.first_vertex);seen[0]=1;
    for(size_t j=0;j<cycle.size();++j)for(size_t k=top.neighbor_offsets[cycle[j]];k<top.neighbor_offsets[cycle[j]+1];++k){auto v=top.neighbors[k];
        if(v<shell.first_vertex||v>=shell.end_vertex)return "link crosses basin boundary";if(!seen[v-shell.first_vertex]){seen[v-shell.first_vertex]=1;cycle.push_back(v);}}
    return cycle.size()==seen.size()?nullptr:"shell is disconnected";
}
inline bool closed(const IndependentTopology& top,const IndependentShell& shell) {
    return !shellTopologyIssue(top,shell);
}
inline std::string basinFailure(StableAtomId atom,const char* issue) {
    return "QTAIM: basin "+std::to_string(atom)+": "+issue;
}
inline double volume(const IndependentTopology& top,const IndependentShell& shell,std::span<const SurfacePoint> p) {
    double v=0;for(size_t t=shell.first_triangle;t<shell.end_triangle;++t){const auto& tri=top.triangles[t].vertices;
        v+=dot(p[tri[0]]-shell.nucleus,cross(p[tri[1]]-shell.nucleus,p[tri[2]]-shell.nucleus))/6.;}return v;
}
}

inline IndependentBasins::IndependentBasins(std::shared_ptr<const IndependentTopology> top,std::vector<SurfacePoint> positions)
    :topology_(std::move(top)),positions_(std::move(positions)),next_(positions_.size()) {
    const auto n=positions_.size();
    if(!topology_ || !n || topology_->origins.size()!=n || topology_->owners.size()!=n || topology_->target_spacing.size()!=n ||
       topology_->neighbor_offsets.size()!=n+1 || topology_->triangle_offsets.size()!=n+1 || topology_->shells.empty())
        throw std::invalid_argument("QTAIM: independent geometry size mismatch");
    const auto& t=*topology_;
    if(t.neighbor_offsets.front()!=0||t.triangle_offsets.front()!=0||t.neighbor_offsets.back()!=t.neighbors.size()||t.triangle_offsets.back()!=t.incident_triangles.size())
        throw std::invalid_argument("QTAIM: invalid independent adjacency");
    for(auto v:t.neighbors)if(v>=n)throw std::invalid_argument("QTAIM: invalid independent neighbor");
    for(auto v:t.incident_triangles)if(v>=t.triangles.size())throw std::invalid_argument("QTAIM: invalid independent incidence");
    std::vector<StableAtomId> atoms;for(const auto& shell:t.shells)atoms.push_back(shell.atom);std::sort(atoms.begin(),atoms.end());
    if(std::adjacent_find(atoms.begin(),atoms.end())!=atoms.end())throw std::invalid_argument("QTAIM: duplicate independent basin");
    size_t next_vertex=0,next_triangle=0;
    for(size_t i=0;i<t.shells.size();++i){const auto& s=t.shells[i];
        if(s.first_vertex!=next_vertex||s.first_triangle!=next_triangle||s.end_vertex<=s.first_vertex||s.end_vertex>n||s.end_triangle<=s.first_triangle||s.end_triangle>t.triangles.size())
            throw std::invalid_argument("QTAIM: invalid independent shell range");
        for(size_t k=0;k<3;++k)if(!std::isfinite(s.nucleus[k]))throw std::invalid_argument("QTAIM: invalid independent nucleus");
        for(size_t v=s.first_vertex;v<s.end_vertex;++v){
            if(t.owners[v]!=i||!(t.target_spacing[v]>0)||!std::isfinite(t.target_spacing[v])||t.neighbor_offsets[v]>=t.neighbor_offsets[v+1]||t.triangle_offsets[v]>=t.triangle_offsets[v+1]||
               t.neighbor_offsets[v+1]>t.neighbors.size()||t.triangle_offsets[v+1]>t.incident_triangles.size())throw std::invalid_argument("QTAIM: invalid independent vertex");
            for(size_t k=0;k<3;++k)if(!std::isfinite(positions_[v][k]))throw std::invalid_argument("QTAIM: nonfinite independent position");
        }
        for(size_t j=s.first_triangle;j<s.end_triangle;++j)for(auto v:t.triangles[j].vertices)if(v<s.first_vertex||v>=s.end_vertex)throw std::invalid_argument("QTAIM: triangle crosses independent shells");
        if(const auto issue=independent_detail::shellTopologyIssue(t,s))
            throw std::invalid_argument(independent_detail::basinFailure(s.atom,issue));
        next_vertex=s.end_vertex;next_triangle=s.end_triangle;
    }
    if(next_vertex!=n||next_triangle!=t.triangles.size())throw std::invalid_argument("QTAIM: incomplete independent shell ranges");
}

// Split only after the ordinary Voronoi builder and its geometric preparation.
// Sorted placed references preserve seams within a basin, including self-image interfaces.
inline IndependentBasins makeIndependentBasins(const SurfaceState& source,std::span<const BasinCenter> centers) {
    if(source.iterationOpen())throw std::logic_error("QTAIM: cannot split an unpublished surface");
    std::vector<BasinCenter> sorted(centers.begin(),centers.end());std::sort(sorted.begin(),sorted.end(),[](auto a,auto b){return a.atom<b.atom;});
    for(size_t i=0;i<sorted.size();++i){if(i&&sorted[i-1].atom==sorted[i].atom)throw std::invalid_argument("QTAIM: duplicate basin center");
        for(size_t k=0;k<3;++k)if(!std::isfinite(sorted[i].position[k]))throw std::invalid_argument("QTAIM: invalid basin center");}
    auto top=std::make_shared<IndependentTopology>();top->source_generation=source.topology()->generation;top->frame=source.frame();std::vector<SurfacePoint> positions;
    if(sorted.size()!=source.topology()->basins.size())throw std::invalid_argument("QTAIM: basin center count mismatch");
    for(const auto& basin:source.topology()->basins){const auto center=std::lower_bound(sorted.begin(),sorted.end(),basin.atom,[](auto a,auto id){return a.atom<id;});
        if(center==sorted.end()||center->atom!=basin.atom)throw std::invalid_argument("QTAIM: missing basin center");
        IndependentShell shell{basin.atom,center->position,positions.size(),0,top->triangles.size(),0};
        std::vector<PeriodicVertexRef> refs;
        for(auto use:basin.surfaces)for(auto tid:source.topology()->surfaces[use.surface].triangles)for(auto ref:source.topology()->triangles[tid].vertices){ref.shift=mesh_detail::add(ref.shift,use.shift);refs.push_back(ref);}
        std::sort(refs.begin(),refs.end());refs.erase(std::unique(refs.begin(),refs.end()),refs.end());
        for(auto ref:refs){independent_detail::index(positions.size());positions.push_back(source.position(ref));top->origins.push_back(ref);top->owners.push_back(independent_detail::index(top->shells.size()));top->target_spacing.push_back(source.resolution().target_spacing[ref.vertex]);}
        for(auto use:basin.surfaces)for(auto tid:source.topology()->surfaces[use.surface].triangles){IndependentTriangle tri{{},tid};
            for(size_t j=0;j<3;++j){auto ref=source.topology()->triangles[tid].vertices[j];ref.shift=mesh_detail::add(ref.shift,use.shift);
                tri.vertices[j]=independent_detail::index(shell.first_vertex+(std::lower_bound(refs.begin(),refs.end(),ref)-refs.begin()));}
            if(use.orientation==Orientation::Reverse)std::swap(tri.vertices[1],tri.vertices[2]);top->triangles.push_back(tri);}
        shell.end_vertex=positions.size();shell.end_triangle=top->triangles.size();top->shells.push_back(shell);
    }
    independent_detail::adjacency(*top);
    return IndependentBasins(std::move(top),std::move(positions));
}

struct IndependentInitializationOptions {
    double cutoff=12.;
    size_t coverage_samples=8192;
    uint64_t coverage_seed=42;
    // Applies only to the initial Voronoi build from fractional nuclear sites.
    const voronoi::PairDensityPlanePolicy* pair_density=nullptr;
};

struct IndependentInitializationDiagnostics {
    size_t samples=0, uncovered=0, overlapping=0, triple_or_more=0, ambiguous=0;
    size_t fallback_faces=0;
    uint64_t missing_pair_cuts=0;
    double cell_volume=0, shell_volume=0, uncovered_volume=0, overlap_volume=0;
};

namespace independent_detail {
struct InitialShellMesh {
    std::vector<SurfacePoint> points;
    std::vector<double> spacing;
    std::vector<BasinBoundary::Triangle> triangles;
    size_t fallback_faces=0;
};

inline InitialShellMesh triangulateCell(const voronoi::VoronoiCell& source,
    const SurfacePoint& shift,const SamplingConfig& config,size_t atoms,std::pmr::memory_resource* memory,
    std::atomic_size_t* total_points=nullptr) {
    const auto& raw=source.topo;
    if(!source.active||raw.face.size()<4) throw std::invalid_argument("incomplete Voronoi cell");
    InitialShellMesh mesh;
    const double derivative=1-config.endpoint_bias+config.endpoint_bias*std::numbers::pi/2;
    const double corner_spacing=std::max(config.min_spacing,config.he*(1-config.endpoint_bias)/derivative);
    auto add=[&](const SurfacePoint& point,double spacing) {
        if(mesh.points.size()>=config.max_vertices) throw std::length_error("shell vertex budget exceeded");
        if(total_points && total_points->fetch_add(1,std::memory_order_relaxed)>=config.max_vertices)
            throw std::length_error("global vertex budget exceeded");
        const auto id=index(mesh.points.size());
        mesh.points.push_back(point);
        mesh.spacing.push_back(spacing);
        return id;
    };
    // Clipping can leave two corners of an exactly coincident cut separated
    // by roundoff. Weld short edges within this cell before meshing its faces.
    std::vector<size_t> parent(raw.vert.size());
    std::iota(parent.begin(),parent.end(),size_t{0});
    auto representative=[&](size_t v) {
        while(parent[v]!=v) {parent[v]=parent[parent[v]];v=parent[v];}
        return v;
    };
    double coordinate_scale=1.;
    for(size_t v=0;v<raw.vert.size();++v) {
        const auto point=raw.vert.data()[v].pos+shift;
        for(size_t k=0;k<3;++k) coordinate_scale=std::max(coordinate_scale,std::abs(point[k]));
    }
    const double weld=std::min(config.merge_tolerance,128*std::numeric_limits<double>::epsilon()*coordinate_scale);
    for(size_t e=0;e<raw.edge.size();++e) {
        const auto& edge=raw.edge.data()[e];
        if(edge.twin_edge_id==voronoi::INVALID_LOCAL_ID) throw std::invalid_argument("Voronoi cell has an open edge");
        const auto twin=raw.edge.index_of(edge.twin_edge_id);
        if(e>twin) continue;
        if(e==twin) throw std::invalid_argument("invalid Voronoi edge twin");
        const auto a=raw.vert.index_of(edge.origin_vertex_id),b=raw.vert.index_of(raw.edge.data()[twin].origin_vertex_id);
        if((raw.vert.data()[a].pos-raw.vert.data()[b].pos).rSq()>weld*weld) continue;
        const auto ra=representative(a),rb=representative(b);
        parent[std::max(ra,rb)]=std::min(ra,rb);
    }
    std::vector<SurfaceIndex> corners(raw.vert.size());
    for(size_t v=0;v<raw.vert.size();++v) {
        const auto root=representative(v);
        corners[v]=root==v ? add(raw.vert.data()[v].pos+shift,corner_spacing) : corners[root];
    }

    // The two half-edges of an edge reuse exactly the same samples within this cell.
    std::vector<std::vector<SurfaceIndex>> edge_samples(raw.edge.size());
    for(size_t e=0;e<raw.edge.size();++e) {
        const auto& edge=raw.edge.data()[e];
        const auto twin=raw.edge.index_of(edge.twin_edge_id);
        if(e>twin) continue;
        const auto a=corners[raw.vert.index_of(edge.origin_vertex_id)];
        const auto b=corners[raw.vert.index_of(raw.edge.data()[twin].origin_vertex_id)];
        if(a==b) continue;
        const auto start=mesh.points[a],delta=mesh.points[b]-start;
        const double length=delta.r();
        if(!(length>0)||!std::isfinite(length)) throw std::invalid_argument("degenerate Voronoi edge");
        auto& samples=edge_samples[e];
        samples.push_back(a);
        if(length>config.he) {
            const auto coordinates=mesh_detail::sampleInitialLine(length,config.he,config.endpoint_bias,
                config.min_spacing,config.max_face_vertices);
            for(size_t j=1;j+1<coordinates.size();++j)
                samples.push_back(add(start+delta*coordinates[j].parameter,coordinates[j].target));
        }
        samples.push_back(b);
        edge_samples[twin].assign(samples.rbegin(),samples.rend());
    }

    for(size_t f=0;f<raw.face.size();++f) {
        const auto& polygon=raw.face.data()[f];
        if((polygon._pad&1)||polygon.other_cell>=atoms)
            throw std::invalid_argument("unclipped seed face (increase Voronoi cutoff or check density profiles)");
        mesh_detail::LocalFace face;
        auto h=polygon.first_edge_id;
        size_t edges=0;
        do {
            if(++edges>raw.edge.size()) throw std::invalid_argument("broken Voronoi face cycle");
            const auto e=raw.edge.index_of(h);
            const auto& samples=edge_samples[e];
            if(!samples.empty()) face.corners.push_back(face.points.size());
            for(size_t j=0;j+1<samples.size();++j) {
                const auto v=samples[j];
                face.refs.push_back({v,{}});
                face.points.push_back(mesh.points[v]);
                face.targets.push_back(mesh.spacing[v]);
            }
            h=raw.edge.data()[e].next_edge_id;
        } while(h!=polygon.first_edge_id);
        // A sliver face can reduce to a doubled edge under the corner weld.
        if(face.corners.size()<3) continue;
        if(face.points.size()>config.max_face_vertices) throw std::length_error("face vertex budget exceeded");
        if(config.method!=InitialMeshingMethod::RegularGrid)
            for(size_t j=0;j<face.points.size();++j) face.boundary.insert(face.key(j,(j+1)%face.points.size()));
        const auto origin=face.points.front();
        SurfacePoint normal{};
        for(size_t j=1;j+1<face.points.size();++j) normal+=cross(face.points[j]-origin,face.points[j+1]-origin);
        if(!(normal.r()>0)) throw std::invalid_argument("degenerate Voronoi face normal");
        const bool reverse=dot(normal,origin-(source.meta.center+shift))<0;
        const size_t boundary_size=face.points.size(),old_size=mesh.points.size();
        auto triangulate_fan=[&] {
            if(boundary_size>=config.max_face_vertices)
                throw std::length_error("face vertex budget exceeded");
            // The fallback preserves all sampled edges of this cell's convex face.
            mesh.points.resize(old_size);
            mesh.spacing.resize(old_size);
            face.refs.resize(boundary_size);
            face.triangles.clear();
            SurfacePoint center{};
            for(size_t j=0;j<boundary_size;++j) center+=face.points[j]-origin;
            const auto v=add(origin+center/double(boundary_size),config.hm);
            face.refs.push_back({v,{}});
            for(size_t j=0;j<boundary_size;++j) face.triangles.push_back({j,(j+1)%boundary_size,boundary_size});
            ++mesh.fallback_faces;
        };
        try {
            face.refine(config,add,memory);
        } catch(const mesh_detail::SharedBoundaryRefinement&) {
            triangulate_fan();
        } catch(const std::runtime_error&) {
            if(config.method!=InitialMeshingMethod::RegularGrid) throw;
            triangulate_fan();
        }
        for(auto tri:face.triangles) {
            if(reverse) std::swap(tri[1],tri[2]);
            mesh.triangles.push_back({face.refs[tri[0]].vertex,face.refs[tri[1]].vertex,face.refs[tri[2]].vertex});
        }
    }
    return mesh;
}

struct InitialBounds {SurfacePoint low,high;};

inline void initialCoverage(const geometry::Cell<double>& cell,std::span<const BasinBoundary> boundaries,
    std::span<const InitialBounds> boxes,size_t count,uint64_t seed,IndependentInitializationDiagnostics& report,
    voronoi::WorkerPool* pool) {
    std::mt19937_64 random(seed);
    std::vector<SurfacePoint> samples(count);
    for(auto& p:samples)for(size_t k=0;k<3;++k) p[k]=double(random()>>11)*0x1p-53;
    std::vector<uint8_t> membership(count);
    const auto& matrix=cell.fracToCart();
    struct Scratch {};
    const auto classify=[&](size_t i,Scratch&) {
        const auto& p=samples[i];
        uint8_t owners=0;
        for(size_t j=0;j<boxes.size()&&owners<3;++j) {
            const auto& box=boxes[j];
            SurfacePoint lower,upper;
            for(size_t k=0;k<3;++k) {
                lower[k]=std::ceil(box.low[k]-p[k]-1e-12);
                upper[k]=std::floor(box.high[k]-p[k]+1e-12);
            }
            for(double x=lower[0];x<=upper[0]&&owners<3;++x)
                for(double y=lower[1];y<=upper[1]&&owners<3;++y)
                    for(double z=lower[2];z<=upper[2]&&owners<3;++z) {
                        const auto query=matrix*(p+SurfacePoint{x,y,z});
                        BasinPointLocation location;
                        try {
                            location=boundaries[j].locateAlongNucleusSegment(query,true);
                        } catch(const std::runtime_error&) {
                            membership[i]=4;return;
                        }
                        if(location==BasinPointLocation::Boundary){membership[i]=4;return;}
                        if(location==BasinPointLocation::Inside)++owners;
                    }
        }
        membership[i]=owners;
    };
    if(pool) pool->parallel_for<Scratch>(count,[]{return Scratch{};},classify,"qtaim.initial.coverage");
    else {Scratch scratch;for(size_t i=0;i<count;++i) classify(i,scratch);}
    report.samples=count;
    for(auto n:membership) {
        report.uncovered+=n==0;
        report.overlapping+=n==2||n==3;
        report.triple_or_more+=n==3;
        report.ambiguous+=n==4;
    }
    if(count>report.ambiguous) {
        const auto weight=report.cell_volume/double(count-report.ambiguous);
        report.uncovered_volume=weight*report.uncovered;
        report.overlap_volume=weight*report.overlapping;
    }
}

template<bool representatives_only=false>
inline IndependentBasins initializeCellShells(const voronoi::VoronoiContext& context,
    const geometry::Cell<double>& cell,const std::vector<StableAtomId>& atoms,std::span<const BasinCenter> centers,
    SamplingConfig sampling,uint64_t frame,voronoi::WorkerPool* pool,
    const IndependentInitializationOptions& options,IndependentInitializationDiagnostics* diagnostics,
    std::span<const uint8_t> selected={}) {
    sampling.validate();
    if(sampling.bulk_spacing>0) sampling.hm=sampling.he=sampling.bulk_spacing;
    sampling.bulk_spacing=sampling.hm;
    std::vector<size_t> order(atoms.size());
    std::iota(order.begin(),order.end(),size_t{0});
    std::sort(order.begin(),order.end(),[&](auto a,auto b){return atoms[a]<atoms[b];});
    std::vector<BasinCenter> sorted(centers.begin(),centers.end());
    std::sort(sorted.begin(),sorted.end(),[](const auto& a,const auto& b){return a.atom<b.atom;});
    if(atoms.size()!=sorted.size()||atoms.size()!=context.cells.size()||!context.use_pbc)
        throw std::invalid_argument("QTAIM: inconsistent periodic independent initialization inputs");
    for(size_t i=0;i<order.size();++i) {
        if(sorted[i].atom!=atoms[order[i]]||(i&&sorted[i].atom==sorted[i-1].atom))
            throw std::invalid_argument(basinFailure(atoms[order[i]],"missing or duplicate nucleus"));
        if(!integration_detail::finite(sorted[i].position))
            throw std::invalid_argument(basinFailure(sorted[i].atom,"nonfinite nucleus"));
    }

    if constexpr(representatives_only) {
        if(selected.size()!=atoms.size()||diagnostics)
            throw std::invalid_argument("QTAIM: inconsistent representative initialization inputs");
        size_t active=0;
        for(size_t i=0;i<order.size();++i) if(selected[order[i]]) {
            order[active]=order[i];
            sorted[active]=sorted[i];
            ++active;
        }
        order.resize(active);
        sorted.resize(active);
    }
    std::vector<InitialShellMesh> meshes(order.size());
    std::atomic_size_t total_points{0};
    struct Scratch {std::pmr::memory_resource* memory;};
    auto build=[&](size_t i,Scratch& scratch) {
        const auto& source=context.cells[order[i]];
        const auto& center=sorted[i];
        try {
            auto image=cell.cartToFrac()*(center.position-source.meta.center);
            for(size_t k=0;k<3;++k) image[k]=std::round(image[k]);
            meshes[i]=triangulateCell(source,cell.fracToCart()*image,sampling,atoms.size(),scratch.memory,&total_points);
        } catch(const std::length_error& error) {
            throw std::length_error(basinFailure(center.atom,error.what()));
        } catch(const std::exception& error) {
            throw std::invalid_argument(basinFailure(center.atom,error.what()));
        }
    };
    if(pool) pool->parallel_for<Scratch>(order.size(),[](voronoi::WorkerContext& context){return Scratch{context.memory};},
        build,"qtaim.initial.shells");
    else {Scratch scratch{std::pmr::get_default_resource()};for(size_t i=0;i<order.size();++i) build(i,scratch);}

    auto topology=std::make_shared<IndependentTopology>();
    topology->frame=frame;
    std::vector<SurfacePoint> positions;
    for(size_t i=0;i<meshes.size();++i) {
        auto& mesh=meshes[i];
        const size_t first=positions.size();
        if(mesh.points.size()>sampling.max_vertices-first)
            throw std::length_error(basinFailure(sorted[i].atom,"global vertex budget exceeded"));
        IndependentShell shell{sorted[i].atom,sorted[i].position,first,first+mesh.points.size(),topology->triangles.size(),0};
        for(size_t j=0;j<mesh.points.size();++j) {
            topology->origins.push_back({index(first+j),{}});
            topology->owners.push_back(index(i));
        }
        positions.insert(positions.end(),mesh.points.begin(),mesh.points.end());
        topology->target_spacing.insert(topology->target_spacing.end(),mesh.spacing.begin(),mesh.spacing.end());
        for(auto triangle:mesh.triangles) {
            for(auto& v:triangle) v=index(first+v);
            topology->triangles.push_back({triangle,invalid_surface_index});
        }
        shell.end_triangle=topology->triangles.size();
        topology->shells.push_back(shell);
    }
    adjacency(*topology);
    IndependentBasins state(topology,std::move(positions));

    std::vector<BasinBoundary> boundaries;
    std::vector<InitialBounds> boxes;
    for(size_t i=0;i<meshes.size();++i) {
        const auto& shell=topology->shells[i];
        try {
            BasinBoundary boundary(shell.nucleus,meshes[i].points,meshes[i].triangles,shell.atom,topology->generation);
            if(!(boundary.signedMeshVolume()>0)) throw std::invalid_argument("shell is not outward-oriented");
            if(boundary.locateFromExterior(shell.nucleus)!=BasinPointLocation::Inside)
                throw std::invalid_argument("nucleus is outside the shell");
            if(diagnostics) {
                diagnostics->shell_volume+=boundary.signedMeshVolume();
                diagnostics->fallback_faces+=meshes[i].fallback_faces;
                if(options.coverage_samples) {
                    InitialBounds box{{INFINITY,INFINITY,INFINITY},{-INFINITY,-INFINITY,-INFINITY}};
                    for(const auto& p:meshes[i].points) {
                        const auto f=cell.cartToFrac()*p;
                        for(size_t k=0;k<3;++k) {box.low[k]=std::min(box.low[k],f[k]);box.high[k]=std::max(box.high[k],f[k]);}
                    }
                    boxes.push_back(box);
                    boundaries.push_back(std::move(boundary));
                }
            }
        } catch(const std::exception& error) {
            throw std::invalid_argument(basinFailure(shell.atom,error.what()));
        }
    }
    if(diagnostics&&options.coverage_samples) initialCoverage(cell,boundaries,boxes,options.coverage_samples,
        options.coverage_seed,*diagnostics,pool);
    return state;
}
} // namespace independent_detail

inline IndependentBasins initializeIndependentBasins(const voronoi::VoronoiContext& context,
    const geometry::Cell<double>& cell,const std::vector<StableAtomId>& atoms,std::span<const BasinCenter> centers,
    const SamplingConfig& sampling={},uint64_t frame=0,voronoi::WorkerPool* pool=nullptr,
    const IndependentInitializationOptions& options={},IndependentInitializationDiagnostics* diagnostics=nullptr) {
    if(atoms.empty()) throw std::invalid_argument("QTAIM: empty periodic independent initialization");
    if(options.pair_density) throw std::invalid_argument("QTAIM: selecting pair-density cuts requires fractional sites");
    for(size_t i=0;i<9;++i) if(std::abs(context.grid.frac_to_cart()[i]-cell.fracToCart()[i])>1e-10)
        throw std::invalid_argument("QTAIM: independent initialization cell differs from Voronoi context");
    if(diagnostics) {
        *diagnostics={};
        diagnostics->cell_volume=std::abs(cell.fracToCart().Det());
    }
    return independent_detail::initializeCellShells(context,cell,atoms,centers,sampling,frame,pool,options,diagnostics);
}

inline IndependentBasins initializeIndependentBasins(const std::vector<SurfacePoint>& fractional,
    const geometry::Cell<double>& cell,const std::vector<StableAtomId>& atoms,std::span<const BasinCenter> centers,
    const SamplingConfig& sampling={},uint64_t frame=0,voronoi::WorkerPool* pool=nullptr,
    const IndependentInitializationOptions& options={},IndependentInitializationDiagnostics* diagnostics=nullptr) {
    if(fractional.empty()||fractional.size()!=atoms.size()||fractional.size()!=centers.size()||
        fractional.size()>=voronoi::INVALID_ATOM_ID||!std::isfinite(options.cutoff)||options.cutoff<=0)
        throw std::invalid_argument("QTAIM: invalid independent initialization inputs");
    auto sites=fractional;
    for(size_t i=0;i<sites.size();++i) {
        if(!integration_detail::finite(sites[i]))
            throw std::invalid_argument(independent_detail::basinFailure(atoms[i],"nonfinite Voronoi site"));
        for(size_t k=0;k<3;++k) sites[i][k]-=std::floor(sites[i][k]);
    }
    voronoi::VoronoiPipeline pipeline;
    pipeline.pool=pool;
    if(options.pair_density) {
        auto policy=*options.pair_density;
        pipeline.config.collect_diagnostics=diagnostics!=nullptr;
        pipeline.buildWithPlanePolicy(sites,cell,options.cutoff,policy);
    } else {
        pipeline.build(sites,cell,options.cutoff,true);
    }
    auto shell_options=options;
    shell_options.pair_density=nullptr;
    auto basins=initializeIndependentBasins(pipeline.context,cell,atoms,centers,sampling,frame,pool,shell_options,diagnostics);
    if(diagnostics) diagnostics->missing_pair_cuts=pipeline.diagnostics().missing_pair_cuts;
    return basins;
}

enum class IndependentStage { Normal, Attraction, StarCorrection, MeshRepair, NeighborPlane, ActiveProbes };
struct IndependentStarReport {
    std::vector<uint8_t> hidden,ambiguous;
    size_t hidden_count=0,ambiguous_count=0,triangle_tests=0;
    bool limited=false,angular_coverage_valid=true;
};
namespace independent_detail {
// Balanced BVH topology is built once and refitted after coordinate publication.
// No maps, sets or pairwise triangle intersection scans are used.
class RayIndex {
    struct Node {SurfacePoint low,high;size_t begin=0,end=0,left=0,right=0;};
    const IndependentTopology& top_;std::vector<Node> nodes_;std::vector<SurfaceIndex> triangles_;std::vector<size_t> roots_;
    size_t build(size_t begin,size_t end,std::span<const SurfacePoint> p) {
        const auto id=nodes_.size();nodes_.push_back({{}, {},begin,end});
        if(end-begin>8){SurfacePoint lo{INFINITY,INFINITY,INFINITY},hi{-INFINITY,-INFINITY,-INFINITY};
            auto centroid=[&](SurfaceIndex t){const auto& v=top_.triangles[t].vertices;return (p[v[0]]+p[v[1]]+p[v[2]])/3.;};
            for(size_t i=begin;i<end;++i){const auto c=centroid(triangles_[i]);for(size_t k=0;k<3;++k){lo[k]=std::min(lo[k],c[k]);hi[k]=std::max(hi[k],c[k]);}}
            size_t axis=0;for(size_t k=1;k<3;++k)if(hi[k]-lo[k]>hi[axis]-lo[axis])axis=k;const auto mid=(begin+end)/2;
            std::nth_element(triangles_.begin()+begin,triangles_.begin()+mid,triangles_.begin()+end,[&](auto a,auto b){const double x=centroid(a)[axis],y=centroid(b)[axis];return x==y?a<b:x<y;});
            const auto left=build(begin,mid,p),right=build(mid,end,p);nodes_[id].left=left;nodes_[id].right=right;}
        return id;
    }
    static bool box(const Node& n,const SurfacePoint& origin,const SurfacePoint& d,double eps) {
        double low=eps,high=1-eps;
        for(size_t k=0;k<3;++k){if(d[k]==0){if(origin[k]<n.low[k]||origin[k]>n.high[k])return false;}
            else {double a=(n.low[k]-origin[k])/d[k],b=(n.high[k]-origin[k])/d[k];if(a>b)std::swap(a,b);low=std::max(low,a);high=std::min(high,b);if(low>high)return false;}}
        return true;
    }
public:
    RayIndex(const IndependentTopology& top,std::span<const SurfacePoint> p):top_(top) {
        triangles_.resize(top.triangles.size());std::iota(triangles_.begin(),triangles_.end(),SurfaceIndex{0});
        for(const auto& shell:top.shells)roots_.push_back(build(shell.first_triangle,shell.end_triangle,p));refit(p);
    }
    void refit(std::span<const SurfacePoint> p) {
        for(size_t i=nodes_.size();i-->0;){auto& n=nodes_[i];n.low={INFINITY,INFINITY,INFINITY};n.high={-INFINITY,-INFINITY,-INFINITY};
            if(n.left){for(auto c:{n.left,n.right})for(size_t k=0;k<3;++k){n.low[k]=std::min(n.low[k],nodes_[c].low[k]);n.high[k]=std::max(n.high[k],nodes_[c].high[k]);}}
            else for(size_t j=n.begin;j<n.end;++j)for(auto v:top_.triangles[triangles_[j]].vertices)for(size_t k=0;k<3;++k){n.low[k]=std::min(n.low[k],p[v][k]);n.high[k]=std::max(n.high[k],p[v][k]);}}
    }
    struct Hit {bool hidden=false,ambiguous=false,limited=false;size_t tests=0;};
    Hit queryPoint(size_t owner,const SurfacePoint& endpoint,std::span<const SurfacePoint> p,double tolerance,size_t budget,
        SurfaceIndex endpoint_vertex=invalid_surface_index) const {
        Hit result;const auto origin=top_.shells[owner].nucleus,d=endpoint-origin;
        const double length=d.r();if(length<=tolerance){result.ambiguous=true;return result;}const double eps=std::min(.1,tolerance/length);
        std::array<size_t,64> stack{};size_t count=1;stack[0]=roots_[owner];
        while(count){const auto& n=nodes_[stack[--count]];if(!box(n,origin,d,eps))continue;
            if(n.left){if(count+2>stack.size())throw std::logic_error("QTAIM: ray tree depth exceeded");stack[count++]=n.left;stack[count++]=n.right;continue;}
            for(size_t j=n.begin;j<n.end;++j){const auto& v=top_.triangles[triangles_[j]].vertices;
                if(endpoint_vertex!=invalid_surface_index&&std::find(v.begin(),v.end(),endpoint_vertex)!=v.end())continue;
                if(result.tests==budget){result.limited=true;return result;}++result.tests;
                const auto a=p[v[0]],e1=p[v[1]]-a,e2=p[v[2]]-a,h=cross(d,e2),normal=cross(e1,e2);const double det=dot(e1,h);
                const double scale=e1.r()*e2.r()*length;
                if(std::abs(det)<=1e-13*scale){if(normal.r()==0 || std::abs(dot(origin-a,normal))<=tolerance*normal.r())result.ambiguous=true;continue;}
                const auto s=origin-a,q=cross(s,e1);const double u=dot(s,h)/det,w=dot(d,q)/det,t=dot(e2,q)/det;
                constexpr double bary=1e-10;
                if(u>=-bary&&w>=-bary&&u+w<=1+bary&&t>eps&&t<1-eps){result.hidden=true;return result;}
            }
        }
        return result;
    }
    Hit query(size_t vertex,std::span<const SurfacePoint> p,double tolerance,size_t budget) const {
        return queryPoint(top_.owners[vertex],p[vertex],p,tolerance,budget,independent_detail::index(vertex));
    }
};
inline bool angularCoverage(const IndependentTopology& top,std::span<const SurfacePoint> p,double tolerance) {
    for(const auto& shell:top.shells){double omega=0;
        for(size_t t=shell.first_triangle;t<shell.end_triangle;++t){const auto& v=top.triangles[t].vertices;const auto a=p[v[0]]-shell.nucleus,b=p[v[1]]-shell.nucleus,c=p[v[2]]-shell.nucleus;
            const auto n=cross(b-a,c-a);if(n.r()==0||dot(n,a)<=tolerance*n.r())return false;
            const double denominator=a.r()*b.r()*c.r()+dot(a,b)*c.r()+dot(b,c)*a.r()+dot(c,a)*b.r();omega+=2*std::atan2(dot(a,cross(b,c)),denominator);}
        if(std::abs(omega-4*std::numbers::pi)>1e-6)return false;
    }return true;
}
inline IndependentStarReport star(const IndependentBasins& state,RayIndex& rays,double tolerance,size_t budget,voronoi::WorkerPool* pool) {
    const auto& p=state.positions();rays.refit(p);IndependentStarReport result;result.hidden.resize(p.size());result.ambiguous.resize(p.size());std::vector<RayIndex::Hit> hits(p.size());
    relaxation_detail::parallel(pool,p.size(),[&](size_t i,relaxation_detail::Scratch&){hits[i]=rays.query(i,p,tolerance,budget/p.size()+(i<budget%p.size()));},"qtaim.independent.star");
    for(size_t i=0;i<p.size();++i){result.hidden[i]=hits[i].hidden;result.ambiguous[i]=hits[i].ambiguous;result.hidden_count+=hits[i].hidden;result.ambiguous_count+=hits[i].ambiguous;result.triangle_tests+=hits[i].tests;result.limited|=hits[i].limited;}
    result.angular_coverage_valid=angularCoverage(state.topology(),p,tolerance);return result;
}
inline SurfacePoint neighborMean(const IndependentTopology& top,std::span<const SurfacePoint> p,size_t i) {
    SurfacePoint mean;for(size_t j=top.neighbor_offsets[i];j<top.neighbor_offsets[i+1];++j)mean+=p[top.neighbors[j]];
    return mean/double(top.neighbor_offsets[i+1]-top.neighbor_offsets[i]);
}
struct Plane {SurfacePoint normal;double shortest=INFINITY;bool valid=false;};
struct CentroidMovement {
    SurfacePoint tangential,normal;
    SurfacePoint total()const {return tangential+normal;}
};
inline CentroidMovement centroidMovement(const SurfacePoint& toward_mean,const SurfacePoint& unit_normal,double alpha) {
    const auto perpendicular=unit_normal*dot(toward_mean,unit_normal);
    return {(toward_mean-perpendicular)*.5,perpendicular*alpha};
}
inline SurfacePoint cachedNormalStep(const TripleDouble& field,const SurfacePoint& normal,double spacing,
    double shortest_edge,const RelaxationOptions& options) {
    if(relaxation_detail::scaledFlux(field.grad,normal,options)<=1)return {};
    const auto hessian_normal=field.hess*normal;
    const double curvature=dot(normal,hessian_normal);
    if(std::abs(curvature)<=options.curvature_absolute)return {};
    const double residual=dot(field.grad,normal);
    double damping=0;
    if(cross(normal,hessian_normal).r()>1e-10*relaxation_detail::matrixScale(field.hess)) {
        const double coupling=(field.grad-normal*residual).r()/(spacing*std::abs(curvature));
        damping=2*coupling*coupling;
    }
    const double bound=std::min(options.maximum_displacement_fraction*shortest_edge,options.step_fraction*spacing);
    const double step=-residual/curvature/(1+damping);
    return std::isfinite(step)?normal*std::clamp(step,-bound,bound):SurfacePoint{};
}
inline Plane plane(const IndependentTopology& top,std::span<const SurfacePoint> p,size_t i,relaxation_detail::Scratch& scratch) {
    auto& points=scratch.points;points.clear();const auto mean=neighborMean(top,p,i);Plane result;geometry::Matrix<double> covariance;
    for(size_t j=top.neighbor_offsets[i];j<top.neighbor_offsets[i+1];++j){const auto v=top.neighbors[j];points.push_back(p[v]);result.shortest=std::min(result.shortest,(p[v]-p[i]).r());}
    auto fit=[&](const SurfacePoint& m){covariance={};for(auto point:points){const auto d=point-m;for(size_t a=0;a<3;++a)for(size_t b=0;b<3;++b)covariance.El(a,b)+=d[a]*d[b];}
        const auto eig=covariance.EigenvaluesAndVectors();if(!(eig.values[1]>1e-12*eig.values[0]&&eig.values[1]>0))return false;result.normal=eig.vectors[2];return true;};
    result.valid=fit(mean);
    if(!result.valid){auto& refs=scratch.refs;refs.clear();for(size_t j=top.neighbor_offsets[i];j<top.neighbor_offsets[i+1];++j){auto v=top.neighbors[j];refs.push_back({v,{}});
            for(size_t k=top.neighbor_offsets[v];k<top.neighbor_offsets[v+1];++k)if(top.neighbors[k]!=i)refs.push_back({top.neighbors[k],{}});}
        std::sort(refs.begin(),refs.end());refs.erase(std::unique(refs.begin(),refs.end()),refs.end());points.clear();SurfacePoint m;for(auto ref:refs){points.push_back(p[ref.vertex]);m+=p[ref.vertex];}
        if(!points.empty())result.valid=fit(m/double(points.size()));}
    SurfacePoint oriented;for(size_t j=top.triangle_offsets[i];j<top.triangle_offsets[i+1];++j){const auto& v=top.triangles[top.incident_triangles[j]].vertices;oriented+=cross(p[v[1]]-p[v[0]],p[v[2]]-p[v[0]]);}
    if(dot(result.normal,oriented)<0)result.normal=-result.normal;result.valid&=oriented.r()>0&&result.shortest>0;return result;
}
}

inline IndependentStarReport checkIndependentStar(const IndependentBasins& state,double tolerance=1e-9,size_t max_tests=30000000,voronoi::WorkerPool* pool=nullptr) {
    if(!(tolerance>0)||!std::isfinite(tolerance))throw std::invalid_argument("QTAIM: invalid ray tolerance");
    independent_detail::RayIndex rays(state.topology(),state.positions());return independent_detail::star(state,rays,tolerance,max_tests,pool);
}

struct IndependentNeighborPlaneOptions {
    geometry::Cell<double> cell;
    double cutoff=.5, fraction=.1, maximum_step_fraction=.25;
    bool close_gaps=false;
    void validate() const {
        const double volume=std::abs(cell.fracToCart().Det());
        if(!(volume>0)||!std::isfinite(volume)||!(cutoff>0)||!std::isfinite(cutoff)||
           !(fraction>0&&fraction<=.5)||!(maximum_step_fraction>0&&maximum_step_fraction<=.5))
            throw std::invalid_argument("QTAIM: invalid neighbor-plane options");
    }
};

namespace independent_detail {
struct NeighborPlaneReport {size_t pairs=0, gap_pairs=0, moved=0;double max_movement=0;};

struct ActiveProbeRollbackStreak {
    size_t steps=0,void_steps=0;
    void observe(const SurfacePoint& previous_normal,const SurfacePoint& probe_movement,
        const SurfacePoint& void_movement={},double minimum_normal_squared=0) {
        // Compare R without division. A zero normal step cannot count as a rollback.
        const double previous_squared=previous_normal.rSq();
        const double returned=-dot(probe_movement,previous_normal);
        const bool rollback=returned>.5*previous_squared;
        steps=rollback?steps+1:0;
        const double void_returned=-dot(void_movement,previous_normal);
        void_steps=rollback&&previous_squared>=minimum_normal_squared&&void_returned>.5*returned?void_steps+1:0;
    }
    bool persistent() const noexcept {return steps>3;}
};

inline double periodicGridScale(const geometry::Cell<double>& cell) {
    double scale=1;
    const auto& to_frac=cell.cartToFrac();
    for(size_t k=0;k<3;++k) {
        double row_squared=0;
        for(size_t j=0;j<3;++j)row_squared+=to_frac.El(k,j)*to_frac.El(k,j);
        scale=std::max(scale,cell.lat_dir(k)*std::sqrt(row_squared));
    }
    return scale;
}

inline void pullTowardActiveProbes(const geometry::Cell<double>& cell,double radius,
    std::span<const SurfacePoint> positions,std::span<const SurfacePoint> fractional_probes,
    std::span<SurfacePoint> next,voronoi::WorkerPool* pool,std::span<const uint8_t> void_probes={},
    std::span<SurfacePoint> void_movement={}) {
    if(!void_movement.empty()&&(void_movement.size()!=positions.size()||void_probes.size()!=fractional_probes.size()))
        throw std::invalid_argument("QTAIM: invalid void probe buffers");
    if(fractional_probes.empty()) {
        std::copy(positions.begin(),positions.end(),next.begin());
        std::fill(void_movement.begin(),void_movement.end(),SurfacePoint{});
        return;
    }
    std::vector<SurfacePoint> fractional;
    fractional.reserve(positions.size()+fractional_probes.size());
    const auto& to_frac=cell.cartToFrac();
    const auto& to_cart=cell.fracToCart();
    for(const auto& point:positions) {
        auto wrapped=to_frac*point;
        for(size_t k=0;k<3;++k)wrapped[k]-=std::floor(wrapped[k]);
        fractional.push_back(wrapped);
    }
    fractional.insert(fractional.end(),fractional_probes.begin(),fractional_probes.end());
    geometry::SG<double> grid(cell,true,radius*periodicGridScale(cell));
    grid.updateOnlyPoints(fractional);
    const double radius_squared=radius*radius;
    relaxation_detail::parallel(pool,positions.size(),[&](size_t i,relaxation_detail::Scratch&) {
        SurfacePoint sum,void_sum;
        size_t count=0;
        grid.for_each_neighbor<false>(index(i),[&](const auto& neighbor) {
            if(neighbor.idx<positions.size())return;
            const auto shift=neighbor.shiftcode.get_shift();
            const SurfacePoint image{double(shift[0]),double(shift[1]),double(shift[2])};
            const auto delta=to_cart*(fractional[neighbor.idx]-fractional[i]+image);
            if(delta.rSq()>radius_squared)return;
            sum+=delta;
            if(!void_movement.empty()&&void_probes[neighbor.idx-positions.size()])void_sum+=delta;
            ++count;
        });
        const double factor=count?.5/double(count):0;
        next[i]=positions[i]+sum*factor;
        if(!void_movement.empty())void_movement[i]=void_sum*factor;
    },"qtaim.independent.active_probes");
}

inline NeighborPlaneReport pullTowardNeighborPlanes(const IndependentTopology& top,
    std::span<const SurfacePoint> positions,std::span<const Plane> planes,
    const IndependentNeighborPlaneOptions& options,std::span<SurfacePoint> next) {
    const auto& cell=options.cell;
    const auto& to_frac=cell.cartToFrac();
    const auto& to_cart=cell.fracToCart();
    std::vector<SurfacePoint> wrapped;
    std::vector<LatticeShift> wraps;
    wrapped.reserve(positions.size());
    wraps.reserve(positions.size());
    for(const auto& point:positions) {
        auto p=to_frac*point;
        LatticeShift wrap{};
        for(size_t k=0;k<3;++k) {
            const double shift=std::floor(p[k]);
            if(!std::isfinite(shift)||shift<INT32_MIN||shift>INT32_MAX)
                throw std::overflow_error("QTAIM: neighbor-plane wrap overflow");
            wrap[k]=int32_t(shift);
            p[k]-=shift;
        }
        wrapped.push_back(p);
        wraps.push_back(wrap);
    }
    geometry::SG<double> grid(cell,true,options.cutoff*periodicGridScale(cell));
    grid.updateOnlyPoints(wrapped);
    const double cutoff_squared=options.cutoff*options.cutoff;
    const auto visit_contacts=[&](const auto& visit) {
        grid.for_each_candidate_pair([&](const auto& candidate) {
            const auto a=candidate.first,b=candidate.second;
            if(a==b)return;
            const auto small=candidate.shiftcode.get_shift();
            const LatticeShift shift=subtractShift(
                {int32_t(small[0]),int32_t(small[1]),int32_t(small[2])},subtractShift(wraps[b],wraps[a]));
            if(top.owners[a]==top.owners[b]&&shift==LatticeShift{})return;
            const SurfacePoint translation{double(small[0]),double(small[1]),double(small[2])};
            const auto delta=to_cart*(wrapped[b]-wrapped[a]+translation);
            const double distance_squared=delta.rSq();
            if(distance_squared>=cutoff_squared)return;
            const auto key=canonicalInterface(top.shells[top.owners[a]].atom,top.shells[top.owners[b]].atom,shift).key;
            visit(a,b,key,delta,distance_squared);
        });
    };
    struct Nearest {double distance_squared=INFINITY;InterfaceKey key{};};
    std::vector<Nearest> nearest(positions.size());
    visit_contacts([&](size_t a,size_t b,const InterfaceKey& key,const SurfacePoint&,double distance_squared) {
        for(auto v:{a,b}) {
            auto& contact=nearest[v];
            if(std::tie(distance_squared,key)<std::tie(contact.distance_squared,contact.key))
                contact={distance_squared,key};
        }
    });
    std::vector<double> weights(positions.size());
    std::fill(next.begin(),next.end(),SurfacePoint{});
    NeighborPlaneReport report;
    const double lateral_limit_squared=.36*cutoff_squared;
    visit_contacts([&](size_t a,size_t b,const InterfaceKey& key,const SurfacePoint& delta,double distance_squared) {
        if(nearest[a].key!=key||nearest[b].key!=key)return;
        const auto& na=planes[a].normal;
        const auto& nb=planes[b].normal;
        if(dot(na,nb)>-.8)return;
        const double gap_a=dot(delta,na),gap_b=-dot(delta,nb);
        const bool gap=gap_a>0&&gap_b>0;
        const bool overlap=gap_a<0&&gap_b<0;
        if(!overlap&&!(options.close_gaps&&gap))return;
        const auto normal=(na-nb)/(na-nb).r();
        const double separation=dot(delta,normal);
        const double lateral_squared=std::max(0.,distance_squared-separation*separation);
        if(lateral_squared>=lateral_limit_squared)return;
        const double weight=(1-lateral_squared/lateral_limit_squared)*(1-distance_squared/cutoff_squared);
        const auto movement=normal*(weight*options.fraction*separation);
        next[a]+=movement;
        next[b]-=movement;
        weights[a]+=weight;
        weights[b]+=weight;
        ++report.pairs;
        report.gap_pairs+=gap;
    });
    for(size_t i=0;i<positions.size();++i) {
        if(weights[i]>0) {
            next[i]=next[i]/weights[i];
            const double length=next[i].r();
            const double limit=options.maximum_step_fraction*planes[i].shortest;
            if(length>limit)next[i]=next[i]*(limit/length);
            report.max_movement=std::max(report.max_movement,std::min(length,limit));
            report.moved+=length>0;
        }
        next[i]+=positions[i];
    }
    return report;
}
}

struct IndependentMeshOptions {
    bool enabled=true;
    double maximum_shape_ratio=5,collapse_fraction=.5;
    size_t rounds=4,max_operations=100000,max_vertices=5000000;
    void validate()const {
        if(!std::isfinite(maximum_shape_ratio)||maximum_shape_ratio<=1||!std::isfinite(collapse_fraction)||collapse_fraction<=0||
           !rounds||!max_operations||!max_vertices)throw std::invalid_argument("QTAIM: invalid independent remeshing options");
    }
};
struct IndependentDensityRefinement {
    double mean_density=0, mesh_spacing=0; // electrons/angstrom^3, angstrom
    std::optional<double> final_mesh_spacing;
    double threshold(double spacing) const noexcept { return 2*mean_density*spacing*spacing; }
    double targetSpacing(double initial_alpha,double alpha) const {
        if(!final_mesh_spacing)return mesh_spacing;
        if(alpha==0)return *final_mesh_spacing;
        if(alpha==initial_alpha)return mesh_spacing;
        const auto first=std::find(independent_alpha_levels.begin(),independent_alpha_levels.end(),initial_alpha);
        const auto current=std::find(first,independent_alpha_levels.end(),alpha);
        if(current==independent_alpha_levels.end())
            throw std::invalid_argument("QTAIM: invalid alpha for density refinement schedule");
        const auto last=independent_alpha_levels.end()-1;
        const double progress=double(current-first)/double(last-first);
        return mesh_spacing*std::pow(*final_mesh_spacing/mesh_spacing,progress);
    }
    void validate() const {
        const auto valid=[&](double spacing) {
            return spacing>0&&threshold(spacing)>0&&std::isfinite(threshold(spacing));
        };
        if(!(mean_density>0)||!valid(mesh_spacing)||
           (final_mesh_spacing&&(!valid(*final_mesh_spacing)||*final_mesh_spacing>mesh_spacing)))
            throw std::invalid_argument("QTAIM: invalid density refinement options");
    }
};
struct IndependentDensityMeshReport {
    bool checked=false;
    size_t candidates=0,splits=0,deferred=0,midpoint_samples=0;
    size_t resampled_vertices=0;
    double shortest_deferred_edge=0,longest_deferred_edge=0;
    std::vector<std::array<SurfaceIndex,2>> deferred_examples;
};
struct IndependentMeshResult {
    size_t collapses=0,splits=0,remaining_bad=0,publications=0;
    size_t rollback_splits=0;
    size_t length_splits=0,remaining_long_edges=0;
    size_t short_edge_collapses=0;
    bool limited=false;
    bool field_limited=false,invalid_field=false;
    double scan_seconds=0,edit_seconds=0;
    IndependentDensityMeshReport density;
    // Unchanged vertices retain their original index; moved/new vertices have no cache source.
    std::vector<SurfaceIndex> new_to_old;
    bool changed()const noexcept{return collapses||splits;}
};
class IndependentMeshEditor {
    struct Edge {SurfaceIndex a,b;auto operator<=>(const Edge&)const=default;};
    enum class SplitReason {Rollback,Density,Length,Geometry};
    struct Candidate {Edge edge;bool collapse;SplitReason reason=SplitReason::Geometry;};
    static bool bad(const IndependentTopology& top,std::span<const SurfacePoint> p,const IndependentTriangle& t,
        const IndependentMeshOptions& o,const RelaxationOptions& normal,size_t* shortest=nullptr,size_t* longest=nullptr) {
        std::array<double,3> lengths;
        for(size_t k=0;k<3;++k)lengths[k]=(p[t.vertices[k]]-p[t.vertices[(k+1)%3]]).r();
        const size_t lo=std::min_element(lengths.begin(),lengths.end())-lengths.begin(),hi=std::max_element(lengths.begin(),lengths.end())-lengths.begin();
        if(shortest)*shortest=lo;if(longest)*longest=hi;
        if(lengths[lo]<=normal.minimum_step||lengths[hi]>o.maximum_shape_ratio*lengths[lo])return true;
        if(normal.check_triangle_quality&&mesh_detail::quality(p[t.vertices[0]],p[t.vertices[1]],p[t.vertices[2]])<normal.minimum_quality)return true;
        if(normal.check_edge_lengths)for(size_t k=0;k<3;++k)if(lengths[k]>normal.max_edge_ratio*std::min(top.target_spacing[t.vertices[k]],top.target_spacing[t.vertices[(k+1)%3]]))return true;
        return false;
    }
    template<class Alive>
    static bool linkCondition(Edge e,std::span<const IndependentTriangle> triangles,
        std::span<const SurfaceIndex> a_faces,std::span<const SurfaceIndex> b_faces,
        std::span<const SurfaceIndex> a_neighbors,std::span<const SurfaceIndex> b_neighbors,Alive alive) {
        std::array<SurfaceIndex,2> opposite{};size_t count=0;
        for(auto j:a_faces)if(alive(j)){const auto& v=triangles[j].vertices;
            if(std::find(v.begin(),v.end(),e.b)!=v.end()){if(count==2)return false;for(auto x:v)if(x!=e.a&&x!=e.b)opposite[count++]=x;}}
        if(count!=2||opposite[0]==opposite[1])return false;
        size_t common=0;
        for(auto v:a_neighbors){
            if(std::binary_search(b_neighbors.begin(),b_neighbors.end(),v)){
                if(v!=opposite[0]&&v!=opposite[1])return false;++common;}}
        if(common!=2)return false;
        // Full link condition: the two vertex links must not share an edge.
        // In particular, collapsing a tetrahedron must not create duplicate faces.
        for(auto j:a_faces)if(alive(j)){const auto& a=triangles[j].vertices;
            if(std::find(a.begin(),a.end(),e.b)!=a.end())continue;std::array<SurfaceIndex,2> pair{};size_t n=0;for(auto v:a)if(v!=e.a)pair[n++]=v;
            for(auto k:b_faces)if(alive(k)){const auto& b=triangles[k].vertices;
                if(std::find(b.begin(),b.end(),pair[0])!=b.end()&&std::find(b.begin(),b.end(),pair[1])!=b.end())return false;}}
        return true;
    }
    static std::span<const SurfaceIndex> incident(const IndependentTopology& top,SurfaceIndex vertex) {
        return std::span(top.incident_triangles).subspan(top.triangle_offsets[vertex],
            top.triangle_offsets[vertex+1]-top.triangle_offsets[vertex]);
    }
    static std::span<const SurfaceIndex> neighbors(const IndependentTopology& top,SurfaceIndex vertex) {
        return std::span(top.neighbors).subspan(top.neighbor_offsets[vertex],
            top.neighbor_offsets[vertex+1]-top.neighbor_offsets[vertex]);
    }
    static bool contractible(const IndependentTopology& top,Edge e) {
        const auto& shell=top.shells[top.owners[e.a]];
        return shell.end_vertex-shell.first_vertex>4&&linkCondition(e,top.triangles,incident(top,e.a),
            incident(top,e.b),neighbors(top,e.a),neighbors(top,e.b),[](SurfaceIndex){return true;});
    }
    static void cleanShortEdges(IndependentBasins& state,IndependentMeshResult& result,
        std::vector<double>& refinement_density,size_t max_operations) {
        using Entry=std::pair<double,Edge>;
        std::priority_queue<Entry,std::vector<Entry>,std::greater<>> pending;
        const auto& old=state.topology();
        const auto& p=state.positions();
        auto enqueue=[&](SurfaceIndex a,SurfaceIndex b) {
            const double limit=.01*std::min(old.target_spacing[a],old.target_spacing[b]);
            const double length=(p[a]-p[b]).rSq();
            if(length<limit*limit)pending.push({length,{std::min(a,b),std::max(a,b)}});
        };
        for(SurfaceIndex a=0;a<p.size();++a)for(auto b:neighbors(old,a))if(a<b)enqueue(a,b);
        if(pending.empty())return;

        auto triangles=old.triangles;
        std::vector<uint8_t> vertex_alive(p.size(),1),face_alive(triangles.size(),1),neighbor_dirty(p.size());
        std::vector<std::vector<SurfaceIndex>> updated_incidence(p.size());
        std::vector<size_t> shell_sizes;
        for(const auto& shell:old.shells)shell_sizes.push_back(shell.end_vertex-shell.first_vertex);
        const auto alive=[&](SurfaceIndex face){return face_alive[face]!=0;};
        const auto current_incidence=[&](SurfaceIndex vertex) {
            const auto& edited=updated_incidence[vertex];
            return edited.empty()?incident(old,vertex):std::span<const SurfaceIndex>(edited);
        };
        auto gather=[&](SurfaceIndex vertex,std::vector<SurfaceIndex>& out) {
            out.clear();
            for(auto face:current_incidence(vertex))if(alive(face))
                for(auto v:triangles[face].vertices)if(v!=vertex)out.push_back(v);
            std::sort(out.begin(),out.end());
            out.erase(std::unique(out.begin(),out.end()),out.end());
        };
        std::vector<SurfaceIndex> a_neighbors,b_neighbors,merged,affected,near;
        while(!pending.empty()) {
            const auto e=pending.top().second;pending.pop();
            const auto owner=old.owners[e.a];
            if(!vertex_alive[e.a]||!vertex_alive[e.b]||shell_sizes[owner]<=4)continue;
            gather(e.a,a_neighbors);gather(e.b,b_neighbors);
            const auto a_faces=current_incidence(e.a),b_faces=current_incidence(e.b);
            if(!linkCondition(e,triangles,a_faces,b_faces,a_neighbors,b_neighbors,alive))continue;
            const auto stays_oriented=[&](SurfaceIndex face) {
                if(!alive(face))return true;
                auto vertices=triangles[face].vertices;
                if(std::find(vertices.begin(),vertices.end(),e.a)!=vertices.end())return true;
                const auto normal_a=independent_detail::cross(p[vertices[1]]-p[vertices[0]],p[vertices[2]]-p[vertices[0]]);
                const double area_a=normal_a.rSq();
                if(area_a<=1e-26)return true;
                for(auto& v:vertices)if(v==e.b)v=e.a;
                const auto normal_b=independent_detail::cross(p[vertices[1]]-p[vertices[0]],p[vertices[2]]-p[vertices[0]]);
                const double area_b=normal_b.rSq();
                return area_b>1e-26&&area_b>area_a*1e-6&&independent_detail::dot(normal_a,normal_b)>.5*std::sqrt(area_a*area_b);
            };
            if(!std::all_of(b_faces.begin(),b_faces.end(),stays_oriented))continue;
            if(result.collapses+result.splits>=max_operations){result.limited=true;break;}
            for(auto face:b_faces)if(alive(face)) {
                auto& vertices=triangles[face].vertices;
                if(std::find(vertices.begin(),vertices.end(),e.a)!=vertices.end())face_alive[face]=0;
                else for(auto& v:vertices)if(v==e.b)v=e.a;
            }
            merged.clear();
            std::set_union(a_faces.begin(),a_faces.end(),b_faces.begin(),b_faces.end(),std::back_inserter(merged));
            std::erase_if(merged,[&](SurfaceIndex face){return !alive(face);});
            updated_incidence[e.a].swap(merged);
            vertex_alive[e.b]=0;
            --shell_sizes[owner];
            ++result.collapses;
            ++result.short_edge_collapses;
            affected.clear();
            std::set_union(a_neighbors.begin(),a_neighbors.end(),b_neighbors.begin(),b_neighbors.end(),
                std::back_inserter(affected));
            for(auto v:affected)if(vertex_alive[v]) {
                neighbor_dirty[v]=1;
                gather(v,near);
                for(auto neighbor:near)enqueue(v,neighbor);
            }
        }
        if(!result.short_edge_collapses)return;

        auto top=std::make_shared<IndependentTopology>();
        top->source_generation=old.source_generation;top->frame=old.frame;top->generation=old.generation+1;
        std::vector<SurfaceIndex> vertex_map(p.size()),face_map(triangles.size()),sources;
        std::vector<SurfacePoint> output;
        std::vector<double> density;
        for(auto shell:old.shells) {
            const auto first_vertex=std::exchange(shell.first_vertex,output.size());
            const auto first_face=std::exchange(shell.first_triangle,top->triangles.size());
            for(size_t v=first_vertex;v<shell.end_vertex;++v)if(vertex_alive[v]) {
                vertex_map[v]=independent_detail::index(output.size());
                output.push_back(p[v]);
                top->origins.push_back(old.origins[v]);top->owners.push_back(old.owners[v]);
                top->target_spacing.push_back(old.target_spacing[v]);sources.push_back(result.new_to_old[v]);
                if(!refinement_density.empty())density.push_back(refinement_density[v]);
            }
            for(size_t t=first_face;t<shell.end_triangle;++t)if(alive(independent_detail::index(t))) {
                face_map[t]=independent_detail::index(top->triangles.size());
                auto triangle=triangles[t];
                for(auto& vertex:triangle.vertices)vertex=vertex_map[vertex];
                top->triangles.push_back(triangle);
            }
            shell.end_vertex=output.size();shell.end_triangle=top->triangles.size();
            top->shells.push_back(shell);
        }
        for(SurfaceIndex v=0;v<p.size();++v)if(vertex_alive[v]) {
            top->neighbor_offsets.push_back(top->neighbors.size());
            top->triangle_offsets.push_back(top->incident_triangles.size());
            if(neighbor_dirty[v])gather(v,near);
            for(auto vertex:neighbor_dirty[v]?std::span<const SurfaceIndex>(near):neighbors(old,v))
                top->neighbors.push_back(vertex_map[vertex]);
            for(auto face:current_incidence(v))if(alive(face))top->incident_triangles.push_back(face_map[face]);
        }
        top->neighbor_offsets.push_back(top->neighbors.size());
        top->triangle_offsets.push_back(top->incident_triangles.size());
        state.topology_=std::move(top);state.positions_=std::move(output);state.next_.resize(state.positions_.size());
        result.new_to_old=std::move(sources);
        refinement_density=std::move(density);
        ++result.publications;
    }
public:
    using MidpointDensity=std::function<bool(std::span<const SurfacePoint>,std::span<double>)>;
    static size_t countBad(const IndependentBasins& state,const IndependentMeshOptions& options,const RelaxationOptions& normal) {
        size_t result=0;for(const auto& tri:state.topology().triangles)result+=bad(state.topology(),state.positions(),tri,options,normal);return result;
    }
    static IndependentMeshResult repair(IndependentBasins& state,const IndependentMeshOptions& options={},
        const RelaxationOptions& normal={},std::span<const relaxation_detail::FieldCache> samples={},
        double density_threshold=0,std::span<const independent_detail::ActiveProbeRollbackStreak> rollback={},
        double rollback_spacing=0,bool measure_time=false,double refinement_spacing=0,
        const std::function<void(const IndependentBasins&)>* before_cleanup=nullptr,
        const MidpointDensity* sample_midpoints=nullptr) {
        using Clock=std::chrono::steady_clock;
        const auto timestamp=[&](){return measure_time?Clock::now():Clock::time_point{};};
        const auto add_time=[&](double& target,Clock::time_point start){
            if(measure_time)target+=std::chrono::duration<double>(Clock::now()-start).count();
        };
        options.validate();IndependentMeshResult result;result.new_to_old.resize(state.positions().size());std::iota(result.new_to_old.begin(),result.new_to_old.end(),SurfaceIndex{0});
        if(!options.enabled){result.remaining_bad=countBad(state,options,normal);return result;}
        result.density.checked=!samples.empty();
        if(result.density.checked&&(samples.size()!=state.positions().size()||!(density_threshold>0)||!std::isfinite(density_threshold)))
            throw std::invalid_argument("QTAIM: invalid density refinement samples");
        if(result.density.checked&&(!sample_midpoints||!*sample_midpoints))
            throw std::invalid_argument("QTAIM: missing density evaluator for new vertices");
        if(!rollback.empty()&&(rollback.size()!=state.positions().size()||!(rollback_spacing>0)||!std::isfinite(rollback_spacing)))
            throw std::invalid_argument("QTAIM: invalid rollback refinement samples");
        const double rollback_length_squared=2*rollback_spacing*rollback_spacing;
        const double length_limit_squared=2*refinement_spacing*refinement_spacing;
        std::vector<double> refinement_density;
        if(refinement_spacing>0) {
            if(!result.density.checked)throw std::invalid_argument("QTAIM: missing field for mesh retargeting");
            auto top=std::make_shared<IndependentTopology>(state.topology());
            ++top->generation;
            for(double& h:top->target_spacing)h=std::min(h,refinement_spacing);
            state.topology_=std::move(top);
        }
        if(result.density.checked) {
            refinement_density.reserve(samples.size());
            for(const auto& sample:samples)refinement_density.push_back(sample.value.val);
        }
        auto long_edges=[&](auto&& visit) {
            const auto& top=state.topology();
            const auto& p=state.positions();
            size_t count=0;
            for(size_t a=0;a<p.size();++a)for(size_t j=top.neighbor_offsets[a];j<top.neighbor_offsets[a+1];++j) {
                const auto b=top.neighbors[j];
                if(a<b&&(p[a]-p[b]).rSq()>length_limit_squared) {
                    visit(Edge{static_cast<SurfaceIndex>(a),b});
                    ++count;
                }
            }
            return count;
        };
        auto density_edges=[&](auto&& visit) {
            const auto& top=state.topology();
            const auto& p=state.positions();
            size_t count=0;
            for(size_t a=0;a<p.size();++a) {
                if(!std::isfinite(refinement_density[a]))continue;
                for(size_t j=top.neighbor_offsets[a];j<top.neighbor_offsets[a+1];++j) {
                    const auto b=top.neighbors[j];
                    if(a>=b||!std::isfinite(refinement_density[b]))continue;
                    const double rho=std::max(refinement_density[a],refinement_density[b]);
                    if((p[a]-p[b]).rSq()*rho>density_threshold) {
                        visit(Edge{static_cast<SurfaceIndex>(a),b});
                        ++count;
                    }
                }
            }
            return count;
        };
        for(size_t round=0;round<options.rounds;++round){const auto scan_begin=timestamp();const auto& old=state.topology();const auto& p=state.positions();std::vector<Candidate> candidates;
            if(result.density.checked) {
                const auto count=density_edges([&](Edge edge){candidates.push_back({edge,false,SplitReason::Density});});
                if(round==0)result.density.candidates=count;
            }
            if(!rollback.empty()) {
                for(size_t a=0;a<p.size();++a) {
                    const auto source=result.new_to_old[a];
                    if(source==invalid_surface_index||rollback[source].void_steps<=3)continue;
                    for(size_t j=old.neighbor_offsets[a];j<old.neighbor_offsets[a+1];++j) {
                        const auto b=old.neighbors[j];
                        if((p[a]-p[b]).rSq()<=rollback_length_squared)continue;
                        const auto vertex=static_cast<SurfaceIndex>(a);
                        candidates.push_back({{std::min(vertex,b),std::max(vertex,b)},false,SplitReason::Rollback});
                    }
                }
            }
            if(refinement_spacing>0)long_edges([&](Edge edge){candidates.push_back({edge,false,SplitReason::Length});});
            else for(const auto& tri:old.triangles){size_t lo,hi;if(!bad(old,p,tri,options,normal,&lo,&hi))continue;
                auto edge=[&](size_t k){auto a=tri.vertices[k],b=tri.vertices[(k+1)%3];return Edge{std::min(a,b),std::max(a,b)};};
                const auto short_edge=edge(lo);const double length=(p[short_edge.a]-p[short_edge.b]).r();
                bool collapse=length<options.collapse_fraction*std::min(old.target_spacing[short_edge.a],old.target_spacing[short_edge.b])&&contractible(old,short_edge);
                if(collapse&&result.density.checked) {
                    const auto a=result.new_to_old[short_edge.a],b=result.new_to_old[short_edge.b];
                    collapse=a!=invalid_surface_index&&b!=invalid_surface_index&&
                        length*length*std::max(samples[a].value.val,samples[b].value.val)<
                            density_threshold*options.collapse_fraction*options.collapse_fraction;
                }
                candidates.push_back({collapse?short_edge:edge(hi),collapse});
            }
            if(candidates.empty()){add_time(result.scan_seconds,scan_begin);break;}
            std::sort(candidates.begin(),candidates.end(),[](auto a,auto b){
                return std::tie(a.edge,a.collapse,a.reason)<std::tie(b.edge,b.collapse,b.reason);
            });
            candidates.erase(std::unique(candidates.begin(),candidates.end(),[](auto a,auto b){return a.edge==b.edge;}),candidates.end());
            std::vector<uint8_t> blocked(p.size());std::vector<Candidate> selected;size_t additions=0;
            for(auto c:candidates){bool conflict=blocked[c.edge.a]||blocked[c.edge.b];
                if(refinement_spacing==0)
                    for(auto v:{c.edge.a,c.edge.b})for(size_t j=old.neighbor_offsets[v];j<old.neighbor_offsets[v+1];++j)conflict|=blocked[old.neighbors[j]]!=0;
                if(conflict)continue;
                if (c.collapse) {
                    const auto middle = (p[c.edge.a] + p[c.edge.b]) * .5;
                    bool valid = true;
                    for (auto vertex : {c.edge.a, c.edge.b}) {
                        for (size_t j = old.triangle_offsets[vertex]; j < old.triangle_offsets[vertex + 1]; ++j) {
                            const auto& triangle = old.triangles[old.incident_triangles[j]].vertices;
                            const auto opposite = vertex == c.edge.a ? c.edge.b : c.edge.a;
                            if (std::find(triangle.begin(), triangle.end(), opposite) != triangle.end()) continue;
                            const std::array<SurfacePoint, 3> before{p[triangle[0]], p[triangle[1]], p[triangle[2]]};
                            auto after = before;
                            after[std::find(triangle.begin(), triangle.end(), vertex)-triangle.begin()] = middle;
                            const auto old_normal = SurfacePoint::Vector(before[1]-before[0], before[2]-before[0]);
                            const auto new_normal = SurfacePoint::Vector(after[1]-after[0], after[2]-after[0]);
                            if (!(SurfacePoint::Scalar(old_normal, new_normal) > 0.)) valid = false;
                        }
                    }
                    if (!valid) continue;
                }
                if(result.collapses+result.splits+selected.size()>=options.max_operations){result.limited=true;break;}
                if(!c.collapse&&p.size()+additions>=options.max_vertices){result.limited=true;continue;}
                selected.push_back(c);additions+=!c.collapse;
                for(auto v:{c.edge.a,c.edge.b}){
                    // A split-only batch can share neighbours. Disjoint endpoints ensure one split per triangle.
                    blocked[v]=1;
                    if(refinement_spacing==0)
                        for(size_t j=old.neighbor_offsets[v];j<old.neighbor_offsets[v+1];++j)blocked[old.neighbors[j]]=1;
                }}
            add_time(result.scan_seconds,scan_begin);
            if(selected.empty())break;
            const auto edit_begin=timestamp();
            std::vector<double> midpoint_density;
            if(result.density.checked&&additions) {
                std::vector<SurfacePoint> midpoints;
                midpoints.reserve(additions);
                for(auto candidate:selected)if(!candidate.collapse)
                    midpoints.push_back((p[candidate.edge.a]+p[candidate.edge.b])*.5);
                midpoint_density.resize(additions);
                if(!(*sample_midpoints)(midpoints,midpoint_density)) {
                    result.field_limited=true;
                    break;
                }
                result.density.midpoint_samples+=additions;
                if(!std::all_of(midpoint_density.begin(),midpoint_density.end(),[](double value){return std::isfinite(value);})) {
                    result.invalid_field=true;
                    break;
                }
            }
            std::vector<SurfaceIndex> representative(p.size());std::iota(representative.begin(),representative.end(),SurfaceIndex{0});
            std::vector<size_t> split_for_triangle(old.triangles.size(),std::numeric_limits<size_t>::max());
            auto positions=p;std::vector<uint8_t> moved(p.size());
            struct Split {Edge edge;SurfacePoint point;double spacing;SurfaceIndex vertex=invalid_surface_index;};std::vector<Split> splits;
            for(auto c:selected){if(c.collapse){representative[c.edge.b]=c.edge.a;positions[c.edge.a]=(p[c.edge.a]+p[c.edge.b])*.5;moved[c.edge.a]=1;++result.collapses;}
                else {const auto id=splits.size();
                    auto spacing=(old.target_spacing[c.edge.a]+old.target_spacing[c.edge.b])*.5;
                    if(c.reason==SplitReason::Rollback){spacing=std::min(spacing,rollback_spacing);++result.rollback_splits;}
                    splits.push_back({c.edge,(p[c.edge.a]+p[c.edge.b])*.5,spacing});
                    ++result.splits;result.density.splits+=c.reason==SplitReason::Density;result.length_splits+=c.reason==SplitReason::Length;
                    for(size_t j=old.triangle_offsets[c.edge.a];j<old.triangle_offsets[c.edge.a+1];++j){auto tid=old.incident_triangles[j];const auto& v=old.triangles[tid].vertices;
                        if(std::find(v.begin(),v.end(),c.edge.b)!=v.end())split_for_triangle[tid]=id;}}}
            auto top=std::make_shared<IndependentTopology>();top->source_generation=old.source_generation;top->frame=old.frame;top->generation=old.generation+1;
            std::vector<SurfacePoint> output;std::vector<SurfaceIndex> mapping(p.size(),invalid_surface_index),new_sources;
            std::vector<double> new_density;
            if(!refinement_density.empty())new_density.reserve(p.size()+splits.size());
            size_t split_cursor=0;
            for(size_t b=0;b<old.shells.size();++b){auto shell=old.shells[b];shell.first_vertex=output.size();shell.first_triangle=top->triangles.size();
                for(size_t v=old.shells[b].first_vertex;v<old.shells[b].end_vertex;++v)if(representative[v]==v){mapping[v]=independent_detail::index(output.size());output.push_back(positions[v]);
                    top->origins.push_back(moved[v]?PeriodicVertexRef{}:old.origins[v]);top->owners.push_back(independent_detail::index(b));top->target_spacing.push_back(old.target_spacing[v]);new_sources.push_back(moved[v]?invalid_surface_index:result.new_to_old[v]);
                    if(!refinement_density.empty())new_density.push_back(moved[v]?std::numeric_limits<double>::quiet_NaN():refinement_density[v]);}
                while(split_cursor<splits.size()&&old.owners[splits[split_cursor].edge.a]==b){auto& s=splits[split_cursor];s.vertex=independent_detail::index(output.size());output.push_back(s.point);top->origins.push_back({});top->owners.push_back(independent_detail::index(b));top->target_spacing.push_back(s.spacing);new_sources.push_back(invalid_surface_index);
                    if(result.density.checked)new_density.push_back(midpoint_density[split_cursor]);
                    ++split_cursor;}
                for(size_t v=old.shells[b].first_vertex;v<old.shells[b].end_vertex;++v)if(representative[v]!=v)mapping[v]=mapping[representative[v]];
                for(size_t tid=old.shells[b].first_triangle;tid<old.shells[b].end_triangle;++tid){const auto& tri=old.triangles[tid];auto vertices=tri.vertices;for(auto& v:vertices)v=mapping[v];
                    if(vertices[0]==vertices[1]||vertices[1]==vertices[2]||vertices[2]==vertices[0])continue;
                    const auto split=split_for_triangle[tid];if(split==std::numeric_limits<size_t>::max())top->triangles.push_back({vertices,tri.source_triangle});
                    else {const auto& s=splits[split];for(size_t k=0;k<3;++k){auto a=tri.vertices[k],c=tri.vertices[(k+1)%3];if(Edge{std::min(a,c),std::max(a,c)}==s.edge){
                            top->triangles.push_back({{vertices[k],s.vertex,vertices[(k+2)%3]},tri.source_triangle});top->triangles.push_back({{s.vertex,vertices[(k+1)%3],vertices[(k+2)%3]},tri.source_triangle});break;}}}}
                shell.end_vertex=output.size();shell.end_triangle=top->triangles.size();top->shells.push_back(shell);}
            independent_detail::adjacency(*top);
            // The local link condition and disjoint operation stars preserve closure.
            // Publish the repaired current geometry; never restore an earlier optimization state.
            state.topology_=std::move(top);state.positions_=std::move(output);state.next_.resize(state.positions_.size());result.new_to_old=std::move(new_sources);++result.publications;
            refinement_density=std::move(new_density);
            add_time(result.edit_seconds,edit_begin);
            if(result.limited)break;
        }
        if(result.density.checked&&result.changed()) {
            if(before_cleanup&&*before_cleanup)(*before_cleanup)(state);
            const auto edit_begin=timestamp();
            cleanShortEdges(state,result,refinement_density,options.max_operations);
            add_time(result.edit_seconds,edit_begin);
        }
        const auto scan_begin=timestamp();
        if(result.density.checked) {
            std::vector<SurfacePoint> unsampled;
            std::vector<size_t> unsampled_indices;
            for (size_t i = 0; i < refinement_density.size(); ++i)
                if (!std::isfinite(refinement_density[i])) {
                    unsampled_indices.push_back(i);
                    unsampled.push_back(state.positions()[i]);
                }
            if (!unsampled.empty() && !result.field_limited && !result.invalid_field) {
                std::vector<double> density(unsampled.size());
                if (!(*sample_midpoints)(unsampled, density)) result.field_limited = true;
                else {
                    result.density.resampled_vertices += unsampled.size();
                    for (size_t i = 0; i < density.size(); ++i) {
                        if (!std::isfinite(density[i])) result.invalid_field = true;
                        refinement_density[unsampled_indices[i]] = density[i];
                    }
                }
            }
            double shortest=INFINITY,longest=0;
            result.density.deferred=density_edges([&](Edge edge){
                const double length=(state.positions()[edge.a]-state.positions()[edge.b]).rSq();
                shortest=std::min(shortest,length);longest=std::max(longest,length);
                if(measure_time&&refinement_spacing>0&&result.density.deferred_examples.size()<4)
                    result.density.deferred_examples.push_back({edge.a,edge.b});
            });
            if(result.density.deferred) {
                result.density.shortest_deferred_edge=std::sqrt(shortest);
                result.density.longest_deferred_edge=std::sqrt(longest);
            }
        }
        if(refinement_spacing>0)result.remaining_long_edges=long_edges([](Edge){});
        result.remaining_bad=countBad(state,options,normal);
        add_time(result.scan_seconds,scan_begin);
        return result;
    }
};

struct IndependentBasinMetrics {
    StableAtomId atom=0;size_t points=0,hidden=0,ambiguous=0;
    double mean_normal=0,mean_attraction=0,mean_rescue=0,max_scaled_flux=0,compensation=0;
    double mean_tangential=0,mean_alpha_movement=0;
    size_t compensation_points=0;
};
struct IndependentActiveProbeReport {
    size_t void_probes=0,overlap_probes=0,retained_probes=0,moved=0,rollback_vertices=0,rollback_splits=0;
    double max_movement=0;
};
struct IndependentIterationTiming {
    double total=0,field_before_normal=0,field_before_repair=0,field_after_repair=0,normal=0;
    double planes_after_probes=0,planes_after_normal=0,planes_after_attraction=0,planes_after_repair=0;
    double attraction=0,mesh_repair=0,mesh_scan=0,mesh_edit=0,publication=0;
};
struct IndependentIterationReport {
    std::optional<IndependentIterationTiming> timing;
    std::optional<double> rms_normal,median_normal,rms_net_normal;
    size_t iteration=0,evaluations=0,rejections=0,ray_tests=0;
    double alpha_used=.70,alpha_next=.70,max_scaled_flux=0;
    bool flux_sampled_before_normal=false;
    double mean_normal=0,max_normal=0,mean_attraction=0,max_attraction=0,mean_rescue=0,max_rescue=0,mean_net=0,max_net=0;
    double mean_tangential=0,max_tangential=0,mean_alpha_movement=0,max_alpha_movement=0;
    size_t hidden_after_normal=0,hidden_after_attraction=0,hidden_after_rescue=0,ambiguous=0;
    bool angular_coverage_valid=false;
    size_t mesh_collapses=0,mesh_splits=0,remaining_bad_triangles=0;
    size_t mesh_length_splits=0,remaining_long_edges=0,mesh_short_edge_collapses=0;
    double density_target_spacing=0;
    IndependentDensityMeshReport density_mesh;
    independent_detail::NeighborPlaneReport neighbor_plane;
    IndependentActiveProbeReport active_probes;
    CompensationReport compensation;
    std::vector<SurfaceIndex> hidden_normal,hidden_attraction,hidden_final;
    std::vector<IndependentBasinMetrics> basins;
};
enum class IndependentDensitySampling { BeforeNormalStep, BeforeRepair, BeforeZeroRetarget };
struct IndependentRelaxationOptions {
    IndependentAlphaOptions alpha;
    IndependentMeshOptions mesh;
    std::optional<IndependentDensityRefinement> density_refinement;
    std::optional<double> mesh_spacing_on_first_zero;
    std::optional<IndependentNeighborPlaneOptions> neighbor_plane;
    // Fills the entire next-position buffer from one published geometry.
    std::function<IndependentActiveProbeReport(const IndependentBasins&,std::span<SurfacePoint>,
        std::span<SurfacePoint>)> active_probe_correction;
    bool active_probes_after_alpha_zero=false;
    bool track_active_probe_rollback=true;
    std::optional<double> rollback_refinement_spacing;
    bool check_final_star=false;
    bool measure_zero_alpha_normal_distribution=false;
    bool stop_on_convergence=true;
    bool repair_only_at_alpha_changes=true;
    bool measure_iteration_timing=false;
    bool normal_step_from_cached_field=true;
    IndependentDensitySampling density_sampling=IndependentDensitySampling::BeforeNormalStep;
    RelaxationOptions normal; // Scalar Newton options; quality/edge thresholds also feed remeshing.
    size_t max_iterations=400,max_evaluations=10000000,max_ray_tests=30000000,stagnation_iterations=12;
    double ray_tolerance=1e-9,movement_tolerance=1e-6;
    std::function<void(size_t,IndependentStage,const IndependentBasins&)> substep_observer;
    std::function<void(const IndependentBasins&)> before_zero_retarget_cleanup;
    std::function<void(const IndependentIterationReport&,const IndependentBasins&)> iteration_observer;
    // Evaluated only after a complete publication, remeshing and final metrics.
    std::function<bool(const IndependentIterationReport&,const IndependentBasins&)> stop_after_iteration;
    void validate() const {
        alpha.validate();normal.validate();mesh.validate();
        if(density_refinement)density_refinement->validate();
        if(mesh_spacing_on_first_zero&&(!mesh.enabled||!density_refinement||
           !std::isfinite(*mesh_spacing_on_first_zero)||!(*mesh_spacing_on_first_zero>0)||
           *mesh_spacing_on_first_zero>density_refinement->mesh_spacing))
            throw std::invalid_argument("QTAIM: invalid mesh spacing at alpha zero");
        if(neighbor_plane)neighbor_plane->validate();
        if(neighbor_plane&&active_probe_correction)
            throw std::invalid_argument("QTAIM: select one inter-basin correction");
        if(rollback_refinement_spacing&&(!active_probe_correction||!track_active_probe_rollback||!(*rollback_refinement_spacing>0)||
           !std::isfinite(*rollback_refinement_spacing)))
            throw std::invalid_argument("QTAIM: invalid rollback refinement spacing");
        if(!max_iterations||!max_evaluations||!max_ray_tests||!stagnation_iterations||!(ray_tolerance>0)||!std::isfinite(ray_tolerance)||
           !(movement_tolerance>0)||!std::isfinite(movement_tolerance))throw std::invalid_argument("QTAIM: invalid independent limits");
    }
};
struct IndependentRelaxationResult {
    RelaxationStatus status=RelaxationStatus::IterationLimit;
    size_t iterations=0,evaluations=0,ray_tests=0,publications=0;
    double alpha=.70,elapsed_seconds=0;
    size_t plane_builds=0,mesh_publications=0,mesh_collapses=0,mesh_splits=0;
    bool star_checked=false;
    IndependentStarReport initial_star,final_star;
    IndependentIterationReport last;
    bool converged()const noexcept{return status==RelaxationStatus::Converged;}
};

template<class Field> IndependentRelaxationResult relaxSurface(IndependentBasins& state,const Field& field,
    const IndependentRelaxationOptions& options={},voronoi::WorkerPool* pool=nullptr,
    IndependentAlpha* continued_alpha=nullptr) {
    using namespace independent_detail;using namespace relaxation_detail;
    options.validate();
    IndependentAlpha local_alpha(options.alpha);
    auto& alpha=continued_alpha?*continued_alpha:local_alpha;
    IndependentRelaxationResult result;result.alpha=alpha.value();
    using Clock=std::chrono::steady_clock;
    const auto started=Clock::now();
    struct PhaseTimer {
        double* seconds;
        Clock::time_point begin;
        explicit PhaseTimer(double* target):seconds(target),begin(target?Clock::now():Clock::time_point{}) {}
        ~PhaseTimer() {if(seconds)*seconds+=std::chrono::duration<double>(Clock::now()-begin).count();}
    };
    IndependentIterationTiming* timing=nullptr;
    auto measure=[&](double IndependentIterationTiming::*phase) {
        return PhaseTimer(timing?&(timing->*phase):nullptr);
    };
    auto finish=[&](RelaxationStatus status){
        if(options.check_final_star){result.final_star=checkIndependentStar(state,options.ray_tolerance,options.max_ray_tests,pool);result.star_checked=true;result.ray_tests=result.final_star.triangle_tests;
            if(result.final_star.limited)status=RelaxationStatus::ValidationLimit;
            else if(status==RelaxationStatus::Converged&&(result.final_star.hidden_count||result.final_star.ambiguous_count||!result.final_star.angular_coverage_valid))status=RelaxationStatus::NeedsRefinement;}
        result.status=status;result.alpha=alpha.value();result.elapsed_seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();return result;
    };
    size_t n=state.positions().size();if(!n)return finish(RelaxationStatus::InvalidGeometry);
    const IndependentTopology* top=&state.topology();
    std::vector<FieldCache> cache(n);std::vector<Proposal> proposals(n);std::vector<Plane> planes(n);
    std::vector<SurfacePoint> next(n),before(n),normal_moves(n),attraction(n),alpha_moves(n);
    const bool track_rollback=options.active_probe_correction&&options.track_active_probe_rollback;
    std::vector<ActiveProbeRollbackStreak> rollback_streaks(track_rollback?n:0);
    std::vector<double> normal_distances;
    std::vector<SurfacePoint> void_movement(options.rollback_refinement_spacing?n:0);
    const double minimum_normal=options.rollback_refinement_spacing.value_or(0)*.02;
    std::vector<VertexCorrectionState> correction(n);for(auto& c:correction)c.mode=CorrectionMode::MeshNormal;
    size_t stagnant=0;
    double density_target_spacing=options.density_refinement
        ?options.density_refinement->targetSpacing(options.alpha.initial,alpha.value()):0;
    auto refresh=[&](double IndependentIterationTiming::*phase,bool all_vertices=false){
        auto timer=measure(phase);
        const auto& positions=state.positions();
        const auto stale=[&](size_t i){return !cache[i].valid||!exact(cache[i].point,positions[i]);};
        size_t needed=n;
        if(!all_vertices) {
            needed=0;
            for(size_t i=0;i<n;++i)needed+=stale(i);
        }
        if(needed>options.max_evaluations-result.evaluations)return false;
        parallel(pool,n,[&](size_t i,Scratch&){
            if(all_vertices||stale(i))cache[i]={positions[i],field(positions[i]),true};
        },"qtaim.independent.field");
        result.evaluations+=needed;
        return true;
    };
    auto valid_field=[&](){return std::all_of(cache.begin(),cache.end(),[](const auto& c){return finite(c.value);});};
    auto publish=[&](size_t iteration,IndependentStage stage){auto timer=measure(&IndependentIterationTiming::publication);state.publish(next);++result.publications;if(options.substep_observer)options.substep_observer(iteration,stage,state);};
    auto compute_planes=[&](double IndependentIterationTiming::*phase){auto timer=measure(phase);++result.plane_builds;parallel(pool,n,[&](size_t i,Scratch& scratch){planes[i]=plane(*top,state.positions(),i,scratch);},"qtaim.independent.planes");
        return std::all_of(planes.begin(),planes.end(),[](auto p){return p.valid;});};
    auto measure_flux=[&](IndependentIterationReport& report){
        for(size_t i=0;i<n;++i) {
            const double flux=scaledFlux(cache[i].value.grad,planes[i].normal,options.normal);
            report.max_scaled_flux=std::max(report.max_scaled_flux,flux);
            auto& basin=report.basins[top->owners[i]];
            basin.max_scaled_flux=std::max(basin.max_scaled_flux,flux);
        }
    };
    const IndependentMeshEditor::MidpointDensity sample_midpoints=[&](std::span<const SurfacePoint> positions,std::span<double> density){
        if(positions.size()>options.max_evaluations-result.evaluations)return false;
        parallel(pool,positions.size(),[&](size_t i,Scratch&){
            density[i]=field(positions[i]).val;
        },"qtaim.independent.midpoint-density");
        result.evaluations+=positions.size();
        return true;
    };
    auto repair=[&](size_t iteration,double density_threshold=0,bool refine_rollback=false,double refinement_spacing=0){
        auto timer=measure(&IndependentIterationTiming::mesh_repair);
        const auto samples=density_threshold>0?std::span<const FieldCache>(cache):std::span<const FieldCache>{};
        const auto rollback=refine_rollback?std::span<const ActiveProbeRollbackStreak>(rollback_streaks):
            std::span<const ActiveProbeRollbackStreak>{};
        auto mesh_options=options.mesh;
        if(refinement_spacing>0)mesh_options.rounds=std::max(size_t{96},mesh_options.rounds);
        auto repaired=IndependentMeshEditor::repair(state,mesh_options,options.normal,samples,density_threshold,
            rollback,options.rollback_refinement_spacing.value_or(0),timing!=nullptr,refinement_spacing,
            refinement_spacing>0?&options.before_zero_retarget_cleanup:nullptr,
            density_threshold>0?&sample_midpoints:nullptr);
        top=&state.topology();
        if(timing){timing->mesh_scan=repaired.scan_seconds;timing->mesh_edit=repaired.edit_seconds;}
        result.mesh_collapses+=repaired.collapses;result.mesh_splits+=repaired.splits;result.mesh_publications+=repaired.publications;
        if(repaired.changed()){
            auto old_cache=std::move(cache);auto old_progress=std::move(correction);
            n=state.positions().size();top=&state.topology();cache.assign(n,{});correction.assign(n,{});
            for(size_t i=0;i<n;++i){correction[i].mode=CorrectionMode::MeshNormal;const auto old=repaired.new_to_old[i];
                if(old!=invalid_surface_index){cache[i]=old_cache[old];correction[i]=old_progress[old];}}
            if(track_rollback) {
                auto old_normal_moves=std::move(normal_moves);
                auto old_streaks=std::move(rollback_streaks);
                normal_moves.assign(n,SurfacePoint{});
                rollback_streaks.assign(n,ActiveProbeRollbackStreak{});
                for(size_t i=0;i<n;++i) {
                    const auto old=repaired.new_to_old[i];
                    if(old==invalid_surface_index)continue;
                    normal_moves[i]=old_normal_moves[old];
                    rollback_streaks[i]=old_streaks[old];
                }
            } else normal_moves.resize(n);
            if(options.rollback_refinement_spacing)void_movement.resize(n);
            proposals.resize(n);planes.resize(n);next.resize(n);before.resize(n);attraction.resize(n);alpha_moves.resize(n);
            if(options.substep_observer)options.substep_observer(iteration,IndependentStage::MeshRepair,state);
        }
        return repaired;
    };
    auto initial_repair=options.repair_only_at_alpha_changes?IndependentMeshResult{}:repair(0);
    if(!compute_planes(&IndependentIterationTiming::planes_after_repair))
        return finish(initial_repair.remaining_bad?RelaxationStatus::NeedsRefinement:RelaxationStatus::InvalidGeometry);
    for(size_t iteration=1;iteration<=options.max_iterations;++iteration){
        IndependentIterationReport report;report.iteration=iteration;report.alpha_used=alpha.value();const size_t eval_before=result.evaluations;
        if(options.measure_iteration_timing) timing=&report.timing.emplace();
        const auto iteration_begin=timing?Clock::now():Clock::time_point{};
        report.basins.resize(top->shells.size());
        for(size_t b=0;b<top->shells.size();++b)report.basins[b].atom=top->shells[b].atom;
        before=state.positions();
        if(options.active_probe_correction&&(!options.active_probes_after_alpha_zero||alpha.value()==0)) {
            report.active_probes=options.active_probe_correction(state,next,void_movement);
            for(size_t i=0;i<n;++i) {
                const auto displacement=next[i]-before[i];
                const double movement=displacement.r();
                if(!std::isfinite(movement))return finish(RelaxationStatus::InvalidGeometry);
                if(track_rollback)
                    rollback_streaks[i].observe(normal_moves[i],displacement,
                        void_movement.empty()?SurfacePoint{}:void_movement[i],minimum_normal*minimum_normal);
                report.active_probes.moved+=movement>0;
                report.active_probes.max_movement=std::max(report.active_probes.max_movement,movement);
            }
            if(report.active_probes.moved) {
                publish(iteration,IndependentStage::ActiveProbes);
                if(!compute_planes(&IndependentIterationTiming::planes_after_probes)){result.last=report;return finish(RelaxationStatus::NeedsRefinement);}
            }
        }
        if(!refresh(&IndependentIterationTiming::field_before_normal,options.normal_step_from_cached_field))
            return finish(RelaxationStatus::EvaluationLimit);
        if(!valid_field())return finish(RelaxationStatus::InvalidField);
        if(options.normal_step_from_cached_field) {
            report.flux_sampled_before_normal=true;
            measure_flux(report);
        }
        bool limited=false;
        {
            auto timer=measure(&IndependentIterationTiming::normal);
            if(options.normal_step_from_cached_field) {
                parallel(pool,n,[&](size_t i,Scratch&){
                    const auto position=state.positions()[i];
                    next[i]=position+cachedNormalStep(cache[i].value,planes[i].normal,top->target_spacing[i],planes[i].shortest,options.normal);
                    normal_moves[i]=next[i]-position;
                },"qtaim.independent.normal");
            } else {
                const size_t remaining=options.max_evaluations-result.evaluations;
                parallel(pool,n,[&](size_t i,Scratch& scratch){
                    Proposal p;p.candidate=cache[i];p.trust=correction[i].trust;p.damping=correction[i].damping;
                    const auto allowance=std::min(options.normal.max_point_evaluations,remaining/n+(i<remaining%n));
                    proposals[i]=proposeFixedNormal(field,cache[i],planes[i].normal,top->target_spacing[i],options.normal.maximum_displacement_fraction*planes[i].shortest,options.normal,allowance,scratch,p);
                    next[i]=proposals[i].candidate.point;
                },"qtaim.independent.normal");
                for(size_t i=0;i<n;++i) {
                    const auto& p=proposals[i];result.evaluations+=p.evaluations;report.rejections+=p.rejections;limited|=p.limited;
                    normal_moves[i]=next[i]-state.positions()[i];correction[i].trust=p.trust;correction[i].damping=p.damping;cache[i]=p.candidate;
                }
            }
        }
        // Accepted normal movement is always published. Geometry never rolls it back.
        publish(iteration,IndependentStage::Normal);
        // The normal publication changes the neighbours' plane. Redistribute
        // against this new frozen snapshot, not the plane of the Newton step.
        if(!compute_planes(&IndependentIterationTiming::planes_after_normal))return finish(RelaxationStatus::NeedsRefinement);
        {
            auto timer=measure(&IndependentIterationTiming::attraction);
            parallel(pool,n,[&](size_t i,Scratch&){
                const auto move=centroidMovement(neighborMean(*top,state.positions(),i)-state.positions()[i],planes[i].normal,alpha.value());
                alpha_moves[i]=move.normal;attraction[i]=move.total();next[i]=state.positions()[i]+attraction[i];
            },"qtaim.independent.attraction");
        }
        publish(iteration,IndependentStage::Attraction);
        report.compensation=alpha.update(alpha_moves,normal_moves);report.alpha_next=alpha.value();
        if(options.neighbor_plane) {
            if(!compute_planes(&IndependentIterationTiming::planes_after_attraction)){result.last=report;return finish(RelaxationStatus::NeedsRefinement);}
            report.neighbor_plane=pullTowardNeighborPlanes(*top,state.positions(),planes,*options.neighbor_plane,next);
            if(report.neighbor_plane.moved)publish(iteration,IndependentStage::NeighborPlane);
        }
        std::vector<double> numerator(top->shells.size()),denominator(top->shells.size());
        for(size_t i=0;i<n;++i){const double dn=normal_moves[i].r(),da=attraction[i].r(),net=(state.positions()[i]-before[i]).r();
            const double tangent=(attraction[i]-alpha_moves[i]).r(),controlled=alpha_moves[i].r();
            report.mean_normal+=dn;report.max_normal=std::max(report.max_normal,dn);report.mean_attraction+=da;report.max_attraction=std::max(report.max_attraction,da);report.mean_net+=net;report.max_net=std::max(report.max_net,net);
            report.mean_tangential+=tangent;report.max_tangential=std::max(report.max_tangential,tangent);report.mean_alpha_movement+=controlled;report.max_alpha_movement=std::max(report.max_alpha_movement,controlled);
            auto b=top->owners[i];auto& m=report.basins[b];++m.points;m.mean_normal+=dn;m.mean_attraction+=da;m.mean_tangential+=tangent;m.mean_alpha_movement+=controlled;
            ++m.compensation_points;numerator[b]+=(alpha_moves[i]+normal_moves[i]).r();denominator[b]+=controlled+dn;
        }
        for(size_t b=0;b<report.basins.size();++b){auto& m=report.basins[b];m.mean_normal/=m.points;m.mean_attraction/=m.points;m.mean_tangential/=m.points;m.mean_alpha_movement/=m.points;if(denominator[b]>0)m.compensation=std::clamp(1-numerator[b]/denominator[b],0.,1.);}
        if(options.measure_zero_alpha_normal_distribution&&report.alpha_used==0) {
            normal_distances.resize(n);
            double squared=0;
            for(size_t i=0;i<n;++i) {
                const double length_sq=normal_moves[i].rSq();
                normal_distances[i]=std::sqrt(length_sq);
                squared+=length_sq;
            }
            const auto middle=normal_distances.begin()+n/2;
            std::nth_element(normal_distances.begin(),middle,normal_distances.end());
            report.rms_normal=std::sqrt(squared/n);
            report.median_normal=n%2?*middle:(*middle+*std::max_element(normal_distances.begin(),middle))*.5;
        }
        report.mean_normal/=n;report.mean_attraction/=n;report.mean_net/=n;report.mean_tangential/=n;report.mean_alpha_movement/=n;
        // Rebuild at the full-iteration boundary for the residual and next normal step.
        const bool refine_rollback=options.rollback_refinement_spacing&&
            std::any_of(rollback_streaks.begin(),rollback_streaks.end(),[](const auto& s){return s.void_steps>3;});
        const bool repair_now=!options.repair_only_at_alpha_changes||report.compensation.changed||refine_rollback;
        const bool refine_density=repair_now&&options.mesh.enabled&&options.density_refinement&&
            (report.compensation.changed||report.alpha_next==0);
        const double refinement_spacing=report.alpha_used>0&&report.alpha_next==0
            ?options.mesh_spacing_on_first_zero.value_or(0):0;
        if(options.density_refinement&&report.compensation.changed)
            density_target_spacing=options.density_refinement->targetSpacing(options.alpha.initial,report.alpha_next);
        if(refinement_spacing>0)density_target_spacing=refinement_spacing;
        report.density_target_spacing=density_target_spacing;
        const bool fresh_density=options.density_sampling==IndependentDensitySampling::BeforeRepair||
            (refinement_spacing>0&&options.density_sampling==IndependentDensitySampling::BeforeZeroRetarget);
        if(refine_density&&(!options.normal_step_from_cached_field||fresh_density)) {
            if(!refresh(&IndependentIterationTiming::field_before_repair,fresh_density)){result.last=report;return finish(RelaxationStatus::EvaluationLimit);}
            if(!valid_field()){result.last=report;return finish(RelaxationStatus::InvalidField);}
        }
        const auto repaired=repair_now?repair(iteration,
            refine_density?options.density_refinement->threshold(report.density_target_spacing):0,refine_rollback,refinement_spacing)
            :IndependentMeshResult{};
        report.mesh_collapses=repaired.collapses;report.mesh_splits=repaired.splits;report.remaining_bad_triangles=repaired.remaining_bad;
        report.mesh_length_splits=repaired.length_splits;report.remaining_long_edges=repaired.remaining_long_edges;
        report.mesh_short_edge_collapses=repaired.short_edge_collapses;
        report.density_mesh=repaired.density;
        report.active_probes.rollback_splits=repaired.rollback_splits;
        report.active_probes.rollback_vertices=std::count_if(rollback_streaks.begin(),rollback_streaks.end(),
            [](const auto& streak){return streak.persistent();});
        result.iterations=iteration;result.alpha=alpha.value();
        if(repaired.field_limited||repaired.invalid_field){result.last=report;
            return finish(repaired.field_limited?RelaxationStatus::EvaluationLimit:RelaxationStatus::InvalidField);}
        if(!compute_planes(&IndependentIterationTiming::planes_after_repair)){result.last=report;return finish(RelaxationStatus::NeedsRefinement);}
        if(options.measure_zero_alpha_normal_distribution&&report.alpha_used==0&&!repaired.changed()) {
            double squared=0;
            for(size_t i=0;i<n;++i) {
                const double motion=dot(state.positions()[i]-before[i],planes[i].normal);
                squared+=motion*motion;
            }
            report.rms_net_normal=std::sqrt(squared/n);
        }
        const bool small=std::max({report.max_normal,report.max_attraction,report.neighbor_plane.max_movement,
                                 report.active_probes.max_movement}) <= options.movement_tolerance;
        const bool convergence_candidate=options.stop_on_convergence && small &&
            !repaired.changed() && !repaired.remaining_bad;
        if(!options.normal_step_from_cached_field || convergence_candidate) {
            if(!refresh(&IndependentIterationTiming::field_after_repair)){result.last=report;return finish(RelaxationStatus::EvaluationLimit);}
            if(!valid_field()){result.last=report;return finish(RelaxationStatus::InvalidField);}
            report.max_scaled_flux=0.;
            for (auto& basin : report.basins) basin.max_scaled_flux=0.;
            measure_flux(report);
        }
        if(timing){timing->total=std::chrono::duration<double>(Clock::now()-iteration_begin).count();timing=nullptr;}
        report.evaluations=result.evaluations-eval_before;result.last=report;if(options.iteration_observer)options.iteration_observer(report,state);
        if(refinement_spacing>0&&(repaired.limited||repaired.remaining_long_edges||repaired.density.deferred))
            return finish(RelaxationStatus::NeedsRefinement);
        if(options.stop_after_iteration && options.stop_after_iteration(report,state))return finish(RelaxationStatus::Stopped);
        if(convergence_candidate && report.max_scaled_flux<=1 &&
           (repair_now||!IndependentMeshEditor::countBad(state,options.mesh,options.normal)))
            return finish(RelaxationStatus::Converged);
        if(repaired.limited)return finish(RelaxationStatus::NeedsRefinement);
        if(limited && result.evaluations==options.max_evaluations)return finish(RelaxationStatus::EvaluationLimit);
        if(report.max_net<=options.movement_tolerance && !report.compensation.changed && !repaired.changed())++stagnant;else stagnant=0;
        if(stagnant>=options.stagnation_iterations)return finish(RelaxationStatus::Stalled);
    }
    return finish(RelaxationStatus::IterationLimit);
}

} // namespace cpplib::qtaim
