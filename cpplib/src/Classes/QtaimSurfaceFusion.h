// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "QtaimIndependentBasins.h"

namespace cpplib::qtaim {

// Rank-two fusion deliberately does not create junctions. A shell use is a
// placement of a unique vertex, not a second independently movable vertex.
struct FusionMembership {
    SurfaceIndex basin; LatticeShift shift{};
    auto operator<=>(const FusionMembership&) const = default;
};
struct FusionFace { std::array<PeriodicVertexRef,3> vertices; };
struct FusionShell { StableAtomId atom; SurfacePoint nucleus; std::vector<FusionFace> faces; };
struct FusionContact { uint32_t left,right,shift_id; };
static_assert(sizeof(FusionContact)==12);
struct FusionShift { LatticeShift lattice; SurfacePoint cartesian; };
struct FusionHistory {
    SurfaceIndex left,right,result; SurfacePoint left_position,right_position;
    FusionMembership left_basin,right_basin; LatticeShift right_shift;
};
struct FusionVertex {
    SurfacePoint position; double spacing=.5; bool active=true;
    SurfaceIndex parent=invalid_surface_index; LatticeShift parent_shift{};
    std::vector<FusionMembership> memberships;
    // Frozen source adjacency used by the advancing front, never by remeshing.
    std::vector<PeriodicVertexRef> source_neighbors;
    VertexCorrectionState correction;
};
struct FusionTriangleUse { SurfaceIndex triangle,basin; Orientation orientation; LatticeShift shift; };
struct FusionMesh {
    std::vector<std::array<PeriodicVertexRef,3>> triangles;
    std::vector<FusionTriangleUse> uses;
};
class FusingBasins;
enum class FusionStage { AfterMerge, Normal, Tangent };
struct FusionOptions {
    double cutoff=1., alpha=0.;
    bool audit_topology=false;
    size_t max_iterations=50, candidate_refresh_every=4;
    size_t max_candidates=10000000,max_vertices=5000000,max_patch_vertices=128;
    RelaxationOptions normal;
    // Optional diagnostic publications; absent in the normal hot path.
    std::function<void(size_t,FusionStage,const FusingBasins&)> substep_observer;
    void validate() const {
        normal.validate();
        if(!(cutoff>0)||!std::isfinite(cutoff)||alpha!=0||!max_iterations||!candidate_refresh_every||
           !max_candidates||!max_vertices||max_patch_vertices<4)
            throw std::invalid_argument("QTAIM: invalid rank-two fusion options (alpha must be zero)");
    }
};
struct FusionIteration {
    size_t iteration=0,candidates=0,seeds=0,merges=0,promotions=0,splits=0;
    size_t front=0,shared_points=0,unshared_points=0,shared_triangles=0,patches=0,deferred_patches=0;
    size_t evaluations=0,publications=0; double maximum_movement=0,seconds=0;
    bool refreshed=false, any_surface_merge=false;
};
enum class FusionStatus { Completed, IterationLimit, CandidateLimit, VertexLimit, InvalidField, InvalidGeometry };
struct FusionResult {
    FusionStatus status=FusionStatus::IterationLimit;
    std::vector<FusionIteration> iterations;
    size_t evaluations=0; double elapsed_seconds=0;
};

namespace fusion_detail {
using relaxation_detail::dot; using relaxation_detail::cross;
inline LatticeShift add(LatticeShift a,LatticeShift b) {return subtractShift(a,subtractShift({},b));}
inline SurfacePoint translation(const geometry::Cell<double>& cell,LatticeShift s) {return mesh_detail::translation(cell,s);}
inline double square(const SurfacePoint& p) {return dot(p,p);}
inline InterfaceKey interface(const FusionMembership& a,const FusionMembership& b,LatticeShift b_shift,
    const std::vector<FusionShell>& shells) {
    return canonicalInterface(shells[a.basin].atom,shells[b.basin].atom,add(b_shift,subtractShift(a.shift,b.shift))).key;
}
inline auto edge(PeriodicVertexRef a,PeriodicVertexRef b) {
    // Edges are in one shell's coordinate frame; do not erase placement.
    if(b<a)std::swap(a,b);return std::pair{a,b};
}
}

class FusingBasins {
public:
    geometry::Cell<double> cell;
    std::vector<FusionVertex> vertices;
    std::vector<FusionShell> shells;
    std::vector<FusionHistory> history;
    std::vector<InterfaceKey> seeded_interfaces;
    uint64_t generation=1;

    explicit FusingBasins(const IndependentBasins& source,const geometry::Cell<double>& cell_):cell(cell_) {
        const auto& top=source.topology();vertices.resize(source.positions().size());
        for(size_t i=0;i<vertices.size();++i){auto& v=vertices[i];v.position=source.positions()[i];v.spacing=top.target_spacing[i];
            v.correction.mode=CorrectionMode::MeshNormal;
            for(size_t j=top.neighbor_offsets[i];j<top.neighbor_offsets[i+1];++j)v.source_neighbors.push_back({top.neighbors[j],{}});}
        for(const auto& shell:top.shells){FusionShell out{shell.atom,shell.nucleus,{}};
            for(size_t t=shell.first_triangle;t<shell.end_triangle;++t){FusionFace f;
                for(size_t k=0;k<3;++k)f.vertices[k]={top.triangles[t].vertices[k],{}};out.faces.push_back(f);}shells.push_back(std::move(out));}
        rebuildMemberships();
    }
    PeriodicVertexRef resolve(PeriodicVertexRef r)const {
        size_t depth=0;
        while(!vertices.at(r.vertex).active){const auto& v=vertices[r.vertex];
            if(v.parent==invalid_surface_index||++depth>vertices.size())throw std::logic_error("QTAIM: invalid fusion ancestry");
            r.shift=fusion_detail::add(r.shift,v.parent_shift);r.vertex=v.parent;}
        return r;
    }
    SurfacePoint position(PeriodicVertexRef r)const {r=resolve(r);return vertices[r.vertex].position+fusion_detail::translation(cell,r.shift);}
    void rebuildMemberships() {
        for(auto& v:vertices)v.memberships.clear();
        for(size_t b=0;b<shells.size();++b)for(auto& f:shells[b].faces)for(auto& r:f.vertices){r=resolve(r);vertices[r.vertex].memberships.push_back({independent_detail::index(b),r.shift});}
        for(auto& v:vertices){auto& m=v.memberships;std::sort(m.begin(),m.end());m.erase(std::unique(m.begin(),m.end()),m.end());}
    }
    InterfaceKey key(SurfaceIndex i)const {
        const auto& m=vertices[i].memberships;if(m.size()!=2)throw std::logic_error("QTAIM: point is not a pair interface");
        return fusion_detail::interface(m[0],m[1],{},shells);
    }
    std::vector<PeriodicVertexRef> neighbors(SurfaceIndex i,FusionMembership membership) const {
        std::vector<PeriodicVertexRef> out;
        for(const auto& f:shells[membership.basin].faces)for(size_t k=0;k<3;++k)
            if(f.vertices[k]==PeriodicVertexRef{i,membership.shift})for(size_t j=0;j<3;++j)if(k!=j){auto r=f.vertices[j];r.shift=subtractShift(r.shift,membership.shift);out.push_back(r);}
        std::sort(out.begin(),out.end());out.erase(std::unique(out.begin(),out.end()),out.end());return out;
    }
    // Publication view: canonical triangle geometry is stored once, shell uses
    // retain winding and placement. Unmatched faces remain explicitly one-sided.
    FusionMesh mesh()const {
        struct Entry {std::array<PeriodicVertexRef,3> triangle;FusionTriangleUse use;};std::vector<Entry> entries;
        for(size_t b=0;b<shells.size();++b)for(const auto& f:shells[b].faces){auto v=f.vertices;
            const auto k=std::min_element(v.begin(),v.end())-v.begin();std::rotate(v.begin(),v.begin()+k,v.end());
            const auto shift=v[0].shift;for(auto& r:v)r.shift=subtractShift(r.shift,shift);
            auto orientation=Orientation::Forward;if(v[2]<v[1]){std::swap(v[1],v[2]);orientation=Orientation::Reverse;}
            entries.push_back({v,{0,independent_detail::index(b),orientation,shift}});}
        std::sort(entries.begin(),entries.end(),[](const auto& a,const auto& b){return a.triangle<b.triangle;});FusionMesh out;
        for(auto e:entries){if(out.triangles.empty()||out.triangles.back()!=e.triangle)out.triangles.push_back(e.triangle);
            e.use.triangle=independent_detail::index(out.triangles.size()-1);out.uses.push_back(e.use);}return out;
    }
    std::vector<size_t> componentCounts()const {
        std::vector<size_t> result;
        for(const auto& shell:shells){std::vector<PeriodicVertexRef> refs;for(const auto& f:shell.faces)for(auto r:f.vertices)refs.push_back(r);
            std::sort(refs.begin(),refs.end());refs.erase(std::unique(refs.begin(),refs.end()),refs.end());
            std::vector<size_t> parent(refs.size());std::iota(parent.begin(),parent.end(),0);
            auto root=[&](size_t i){while(i!=parent[i]){parent[i]=parent[parent[i]];i=parent[i];}return i;};
            for(const auto& f:shell.faces){const auto a=size_t(std::lower_bound(refs.begin(),refs.end(),f.vertices[0])-refs.begin());
                for(size_t k=1;k<3;++k){const auto b=size_t(std::lower_bound(refs.begin(),refs.end(),f.vertices[k])-refs.begin());parent[root(b)]=root(a);}}
            size_t count=0;for(size_t i=0;i<parent.size();++i)count+=root(i)==i;result.push_back(count);
        }return result;
    }
    bool closed(std::string* reason=nullptr)const {
        // Audit only. Mutations below use disk replacement and coherent edge splits.
        for(const auto& shell:shells){struct E {PeriodicVertexRef a,b;int sign;};std::vector<E> edges;
            struct Corner {PeriodicVertexRef center,from,to;auto operator<=>(const Corner&)const=default;};std::vector<Corner> corners;
            std::vector<std::array<PeriodicVertexRef,3>> triangles;
            for(const auto& f:shell.faces){auto sorted=f.vertices;std::sort(sorted.begin(),sorted.end());
                if(sorted[0]==sorted[1]||sorted[1]==sorted[2]){if(reason)*reason="degenerate basin="+std::to_string(shell.atom);return false;}triangles.push_back(sorted);
                for(size_t k=0;k<3;++k){corners.push_back({f.vertices[k],f.vertices[(k+1)%3],f.vertices[(k+2)%3]});auto a=f.vertices[k],b=f.vertices[(k+1)%3];const int sign=a<b?1:-1;if(b<a)std::swap(a,b);edges.push_back({a,b,sign});}}
            std::sort(triangles.begin(),triangles.end());if(std::adjacent_find(triangles.begin(),triangles.end())!=triangles.end()){if(reason)*reason="duplicate basin="+std::to_string(shell.atom);return false;}
            std::sort(edges.begin(),edges.end(),[](auto a,auto b){return std::tie(a.a,a.b)<std::tie(b.a,b.b);});
            for(size_t i=0;i<edges.size();){size_t j=i+1;while(j<edges.size()&&edges[i].a==edges[j].a&&edges[i].b==edges[j].b)++j;
                if(j-i!=2||edges[i].sign+edges[i+1].sign!=0){if(reason)*reason="edge basin="+std::to_string(shell.atom)+" uses="+std::to_string(j-i)+" vertices="+std::to_string(edges[i].a.vertex)+","+std::to_string(edges[i].b.vertex);return false;}i=j;}
            std::sort(corners.begin(),corners.end());
            for(size_t i=0;i<corners.size();){size_t j=i+1;while(j<corners.size()&&corners[j].center==corners[i].center)++j;
                auto current=corners[i].from;const auto start=current;
                for(size_t k=i;k<j;++k){const auto found=std::lower_bound(corners.begin()+i,corners.begin()+j,current,[](const auto& c,auto v){return c.from<v;});
                    if(found==corners.begin()+j||found->from!=current||(k>i&&current==start))return false;current=found->to;}
                if(current!=start)return false;i=j;}
        }
        const auto components=componentCounts();for(size_t i=0;i<components.size();++i)if(components[i]!=1){if(reason)*reason="disconnected basin="+std::to_string(shells[i].atom);return false;}
        return true;
    }
};

namespace fusion_detail {
inline std::pair<std::array<PeriodicVertexRef,3>,Orientation> canonicalTriangle(std::array<PeriodicVertexRef,3> v) {
    const auto k=std::min_element(v.begin(),v.end())-v.begin();std::rotate(v.begin(),v.begin()+k,v.end());
    const auto shift=v[0].shift;for(auto& r:v)r.shift=subtractShift(r.shift,shift);
    auto orientation=Orientation::Forward;if(v[2]<v[1]){std::swap(v[1],v[2]);orientation=Orientation::Reverse;}return {v,orientation};
}
inline bool consistentAt(const FusingBasins& s,SurfaceIndex vertex,SurfaceIndex extra=invalid_surface_index) {
    std::vector<SurfaceIndex> basins;for(auto m:s.vertices[vertex].memberships)basins.push_back(m.basin);if(extra!=invalid_surface_index)basins.push_back(extra);
    std::sort(basins.begin(),basins.end());basins.erase(std::unique(basins.begin(),basins.end()),basins.end());
    std::vector<std::pair<std::array<PeriodicVertexRef,3>,Orientation>> triangles;
    for(auto b:basins)for(const auto& f:s.shells[b].faces){auto v=f.vertices;bool incident=false;for(auto& r:v){r=s.resolve(r);incident|=r.vertex==vertex;}
        if(incident){if(v[0]==v[1]||v[1]==v[2]||v[2]==v[0])return false;triangles.push_back(canonicalTriangle(v));}}
    std::sort(triangles.begin(),triangles.end());for(size_t i=0;i<triangles.size();){size_t j=i+1;while(j<triangles.size()&&triangles[i].first==triangles[j].first)++j;
        if(j-i>2||(j-i==2&&triangles[i].second==triangles[i+1].second))return false;i=j;}return true;
}
struct Candidates {
    std::vector<FusionContact> contacts;std::vector<FusionShift> shifts;
    std::vector<SurfacePoint> built_positions;size_t built_vertices=0;
    bool build(const FusingBasins& state,const FusionOptions& options) {
        struct Raw {SurfaceIndex a,b;LatticeShift shift;};std::vector<Raw> raw;
        std::vector<SurfacePoint> fractional;std::vector<SurfaceIndex> ids;std::vector<LatticeShift> wraps;
        for(size_t i=0;i<state.vertices.size();++i)if(state.vertices[i].active){auto p=state.cell.cartToFrac()*state.vertices[i].position;LatticeShift w;
            for(size_t k=0;k<3;++k){const double x=std::floor(p[k]);if(x<INT32_MIN||x>INT32_MAX)throw std::overflow_error("QTAIM: fusion wrap overflow");w[k]=int32_t(x);p[k]-=x;}
            fractional.push_back(p);ids.push_back(independent_detail::index(i));wraps.push_back(w);}
        // Cover the radial cutoff in skew cells too; SG itself uses fractional buckets.
        double scale=1;for(size_t k=0;k<3;++k){double row=0;for(size_t j=0;j<3;++j)row+=std::pow(state.cell.cartToFrac().El(k,j),2);scale=std::max(scale,state.cell.lat_dir(k)*std::sqrt(row));}
        geometry::SG<double> grid(state.cell,true,options.cutoff*scale);grid.updateOnlyPoints(fractional);bool limited=false;
        grid.for_each_candidate_pair([&](const auto& c){if(limited)return;const auto small=c.shiftcode.get_shift();LatticeShift s;
            for(size_t k=0;k<3;++k)s[k]=int32_t(small[k]);s=add(s,subtractShift(wraps[c.first],wraps[c.second]));
            const auto a=ids[c.first],b=ids[c.second];if(a==b)return;
            if(square(state.vertices[b].position+translation(state.cell,s)-state.vertices[a].position)>options.cutoff*options.cutoff)return;
            if(raw.size()==options.max_candidates){limited=true;return;}raw.push_back({a,b,s});});
        if(limited)return false;
        std::vector<LatticeShift> codes;for(auto r:raw)codes.push_back(r.shift);std::sort(codes.begin(),codes.end());codes.erase(std::unique(codes.begin(),codes.end()),codes.end());
        shifts.clear();for(auto s:codes)shifts.push_back({s,translation(state.cell,s)});contacts.clear();contacts.reserve(raw.size());
        for(auto r:raw)contacts.push_back({r.a,r.b,uint32_t(std::lower_bound(codes.begin(),codes.end(),r.shift)-codes.begin())});
        built_vertices=state.vertices.size();built_positions.resize(built_vertices);for(size_t i=0;i<built_vertices;++i)built_positions[i]=state.vertices[i].position;return true;
    }
    bool moved(const FusingBasins& s,double cutoff)const {
        if(built_vertices!=s.vertices.size())return true;
        for(size_t i=0;i<built_vertices;++i)if(s.vertices[i].active&&square(s.vertices[i].position-built_positions[i])>cutoff*cutoff/64)return true;
        return false;
    }
};
struct Pair {SurfaceIndex a,b;LatticeShift shift;InterfaceKey key;double distance2;};
struct Selection {std::vector<Pair> pairs,refinement;std::vector<InterfaceKey> nearest;std::vector<double> distances;};
inline Selection select(const FusingBasins& state,const Candidates& candidates,const FusionOptions& options) {
    Selection result;result.nearest.resize(state.vertices.size());result.distances.assign(state.vertices.size(),INFINITY);
    std::vector<Pair> available;
    auto consider=[&](PeriodicVertexRef a,PeriodicVertexRef b,double d){const auto& va=state.vertices[a.vertex];if(va.memberships.size()!=1)return;
        const auto own=va.memberships[0];for(auto foreign:state.vertices[b.vertex].memberships){const auto rel=subtractShift(b.shift,a.shift);
            if(own.basin==foreign.basin&&add(rel,subtractShift(own.shift,foreign.shift))==LatticeShift{})continue;
            const auto k=interface(own,foreign,rel,state.shells);const double tolerance=1e-12*std::max(1.,d);
            if(d<result.distances[a.vertex]-tolerance||(std::abs(d-result.distances[a.vertex])<=tolerance&&k<result.nearest[a.vertex])){
                result.distances[a.vertex]=d;result.nearest[a.vertex]=k;}}};
    for(auto c:candidates.contacts){const auto a=state.resolve({c.left,{}}),b=state.resolve({c.right,candidates.shifts[c.shift_id].lattice});
        if(a.vertex==b.vertex)continue;const auto delta=state.position(b)-state.position(a);const double d=square(delta);
        if(d>options.cutoff*options.cutoff)continue;consider(a,b,d);consider(b,a,d);
        const auto& ma=state.vertices[a.vertex].memberships;const auto& mb=state.vertices[b.vertex].memberships;
        if(ma.size()!=1||mb.size()!=1)continue;const auto shift=subtractShift(b.shift,a.shift);
        if(ma[0].basin==mb[0].basin&&add(shift,subtractShift(ma[0].shift,mb[0].shift))==LatticeShift{})continue;
        available.push_back({a.vertex,b.vertex,shift,interface(ma[0],mb[0],shift,state.shells),d});}
    for(auto p:available)if(result.nearest[p.a]==p.key&&result.nearest[p.b]==p.key){
        if(p.distance2<=options.cutoff*options.cutoff/4)result.pairs.push_back(p);else result.refinement.push_back(p);}
    std::sort(result.pairs.begin(),result.pairs.end(),[](const auto& a,const auto& b){return std::tie(a.distance2,a.a,a.b,a.shift)<std::tie(b.distance2,b.a,b.b,b.shift);});
    result.pairs.erase(std::unique(result.pairs.begin(),result.pairs.end(),[](auto a,auto b){return a.a==b.a&&a.b==b.b&&a.shift==b.shift;}),result.pairs.end());return result;
}

inline bool touches(const FusingBasins& s,SurfaceIndex i,const InterfaceKey& key) {
    for(auto r:s.vertices[i].source_neighbors){r=s.resolve(r);if(s.vertices[r.vertex].memberships.size()==2&&s.key(r.vertex)==key)return true;}return false;
}
inline SurfaceIndex weld(FusingBasins& s,const Pair& p) {
    const auto left=s.vertices[p.a],right=s.vertices[p.b];FusionVertex v;
    v.position=(left.position+right.position+translation(s.cell,p.shift))*.5;v.spacing=std::min(left.spacing,right.spacing);v.correction.mode=CorrectionMode::MeshNormal;
    v.source_neighbors=left.source_neighbors;
    v.memberships=left.memberships;for(auto m:right.memberships){m.shift=subtractShift(m.shift,p.shift);v.memberships.push_back(m);}
    for(auto r:right.source_neighbors){r.shift=add(r.shift,p.shift);v.source_neighbors.push_back(r);}
    const auto id=independent_detail::index(s.vertices.size());s.vertices.push_back(std::move(v));
    s.history.push_back({p.a,p.b,id,left.position,right.position,left.memberships[0],right.memberships[0],p.shift});
    s.vertices[p.a].active=false;s.vertices[p.a].parent=id;s.vertices[p.a].parent_shift={};
    s.vertices[p.b].active=false;s.vertices[p.b].parent=id;s.vertices[p.b].parent_shift=subtractShift({},p.shift);
    if(!consistentAt(s,id)){
        // Unpublished topology draft only; no accepted optimization coordinate is restored.
        s.vertices[p.a].active=true;s.vertices[p.a].parent=invalid_surface_index;s.vertices[p.a].parent_shift={};
        s.vertices[p.b].active=true;s.vertices[p.b].parent=invalid_surface_index;s.vertices[p.b].parent_shift={};
        s.vertices.pop_back();s.history.pop_back();return invalid_surface_index;}
    ++s.generation;return id;
}

// Barycentric projection onto a triangle. Only interior/edge insertion is legal;
// no arbitrary nearest-centroid bridge is introduced across folded sheets.
struct Projection {double distance2=INFINITY;std::array<double,3> bary{};size_t triangle=0;};
inline Projection project(const FusingBasins& s,SurfacePoint p,const FusionShell& shell) {
    Projection result;
    for(size_t i=0;i<shell.faces.size();++i){const auto& f=shell.faces[i];const auto a=s.position(f.vertices[0]),u=s.position(f.vertices[1])-a,v=s.position(f.vertices[2])-a,w=p-a;
        const double uu=dot(u,u),uv=dot(u,v),vv=dot(v,v),wu=dot(w,u),wv=dot(w,v),den=uu*vv-uv*uv;
        if(den<=1e-24)continue;const double b=(wu*vv-wv*uv)/den,c=(wv*uu-wu*uv)/den,a0=1-b-c;
        if(std::min({a0,b,c})<-1e-9)continue;const double d=square(w-u*b-v*c);
        if(d<result.distance2)result={d,{a0,b,c},i};}return result;
}
inline bool insert(FusingBasins& s,SurfaceIndex vertex,FusionMembership target,double cutoff) {
    auto& shell=s.shells[target.basin];const PeriodicVertexRef r{vertex,target.shift};const auto p=s.position(r);const auto hit=project(s,p,shell);
    if(hit.distance2>cutoff*cutoff/4)return false;const auto old=shell.faces[hit.triangle];
    size_t zeros=0,opposite=0;for(size_t k=0;k<3;++k)if(hit.bary[k]<=1e-8){++zeros;opposite=k;}
    if(zeros>1)return false; // A distinct coincident vertex must be handled by pairing, not a zero-area fan.
    const auto original_size=shell.faces.size();std::vector<std::pair<size_t,FusionFace>> backup;
    if(zeros==1){const auto a=old.vertices[(opposite+1)%3],b=old.vertices[(opposite+2)%3];std::vector<size_t> incident;
        for(size_t i=0;i<shell.faces.size();++i){const auto& v=shell.faces[i].vertices;if(std::find(v.begin(),v.end(),a)!=v.end()&&std::find(v.begin(),v.end(),b)!=v.end())incident.push_back(i);}
        if(incident.size()!=2)return false;
        for(auto tid:incident){const auto f=shell.faces[tid];backup.push_back({tid,f});for(size_t k=0;k<3;++k)if(edge(f.vertices[k],f.vertices[(k+1)%3])==edge(a,b)){
            shell.faces[tid]={{{f.vertices[k],r,f.vertices[(k+2)%3]}}};shell.faces.push_back({{{r,f.vertices[(k+1)%3],f.vertices[(k+2)%3]}}});break;}}
    }else{
        backup.push_back({hit.triangle,old});
        shell.faces[hit.triangle]={{{old.vertices[0],old.vertices[1],r}}};
        shell.faces.push_back({{{old.vertices[1],old.vertices[2],r}}});shell.faces.push_back({{{old.vertices[2],old.vertices[0],r}}});}
    if(!consistentAt(s,vertex,target.basin)){shell.faces.resize(original_size);for(auto [i,f]:backup)shell.faces[i]=f;return false;}
    ++s.generation;return true;
}

// Full local disk retriangulation. Preserve its boundary, discard all internal
// diagonals, then accept visible diagonals in increasing Cartesian length.
// Non-injective projections and oversized cavities are deferred explicitly.
inline bool triangulate(FusingBasins& s,SurfaceIndex basin,const std::vector<size_t>& ids,size_t max_vertices) {
    if(ids.size()<2)return true;auto& shell=s.shells[basin];std::vector<PeriodicVertexRef> refs;
    using E=std::pair<size_t,size_t>;std::vector<E> old_edges;SurfacePoint normal,origin;
    for(auto i:ids)for(auto r:shell.faces[i].vertices)refs.push_back(r);
    std::sort(refs.begin(),refs.end());refs.erase(std::unique(refs.begin(),refs.end()),refs.end());if(refs.size()>max_vertices)return false;
    auto local=[&](auto r){return size_t(std::lower_bound(refs.begin(),refs.end(),r)-refs.begin());};
    std::vector<std::array<size_t,3>> old_triangles;
    for(auto i:ids){const auto& v=shell.faces[i].vertices;const auto a=s.position(v[0]),b=s.position(v[1]),c=s.position(v[2]);normal+=cross(b-a,c-a);
        std::array<size_t,3> t;for(size_t k=0;k<3;++k)t[k]=local(v[k]);old_triangles.push_back(t);
        for(size_t k=0;k<3;++k)old_edges.push_back(std::minmax(t[k],t[(k+1)%3]));}
    if(normal.r()<1e-15)return false;normal=normal/normal.r();SurfacePoint axis=std::abs(normal[0])<.8?SurfacePoint{1,0,0}:SurfacePoint{0,1,0};
    auto ex=cross(normal,axis);ex=ex/ex.r();const auto ey=cross(normal,ex);origin=s.position(refs.front());
    using P=std::array<double,2>;std::vector<P> xy;for(auto r:refs){const auto d=s.position(r)-origin;xy.push_back({dot(d,ex),dot(d,ey)});}
    auto turn=[&](size_t a,size_t b,size_t c){return regular_grid::turn(xy[a],xy[b],xy[c]);};
    for(auto t:old_triangles)if(turn(t[0],t[1],t[2])<=1e-14)return false;
    std::sort(old_edges.begin(),old_edges.end());std::vector<E> edges;
    for(size_t i=0;i<old_edges.size();){size_t j=i+1;while(j<old_edges.size()&&old_edges[j]==old_edges[i])++j;
        if(j-i==1)edges.push_back(old_edges[i]);else if(j-i!=2)return false;i=j;}
    auto on=[&](size_t v,size_t a,size_t b){if(std::abs(turn(a,b,v))>1e-12)return false;const auto x=xy[v],u=xy[a],w=xy[b];return (x[0]-u[0])*(x[0]-w[0])+(x[1]-u[1])*(x[1]-w[1])<=1e-14;};
    auto cross_edges=[&](E a,E b){if(a.first==b.first||a.first==b.second||a.second==b.first||a.second==b.second)return false;
        const auto x=turn(a.first,a.second,b.first),y=turn(a.first,a.second,b.second),u=turn(b.first,b.second,a.first),v=turn(b.first,b.second,a.second);
        return (x*y<0&&u*v<0)||on(b.first,a.first,a.second)||on(b.second,a.first,a.second)||on(a.first,b.first,b.second)||on(a.second,b.first,b.second);};
    for(size_t i=0;i<edges.size();++i)for(size_t j=0;j<i;++j)if(cross_edges(edges[i],edges[j]))return false;
    struct Diagonal {E edge;double length;};std::vector<Diagonal> diagonals;
    for(size_t a=0;a<refs.size();++a)for(size_t b=a+1;b<refs.size();++b){E e{a,b};if(std::binary_search(edges.begin(),edges.end(),e))continue;bool valid=true;
        for(size_t v=0;v<refs.size()&&valid;++v)if(v!=a&&v!=b&&on(v,a,b))valid=false;if(!valid)continue;
        const P mid{(xy[a][0]+xy[b][0])*.5,(xy[a][1]+xy[b][1])*.5};bool inside=false;
        for(auto t:old_triangles)if(regular_grid::turn(xy[t[0]],xy[t[1]],mid)>=-1e-12&&regular_grid::turn(xy[t[1]],xy[t[2]],mid)>=-1e-12&&regular_grid::turn(xy[t[2]],xy[t[0]],mid)>=-1e-12){inside=true;break;}
        if(inside)diagonals.push_back({e,square(s.position(refs[a])-s.position(refs[b]))});}
    std::sort(diagonals.begin(),diagonals.end(),[](auto a,auto b){return std::tie(a.length,a.edge)<std::tie(b.length,b.edge);});
    for(auto d:diagonals){bool valid=true;for(auto e:edges)if(cross_edges(e,d.edge)){valid=false;break;}if(valid)edges.push_back(d.edge);}
    // Walk planar halfedges; only triangular bounded faces are publishable.
    std::vector<std::vector<size_t>> neighbors(refs.size());for(auto [a,b]:edges){neighbors[a].push_back(b);neighbors[b].push_back(a);}
    for(size_t a=0;a<refs.size();++a)std::sort(neighbors[a].begin(),neighbors[a].end(),[&](auto b,auto c){
        return std::atan2(xy[b][1]-xy[a][1],xy[b][0]-xy[a][0])<std::atan2(xy[c][1]-xy[a][1],xy[c][0]-xy[a][0]);});
    std::vector<std::array<size_t,3>> triangles;
    for(auto [a,b]:edges)for(size_t reverse=0;reverse<2;++reverse){auto x=reverse?b:a,y=reverse?a:b;const auto& ring=neighbors[y];
        auto found=std::find(ring.begin(),ring.end(),x);if(found==ring.end())return false;auto k=size_t(found-ring.begin());auto z=ring[k?k-1:ring.size()-1];
        if(turn(x,y,z)<=1e-14)continue;const auto& next=neighbors[z];auto f=std::find(next.begin(),next.end(),y);auto n=size_t(f-next.begin());
        if(next[n?n-1:next.size()-1]!=x)continue;if(x<y&&x<z)triangles.push_back({x,y,z});}
    if(triangles.size()!=old_triangles.size())return false;
    // Exact oriented boundary equality is the local closure contract.
    auto boundary=[](const auto& tris){std::vector<std::pair<size_t,size_t>> e;
        for(auto t:tris)for(size_t k=0;k<3;++k)e.emplace_back(t[k],t[(k+1)%3]);std::sort(e.begin(),e.end());std::vector<std::pair<size_t,size_t>> b;
        for(auto p:e)if(!std::binary_search(e.begin(),e.end(),std::pair{p.second,p.first}))b.push_back(p);return b;};
    if(boundary(triangles)!=boundary(old_triangles))return false;
    std::vector<uint8_t> used(refs.size());std::vector<std::array<PeriodicVertexRef,3>> new_keys;
    for(auto t:triangles){std::array<PeriodicVertexRef,3> key;for(size_t k=0;k<3;++k){used[t[k]]=1;key[k]=refs[t[k]];}std::sort(key.begin(),key.end());new_keys.push_back(key);}
    if(std::find(used.begin(),used.end(),uint8_t(0))!=used.end())return false;
    std::sort(new_keys.begin(),new_keys.end());if(std::adjacent_find(new_keys.begin(),new_keys.end())!=new_keys.end())return false;
    std::vector<std::pair<PeriodicVertexRef,PeriodicVertexRef>> internal_edges;
    std::vector<E> rebuilt_edges;for(auto t:triangles)for(size_t k=0;k<3;++k)rebuilt_edges.push_back(std::minmax(t[k],t[(k+1)%3]));
    std::sort(rebuilt_edges.begin(),rebuilt_edges.end());
    for(size_t i=0;i<rebuilt_edges.size();){size_t j=i+1;while(j<rebuilt_edges.size()&&rebuilt_edges[i]==rebuilt_edges[j])++j;
        if(j-i==2)internal_edges.push_back(edge(refs[rebuilt_edges[i].first],refs[rebuilt_edges[i].second]));else if(j-i!=1)return false;i=j;}
    std::sort(internal_edges.begin(),internal_edges.end());
    for(size_t i=0;i<shell.faces.size();++i)if(std::find(ids.begin(),ids.end(),i)==ids.end()){
        auto key=shell.faces[i].vertices;std::sort(key.begin(),key.end());if(std::binary_search(new_keys.begin(),new_keys.end(),key))return false;
        for(size_t k=0;k<3;++k)if(std::binary_search(internal_edges.begin(),internal_edges.end(),edge(key[k],key[(k+1)%3])))return false;}
    std::vector<FusionFace> backup;for(auto i:ids)backup.push_back(shell.faces[i]);
    for(size_t i=0;i<ids.size();++i){FusionFace f;for(size_t k=0;k<3;++k)f.vertices[k]=refs[triangles[i][k]];shell.faces[ids[i]]=f;}
    for(auto r:refs)if(s.vertices[r.vertex].memberships.size()==2&&!consistentAt(s,r.vertex)){
        for(size_t i=0;i<ids.size();++i)shell.faces[ids[i]]=backup[i];return false;}
    ++s.generation;return true;
}

inline void rebuildPatches(FusingBasins& s,const FusionOptions& options,FusionIteration& report) {
    // Never project different interfaces together: a basin's entire closed shell
    // has no single injective plane. Interface boundaries stay fixed until the
    // separate junction phase. Include the unsown one-ring of each pair patch.
    for(size_t b=0;b<s.shells.size();++b){const auto& faces=s.shells[b].faces;std::vector<uint8_t> affected(faces.size());std::vector<InterfaceKey> keys(faces.size());
        for(size_t t=0;t<faces.size();++t){bool conflict=false;
            for(auto r:faces[t].vertices)if(s.vertices[r.vertex].memberships.size()==2){const auto k=s.key(r.vertex);
                if(affected[t]&&keys[t]!=k)conflict=true;else{affected[t]=1;keys[t]=k;}}
            if(conflict)affected[t]=0;}
        std::vector<uint8_t> done(faces.size());
        for(size_t seed=0;seed<faces.size();++seed)if(affected[seed]&&!done[seed]){std::vector<size_t> patch{seed};done[seed]=1;
            for(size_t j=0;j<patch.size();++j)for(size_t t=0;t<faces.size();++t)if(affected[t]&&!done[t]&&keys[t]==keys[seed]){
                size_t common=0;for(auto a:faces[patch[j]].vertices)for(auto c:faces[t].vertices)common+=a==c;
                if(common==2){done[t]=1;patch.push_back(t);}}
            if(triangulate(s,independent_detail::index(b),patch,options.max_patch_vertices))++report.patches;else ++report.deferred_patches;}
    }
}

inline bool splitEdge(FusingBasins& s,SurfaceIndex basin,PeriodicVertexRef a,PeriodicVertexRef b,double minimum) {
    if((s.position(a)-s.position(b)).r()<2*minimum)return false;
    auto& shell=s.shells[basin];std::vector<size_t> incident;
    for(size_t i=0;i<shell.faces.size();++i){const auto& v=shell.faces[i].vertices;
        if(std::find(v.begin(),v.end(),a)!=v.end()&&std::find(v.begin(),v.end(),b)!=v.end())incident.push_back(i);}
    if(incident.size()!=2)return false;
    // Do not split a shared boundary on only one side.
    if(s.vertices[a.vertex].memberships.size()!=1||s.vertices[b.vertex].memberships.size()!=1)return false;
    FusionVertex v;v.position=(s.position(a)+s.position(b))*.5;v.spacing=std::min(s.vertices[a.vertex].spacing,s.vertices[b.vertex].spacing);
    v.correction.mode=CorrectionMode::MeshNormal;v.source_neighbors={a,b};
    const auto id=independent_detail::index(s.vertices.size());s.vertices.push_back(std::move(v));const PeriodicVertexRef r{id,{}};
    s.vertices[a.vertex].source_neighbors.push_back({id,subtractShift({},a.shift)});
    s.vertices[b.vertex].source_neighbors.push_back({id,subtractShift({},b.shift)});
    for(auto t:incident){const auto f=shell.faces[t];for(size_t k=0;k<3;++k)if(edge(f.vertices[k],f.vertices[(k+1)%3])==edge(a,b)){
        shell.faces[t]={{{f.vertices[k],r,f.vertices[(k+2)%3]}}};shell.faces.push_back({{{r,f.vertices[(k+1)%3],f.vertices[(k+2)%3]}}});break;}}
    ++s.generation;return true;
}

struct FrontPoint {SurfaceIndex vertex;InterfaceKey key;FusionMembership target;};
inline std::vector<FrontPoint> front(const FusingBasins& s,const Selection& selection) {
    std::vector<FrontPoint> out;
    for(size_t i=0;i<s.vertices.size();++i){const auto& v=s.vertices[i];if(!v.active||v.memberships.size()!=1)continue;
        const auto own=v.memberships[0];
        for(auto r:v.source_neighbors){r=s.resolve(r);const auto& other=s.vertices[r.vertex];if(other.memberships.size()!=2)continue;
            const auto k=s.key(r.vertex);if(k!=selection.nearest[i])continue;
            const FusionMembership* target=nullptr;bool adjacent=false;
            for(const auto& m:other.memberships){if(m.basin==own.basin&&m.shift==add(own.shift,r.shift))adjacent=true;else target=&m;}
            if(adjacent&&target){out.push_back({independent_detail::index(i),k,{target->basin,subtractShift(target->shift,r.shift)}});break;}}
    }return out;
}
inline void wave(FusingBasins& s,const Selection& selection,const FusionOptions& options,FusionIteration& report) {
    const auto frontier=front(s,selection);report.front=frontier.size();std::vector<uint8_t> on_front(s.vertices.size());
    for(auto p:frontier)on_front[p.vertex]=1;
    std::vector<InterfaceKey> new_seeds;
    for(const auto& p:selection.pairs){if(s.vertices[p.a].memberships.size()!=1||s.vertices[p.b].memberships.size()!=1||!s.vertices[p.a].active||!s.vertices[p.b].active)continue;
        const bool seeded=std::binary_search(s.seeded_interfaces.begin(),s.seeded_interfaces.end(),p.key);
        if(seeded&&!on_front[p.a]&&!on_front[p.b])continue;
        if(!seeded&&std::find(new_seeds.begin(),new_seeds.end(),p.key)!=new_seeds.end())continue;
        if(s.vertices.size()>=options.max_vertices)break;
        if(weld(s,p)==invalid_surface_index)continue;++report.merges;if(!seeded){new_seeds.push_back(p.key);++report.seeds;}}
    s.seeded_interfaces.insert(s.seeded_interfaces.end(),new_seeds.begin(),new_seeds.end());std::sort(s.seeded_interfaces.begin(),s.seeded_interfaces.end());
    s.rebuildMemberships();
    // Union samples, not a mandatory vertex-to-vertex bijection. An unmatched
    // source point becomes a shared point by conforming insertion on the other shell.
    for(auto p:frontier)if(s.vertices[p.vertex].active&&s.vertices[p.vertex].memberships.size()==1&&selection.distances[p.vertex]<=options.cutoff*options.cutoff/4){
        if(insert(s,p.vertex,p.target,options.cutoff)){++report.promotions;s.vertices[p.vertex].memberships.push_back(p.target);}}
    s.rebuildMemberships();
    // Refine only stalled front samples whose opposite triangle is already close.
    // At most one original edge per sample; minimum child length is cutoff/4.
    std::vector<std::tuple<SurfaceIndex,PeriodicVertexRef,PeriodicVertexRef>> splits;
    // A previously unknown interface need not have a seed within merge distance.
    // Its nearest SG pair can request refinement without assuming Voronoi contact.
    auto distant=selection.refinement;std::sort(distant.begin(),distant.end(),[](const auto& a,const auto& b){return std::tie(a.key,a.distance2,a.a,a.b)<std::tie(b.key,b.distance2,b.a,b.b);});
    InterfaceKey previous{};bool have_previous=false;
    for(const auto& p:distant){if(have_previous&&p.key==previous)continue;previous=p.key;have_previous=true;
        if(std::binary_search(s.seeded_interfaces.begin(),s.seeded_interfaces.end(),p.key)||!s.vertices[p.a].active||!s.vertices[p.b].active)continue;
        for(size_t side=0;side<2;++side){const auto vertex=side?p.b:p.a,other=side?p.a:p.b;
            if(s.vertices[vertex].memberships.size()!=1||s.vertices[other].memberships.size()!=1)continue;
            const auto own=s.vertices[vertex].memberships[0],opposite=s.vertices[other].memberships[0];
            const auto displacement=side?subtractShift({},p.shift):p.shift;
            const auto point=s.vertices[vertex].position+translation(s.cell,subtractShift(opposite.shift,displacement));
            if(project(s,point,s.shells[opposite.basin]).distance2>options.cutoff*options.cutoff/4)continue;
            const PeriodicVertexRef a{vertex,own.shift};PeriodicVertexRef best{};double longest=0;
            for(auto r:s.neighbors(vertex,own)){r.shift=add(r.shift,own.shift);const double length=(s.position(a)-s.position(r)).r();
                if(s.vertices[r.vertex].memberships.size()==1&&length>=options.cutoff/2&&length>longest){longest=length;best=r;}}
            if(best.vertex!=invalid_surface_index)splits.emplace_back(own.basin,a,best);}}
    for(auto p:frontier)if(s.vertices[p.vertex].active&&s.vertices[p.vertex].memberships.size()==1&&selection.distances[p.vertex]>options.cutoff*options.cutoff/4){
        const auto point=s.vertices[p.vertex].position+translation(s.cell,p.target.shift);
        if(project(s,point,s.shells[p.target.basin]).distance2>options.cutoff*options.cutoff/4)continue;
        const auto own=s.vertices[p.vertex].memberships[0];const PeriodicVertexRef a{p.vertex,own.shift};PeriodicVertexRef best{};double longest=0;
        for(auto r:s.neighbors(p.vertex,own)){r.shift=add(r.shift,own.shift);const double length=(s.position(a)-s.position(r)).r();
            if(s.vertices[r.vertex].memberships.size()==1&&length>=options.cutoff/2&&length>longest){longest=length;best=r;}}
        if(best.vertex!=invalid_surface_index)splits.emplace_back(own.basin,a,best);}
    for(auto [b,a,c]:splits){if(s.vertices.size()>=options.max_vertices)break;if(splitEdge(s,b,a,c,options.cutoff/4))++report.splits;}
    s.rebuildMemberships();report.any_surface_merge=report.merges||report.promotions;
}

struct Stencil {
    std::vector<PeriodicVertexRef> neighbors;SurfacePoint oriented;
};
inline std::vector<std::vector<Stencil>> stencils(const FusingBasins& s) {
    std::vector<std::vector<Stencil>> out(s.vertices.size());
    for(size_t i=0;i<out.size();++i)out[i].resize(s.vertices[i].memberships.size());
    for(size_t b=0;b<s.shells.size();++b)for(const auto& f:s.shells[b].faces){
        const auto a=s.position(f.vertices[0]),c=s.position(f.vertices[1]),d=s.position(f.vertices[2]);const auto normal=cross(c-a,d-a);
        for(size_t k=0;k<3;++k){const auto r=f.vertices[k];const auto& memberships=s.vertices[r.vertex].memberships;
            const auto index=std::lower_bound(memberships.begin(),memberships.end(),FusionMembership{independent_detail::index(b),r.shift})-memberships.begin();
            auto& stencil=out[r.vertex][index];stencil.oriented+=normal;
            for(size_t j=0;j<3;++j)if(j!=k){auto n=f.vertices[j];n.shift=subtractShift(n.shift,r.shift);stencil.neighbors.push_back(n);}}}
    for(auto& vertex:out)for(auto& stencil:vertex){auto& n=stencil.neighbors;std::sort(n.begin(),n.end());n.erase(std::unique(n.begin(),n.end()),n.end());}
    return out;
}
struct Plane {SurfacePoint normal,mean;double shortest=INFINITY;bool valid=false;};
inline Plane plane(const FusingBasins& s,SurfaceIndex vertex,const Stencil& stencil) {
    Plane result;if(stencil.neighbors.empty())return result;
    for(auto r:stencil.neighbors){const auto p=s.position(r);result.mean+=p;result.shortest=std::min(result.shortest,(p-s.vertices[vertex].position).r());}
    result.mean=result.mean/double(stencil.neighbors.size());geometry::Matrix<double> covariance;
    for(auto r:stencil.neighbors){const auto d=s.position(r)-result.mean;for(size_t a=0;a<3;++a)for(size_t b=0;b<3;++b)covariance.El(a,b)+=d[a]*d[b];}
    const auto eig=covariance.EigenvaluesAndVectors();
    if(eig.values[1]>1e-12*eig.values[0]&&eig.values[1]>0)result.normal=eig.vectors[2];else if(stencil.oriented.r()>1e-15)result.normal=stencil.oriented/stencil.oriented.r();else return result;
    if(dot(result.normal,stencil.oriented)<0)result.normal=-result.normal;
    result.valid=result.shortest>1e-14&&result.normal.r()>0;return result;
}
template<class Field> bool optimize(FusingBasins& s,const Field& field,const FusionOptions& options,FusionIteration& report,voronoi::WorkerPool* pool) {
    auto st=stencils(s);std::vector<SurfacePoint> next(s.vertices.size());std::vector<size_t> evaluations(s.vertices.size());std::vector<uint8_t> invalid(s.vertices.size());
    relaxation_detail::parallel(pool,s.vertices.size(),[&](size_t i,relaxation_detail::Scratch& scratch){const auto& v=s.vertices[i];next[i]=v.position;if(!v.active)return;
        const auto value=field(v.position);++evaluations[i];if(!relaxation_detail::finite(value)){invalid[i]=1;return;}
        SurfacePoint movement;size_t used=0;double trust=v.correction.trust,damping=v.correction.damping;
        std::array<Plane,2> fitted_planes;double shortest=INFINITY;
        if(st[i].size()>fitted_planes.size()){invalid[i]=2;return;}
        for(size_t k=0;k<st[i].size();++k){fitted_planes[k]=plane(s,independent_detail::index(i),st[i][k]);shortest=std::min(shortest,fitted_planes[k].shortest);}
        for(size_t k=0;k<st[i].size();++k){if(k&&st[i][k].neighbors==st[i][0].neighbors)continue;const auto fitted=fitted_planes[k];if(!fitted.valid){invalid[i]=2;return;}
            relaxation_detail::FieldCache cache{v.position,value,true};relaxation_detail::Proposal initial;initial.candidate=cache;initial.trust=trust;initial.damping=damping;
            const auto p=relaxation_detail::proposeFixedNormal(field,cache,fitted.normal,v.spacing,options.normal.maximum_displacement_fraction*shortest,
                options.normal,options.normal.max_point_evaluations,scratch,initial);
            evaluations[i]+=p.evaluations;movement+=p.candidate.point-v.position;trust=std::min(trust,p.trust);damping=std::max(damping,p.damping);++used;}
        if(!used){invalid[i]=2;return;}next[i]=v.position+movement/double(used);s.vertices[i].correction.trust=trust;s.vertices[i].correction.damping=damping;
    },"qtaim.fusion.normal");
    if(std::find(invalid.begin(),invalid.end(),uint8_t(1))!=invalid.end())return false;
    if(std::find(invalid.begin(),invalid.end(),uint8_t(2))!=invalid.end())throw std::runtime_error("QTAIM: invalid fusion neighbour plane");
    for(size_t i=0;i<next.size();++i)if(s.vertices[i].active){report.maximum_movement=std::max(report.maximum_movement,(next[i]-s.vertices[i].position).r());s.vertices[i].position=next[i];report.evaluations+=evaluations[i];}
    ++report.publications;
    if(options.substep_observer)options.substep_observer(report.iteration,FusionStage::Normal,s);
    // Publication barrier: every plane below sees all normal displacements.
    relaxation_detail::parallel(pool,s.vertices.size(),[&](size_t i,relaxation_detail::Scratch&){const auto& v=s.vertices[i];next[i]=v.position;if(!v.active)return;
        SurfacePoint move;size_t used=0;
        for(size_t k=0;k<st[i].size();++k){if(k&&st[i][k].neighbors==st[i][0].neighbors)continue;const auto fitted=plane(s,independent_detail::index(i),st[i][k]);if(!fitted.valid){invalid[i]=2;return;}
            move+=independent_detail::centroidMovement(fitted.mean-v.position,fitted.normal,0).total();++used;}
        if(used)next[i]=v.position+move/double(used);
    },"qtaim.fusion.tangent");
    if(std::find(invalid.begin(),invalid.end(),uint8_t(2))!=invalid.end())throw std::runtime_error("QTAIM: invalid fusion tangent plane");
    for(size_t i=0;i<next.size();++i)if(s.vertices[i].active){report.maximum_movement=std::max(report.maximum_movement,(next[i]-s.vertices[i].position).r());s.vertices[i].position=next[i];}
    ++report.publications;if(options.substep_observer)options.substep_observer(report.iteration,FusionStage::Tangent,s);return true;
}
inline void metrics(const FusingBasins& state,FusionIteration& report) {
    for(const auto& v:state.vertices)if(v.active){report.shared_points+=v.memberships.size()==2;report.unshared_points+=v.memberships.size()==1;}
    const auto mesh=state.mesh();for(size_t i=0;i<mesh.uses.size();){size_t j=i+1;while(j<mesh.uses.size()&&mesh.uses[j].triangle==mesh.uses[i].triangle)++j;
        if(j-i==2&&mesh.uses[i].orientation!=mesh.uses[i+1].orientation)++report.shared_triangles;i=j;}
}
}

// The saved alpha-zero shells are a direct input. This routine advances all
// rank-two fronts together; junction construction is intentionally a later phase.
template<class Field> FusionResult fuseSurfaces(FusingBasins& state,const Field& field,const FusionOptions& options={},
    voronoi::WorkerPool* pool=nullptr,const std::function<void(const FusionIteration&,const FusingBasins&)>& observer={}) {
    options.validate();FusionResult result;const auto started=std::chrono::steady_clock::now();fusion_detail::Candidates candidates;
    auto finish=[&](FusionStatus status){result.status=status;result.elapsed_seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();return result;};
    for(size_t iteration=1;iteration<=options.max_iterations;++iteration){FusionIteration report;report.iteration=iteration;const auto step_started=std::chrono::steady_clock::now();
        if(iteration==1||(iteration-1)%options.candidate_refresh_every==0||candidates.moved(state,options.cutoff)){
            if(!candidates.build(state,options))return finish(FusionStatus::CandidateLimit);report.refreshed=true;}
        report.candidates=candidates.contacts.size();const auto selection=fusion_detail::select(state,candidates,options);
        fusion_detail::wave(state,selection,options,report);
        auto audit=[&](const char* stage){if(options.audit_topology){std::string why;if(!state.closed(&why))throw std::runtime_error(std::string("QTAIM fusion ")+stage+": "+why);}};
        audit("wave");
        fusion_detail::rebuildPatches(state,options,report);
        audit("rough mesh");
        if(options.substep_observer)options.substep_observer(iteration,FusionStage::AfterMerge,state);
        if(!fusion_detail::optimize(state,field,options,report,pool))return finish(FusionStatus::InvalidField);
        fusion_detail::rebuildPatches(state,options,report);state.rebuildMemberships();
        audit("final mesh");
        // No accepted coordinate rollback. A non-triangulable projected cavity
        // retains its closed combinatorial triangulation and is reported.
        fusion_detail::metrics(state,report);report.seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-step_started).count();
        result.evaluations+=report.evaluations;result.iterations.push_back(report);if(observer)observer(report,state);
        if(state.vertices.size()>=options.max_vertices)return finish(FusionStatus::VertexLimit);
        if(!report.any_surface_merge){
            // A fresh search after this full optimization is mandatory before
            // declaring global stop, including all newly inserted vertices.
            if(!candidates.build(state,options))return finish(FusionStatus::CandidateLimit);
            const auto retry=fusion_detail::select(state,candidates,options);const auto frontier=fusion_detail::front(state,retry);
            bool possible=false;for(const auto& p:retry.pairs)if(!std::binary_search(state.seeded_interfaces.begin(),state.seeded_interfaces.end(),p.key)||
                fusion_detail::touches(state,p.a,p.key)||fusion_detail::touches(state,p.b,p.key)){
                    const bool already_tried=std::any_of(selection.pairs.begin(),selection.pairs.end(),[&](const auto& old){return old.a==p.a&&old.b==p.b&&old.shift==p.shift;});
                    if(!already_tried){possible=true;break;}}
            for(auto p:frontier)possible|=retry.distances[p.vertex]<=options.cutoff*options.cutoff/4&&
                (p.vertex>=selection.distances.size()||selection.distances[p.vertex]>options.cutoff*options.cutoff/4);
            if(!possible&&!report.splits)return finish(FusionStatus::Completed);
        }
    }return finish(FusionStatus::IterationLimit);
}

} // namespace cpplib::qtaim
