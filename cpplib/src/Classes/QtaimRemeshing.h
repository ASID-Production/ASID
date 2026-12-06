// SPDX-License-Identifier: Apache-2.0
#pragma once
#include <iterator>
#include "QtaimRedistribution.h"

namespace cpplib::qtaim {
struct PointCollapseOptions {
    double distance_fraction=.05; // Fraction of hm, not of the endpoint spacing.
    double distance=0; // Positive absolute Angstrom radius overrides the fraction.
    double minimum_quality=1e-8;
    size_t max_operations=4096,max_spatial_entries=10000000;
    bool require_closed_basins=true;
};
struct PointCollapseResult {
    size_t candidates=0,merged_vertices=0,groups=0,promoted_nodes=0;
    size_t rejected_geometry=0,rejected_topology=0,rejected_extent=0;
    bool limited=false;
    std::vector<PeriodicVertexRef> old_to_new;
    bool changed()const{return merged_vertices!=0;}
};
struct MeshAdaptationOptions {
    double maximum_shape_ratio=5.,maximum_displacement_fraction=.5;
    double collapse_fraction=.2;
    double minimum_quality=1e-8;
    size_t max_rounds=4,max_operations_per_round=4096,max_vertices=5000000,max_spatial_entries=10000000;
    bool require_closed_partition=true,split_long_edges=true;
};
struct MeshAdaptationResult {
    size_t flips=0,splits=0,collapses=0,rounds=0,rejected_batches=0;
    size_t remaining_bad_triangles=0,spatial_candidates=0,nonedge_candidates=0;
    bool limited=false;
    bool changed()const{return flips||splits||collapses;}
};
namespace adaptation_detail {
inline LatticeShift add(const LatticeShift& a,const LatticeShift& b){return subtractShift(a,subtractShift({},b));}
inline EdgeKey key(PeriodicVertexRef a,PeriodicVertexRef b){const auto d=subtractShift(b.shift,a.shift);return a.vertex>b.vertex||(a.vertex==b.vertex&&d<LatticeShift{})?EdgeKey{b.vertex,a.vertex,subtractShift({},d)}:EdgeKey{a.vertex,b.vertex,d};}
inline double ratio(const std::array<SurfacePoint,3>& p){const double lo=std::min({(p[0]-p[1]).r(),(p[1]-p[2]).r(),(p[2]-p[0]).r()}),hi=std::max({(p[0]-p[1]).r(),(p[1]-p[2]).r(),(p[2]-p[0]).r()});return lo>0?hi/lo:INFINITY;}
inline std::array<SurfacePoint,3> points(const SurfaceState& s,const SurfaceTriangle& t){return {s.position(t.vertices[0]),s.position(t.vertices[1]),s.position(t.vertices[2])};}
struct EdgeRecord {EdgeKey key;SurfaceIndex triangle;size_t side;auto operator<=>(const EdgeRecord&)const=default;};
inline std::vector<std::pair<EdgeKey,SurfaceIndex>> edgeIndex(const SurfaceTopology& t){std::vector<std::pair<EdgeKey,SurfaceIndex>> out;out.reserve(t.edges.size());for(size_t i=0;i<t.edges.size();++i)out.push_back({t.edges[i].key,SurfaceIndex(i)});std::sort(out.begin(),out.end());return out;}
inline SurfaceIndex findEdge(const std::vector<std::pair<EdgeKey,SurfaceIndex>>& index,EdgeKey k){const auto p=std::lower_bound(index.begin(),index.end(),std::pair{k,SurfaceIndex(0)});return p!=index.end()&&p->first==k?p->second:invalid_surface_index;}

struct SpatialPair {double normalized_distance;EdgeKey placement;auto operator<=>(const SpatialPair&)const=default;};
// Cartesian spatial hash, implemented as sorted bucket records. Each primary
// point queries 27 buckets. Only images near a periodic boundary are stored.
// Candidate discovery does not read mesh edges, vertex classes or face owners.
inline std::vector<SpatialPair> spatialPairs(const SurfaceState& s,double fraction,size_t budget,bool& limited,double absolute_distance=0){
    std::vector<SpatialPair> pairs;if((fraction==0&&absolute_distance==0)||s.geometry().size()<2)return pairs;
    const auto& h=s.resolution().target_spacing;const double radius=absolute_distance>0?absolute_distance:fraction*(*std::max_element(h.begin(),h.end()));
    if(!(radius>0)||!std::isfinite(radius))throw std::invalid_argument("QTAIM: invalid spatial search radius");
    using Bucket=std::array<int64_t,3>;struct Entry {Bucket bucket;SurfaceIndex vertex;LatticeShift shift;SurfacePoint point;};
    struct Primary {Bucket bucket;LatticeShift shift;SurfacePoint point;};
    auto bucket=[&](SurfacePoint p){Bucket b;for(size_t j=0;j<3;++j){const double q=std::floor(p[j]/radius);if(!std::isfinite(q)||std::abs(q)>double(INT64_MAX/2))throw std::overflow_error("QTAIM: spatial bucket overflow");b[j]=int64_t(q);}return b;};
    const auto cart=s.cell().fracToCart(),frac=s.cell().cartToFrac();SurfacePoint margin;
    for(size_t j=0;j<3;++j){double length=0;for(size_t k=0;k<3;++k)length+=frac.El(j,k)*frac.El(j,k);margin[j]=radius*std::sqrt(length);}
    std::vector<Entry> entries;std::vector<Primary> primary(s.geometry().size());
    for(size_t i=0;i<primary.size();++i){auto f=frac*s.geometry().position(i);LatticeShift base;std::array<int32_t,3> lo,hi;
        for(size_t j=0;j<3;++j){const double image=std::floor(f[j]);if(std::abs(image)>INT32_MAX-2)throw std::overflow_error("QTAIM: spatial image overflow");base[j]=-int32_t(image);f[j]-=image;
            const double a=std::ceil(-margin[j]-f[j]),b=std::floor(1+margin[j]-f[j]);if(std::abs(a)>INT32_MAX-2||std::abs(b)>INT32_MAX-2){limited=true;return {};}
            lo[j]=int32_t(a);hi[j]=int32_t(b);}
        const auto p=cart*f;primary[i]={bucket(p),base,p};
        for(int64_t x=lo[0];x<=hi[0];++x)for(int64_t y=lo[1];y<=hi[1];++y)for(int64_t z=lo[2];z<=hi[2];++z){
            if(entries.size()>=budget){limited=true;return {};}
            const LatticeShift image{int32_t(x),int32_t(y),int32_t(z)};const auto point=p+cart*SurfacePoint{double(x),double(y),double(z)};entries.push_back({bucket(point),SurfaceIndex(i),add(base,image),point});}
    }
    std::sort(entries.begin(),entries.end(),[](const auto& a,const auto& b){return a.bucket<b.bucket;});
    for(size_t i=0;i<primary.size();++i){const auto& a=primary[i];for(int dx=-1;dx<=1;++dx)for(int dy=-1;dy<=1;++dy)for(int dz=-1;dz<=1;++dz){const Bucket b{a.bucket[0]+dx,a.bucket[1]+dy,a.bucket[2]+dz};
        auto it=std::lower_bound(entries.begin(),entries.end(),b,[](const Entry& a,const Bucket& b){return a.bucket<b;});
        for(;it!=entries.end()&&it->bucket==b;++it){if(it->vertex<=i)continue;const double distance=(it->point-a.point).r(),target=absolute_distance>0?absolute_distance:std::min(h[i],h[it->vertex]);if(distance>=(absolute_distance>0?absolute_distance:fraction*target))continue;
            if(pairs.size()>=budget){limited=true;return {};}
            pairs.push_back({distance/target,{SurfaceIndex(i),it->vertex,subtractShift(it->shift,a.shift)}});}}
    }
    std::sort(pairs.begin(),pairs.end(),[](const auto& a,const auto& b){return a.placement<b.placement;});pairs.erase(std::unique(pairs.begin(),pairs.end(),[](const auto& a,const auto& b){return a.placement==b.placement;}),pairs.end());std::sort(pairs.begin(),pairs.end());return pairs;
}

// Rebuild incidence once per batch by sorting flat records. No associative containers.
inline void incidence(SurfaceTopology& top){
    top.edges.clear();top.vertices.assign(top.constraints.size(),{});for(auto& s:top.surfaces)s.triangles.clear();
    std::vector<EdgeRecord> records;records.reserve(3*top.triangles.size());
    for(size_t t=0;t<top.triangles.size();++t){auto& tri=top.triangles[t];top.surfaces.at(tri.surface).triangles.push_back(SurfaceIndex(t));
        for(size_t k=0;k<3;++k){records.push_back({key(tri.vertices[k],tri.vertices[(k+1)%3]),SurfaceIndex(t),k});top.vertices.at(tri.vertices[k].vertex).surfaces.push_back(tri.surface);}}
    std::sort(records.begin(),records.end());
    for(size_t i=0;i<records.size();){size_t j=i;const auto eid=SurfaceIndex(top.edges.size());top.edges.push_back({records[i].key,{}});auto& edge=top.edges.back();
        top.vertices[edge.key.a].edges.push_back(eid);if(edge.key.b!=edge.key.a)top.vertices[edge.key.b].edges.push_back(eid);
        while(j<records.size()&&records[j].key==edge.key){const auto r=records[j++];auto& tri=top.triangles[r.triangle];const auto a=tri.vertices[r.side],b=tri.vertices[(r.side+1)%3];const auto delta=subtractShift(b.shift,a.shift);const bool reverse=a.vertex>b.vertex||(a.vertex==b.vertex&&delta<LatticeShift{});
            tri.edges[r.side]={eid,reverse?Orientation::Reverse:Orientation::Forward,reverse?b.shift:a.shift};edge.triangles.push_back(r.triangle);}i=j;}
    for(auto& v:top.vertices){std::sort(v.surfaces.begin(),v.surfaces.end());v.surfaces.erase(std::unique(v.surfaces.begin(),v.surfaces.end()),v.surfaces.end());}
}
// Validate oriented edge incidence/volumes with flat arrays, including junctions/PBC.
inline bool closed(const SurfaceState& s){
    const auto& top=*s.topology();double sum=0;
    struct Use {SurfaceIndex edge;LatticeShift shift;int sign;auto operator<=>(const Use&)const=default;};
    std::vector<Use> uses;
    for(const auto& basin:top.basins){uses.clear();double volume=0;SurfacePoint origin;bool first=true;
        for(auto use:basin.surfaces)for(auto tid:top.surfaces[use.surface].triangles){const auto& t=top.triangles[tid];auto p=points(s,t);const auto translate=s.cell().fracToCart()*SurfacePoint{double(use.shift[0]),double(use.shift[1]),double(use.shift[2])};for(auto& q:p)q+=translate;
            if(first){origin=p[0];first=false;}volume+=int(use.orientation)*SurfacePoint::Scalar(p[0]-origin,SurfacePoint::Vector(p[1]-origin,p[2]-origin))/6.;
            for(auto e:t.edges)uses.push_back({e.edge,add(e.shift,use.shift),int(use.orientation)*int(e.orientation)});}
        if(!(volume>0)||!std::isfinite(volume))return false;sum+=volume;std::sort(uses.begin(),uses.end());
        for(size_t i=0;i<uses.size();){size_t j=i;int sign=0;while(j<uses.size()&&uses[j].edge==uses[i].edge&&uses[j].shift==uses[i].shift)sign+=uses[j++].sign;if(j-i!=2||sign)return false;i=j;}}
    const double expected=std::abs(s.cell().fracToCart().Det());return std::abs(sum-expected)<=1e-7*std::max(1.,expected);
}
inline bool uniqueTriangles(const SurfaceTopology& top){
    using Record=std::pair<SurfaceIndex,std::array<PeriodicVertexRef,3>>;std::vector<Record> records;records.reserve(top.triangles.size());
    for(const auto& t:top.triangles){auto v=t.vertices;std::sort(v.begin(),v.end());const auto origin=v[0].shift;for(auto& r:v)r.shift=subtractShift(r.shift,origin);records.push_back({t.surface,v});}
    std::sort(records.begin(),records.end());return std::adjacent_find(records.begin(),records.end())==records.end();
}
}
// Immutable generation replacement is legal only between completed worker phases.
class SurfaceMeshEditor {
    struct Draft {
        SurfaceTopology top;std::vector<SurfacePoint> positions;ResolutionState resolution;std::vector<VertexCorrectionState> correction;
        explicit Draft(const SurfaceState& s):top(*s.topology()),resolution(s.resolution()),correction(s.correction()) {for(size_t i=0;i<s.geometry().size();++i)positions.push_back(s.geometry().position(i));}
    };
    static bool publish(SurfaceState& s,Draft&& d,const MeshAdaptationOptions& o){
        if(d.top.generation==UINT64_MAX)throw std::overflow_error("QTAIM: topology generation overflow");++d.top.generation;
        adaptation_detail::incidence(d.top);if(!adaptation_detail::uniqueTriangles(d.top))return false;
        for(auto& c:d.correction)c.last_tangential={}; // All neighborhoods may have changed.
        VertexGeometry geometry(d.positions.size());for(size_t i=0;i<d.positions.size();++i)geometry.set(i,d.positions[i]);
        auto top=std::make_shared<const SurfaceTopology>(std::move(d.top));SurfaceState candidate(top,s.cell(),std::move(geometry),s.frame(),std::move(d.resolution),std::move(d.correction));
        for(const auto& t:top->triangles){auto p=adaptation_detail::points(candidate,t);if(!(redistribution_detail::triangleQuality(p[0],p[1],p[2])>=o.minimum_quality))return false;}
        if(o.require_closed_partition&&!adaptation_detail::closed(candidate))return false;
        s=std::move(candidate);return true;
    }
    static std::vector<SurfaceIndex> edgeLines(const SurfaceTopology& t,const std::vector<std::pair<EdgeKey,SurfaceIndex>>& index){
        std::vector<SurfaceIndex> out(t.edges.size(),invalid_surface_index);
        for(size_t l=0;l<t.line_samples.size();++l){const auto& v=t.line_samples[l].vertices;for(size_t j=1;j<v.size();++j){auto e=adaptation_detail::findEdge(index,adaptation_detail::key(v[j-1],v[j]));if(e!=invalid_surface_index)out[e]=SurfaceIndex(l);}}
        return out;
    }
    static bool shapeBatch(SurfaceState& s,const MeshAdaptationOptions& o,MeshAdaptationResult& result){
        using namespace adaptation_detail;const auto& t=*s.topology();
        std::vector<std::pair<double,SurfaceIndex>> requests;
        for(const auto& tri:t.triangles){const auto p=points(s,tri);const double r=ratio(p);if(r<=o.maximum_shape_ratio)continue;size_t side=0;for(size_t j=1;j<3;++j)if((p[j]-p[(j+1)%3]).rSq()>(p[side]-p[(side+1)%3]).rSq())side=j;requests.push_back({-r,tri.edges[side].edge});}
        if(requests.empty())return false;
        const auto index=edgeIndex(t);const auto lines=edgeLines(t,index);
        std::sort(requests.begin(),requests.end());std::vector<uint8_t> used(t.triangles.size()),requested(t.edges.size());Draft d(s);std::vector<SurfaceIndex> mids(t.edges.size(),invalid_surface_index);size_t flips=0,splits=0;
        for(auto [priority,eid]:requests){if(flips+splits>=o.max_operations_per_round){result.limited=true;break;}if(requested[eid])continue;requested[eid]=1;const auto& e=t.edges[eid];bool busy=false;for(auto tid:e.triangles)busy|=used[tid]!=0;if(busy)continue;
            bool flipped=false;
            if(e.triangles.size()==2&&lines[eid]==invalid_surface_index){const auto ia=e.triangles[0],ib=e.triangles[1];const auto& ta=t.triangles[ia];const auto& tb=t.triangles[ib];
                if(ta.surface==tb.surface){size_t side=0;while(ta.edges[side].edge!=eid)++side;const auto a=ta.vertices[side],b=ta.vertices[(side+1)%3],c=ta.vertices[(side+2)%3];
                    size_t other=0;while(tb.edges[other].edge!=eid)++other;const auto rebase=subtractShift(ta.edges[side].shift,tb.edges[other].shift);auto v=tb.vertices[(other+2)%3];v.shift=add(v.shift,rebase);
                    const SurfaceTriangle n1{ta.surface,{c,v,b},{}},n2{ta.surface,{v,c,a},{}};const auto p1=points(s,n1),p2=points(s,n2),pa=points(s,ta),pb=points(s,tb);
                    const auto na=SurfacePoint::Vector(pa[1]-pa[0],pa[2]-pa[0]),nb=SurfacePoint::Vector(pb[1]-pb[0],pb[2]-pb[0]),nn1=SurfacePoint::Vector(p1[1]-p1[0],p1[2]-p1[0]),nn2=SurfacePoint::Vector(p2[1]-p2[0],p2[2]-p2[0]);
                    const bool orientation=SurfacePoint::Scalar(nn1,na)>0&&SurfacePoint::Scalar(nn1,nb)>0&&SurfacePoint::Scalar(nn2,na)>0&&SurfacePoint::Scalar(nn2,nb)>0;
                    if(c.vertex!=v.vertex&&findEdge(index,key(c,v))==invalid_surface_index&&orientation&&(s.position(c)-s.position(v)).r()<(s.position(a)-s.position(b)).r()*(1-1e-10)&&
                       std::max(ratio(p1),ratio(p2))<std::max(ratio(pa),ratio(pb))*(1-1e-10)&&redistribution_detail::triangleQuality(p1[0],p1[1],p1[2])>=o.minimum_quality&&redistribution_detail::triangleQuality(p2[0],p2[1],p2[2])>=o.minimum_quality){d.top.triangles[ia]=n1;d.top.triangles[ib]=n2;used[ia]=used[ib]=1;++flips;flipped=true;}
                }}
            if(flipped||!o.split_long_edges)continue;
            if(d.positions.size()>=o.max_vertices||d.positions.size()>=invalid_surface_index){result.limited=true;continue;}
            VertexConstraint constraint;const auto line=lines[eid];
            if(line!=invalid_surface_index)constraint={VertexKind::JunctionCurve,line};
            else{const auto surface=t.triangles[e.triangles[0]].surface;bool same=true;for(auto tid:e.triangles)same&=t.triangles[tid].surface==surface;if(!same)continue;
                SurfaceIndex owner=surface;if(t.skeleton){const auto it=std::find_if(t.skeleton->patches.begin(),t.skeleton->patches.end(),[&](const auto& p){return p.surface==surface;});if(it==t.skeleton->patches.end())continue;owner=SurfaceIndex(it-t.skeleton->patches.begin());}constraint={VertexKind::FaceInterior,owner};}
            const auto mid=SurfaceIndex(d.positions.size());mids[eid]=mid;d.positions.push_back((s.geometry().position(e.key.a)+s.position({e.key.b,e.key.shift}))/2);d.top.constraints.push_back(constraint);
            d.resolution.target_spacing.push_back((s.resolution().target_spacing[e.key.a]+s.resolution().target_spacing[e.key.b])/2);
            if(!d.top.point_basins.empty()){auto right=d.top.point_basins[e.key.b];for(auto& image:right)image.shift=add(image.shift,e.key.shift);std::sort(right.begin(),right.end());std::vector<BasinImage> labels;std::set_intersection(d.top.point_basins[e.key.a].begin(),d.top.point_basins[e.key.a].end(),right.begin(),right.end(),std::back_inserter(labels));if(labels.size()<2){result.limited=true;mids[eid]=invalid_surface_index;d.positions.pop_back();d.top.constraints.pop_back();d.resolution.target_spacing.pop_back();continue;}d.top.point_basins.push_back(std::move(labels));}
            VertexCorrectionState correction;correction.mode=constraint.kind==VertexKind::FaceInterior?CorrectionMode::MeshNormal:CorrectionMode::Joint;correction.reason=SwitchReason::LostAccuracy;if(constraint.kind==VertexKind::JunctionCurve)correction.trust=.25;d.correction.push_back(correction);
            for(auto tid:e.triangles){const auto& tri=t.triangles[tid];size_t side=0;while(tri.edges[side].edge!=eid)++side;const auto a=tri.vertices[side],b=tri.vertices[(side+1)%3],c=tri.vertices[(side+2)%3];const PeriodicVertexRef m{mid,tri.edges[side].shift};
                d.top.triangles[tid]={tri.surface,{a,m,c},{}};d.top.triangles.push_back({tri.surface,{m,b,c},{}});used[tid]=1;}++splits;
        }
        if(!flips&&!splits)return false;
        for (size_t l = 0; l < t.line_samples.size(); ++l) {
            std::vector<PeriodicVertexRef> refs;
            const auto& old = t.line_samples[l].vertices;
            for (size_t j = 0; j < old.size(); ++j) {
                refs.push_back(old[j]);
                if (j + 1 == old.size()) continue;
                const auto first = old[j], last = old[j + 1];
                const auto line_edge = key(first, last);
                const auto eid = findEdge(index, line_edge);
                if (eid != invalid_surface_index && mids[eid] != invalid_surface_index) {
                    const bool forward = first.vertex == line_edge.a &&
                        subtractShift(last.shift, first.shift) == line_edge.shift;
                    refs.push_back({mids[eid], forward ? first.shift : last.shift});
                }
            }
            d.top.line_samples[l].vertices = std::move(refs);
        }
        if(!publish(s,std::move(d),o)){++result.rejected_batches;return false;}result.flips+=flips;result.splits+=splits;return true;
    }
    static bool collapseBatch(SurfaceState& s,const MeshAdaptationOptions& o,MeshAdaptationResult& result){
        using namespace adaptation_detail;if(o.collapse_fraction==0)return false;const auto& t=*s.topology();const size_t n=t.vertices.size();
        bool limited=false;const auto requests=spatialPairs(s,o.collapse_fraction,o.max_spatial_entries,limited);result.limited|=limited;result.spatial_candidates+=requests.size();
        if(requests.empty())return false;
        const auto index=edgeIndex(t);const auto lines=edgeLines(t,index);
        std::vector<std::vector<PeriodicVertexRef>> neighbors(n);std::vector<std::vector<SurfaceIndex>> stars(n);
        for(const auto& e:t.edges){neighbors[e.key.a].push_back({e.key.b,e.key.shift});neighbors[e.key.b].push_back({e.key.a,subtractShift({},e.key.shift)});}
        for(size_t tid=0;tid<t.triangles.size();++tid)for(auto r:t.triangles[tid].vertices)stars[r.vertex].push_back(SurfaceIndex(tid));
        for(auto& v:neighbors){std::sort(v.begin(),v.end());v.erase(std::unique(v.begin(),v.end()),v.end());}
        Draft d(s);std::vector<SurfaceIndex> parent(n);std::iota(parent.begin(),parent.end(),0);std::vector<LatticeShift> rebase(n);std::vector<uint8_t> locked(n);size_t count=0;
        for(const auto& request:requests){if(count>=o.max_operations_per_round){result.limited=true;break;}const auto e=request.placement;
            const auto ca=t.constraints[e.a],cb=t.constraints[e.b];if(ca!=cb||ca.kind==VertexKind::JunctionNode||locked[e.a]||locked[e.b])continue;
            const auto eid=findEdge(index,e);if(eid==invalid_surface_index){++result.nonedge_candidates;continue;} // Needs patch surgery, not an edge collapse.
            const auto& edge=t.edges[eid];
            const auto constraint=t.constraints[e.a];if(constraint.kind==VertexKind::JunctionCurve&&(constraint.owner>=t.line_samples.size()||lines[eid]!=constraint.owner||t.line_samples[constraint.owner].vertices.size()<=3))continue;
            // Link condition in A's periodic frame: common neighbors must be
            // precisely the opposite corners of triangles incident to AB.
            std::vector<PeriodicVertexRef> right,common,opposite;for(auto r:neighbors[e.b]){r.shift=add(r.shift,e.shift);right.push_back(r);}std::sort(right.begin(),right.end());
            std::set_intersection(neighbors[e.a].begin(),neighbors[e.a].end(),right.begin(),right.end(),std::back_inserter(common));
            for(auto tid:edge.triangles){const auto& tri=t.triangles[tid];size_t side=0;while(tri.edges[side].edge!=eid)++side;auto r=tri.vertices[(side+2)%3];r.shift=subtractShift(r.shift,tri.edges[side].shift);opposite.push_back(r);}
            std::sort(opposite.begin(),opposite.end());opposite.erase(std::unique(opposite.begin(),opposite.end()),opposite.end());if(common!=opposite)continue;
            const double edge_length=(s.geometry().position(e.a)-s.position({e.b,e.shift})).r();
            bool bounded=true;
            for(auto v:{e.a,e.b}){double shortest=INFINITY;for(auto ref:neighbors[v])shortest=std::min(shortest,(s.geometry().position(v)-s.position(ref)).r());
                bounded&=edge_length*.5<=o.maximum_displacement_fraction*shortest*(1+1e-10);}
            if(!bounded)continue;
            const auto mid=(s.geometry().position(e.a)+s.position({e.b,e.shift}))/2;bool valid=true;
            std::vector<SurfaceIndex> affected=stars[e.a];affected.insert(affected.end(),stars[e.b].begin(),stars[e.b].end());std::sort(affected.begin(),affected.end());affected.erase(std::unique(affected.begin(),affected.end()),affected.end());
            for(auto tid:affected){const auto& tri=t.triangles[tid];auto mapped=tri.vertices;for(auto& r:mapped)if(r.vertex==e.b){r.vertex=e.a;r.shift=subtractShift(r.shift,e.shift);}
                if(mapped[0]==mapped[1]||mapped[1]==mapped[2]||mapped[2]==mapped[0])continue;
                const auto old=points(s,tri);auto p=old;for(size_t j=0;j<3;++j){const auto r=tri.vertices[j];if(r.vertex==e.a)p[j]+=mid-s.geometry().position(e.a);if(r.vertex==e.b)p[j]+=mid-s.position({e.b,e.shift});}
                const auto no=SurfacePoint::Vector(old[1]-old[0],old[2]-old[0]),nn=SurfacePoint::Vector(p[1]-p[0],p[2]-p[0]);if(SurfacePoint::Scalar(no,nn)<=0||ratio(p)>std::max(o.maximum_shape_ratio,ratio(old))*(1+1e-10)||redistribution_detail::triangleQuality(p[0],p[1],p[2])<o.minimum_quality){valid=false;break;}}
            if(!valid)continue;parent[e.b]=e.a;rebase[e.b]=subtractShift({},e.shift);d.positions[e.a]=mid;d.resolution.target_spacing[e.a]=std::min(d.resolution.target_spacing[e.a],d.resolution.target_spacing[e.b]);
            d.correction[e.a].trust=std::min(d.correction[e.a].trust,d.correction[e.b].trust);d.correction[e.a].damping=std::max(d.correction[e.a].damping,d.correction[e.b].damping);
            d.correction[e.a].longitudinal_trust=std::min(d.correction[e.a].longitudinal_trust,d.correction[e.b].longitudinal_trust);d.correction[e.a].longitudinal_damping=std::max(d.correction[e.a].longitudinal_damping,d.correction[e.b].longitudinal_damping);
            if(d.correction[e.b].mode==CorrectionMode::MeshNormal){d.correction[e.a].mode=CorrectionMode::MeshNormal;d.correction[e.a].reason=SwitchReason::LostAccuracy;}
            if(!d.top.point_basins.empty()){auto& labels=d.top.point_basins[e.a];for(auto image:d.top.point_basins[e.b]){image.shift=add(image.shift,e.shift);labels.push_back(image);}std::sort(labels.begin(),labels.end());labels.erase(std::unique(labels.begin(),labels.end()),labels.end());}
            for(auto tid:affected)for(auto r:t.triangles[tid].vertices)locked[r.vertex]=1;++count;
        }
        if(!count)return false;
        std::vector<SurfaceIndex> compact(n,invalid_surface_index);std::vector<SurfacePoint> positions;ResolutionState resolution=d.resolution;resolution.target_spacing.clear();std::vector<VertexConstraint> constraints;std::vector<VertexCorrectionState> correction;
        for(size_t i=0;i<n;++i)if(parent[i]==i){compact[i]=SurfaceIndex(positions.size());positions.push_back(d.positions[i]);resolution.target_spacing.push_back(d.resolution.target_spacing[i]);constraints.push_back(d.top.constraints[i]);correction.push_back(d.correction[i]);}
        auto remap=[&](PeriodicVertexRef r){r.shift=add(r.shift,rebase[r.vertex]);r.vertex=compact[parent[r.vertex]];return r;};
        std::vector<SurfaceTriangle> triangles;for(auto tri:d.top.triangles){for(auto& r:tri.vertices)r=remap(r);if(tri.vertices[0]==tri.vertices[1]||tri.vertices[1]==tri.vertices[2]||tri.vertices[2]==tri.vertices[0])continue;triangles.push_back(tri);}
        for(auto& line:d.top.line_samples){std::vector<PeriodicVertexRef> refs;for(auto r:line.vertices){r=remap(r);if(refs.empty()||refs.back()!=r)refs.push_back(r);}line.vertices=std::move(refs);}
        if(!d.top.point_basins.empty()){std::vector<std::vector<BasinImage>> labels;for(size_t i=0;i<n;++i)if(parent[i]==i)labels.push_back(std::move(d.top.point_basins[i]));d.top.point_basins=std::move(labels);}
        d.positions=std::move(positions);d.resolution=std::move(resolution);d.correction=std::move(correction);d.top.constraints=std::move(constraints);d.top.triangles=std::move(triangles);
        if(!publish(s,std::move(d),o)){++result.rejected_batches;return false;}result.collapses+=count;return true;
    }
public:
    static PointCollapseResult collapsePoints(SurfaceState& s,const PointCollapseOptions& o);
    static MeshAdaptationResult adapt(SurfaceState& s,const MeshAdaptationOptions& o={}){
        if(s.iterationOpen())throw std::logic_error("QTAIM: remeshing requires a published geometry");
        if(!std::isfinite(o.maximum_displacement_fraction)||o.maximum_displacement_fraction<=0||o.maximum_displacement_fraction>1||!std::isfinite(o.maximum_shape_ratio)||o.maximum_shape_ratio<=1||!std::isfinite(o.collapse_fraction)||o.collapse_fraction<0||o.collapse_fraction>=.5||!std::isfinite(o.minimum_quality)||o.minimum_quality<0||o.minimum_quality>=1||!o.max_rounds||!o.max_operations_per_round||!o.max_spatial_entries||o.max_vertices<s.geometry().size())throw std::invalid_argument("QTAIM: invalid remeshing options");
        MeshAdaptationResult r;
        for(size_t round=0;round<o.max_rounds;++round){const bool collapsed=round==0&&collapseBatch(s,o,r),shaped=shapeBatch(s,o,r);if(!collapsed&&!shaped)break;++r.rounds;}
        for(const auto& t:s.topology()->triangles)r.remaining_bad_triangles+=adaptation_detail::ratio(adaptation_detail::points(s,t))>o.maximum_shape_ratio*(1+1e-10);
        r.limited|=r.remaining_bad_triangles>0&&r.rounds==o.max_rounds;return r;
    }
};
inline MeshAdaptationResult remeshSurface(SurfaceState& s,const MeshAdaptationOptions& o={}){return SurfaceMeshEditor::adapt(s,o);}
} // namespace cpplib::qtaim


#include "QtaimPointCollapse.h"
