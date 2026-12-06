// SPDX-License-Identifier: Apache-2.0
#pragma once

#include <exception>
#include <numbers>
#include <string>
#include <set>
#include <tuple>
#include <unordered_map>
#include "QtaimSurface.h"
#include "QtaimRegularGrid.h"
#include "QtaimRedistribution.h"
#include "QtaimRemeshing.h"
#include "Voronoi.h"

namespace cpplib::qtaim {

enum class InitialMeshingMethod { LegacyFan=0, CentroidFlip=2, RegularGrid=3 };

struct SamplingConfig {
    InitialMeshingMethod method=InitialMeshingMethod::RegularGrid;
    size_t geometric_preparation_iterations=5;
    double geometric_preparation_step_fraction=.2;
    bool check_preparation_diagonals=true;
    std::function<void(const SurfaceState&)> initial_mesh_observer;
    std::function<void(size_t,const SurfaceState&)> preparation_observer;
    double hm=.5,he=.5;
    // Compatibility input for previous callers: a nonzero value sets both hm
    // and he. New code sets hm/he directly and leaves this sentinel at zero.
    double bulk_spacing=0, endpoint_bias=default_endpoint_bias, min_spacing=1e-5;
    double merge_tolerance=1e-7, minimum_quality=.005;
    size_t max_vertices=5000000, max_face_vertices=20000, max_refinement_rounds=32;
    void validate() const {
        if(!std::isfinite(geometric_preparation_step_fraction)||geometric_preparation_step_fraction<=0||geometric_preparation_step_fraction>1)throw std::invalid_argument("QTAIM: invalid preparation displacement fraction");
        if(method!=InitialMeshingMethod::LegacyFan && method!=InitialMeshingMethod::CentroidFlip && method!=InitialMeshingMethod::RegularGrid)
            throw std::invalid_argument("QTAIM: unknown initial meshing method");
        const double mesh_h=bulk_spacing>0?bulk_spacing:hm,edge_h=bulk_spacing>0?bulk_spacing:he;
        if(!std::isfinite(mesh_h)||!std::isfinite(edge_h)||mesh_h<=0||edge_h<=0||min_spacing>std::min(mesh_h,edge_h))throw std::invalid_argument("QTAIM: invalid hm/he");
        if (!std::isfinite(bulk_spacing) || !std::isfinite(endpoint_bias) ||
            !std::isfinite(min_spacing) || !std::isfinite(merge_tolerance) ||
            !std::isfinite(minimum_quality) || bulk_spacing<0 || endpoint_bias<0 ||
            endpoint_bias>=1 || min_spacing<=0 || min_spacing>std::min(mesh_h,edge_h) ||
            merge_tolerance<=0 || merge_tolerance>=min_spacing/4 ||
            minimum_quality<0 || minimum_quality>=1 || !max_vertices ||
            max_face_vertices<4 || !max_refinement_rounds)
            throw std::invalid_argument("QTAIM: invalid sampling configuration");
    }
};

namespace mesh_detail {
struct LineCoordinate {double parameter,target;};
inline std::vector<LineCoordinate> sampleInitialLine(double length,double he,double beta,double minimum,size_t budget){
    const double derivative=1-beta+beta*std::numbers::pi/2,required=std::ceil(length*derivative/he);
    if(!std::isfinite(required)||required>budget||length<=0)throw std::length_error("QTAIM: invalid or oversized initial line");
    size_t n=std::max(size_t{1},size_t(required));
    auto parameter=[&](double u){return (1-beta)*u+.5*beta*(1-std::cos(std::numbers::pi*u));};
    auto spacing=[&](double u){return std::max(minimum,he*(1-beta+beta*std::numbers::pi/2*std::sin(std::numbers::pi*u))/derivative);};
    // The biased line spacing is shortest at the endpoints. Reduce the initial
    // segment count if those segments would be shorter than the minimum.
    size_t lo=1, hi=n;
    while(lo<hi) {
        const auto candidate=lo+(hi-lo+1)/2;
        if(length*parameter(1./candidate)>=minimum) lo=candidate;
        else hi=candidate-1;
    }
    n=lo;
    for(;;){bool resolved=true;for(size_t j=0;j<n;++j)if(length*(parameter(double(j+1)/n)-parameter(double(j)/n))>1.5*std::min(spacing(double(j)/n),spacing(double(j+1)/n))*(1+1e-10)){resolved=false;break;}if(resolved)break;
        if(n>budget/2)throw std::length_error("QTAIM: line sampling budget exceeded");n*=2;}
    std::vector<LineCoordinate> samples;samples.reserve(n+1);double previous=0;
    for(size_t j=0;j<=n;++j){const double u=double(j)/n,t=parameter(u);if(j&&length*(t-previous)<minimum)throw std::runtime_error("QTAIM: initial line spacing below configured minimum");samples.push_back({t,spacing(u)});previous=t;}
    return samples;
}
inline LatticeShift add(const LatticeShift& a,const LatticeShift& b) {
    return subtractShift(a,subtractShift({},b));
}
inline std::pair<EdgeKey,EdgeUse> edge(PeriodicVertexRef a,PeriodicVertexRef b) {
    const auto d=subtractShift(b.shift,a.shift);
    const bool reverse=a.vertex>b.vertex || (a.vertex==b.vertex && d<LatticeShift{});
    if (a==b) throw std::invalid_argument("QTAIM: collapsed periodic edge");
    EdgeKey key=reverse ? EdgeKey{b.vertex,a.vertex,subtractShift({},d)} : EdgeKey{a.vertex,b.vertex,d};
    return {key,{invalid_surface_index,reverse?Orientation::Reverse:Orientation::Forward,reverse?b.shift:a.shift}};
}
template<class T> void unique(std::vector<T>& v,const T& x) {
    if (std::find(v.begin(),v.end(),x)==v.end()) v.push_back(x);
}
inline double quality(const SurfacePoint& a,const SurfacePoint& b,const SurfacePoint& c) {
    const double den=(a-b).rSq()+(b-c).rSq()+(c-a).rSq();
    return den>0 ? 2*std::sqrt(3.)*SurfacePoint::Vector(b-a,c-a).r()/den : 0;
}
inline SurfacePoint translation(const geometry::Cell<double>& cell,const LatticeShift& s) {
    return cell.fracToCart()*SurfacePoint{double(s[0]),double(s[1]),double(s[2])};
}

// Periodic spatial hash; geometric coincidence is checked in Cartesian Angstrom.
// Coordinates alone never justify silently retaining a collapsed edge/face.
class NodeRegistry {
    using Bin=std::array<int64_t,3>;
    struct Hash { size_t operator()(const Bin& b) const noexcept {
        size_t h=0;for(auto x:b) h^=std::hash<int64_t>{}(x)+0x9e3779b9+(h<<6)+(h>>2);return h;
    }};
    const geometry::Cell<double>& cell_;
    double tolerance_;
    Bin counts_{};
    std::unordered_map<Bin,std::vector<SurfaceIndex>,Hash> bins_;
    std::vector<SurfacePoint> fractional_;
public:
    std::vector<SurfacePoint> positions;
    NodeRegistry(const geometry::Cell<double>& cell,double tolerance):cell_(cell),tolerance_(tolerance) {
        const auto inv=cell.cartToFrac();
        for(int i=0;i<3;++i) {
            double norm=0;for(int j=0;j<3;++j) norm+=inv[i*3+j]*inv[i*3+j];
            const double step=tolerance*std::sqrt(norm);
            if (!std::isfinite(step) || step<=0 || step>=.1)
                throw std::invalid_argument("QTAIM: unsuitable cell or merge tolerance");
            counts_[i]=static_cast<int64_t>(std::min(1e12,std::floor(1/step)));
        }
    }
    PeriodicVertexRef get(const SurfacePoint& p) {
        const auto f=cell_.cartToFrac()*p;
        SurfacePoint w;Bin bin;
        for(int i=0;i<3;++i) {
            if (!std::isfinite(f[i]) || std::abs(f[i])>double(std::numeric_limits<int32_t>::max())-2)
                throw std::invalid_argument("QTAIM: invalid periodic vertex coordinate");
            w[i]=f[i]-std::floor(f[i]);
            bin[i]=std::min(counts_[i]-1,static_cast<int64_t>(std::floor(w[i]*counts_[i])));
        }
        for(int x=-1;x<=1;++x) for(int y=-1;y<=1;++y) for(int z=-1;z<=1;++z) {
            Bin b=bin;const int offset[3]={x,y,z};
            for(int i=0;i<3;++i) b[i]=(b[i]+offset[i]+counts_[i])%counts_[i];
            const auto found=bins_.find(b);if(found==bins_.end()) continue;
            for(auto id:found->second) {
                LatticeShift s;for(int i=0;i<3;++i) s[i]=static_cast<int32_t>(std::llround(f[i]-fractional_[id][i]));
                if ((p-positions[id]-translation(cell_,s)).r()<=tolerance_) return {id,s};
            }
        }
        if (positions.size()>=invalid_surface_index) throw std::length_error("QTAIM: node index overflow");
        const auto id=static_cast<SurfaceIndex>(positions.size());
        positions.push_back(cell_.fracToCart()*w);fractional_.push_back(w);bins_[bin].push_back(id);
        LatticeShift s;for(int i=0;i<3;++i) s[i]=static_cast<int32_t>(std::floor(f[i]));
        return {id,s};
    }
};

struct SharedBoundaryRefinement : std::runtime_error {
    std::vector<std::pair<PeriodicVertexRef,PeriodicVertexRef>> edges;
    SharedBoundaryRefinement():std::runtime_error("QTAIM: requests shared boundary refinement"){}
};

struct LocalFace {
    std::vector<size_t> corners;
    using Triangle=std::array<size_t,3>;
    using Edge=std::pair<size_t,size_t>;
    std::vector<PeriodicVertexRef> refs;
    std::vector<SurfacePoint> points;
    std::vector<double> targets;
    std::vector<Triangle> triangles;
    std::set<Edge> boundary;
    static Edge key(size_t a,size_t b) {return std::minmax(a,b);}
    struct Incident {size_t triangle, opposite;};
    std::pmr::map<Edge,std::pmr::vector<Incident>> adjacency(std::pmr::memory_resource* memory=std::pmr::get_default_resource()) const {
        std::pmr::map<Edge,std::pmr::vector<Incident>> result{memory};
        for(size_t t=0;t<triangles.size();++t) for(size_t i=0;i<3;++i)
            result[key(triangles[t][i],triangles[t][(i+1)%3])].push_back({t,triangles[t][(i+2)%3]});
        return result;
    }
    double q(const Triangle& t) const {return quality(points[t[0]],points[t[1]],points[t[2]]);}
    void orient(Triangle& t,const SurfacePoint& normal) const {
        if (SurfacePoint::Scalar(SurfacePoint::Vector(points[t[1]]-points[t[0]],points[t[2]]-points[t[0]]),normal)<0)
            std::swap(t[1],t[2]);
    }
    // Improve the worst of the two elements. Boundary samples remain fixed.
    void improve(const SurfacePoint& normal,const SamplingConfig& config,std::pmr::memory_resource* memory) {
        for(size_t pass=0;pass<512;++pass) {
            const auto edges=adjacency(memory);std::pmr::set<size_t> changed{memory};bool any=false;
            for(const auto& [e,uses]:edges) {
                if (boundary.contains(e) || uses.size()!=2) continue;
                const auto x=uses[0],y=uses[1];
                if (changed.contains(x.triangle) || changed.contains(y.triangle) || x.opposite==y.opposite ||
                    edges.contains(key(x.opposite,y.opposite))) continue;
                const auto a=e.first,b=e.second,c=x.opposite,d=y.opposite;
                const double limit=std::min(config.bulk_spacing,1.5*std::min(targets[c],targets[d]));
                if ((points[c]-points[d]).r()>std::max(limit,(points[a]-points[b]).r())*(1+1e-10)) continue;
                // New diagonal must lie inside the convex quadrilateral.
                const auto sideA=SurfacePoint::Scalar(SurfacePoint::Vector(points[d]-points[c],points[a]-points[c]),normal);
                const auto sideB=SurfacePoint::Scalar(SurfacePoint::Vector(points[d]-points[c],points[b]-points[c]),normal);
                if (!(sideA*sideB<0)) continue;
                Triangle ta{c,d,a},tb{d,c,b};orient(ta,normal);orient(tb,normal);
                if (std::min(q(ta),q(tb))<=std::min(q(triangles[x.triangle]),q(triangles[y.triangle]))+1e-10) continue;
                triangles[x.triangle]=ta;triangles[y.triangle]=tb;
                changed.insert(x.triangle);changed.insert(y.triangle);any=true;
            }
            if(!any) return;
        }
        throw std::runtime_error("QTAIM: face quality improvement did not converge");
    }
    double targetAt(const SurfacePoint& p,size_t boundary_count,const SamplingConfig& config) const {
        double nearest=std::numeric_limits<double>::infinity();
        for(size_t i=0;i<boundary_count;++i) {
            const double d=(p-points[i]).r();
            if(d<=config.merge_tolerance) return targets[i];
            nearest=std::min(nearest,d);
        }
        double weights=0,weighted=0;
        for(size_t i=0;i<boundary_count;++i) {
            const double ratio=nearest/(p-points[i]).r(),w=ratio*ratio*ratio*ratio;
            weights+=w;weighted+=w*targets[i];
        }
        const double trace=weighted/weights,blend=std::min(1.,nearest/config.bulk_spacing);
        return std::clamp(trace+(config.bulk_spacing-trace)*blend,config.min_spacing,config.bulk_spacing);
    }
    template<class AddVertex> void refineLegacy(const SamplingConfig& config,AddVertex&& addVertex,
        std::pmr::memory_resource* memory=std::pmr::get_default_resource()) {
        const size_t boundary_count=points.size();
        SurfacePoint center;for(const auto& p:points) center+=p;center=center/double(points.size());
        const SurfacePoint normal=SurfacePoint::Vector(points[1]-points[0],center-points[0]);
        if (normal.r()==0) throw std::runtime_error("QTAIM: degenerate initial face");
        auto target=[&](const SurfacePoint& p){return targetAt(p,boundary_count,config);};
        auto insert=[&](const SurfacePoint& p) {
            if (points.size()>=config.max_face_vertices) throw std::length_error("QTAIM: face vertex budget exceeded");
            const auto id=points.size();const auto h=target(p);
            refs.push_back({addVertex(p,h),{}});points.push_back(p);targets.push_back(h);return id;
        };
        const auto c=insert(center);
        for(size_t i=0;i<boundary_count;++i) triangles.push_back({i,(i+1)%boundary_count,c});
        for(size_t round=0;round<config.max_refinement_rounds;++round) {
            improve(normal,config,memory);
            const auto edges=adjacency(memory);std::pmr::map<Edge,size_t> mids{memory};
            for(const auto& [e,uses]:edges) {
                if (boundary.contains(e)) continue;
                const double limit=std::min(config.bulk_spacing,1.5*std::min(targets[e.first],targets[e.second]));
                if ((points[e.first]-points[e.second]).r()>limit*(1+1e-10))
                    mids.emplace(e,insert((points[e.first]+points[e.second])/2.));
            }
            if(mids.empty()) {
                for(const auto& t:triangles) if(q(t)<config.minimum_quality)
                    throw std::runtime_error("QTAIM: initial triangle quality below configured minimum");
                return;
            }
            std::pmr::vector<Triangle> next{memory};
            for(const auto& t:triangles) {
                std::array<size_t,3> m{};std::array<bool,3> has{};size_t count=0;
                for(size_t i=0;i<3;++i) if(auto it=mids.find(key(t[i],t[(i+1)%3]));it!=mids.end()) {
                    has[i]=true;m[i]=it->second;++count;
                }
                if(count==0) next.push_back(t);
                else if(count==1) {
                    size_t i=0;while(!has[i])++i;
                    const auto a=t[i],b=t[(i+1)%3],c=t[(i+2)%3];
                    next.push_back({a,m[i],c});next.push_back({m[i],b,c});
                } else if(count==2) {
                    size_t i=0;while(!has[i] || !has[(i+1)%3]) i=(i+1)%3;
                    const auto a=t[i],b=t[(i+1)%3],c=t[(i+2)%3],u=m[i],v=m[(i+1)%3];
                    next.push_back({b,v,u});next.push_back({a,u,c});next.push_back({u,v,c});
                } else {
                    next.push_back({t[0],m[0],m[2]});next.push_back({m[0],t[1],m[1]});
                    next.push_back({m[2],m[1],t[2]});next.push_back({m[0],m[1],m[2]});
                }
            }
            triangles.assign(next.begin(),next.end());
        }
        double ratio=0;
        for(const auto& [e,uses]:adjacency(memory)) if(!boundary.contains(e))
            ratio=std::max(ratio,(points[e.first]-points[e.second]).r()/std::min(config.bulk_spacing,1.5*std::min(targets[e.first],targets[e.second])));
        throw std::runtime_error("QTAIM: face refinement did not converge; vertices="+std::to_string(points.size())+", max spacing ratio="+std::to_string(ratio));
    }
    void flipShorterDiagonals(const SurfacePoint& normal,std::pmr::memory_resource* memory) {
        for(size_t pass=0;pass<512;++pass){const auto edges=adjacency(memory);std::pmr::set<Edge> candidates{memory};std::pmr::set<size_t> changed{memory};bool any=false;
            for(const auto& t:triangles){size_t longest=0;for(size_t k=1;k<3;++k)if((points[t[k]]-points[t[(k+1)%3]]).rSq()>(points[t[longest]]-points[t[(longest+1)%3]]).rSq())longest=k;
                candidates.insert(key(t[longest],t[(longest+1)%3]));}
            for(auto e:candidates){const auto& uses=edges.at(e);if(boundary.contains(e) || uses.size()!=2)continue;const auto x=uses[0],y=uses[1];
                if(changed.contains(x.triangle) || changed.contains(y.triangle) || x.opposite==y.opposite || edges.contains(key(x.opposite,y.opposite)))continue;
                const auto a=e.first,b=e.second,c=x.opposite,d=y.opposite;
                if((points[c]-points[d]).rSq()>=(points[a]-points[b]).rSq()*(1-1e-12))continue;
                const double sa=SurfacePoint::Scalar(SurfacePoint::Vector(points[d]-points[c],points[a]-points[c]),normal),sb=SurfacePoint::Scalar(SurfacePoint::Vector(points[d]-points[c],points[b]-points[c]),normal);
                if(!(sa*sb<0))continue;
                Triangle ta{c,d,a},tb{d,c,b};orient(ta,normal);orient(tb,normal);triangles[x.triangle]=ta;triangles[y.triangle]=tb;
                changed.insert(x.triangle);changed.insert(y.triangle);any=true;
            }
            if(!any)return;
        }
        throw std::runtime_error("QTAIM: centroid-flip diagonal pass budget exceeded");
    }
    void redistributeCentroidPoints(size_t count,const SurfacePoint& normal,const SamplingConfig& config,std::pmr::memory_resource* memory) {
        for(size_t sweep=0;sweep<8;++sweep){const auto edges=adjacency(memory);std::vector<std::vector<size_t>> incident(points.size()),neighbors(points.size());
            for(size_t j=0;j<triangles.size();++j)for(auto v:triangles[j])incident[v].push_back(j);
            for(const auto& [e,uses]:edges){neighbors[e.first].push_back(e.second);neighbors[e.second].push_back(e.first);}
            auto merit=[&](size_t v,const SurfacePoint& p){double score=1.;for(auto j:incident[v]){const auto t=triangles[j];std::array<SurfacePoint,3> a;for(size_t k=0;k<3;++k)a[k]=t[k]==v?p:points[t[k]];
                    if(SurfacePoint::Scalar(SurfacePoint::Vector(a[1]-a[0],a[2]-a[0]),normal)<=0)return 0.;
                    const double hi=std::max({(a[1]-a[0]).r(),(a[2]-a[1]).r(),(a[0]-a[2]).r()}),lo=std::min({(a[1]-a[0]).r(),(a[2]-a[1]).r(),(a[0]-a[2]).r()});
                    score=std::min({score,5*lo/hi,quality(a[0],a[1],a[2])/std::max(config.minimum_quality,1e-15),config.bulk_spacing/hi});}return score;};
            bool moved=false;for(size_t i=count;i<points.size();++i){if(neighbors[i].empty())continue;const double before=merit(i,points[i]);if(before>=1-1e-12)continue;
                SurfacePoint mean;double limit=INFINITY;for(auto v:neighbors[i]){mean+=points[v];limit=std::min(limit,.5*(points[v]-points[i]).r());}mean=mean/double(neighbors[i].size());auto delta=mean-points[i];if(delta.r()>limit)delta=delta*(limit/delta.r());
                auto best=points[i];double score=before;for(double alpha:{1.,.5,.25,.125}){const auto p=points[i]+delta*alpha;const double value=merit(i,p);if(value>score+1e-8){score=value;best=p;}}
                if(score>before+1e-8){points[i]=best;targets[i]=targetAt(best,count,config);moved=true;}}
            if(!moved)return;
        }
    }
    template<class AddVertex> void refineCentroidFlip(const SamplingConfig& config,AddVertex&& addVertex,std::pmr::memory_resource* memory) {
        const size_t count=points.size();const auto origin=points.front();SurfacePoint center,normal;
        for(size_t i=0;i<count;++i){center+=points[i];normal+=SurfacePoint::Vector(points[i]-origin,points[(i+1)%count]-origin);}center=center/double(count);
        if(!(normal.r()>0))throw std::runtime_error("QTAIM: degenerate centroid-flip face");normal=normal/normal.r();
        auto insert=[&](const SurfacePoint& p){if(points.size()>=config.max_face_vertices)throw std::length_error("QTAIM: centroid-flip face vertex budget exceeded");
            for(auto v:points)if((p-v).r()<config.min_spacing)throw std::runtime_error("QTAIM: centroid-flip reached minimum spacing");
            const size_t id=points.size();const double h=targetAt(p,count,config);refs.push_back({addVertex(p,h),{}});points.push_back(p);targets.push_back(h);return id;};
        const auto center_id=insert(center);for(size_t i=0;i<count;++i)triangles.push_back({i,(i+1)%count,center_id});
        for(size_t round=0;round<config.max_refinement_rounds;++round){flipShorterDiagonals(normal,memory);redistributeCentroidPoints(count,normal,config,memory);flipShorterDiagonals(normal,memory);SharedBoundaryRefinement request;
            const auto edges=adjacency(memory);std::pmr::set<size_t> refine{memory};
            for(size_t j=0;j<triangles.size();++j){const auto& t=triangles[j];std::array<double,3> d;bool oversized=false;
                for(size_t k=0;k<3;++k){d[k]=(points[t[k]]-points[t[(k+1)%3]]).r();const double limit=std::min(config.bulk_spacing,1.5*std::min(targets[t[k]],targets[t[(k+1)%3]]));
                    if(d[k]>limit*(1+1e-10)){oversized=true;if(boundary.contains(key(t[k],t[(k+1)%3])))request.edges.push_back({refs[t[k]],refs[t[(k+1)%3]]});}}
                const auto k=size_t(std::max_element(d.begin(),d.end())-d.begin());const auto e=key(t[k],t[(k+1)%3]);
                if(!oversized && d[k]<=5*(*std::min_element(d.begin(),d.end()))*(1+1e-10) && q(t)>=config.minimum_quality)continue;
                refine.insert(j);
                if(boundary.contains(e))request.edges.push_back({refs[e.first],refs[e.second]});
                else for(auto use:edges.at(e))refine.insert(use.triangle);
            }
            if(!request.edges.empty())throw request;
            if(refine.empty())return;
            // Split both sides of the offending interior edge. Otherwise its
            // untouched opposite vertex can prevent every shorter-diagonal flip.
            std::pmr::vector<Triangle> next{memory};
            for(size_t j=0;j<triangles.size();++j){const auto t=triangles[j];if(!refine.contains(j)){next.push_back(t);continue;}
                const auto p=insert((points[t[0]]+points[t[1]]+points[t[2]])/3.);
                next.push_back({t[0],t[1],p});next.push_back({t[1],t[2],p});next.push_back({t[2],t[0],p});}
            triangles.assign(next.begin(),next.end());
        }
        throw std::runtime_error("QTAIM: centroid-flip refinement round budget exceeded");
    }
    template<class AddVertex> void refine(const SamplingConfig& config,AddVertex&& addVertex,
        std::pmr::memory_resource* memory=std::pmr::get_default_resource()) {
        if(config.method==InitialMeshingMethod::RegularGrid){
            const auto count=points.size();regular_grid::Options options;options.hm=config.hm;options.minimum_spacing=config.min_spacing;options.maximum_vertices=config.max_face_vertices;
            auto face=regular_grid::build(points,options);
            for(size_t i=count;i<face.points.size();++i){refs.push_back({addVertex(face.points[i],config.hm),{}});targets.push_back(config.hm);}
            points=std::move(face.points);triangles=std::move(face.triangles);
        }
        else if(config.method==InitialMeshingMethod::CentroidFlip)refineCentroidFlip(config,addVertex,memory);
        else refineLegacy(config,addVertex,memory);
    }

};
} // namespace mesh_detail

struct InitialMeshValidation {
    uint64_t open_basin_edges=0, invalid_triangles=0, invalid_constraints=0;
    double volume=0, expected_volume=0, minimum_quality=1, maximum_edge=0, maximum_triangle_edge_ratio=0;
    std::vector<double> basin_volumes;
    bool volume_matches=false;
    bool ok() const {return !open_basin_edges && !invalid_triangles && !invalid_constraints && volume_matches;}
};

inline InitialMeshValidation validateInitialMesh(const SurfaceState& state,double tolerance=1e-7) {
    using namespace mesh_detail;
    InitialMeshValidation out;const auto& top=*state.topology();
    out.expected_volume=std::abs(state.cell().fracToCart().Det());
    for(const auto& t:top.triangles) {
        const auto a=state.position(t.vertices[0]),b=state.position(t.vertices[1]),c=state.position(t.vertices[2]);
        const double q=quality(a,b,c);out.minimum_quality=std::min(out.minimum_quality,q);
        if (!std::isfinite(q) || q<=0) ++out.invalid_triangles;
        const double shortest=std::min({(a-b).r(),(b-c).r(),(c-a).r()}),longest=std::max({(a-b).r(),(b-c).r(),(c-a).r()});
        out.maximum_edge=std::max(out.maximum_edge,longest);
        out.maximum_triangle_edge_ratio=std::max(out.maximum_triangle_edge_ratio,shortest>0?longest/shortest:std::numeric_limits<double>::infinity());
    }
    for(const auto& basin:top.basins) {
        using PlacedEdge=std::pair<SurfaceIndex,LatticeShift>;
        std::map<PlacedEdge,std::pair<int,int>> edges;double volume=0;
        // A local reference reduces cancellation for translated structures.
        SurfacePoint origin;bool have_origin=false;
        for(const auto& use:basin.surfaces) for(auto id:top.surfaces[use.surface].triangles) {
            const auto& t=top.triangles[id];const double sign=static_cast<int>(use.orientation);
            const auto shift=translation(state.cell(),use.shift);
            const auto a=state.position(t.vertices[0])+shift,b=state.position(t.vertices[1])+shift,c=state.position(t.vertices[2])+shift;
            if(!have_origin) {origin=a;have_origin=true;}
            volume+=sign*SurfacePoint::Scalar(a-origin,SurfacePoint::Vector(b-origin,c-origin))/6.;
            for(const auto& e:t.edges) {
                auto& count=edges[{e.edge,add(e.shift,use.shift)}];++count.first;
                count.second+=int(use.orientation)*int(e.orientation);
            }
        }
        for(const auto& [key,count]:edges) if(count.first!=2 || count.second!=0) ++out.open_basin_edges;
        if(!std::isfinite(volume) || volume<=0) ++out.invalid_triangles;
        out.basin_volumes.push_back(volume);out.volume+=volume;
    }
    if(top.constraints.size()!=top.vertices.size() || state.resolution().target_spacing.size()!=top.vertices.size())
        ++out.invalid_constraints;
    if (top.skeleton) {
        for(const auto& c:top.constraints) {
            const size_t count=c.kind==VertexKind::JunctionNode ? top.skeleton->nodes.size() :
                c.kind==VertexKind::JunctionCurve ? top.skeleton->lines.size() : top.skeleton->patches.size();
            if(c.owner>=count) ++out.invalid_constraints;
        }
        if(top.line_samples.size()!=top.skeleton->lines.size()) ++out.invalid_constraints;
        else if(top.point_basins.empty()) {
            std::map<EdgeKey,SurfaceIndex> edges;
            for(size_t i=0;i<top.edges.size();++i) edges.emplace(top.edges[i].key,static_cast<SurfaceIndex>(i));
            for(size_t line=0;line<top.line_samples.size();++line) {
                const auto& refs=top.line_samples[line].vertices;
                if(refs.size()<2) {++out.invalid_constraints;continue;}
                const auto& original=top.skeleton->lines[line].nodes;
                if(refs.front()!=PeriodicVertexRef{original.a,{}} || refs.back()!=PeriodicVertexRef{original.b,original.shift})
                    ++out.invalid_constraints;
                for(size_t i=0;i<refs.size();++i) {
                    if(refs[i].vertex>=top.constraints.size()) {++out.invalid_constraints;continue;}
                    const auto c=top.constraints[refs[i].vertex];
                    if(i>0 && i+1<refs.size() && c!=VertexConstraint{VertexKind::JunctionCurve,static_cast<SurfaceIndex>(line)})
                        ++out.invalid_constraints;
                    if(i+1<refs.size()) {
                        const auto found=edges.find(edge(refs[i],refs[i+1]).first);
                        if(found==edges.end()) ++out.invalid_constraints;
                        else if(top.edges[found->second].triangles.size()!=top.skeleton->lines[line].basins.size()) ++out.invalid_constraints;
                    }
                }
            }
        }
    }
    out.volume_matches=std::isfinite(out.volume) && std::abs(out.volume-out.expected_volume)<=tolerance*std::max(1.,out.expected_volume);
    return out;
}

// Import only complete periodic partitions. Faces retain the original cyclic
// half-edge order; no connectivity is reconstructed from a point cloud.
inline SurfaceState initializeSurface(const voronoi::VoronoiContext& context,
    const geometry::Cell<double>& cell,const std::vector<StableAtomId>& atoms,
    const SamplingConfig& input={},uint64_t frame=0,voronoi::WorkerPool* pool=nullptr) {
    using namespace mesh_detail;
    input.validate();auto config=input;if(config.bulk_spacing>0){config.hm=config.he=config.bulk_spacing;}config.bulk_spacing=config.hm;
    const bool adaptive_boundary=config.method==InitialMeshingMethod::CentroidFlip;
    if(!context.use_pbc || atoms.empty() || atoms.size()!=context.cells.size())
        throw std::invalid_argument("QTAIM: importer requires a full periodic partition and stable atom IDs");
    for(size_t i=0;i<9;++i) if(std::abs(context.grid.frac_to_cart()[i]-cell.fracToCart()[i])>1e-10)
        throw std::invalid_argument("QTAIM: importer cell differs from Voronoi context");
    SurfaceBuilder builder(atoms);NodeRegistry nodes(cell,config.merge_tolerance);
    struct Face {InterfaceKey key;std::vector<PeriodicVertexRef> boundary;size_t copies=1;};
    std::vector<Face> faces;std::map<InterfaceKey,size_t> face_ids;
    for(size_t a=0;a<atoms.size();++a) {
        const auto& source=context.cells[a];
        if(!source.active || source.topo.face.size()<4) throw std::invalid_argument("QTAIM: incomplete Voronoi partition");
        for(size_t i=0;i<source.topo.face.size();++i) {
            const auto& polygon=source.topo.face.data()[i];
            if((polygon._pad&1) || polygon.other_cell>=atoms.size())
                throw std::invalid_argument("QTAIM: seed or external face in periodic partition");
            const auto shift=polygon.other_shift.get_shift();
            const auto canonical=canonicalInterface(atoms[a],atoms[polygon.other_cell],{shift[0],shift[1],shift[2]});
            std::vector<PeriodicVertexRef> boundary;auto h=polygon.first_edge_id;
            do {
                if(h>=source.topo.edge.size() || boundary.size()>source.topo.edge.size())
                    throw std::invalid_argument("QTAIM: broken polygon half-edge cycle");
                const auto& e=source.topo.edge.get_by_id(h);
                if(e.origin_vertex_id>=source.topo.vert.size()) throw std::invalid_argument("QTAIM: invalid polygon vertex");
                boundary.push_back(nodes.get(source.topo.vert.get_by_id(e.origin_vertex_id).pos+translation(cell,canonical.rebase)));
                h=e.next_edge_id;
            } while(h!=polygon.first_edge_id);
            if(boundary.size()<3) throw std::invalid_argument("QTAIM: degenerate polygon");
            if(canonical.orientation==Orientation::Reverse) std::reverse(boundary.begin(),boundary.end());
            for(size_t j=0;j<boundary.size();++j) {
                if(boundary[j]==boundary[(j+1)%boundary.size()]) throw std::invalid_argument("QTAIM: collapsed polygon edge at merge tolerance");
                for(size_t k=0;k<j;++k) if(boundary[j]==boundary[k]) throw std::invalid_argument("QTAIM: repeated polygon corner");
            }
            if(auto it=face_ids.find(canonical.key);it!=face_ids.end()) {
                auto& face=faces[it->second];
                if(face.boundary.size()!=boundary.size()) throw std::invalid_argument("QTAIM: reciprocal face vertex mismatch");
                const auto start=std::find(boundary.begin(),boundary.end(),face.boundary[0]);
                if(start==boundary.end()) throw std::invalid_argument("QTAIM: reciprocal face placement mismatch");
                for(size_t k=0;k<boundary.size();++k) if(face.boundary[k]!=boundary[(size_t(start-boundary.begin())+k)%boundary.size()])
                    throw std::invalid_argument("QTAIM: reciprocal face winding mismatch");
                ++face.copies;
            } else {face_ids.emplace(canonical.key,faces.size());faces.push_back({canonical.key,std::move(boundary),1});}
        }
    }
    auto skeleton=std::make_shared<SurfaceSkeleton>();skeleton->nodes.resize(nodes.positions.size());
    std::map<EdgeKey,SurfaceIndex> line_ids;
    for(const auto& face:faces) {
        if(face.copies!=2) throw std::invalid_argument("QTAIM: interface requires exactly two reciprocal placements");
        const auto surface=builder.addInterface(face.key.a,face.key.b,face.key.shift);
        const auto patch=static_cast<SurfaceIndex>(skeleton->patches.size());
        SkeletonPatch p{surface,face.boundary,{}};
        for(size_t i=0;i<face.boundary.size();++i) {
            const auto ref=face.boundary[i];auto& node=skeleton->nodes[ref.vertex];
            unique(node.patches,patch);
            unique(node.basins,BasinImage{face.key.a,subtractShift({},ref.shift)});
            unique(node.basins,BasinImage{face.key.b,subtractShift(face.key.shift,ref.shift)});
            auto [key,use]=edge(ref,face.boundary[(i+1)%face.boundary.size()]);
            const auto [it,inserted]=line_ids.emplace(key,static_cast<SurfaceIndex>(skeleton->lines.size()));
            if(inserted) skeleton->lines.push_back({key,{},{}});
            const auto line_id=it->second;auto& line=skeleton->lines[line_id];
            unique(line.patches,patch);
            unique(line.basins,BasinImage{face.key.a,subtractShift({},use.shift)});
            unique(line.basins,BasinImage{face.key.b,subtractShift(face.key.shift,use.shift)});
            unique(skeleton->nodes[key.a].lines,line_id);unique(skeleton->nodes[key.b].lines,line_id);
            p.lines.push_back({line_id,use.orientation,use.shift});
        }
        skeleton->patches.push_back(std::move(p));
    }
    std::vector<SurfacePoint> positions=nodes.positions;
    std::vector<double> targets(positions.size(),config.bulk_spacing);
    const double max_derivative=1-config.endpoint_bias+config.endpoint_bias*std::numbers::pi/2;
    const double endpoint_target=std::max(config.min_spacing,config.he*(1-config.endpoint_bias)/max_derivative);
    for(size_t i=0;i<positions.size();++i) {
        if(skeleton->nodes[i].basins.size()<4) throw std::runtime_error("QTAIM: initial node has fewer than four basin images");
        targets[i]=endpoint_target;
        builder.addVertex(positions[i],{VertexKind::JunctionNode,static_cast<SurfaceIndex>(i)},targets[i]);
    }
    auto addVertex=[&](const SurfacePoint& p,VertexConstraint c,double h) {
        if(positions.size()>=config.max_vertices || positions.size()>=invalid_surface_index)
            throw std::length_error("QTAIM: global mesh vertex budget exceeded");
        const auto id=builder.addVertex(p,c,h);positions.push_back(p);targets.push_back(h);return id;
    };
    if(positions.size()>config.max_vertices) throw std::length_error("QTAIM: node budget exceeded");
    std::vector<LineSampling> samples(skeleton->lines.size());
    for(size_t i=0;i<skeleton->lines.size();++i) {
        const auto& line=skeleton->lines[i];const auto key=line.nodes;
        if(line.basins.size()<3) throw std::runtime_error("QTAIM: initial line has fewer than three basin images");
        const auto a=positions[key.a],b=positions[key.b]+translation(cell,key.shift);
        const double length=(b-a).r();
        if(length<=config.merge_tolerance)throw std::length_error("QTAIM: degenerate initial line");
        const auto coordinates=sampleInitialLine(length,config.he,config.endpoint_bias,config.min_spacing,config.max_vertices);
        auto& out=samples[i].vertices;out.push_back({key.a,{}});
        for(size_t j=1;j<coordinates.size();++j){const auto sample=coordinates[j];
            if(j+1==coordinates.size())out.push_back({key.b,key.shift});
            else out.push_back({addVertex(a+(b-a)*sample.parameter,{VertexKind::JunctionCurve,static_cast<SurfaceIndex>(i)},sample.target),{}});
        }
    }

    if(adaptive_boundary){
        std::vector<double> radius(skeleton->nodes.size(),std::numeric_limits<double>::infinity());
        for(const auto& line:samples){const auto& r=line.vertices;const double length=(positions[r.back().vertex]+translation(cell,r.back().shift)-positions[r.front().vertex]-translation(cell,r.front().shift)).r();
            radius[r.front().vertex]=std::min(radius[r.front().vertex],.2*length);radius[r.back().vertex]=std::min(radius[r.back().vertex],.2*length);
            for(size_t side=0;side<2;++side){const auto a=side?r.back():r.front(),b=side?r[r.size()-2]:r[1];
            radius[a.vertex]=std::min(radius[a.vertex],(positions[b.vertex]+translation(cell,b.shift)-positions[a.vertex]-translation(cell,a.shift)).r());}}
        for(size_t l=0;l<samples.size();++l){auto& r=samples[l].vertices;for(size_t side=0;side<2;++side){const size_t i=side?r.size()-1:0,j=side?r.size()-2:1;const auto a=r[i],b=r[j];
            const auto pa=positions[a.vertex]+translation(cell,a.shift),pb=positions[b.vertex]+translation(cell,b.shift);const double d=(pb-pa).r(),h=radius[a.vertex];
            if(d<=h*(1+1e-6))continue;
            if(h<config.min_spacing || d-h<config.min_spacing)throw std::runtime_error("QTAIM: shared corner radius below minimum spacing");
            const auto p=pa+(pb-pa)*(h/d);const auto id=addVertex(p,{VertexKind::JunctionCurve,static_cast<SurfaceIndex>(l)},std::min(targets[a.vertex],targets[b.vertex]));
            r.insert(r.begin()+(side?r.size()-1:1),{id,{}});}}
    }
    // Prepare locally; all changes to a shared line are applied only after join.
    struct FaceScratch {std::pmr::memory_resource* memory;};
    size_t base=positions.size();
    auto prepareFace=[&](size_t p,FaceScratch& scratch){LocalFace face;const auto& patch=skeleton->patches[p];
        for(const auto& use:patch.lines){auto refs=samples[use.line].vertices;if(use.orientation==Orientation::Reverse)std::reverse(refs.begin(),refs.end());refs.pop_back();
            for(auto ref:refs){ref.shift=add(ref.shift,use.shift);if(ref.vertex<skeleton->nodes.size())face.corners.push_back(face.refs.size());
                face.refs.push_back(ref);face.points.push_back(positions[ref.vertex]+translation(cell,ref.shift));face.targets.push_back(targets[ref.vertex]);}}
        if(config.method!=InitialMeshingMethod::RegularGrid)for(size_t i=0;i<face.refs.size();++i)face.boundary.insert(LocalFace::key(i,(i+1)%face.refs.size()));
        if(face.refs.size()>=config.max_face_vertices)throw std::length_error("QTAIM: boundary exceeds face vertex budget");
        size_t interior=0;face.refine(config,[&](const SurfacePoint&,double){if(base+interior>=invalid_surface_index)throw std::length_error("QTAIM: face index overflow");return static_cast<SurfaceIndex>(base+interior++);},scratch.memory);
        return face;
    };
    if(adaptive_boundary){
        std::vector<uint8_t> verified(skeleton->patches.size());bool ready=false;
        for(size_t round=0;round<config.max_refinement_rounds;++round){base=positions.size();std::set<EdgeKey> requests;
            for(size_t first=0;first<skeleton->patches.size();first+=128){const size_t count=std::min(size_t{128},skeleton->patches.size()-first);std::vector<std::exception_ptr> errors(count);
                auto check=[&](size_t j,FaceScratch& scratch){if(verified[first+j])return;try{prepareFace(first+j,scratch);verified[first+j]=1;}catch(...){errors[j]=std::current_exception();}};
                if(pool)pool->parallel_for<FaceScratch>(count,[](voronoi::WorkerContext& c){return FaceScratch{c.memory};},check,"qtaim.faces.preview");
                else{FaceScratch scratch{std::pmr::get_default_resource()};for(size_t j=0;j<count;++j)check(j,scratch);}
                for(const auto& error:errors)if(error)try{std::rethrow_exception(error);}catch(const SharedBoundaryRefinement& e){for(auto pair:e.edges)requests.insert(edge(pair.first,pair.second).first);}
            }
            if(requests.empty()){ready=true;break;}
            std::set<SurfaceIndex> corner_nodes;for(const auto& e:requests){if(e.a<skeleton->nodes.size())corner_nodes.insert(e.a);if(e.b<skeleton->nodes.size())corner_nodes.insert(e.b);}
            for(const auto& line:samples){const auto& r=line.vertices;if(corner_nodes.contains(r.front().vertex))requests.insert(edge(r[0],r[1]).first);
                if(corner_nodes.contains(r.back().vertex))requests.insert(edge(r[r.size()-2],r.back()).first);}
            size_t inserted=0;for(size_t l=0;l<samples.size();++l){auto old=std::move(samples[l].vertices);auto& out=samples[l].vertices;
                for(size_t j=0;j+1<old.size();++j){out.push_back(old[j]);const auto [k,use]=edge(old[j],old[j+1]);if(!requests.contains(k))continue;
                    const auto a=positions[k.a],b=positions[k.b]+translation(cell,k.shift);if((b-a).r()/2<config.min_spacing)throw std::runtime_error("QTAIM: shared refinement reached minimum spacing");
                    const auto id=addVertex((a+b)/2.,{VertexKind::JunctionCurve,static_cast<SurfaceIndex>(l)},(targets[k.a]+targets[k.b])/2);out.push_back({id,use.shift});++inserted;
                    for(auto p:skeleton->lines[l].patches)verified[p]=0;}
                out.push_back(old.back());}
            if(!inserted)throw std::logic_error("QTAIM: requested an unknown shared boundary segment");
        }
        if(!ready)throw std::runtime_error("QTAIM: shared refinement round budget exceeded");
    }
    base=positions.size();
    for(size_t first=0;first<skeleton->patches.size();first+=128) {
        const size_t count=std::min(size_t{128},skeleton->patches.size()-first);
        std::vector<LocalFace> prepared(count);
        std::vector<std::exception_ptr> errors(count);
        auto prepare=[&](size_t index,FaceScratch& scratch){try{prepared[index]=prepareFace(first+index,scratch);}catch(...){errors[index]=std::current_exception();}};
        if(pool) pool->parallel_for<FaceScratch>(count,[](voronoi::WorkerContext& worker){return FaceScratch{worker.memory};},prepare,"qtaim.faces");
        else {FaceScratch scratch{std::pmr::get_default_resource()};for(size_t i=0;i<count;++i) prepare(i,scratch);}
        for(const auto& error:errors) if(error) std::rethrow_exception(error);
        for(size_t index=0;index<count;++index) {
            const size_t p=first+index;auto& face=prepared[index];const auto surface=skeleton->patches[p].surface;
            std::vector<SurfaceIndex> interior;
            for(size_t i=0;i<face.refs.size();++i) if(face.refs[i].vertex>=base)
                interior.push_back(addVertex(face.points[i],{VertexKind::FaceInterior,static_cast<SurfaceIndex>(p)},face.targets[i]));
            for(auto& ref:face.refs) if(ref.vertex>=base) ref.vertex=interior.at(ref.vertex-base);
            for(const auto& t:face.triangles) builder.addTriangle(surface,{face.refs[t[0]],face.refs[t[1]],face.refs[t[2]]});
        }
    }
    builder.setSkeleton(std::move(skeleton),std::move(samples));
    builder.setResolutionProfile(config.hm,config.endpoint_bias,config.min_spacing,config.he);
    auto state=builder.finish(cell,frame);const auto report=validateInitialMesh(state);
    if(!report.ok()) throw std::runtime_error("QTAIM: initial mesh is not a closed oriented periodic partition");
    for(size_t i=0;i<atoms.size();++i) if(std::abs(report.basin_volumes[i]-context.cells[i].meta.volume)>1e-7*std::max(1.,context.cells[i].meta.volume))
        throw std::runtime_error("QTAIM: imported basin volume differs from raw polyhedron");
    if(config.initial_mesh_observer)config.initial_mesh_observer(state);
    if(config.geometric_preparation_iterations){
        GeometryRedistributionOptions preparation;preparation.iterations=config.geometric_preparation_iterations;
        preparation.step_fraction=config.geometric_preparation_step_fraction;preparation.move_curves=false;
        preparation.minimum_quality=config.minimum_quality;
        preparation.maximum_edge=config.method==InitialMeshingMethod::RegularGrid?std::numeric_limits<double>::infinity():config.hm;
        preparation.maximum_shape_ratio=(config.method==InitialMeshingMethod::LegacyFan||config.method==InitialMeshingMethod::RegularGrid)?std::numeric_limits<double>::infinity():5.;
        preparation.observer=config.preparation_observer;redistributeGeometry(state,preparation,pool);
        const auto prepared=validateInitialMesh(state);
        if(!prepared.ok())throw std::runtime_error("QTAIM: geometric preparation invalidated the periodic partition");
        for(size_t i=0;i<atoms.size();++i)if(std::abs(prepared.basin_volumes[i]-context.cells[i].meta.volume)>1e-7*std::max(1.,context.cells[i].meta.volume))
            throw std::runtime_error("QTAIM: geometric preparation changed an initial Voronoi volume");
    }
    if(config.check_preparation_diagonals){
        MeshAdaptationOptions options;options.collapse_fraction=0;options.split_long_edges=false;
        options.minimum_quality=config.minimum_quality;
        auto candidate=state.copyForFrame(state.cell(),state.frame());
        if (remeshSurface(candidate,options).changed()) {
            const auto checked=validateInitialMesh(candidate);
            bool volumes_match=checked.ok();
            for(size_t i=0;i<atoms.size()&&volumes_match;++i) {
                const double expected=context.cells[i].meta.volume;
                volumes_match=std::abs(checked.basin_volumes[i]-expected)<=1e-7*std::max(1.,expected);
            }
            if (volumes_match) state=std::move(candidate);
        }
    }
    return state;
}

// Transactional subdivision: rebuild incidence and publish a new generation.
// The old state/skeleton remain available to readers; all periodic edge uses split together.
inline SurfaceState splitSurfaceEdge(const SurfaceState& state,SurfaceIndex edge_id) {
    using namespace mesh_detail;
    if(state.iterationOpen()) throw std::logic_error("QTAIM: cannot subdivide an unfinished iteration");
    const auto& top=*state.topology();const auto& e=top.edges.at(edge_id);
    if(!top.skeleton) throw std::invalid_argument("QTAIM: subdivision requires skeleton metadata");
    VertexConstraint owner;bool on_line=false;auto samples=top.line_samples;
    for(size_t line=0;line<samples.size();++line) {
        auto& refs=samples[line].vertices;
        for(size_t i=0;i+1<refs.size();++i) {
            const auto [k,use]=edge(refs[i],refs[i+1]);
            if(k!=e.key) continue;
            if(on_line) throw std::logic_error("QTAIM: edge belongs to multiple skeleton lines");
            owner={VertexKind::JunctionCurve,static_cast<SurfaceIndex>(line)};on_line=true;
            refs.insert(refs.begin()+i+1,{static_cast<SurfaceIndex>(top.vertices.size()),use.shift});break;
        }
    }
    if(!on_line) {
        if(e.triangles.empty()) throw std::invalid_argument("QTAIM: unused mesh edge");
        const auto surface=top.triangles[e.triangles[0]].surface;
        const auto found=std::find_if(top.skeleton->patches.begin(),top.skeleton->patches.end(),[&](const auto& p){return p.surface==surface;});
        if(found==top.skeleton->patches.end()) throw std::logic_error("QTAIM: missing patch");
        owner={VertexKind::FaceInterior,static_cast<SurfaceIndex>(found-top.skeleton->patches.begin())};
        for(auto t:e.triangles) if(top.triangles[t].surface!=surface) throw std::logic_error("QTAIM: unlabelled junction edge");
    }
    std::vector<StableAtomId> atoms;for(const auto& b:top.basins) atoms.push_back(b.atom);
    SurfaceBuilder builder(atoms);
    for(size_t i=0;i<top.vertices.size();++i) builder.addVertex(state.geometry().position(i),top.constraints[i],state.resolution().target_spacing[i],state.geometry().normal(i));
    const auto point=(state.geometry().position(e.key.a)+state.position({e.key.b,e.key.shift}))/2.;
    const auto mid=builder.addVertex(point,owner,(state.resolution().target_spacing[e.key.a]+state.resolution().target_spacing[e.key.b])/2);
    for(const auto& s:top.surfaces) builder.addInterface(s.key.a,s.key.b,s.key.shift);
    for(const auto& t:top.triangles) {
        size_t side=3;for(size_t i=0;i<3;++i) if(t.edges[i].edge==edge_id) {side=i;break;}
        if(side==3) builder.addTriangle(t.surface,t.vertices);
        else {
            const auto a=t.vertices[side],b=t.vertices[(side+1)%3],c=t.vertices[(side+2)%3];
            const PeriodicVertexRef m{mid,t.edges[side].shift};
            builder.addTriangle(t.surface,{a,m,c});builder.addTriangle(t.surface,{m,b,c});
        }
    }
    if(top.generation==std::numeric_limits<uint64_t>::max()) throw std::overflow_error("QTAIM: mesh generation overflow");
    builder.reuseSkeleton(state,std::move(samples),top.generation+1);
    if(state.resolution().bulk_spacing>0) builder.setResolutionProfile(state.resolution().bulk_spacing,
        state.resolution().endpoint_bias,state.resolution().min_spacing,state.resolution().edge_spacing);
    auto correction=state.correction();
    VertexCorrectionState added;
    if(owner.kind!=VertexKind::FaceInterior) added.mode=CorrectionMode::Joint;
    if(owner.kind==VertexKind::JunctionCurve) added.trust=.25;
    else if(correction[e.key.a].mode==CorrectionMode::MeshNormal || correction[e.key.b].mode==CorrectionMode::MeshNormal)
        added={CorrectionMode::MeshNormal,SwitchReason::LostAccuracy};
    correction.push_back(added);builder.setCorrectionState(std::move(correction));
    if(!top.point_basins.empty()){auto labels=top.point_basins;auto right=labels[e.key.b];for(auto& image:right)image.shift=add(image.shift,e.key.shift);std::sort(right.begin(),right.end());std::vector<BasinImage> mid_labels;std::set_intersection(labels[e.key.a].begin(),labels[e.key.a].end(),right.begin(),right.end(),std::back_inserter(mid_labels));if(mid_labels.size()<2)throw std::logic_error("QTAIM: split edge has fewer than two common memberships");labels.push_back(std::move(mid_labels));builder.setPointBasins(std::move(labels));}
    return builder.finish(state.cell(),state.frame());
}
} // namespace cpplib::qtaim
