// SPDX-License-Identifier: Apache-2.0
#pragma once
#include <numeric>
#include <optional>
#include <span>
#include <type_traits>
#include "QtaimSurface.h"
#include "QtaimLebedevData.h"
#include "WorkerPool.h"

namespace cpplib::qtaim {
namespace integration_detail {
inline double dot(const SurfacePoint& a,const SurfacePoint& b){return SurfacePoint::Scalar(a,b);}
inline SurfacePoint cross(const SurfacePoint& a,const SurfacePoint& b){return SurfacePoint::Vector(a,b);}
inline bool finite(const SurfacePoint& p){for(size_t k=0;k<3;++k)if(!std::isfinite(p[k]))return false;return true;}
struct Sum {double value=0,correction=0;void add(double x){const double y=x-correction,t=value+y;correction=(t-value)-y;value=t;}};
template<class Fn> void parallel(voronoi::WorkerPool* pool,size_t n,const Fn& fn,std::string_view phase) {
    struct Scratch {};
    if(pool)pool->parallel_for<Scratch>(n,[]{return Scratch{};},[&](size_t i,Scratch&){fn(i);},phase);
    else for(size_t i=0;i<n;++i)fn(i);
}
}

struct GaussNode {double x,weight;};
inline std::vector<GaussNode> gaussLegendre01(size_t order) {
    if(!order||order>1024)throw std::invalid_argument("QTAIM: Gauss order must be in 1..1024");
    std::vector<GaussNode> nodes(order);
    auto legendre=[&](double x){double p=1,previous=0;for(size_t j=1;j<=order;++j){const double next=((2*j-1)*x*p-(j-1)*previous)/j;previous=p;p=next;}
        return std::pair{p,double(order)*(x*p-previous)/(x*x-1)};};
    for(size_t i=0;i<(order+1)/2;++i){double z=std::cos(std::numbers::pi*(i+.75)/(order+.5));bool converged=false;
        for(size_t k=0;k<64;++k){const auto [p,derivative]=legendre(z);const double delta=p/derivative;z-=delta;
            if(std::abs(delta)<=8*std::numeric_limits<double>::epsilon()){converged=true;break;}}
        if(!converged)throw std::runtime_error("QTAIM: Gauss node did not converge");
        const auto [p,derivative]=legendre(z);const double weight=1/((1-z*z)*derivative*derivative);
        nodes[i]={(1-z)*.5,weight};nodes[order-1-i]={(1+z)*.5,weight};
    }return nodes;
}
struct AngularNode {SurfacePoint direction;double weight;}; // Weights include dOmega, sum = 4*pi.
class AngularQuadrature {
    std::shared_ptr<const std::vector<AngularNode>> nodes_;
public:
    explicit AngularQuadrature(std::vector<AngularNode> nodes):nodes_(std::make_shared<const std::vector<AngularNode>>(std::move(nodes))) {
        if(nodes_->empty())throw std::invalid_argument("QTAIM: empty angular quadrature");integration_detail::Sum total;
        for(const auto& n:*nodes_){if(!integration_detail::finite(n.direction)||std::abs(n.direction.r()-1)>1e-10||!std::isfinite(n.weight))
                throw std::invalid_argument("QTAIM: invalid angular node");total.add(n.weight);}
        // Some higher-order Lebedev rules have negative weights; do not forbid them.
        if(!std::isfinite(total.value)||std::abs(total.value-4*std::numbers::pi)>1e-10*4*std::numbers::pi)throw std::invalid_argument("QTAIM: angular weights must sum to 4*pi");
    }
    const std::vector<AngularNode>& nodes()const noexcept{return *nodes_;}
};
inline AngularQuadrature productSphereQuadrature(size_t polar_order=32,size_t azimuth_count=64) {
    if(azimuth_count<4||azimuth_count>65536||polar_order>1000000/azimuth_count)throw std::invalid_argument("QTAIM: invalid angular grid size");
    const auto polar=gaussLegendre01(polar_order);std::vector<AngularNode> nodes;nodes.reserve(polar_order*azimuth_count);
    const double delta=2*std::numbers::pi/double(azimuth_count);
    for(auto n:polar){const double z=2*n.x-1,r=std::sqrt(std::max(0.,1-z*z));for(size_t j=0;j<azimuth_count;++j){const double phi=(j+.5)*delta;
            nodes.push_back({{r*std::cos(phi),r*std::sin(phi),z},2*n.weight*delta});}}
    return AngularQuadrature(std::move(nodes));
}
inline constexpr size_t default_lebedev_nodes = 974;
inline constexpr size_t default_radial_order = 12;

inline AngularQuadrature lebedevQuadrature(size_t count = default_lebedev_nodes) {
    using namespace integration_detail;
    std::span<const LebedevOrbit> orbits;
    switch (count) {
        case 110: orbits = lebedev_17; break;
        case 194: orbits = lebedev_23; break;
        case 302: orbits = lebedev_29; break;
        case 434: orbits = lebedev_35; break;
        case 590: orbits = lebedev_41; break;
        case 770: orbits = lebedev_47; break;
        case 974: orbits = lebedev_53; break;
    }
    if (!orbits.empty()) {
        std::vector<AngularNode> nodes;
        nodes.reserve(count);
        for (const auto& orbit : orbits) {
            auto coordinates = orbit.coordinates;
            do {
                const auto [x, y, z] = coordinates;
                for (int sx = x == 0 ? 1 : -1; sx <= 1; sx += 2)
                    for (int sy = y == 0 ? 1 : -1; sy <= 1; sy += 2)
                        for (int sz = z == 0 ? 1 : -1; sz <= 1; sz += 2)
                            nodes.push_back({{sx * x, sy * y, sz * z}, 4 * std::numbers::pi * orbit.weight});
            } while (std::next_permutation(coordinates.begin(), coordinates.end()));
        }
        if (nodes.size() != count) throw std::logic_error("QTAIM: invalid Lebedev orbit size");
        return AngularQuadrature(std::move(nodes));
    }
    if(count!=6&&count!=14&&count!=26)throw std::invalid_argument("QTAIM: unsupported Lebedev node count");
    std::vector<AngularNode> nodes;const double scale=4*std::numbers::pi;
    const double axis=count==6?1./6:count==14?1./15:1./21;
    for(size_t k=0;k<3;++k)for(double sign:{-1.,1.}){SurfacePoint p;p[k]=sign;nodes.push_back({p,scale*axis});}
    if(count>=14){const double a=1/std::sqrt(3.),weight=count==14?3./40:9./280;
        for(double x:{-a,a})for(double y:{-a,a})for(double z:{-a,a})nodes.push_back({{x,y,z},scale*weight});}
    if(count==26){const double a=1/std::sqrt(2.);for(size_t zero=0;zero<3;++zero)for(double x:{-a,a})for(double y:{-a,a}){
            SurfacePoint p;p[(zero+1)%3]=x;p[(zero+2)%3]=y;nodes.push_back({p,scale*4./105});}}
    return AngularQuadrature(std::move(nodes));
}

enum class BoundaryHitStatus { Hit, Missing, BudgetExceeded };
struct BoundaryHit {BoundaryHitStatus status=BoundaryHitStatus::Missing;double radius=std::numeric_limits<double>::quiet_NaN();SurfaceIndex triangle=invalid_surface_index;size_t triangle_tests=0;};
enum class BasinPointLocation { Outside, Inside, Boundary };

// Owns an immutable geometry snapshot in the nucleus frame. PBC adapters must
// unwrap the shell before construction; no minimum-image operation is done on rays.
class BasinBoundary {
public:
    using Triangle=std::array<SurfaceIndex,3>;
private:
    struct Face {SurfacePoint a,e1,e2,low,high;};
    struct Node {SurfacePoint low,high;size_t begin=0,end=0,left=0,right=0;};
    SurfacePoint nucleus_;StableAtomId atom_;uint64_t generation_;
    std::vector<Face> faces_;std::vector<Node> nodes_;std::vector<SurfaceIndex> order_;
    double signed_volume_=0,tolerance_=1e-10;
    bool checked_closed_;
    size_t build(size_t begin,size_t end) {
        const auto id=nodes_.size();nodes_.push_back({{INFINITY,INFINITY,INFINITY},{-INFINITY,-INFINITY,-INFINITY},begin,end});
        for(size_t i=begin;i<end;++i)for(size_t k=0;k<3;++k){nodes_[id].low[k]=std::min(nodes_[id].low[k],faces_[order_[i]].low[k]);nodes_[id].high[k]=std::max(nodes_[id].high[k],faces_[order_[i]].high[k]);}
        if(end-begin>8){size_t axis=0;for(size_t k=1;k<3;++k)if(nodes_[id].high[k]-nodes_[id].low[k]>nodes_[id].high[axis]-nodes_[id].low[axis])axis=k;
            const auto mid=(begin+end)/2;std::nth_element(order_.begin()+begin,order_.begin()+mid,order_.begin()+end,[&](auto a,auto b){const double x=faces_[a].low[axis]+faces_[a].high[axis],y=faces_[b].low[axis]+faces_[b].high[axis];return x==y?a<b:x<y;});
            const auto left=build(begin,mid),right=build(mid,end);nodes_[id].left=left;nodes_[id].right=right;}return id;
    }
    bool box(const Node& n,const SurfacePoint& direction,double maximum,const SurfacePoint& origin={},
        bool include_origin=false)const {
        double lo=0,hi=maximum;
        for(size_t k=0;k<3;++k){const double low=n.low[k]-origin[k]-tolerance_,high=n.high[k]-origin[k]+tolerance_;
            if(direction[k]==0){if(low>0||high<0)return false;}
            else{double a=low/direction[k],b=high/direction[k];if(a>b)std::swap(a,b);lo=std::max(lo,a);hi=std::min(hi,b);if(lo>hi)return false;}}
        return include_origin?hi>=0:hi>tolerance_;
    }
    struct Crossings { bool odd=false, at_probe=false, ambiguous=false; };
    Crossings countCrossings(const SurfacePoint& origin,const SurfacePoint& direction,double maximum,
        double probe_distance)const {
        using namespace integration_detail;
        constexpr double edge_tolerance=1e-12;
        constexpr double parallel_tolerance=64*std::numeric_limits<double>::epsilon();
        Crossings result;
        std::array<size_t,64> stack{};
        size_t count=1;
        while(count) {
            const auto& node=nodes_[stack[--count]];
            if(!box(node,direction,maximum+tolerance_,origin,true))continue;
            if(node.left) {
                if(count+2>stack.size())throw std::logic_error("QTAIM: integration BVH depth");
                stack[count++]=node.left;
                stack[count++]=node.right;
                continue;
            }
            for(size_t i=node.begin;i<node.end;++i) {
                const auto& f=faces_[order_[i]];
                const auto s=origin-f.a;
                const auto h=cross(direction,f.e2);
                const double det=dot(f.e1,h);
                if(det*det<=parallel_tolerance*parallel_tolerance*f.e1.rSq()*f.e2.rSq()) {
                    const auto normal=cross(f.e1,f.e2);
                    if(std::abs(dot(s,normal))<=tolerance_*normal.r())result.ambiguous=true;
                    continue;
                }
                const auto q=cross(s,f.e1);
                const double d=dot(f.e2,q)/det;
                if(d < -tolerance_ || d > maximum+tolerance_)continue;
                const double u=dot(s,h)/det, v=dot(direction,q)/det, w=1-u-v;
                if(std::min({u,v,w}) < -edge_tolerance)continue;
                if(std::abs(d-probe_distance)<=tolerance_)return {false,true,false};
                if(d<=tolerance_)continue;
                // A hit on a shared edge or vertex may be a tangent. Retry from
                // the query point along another direction instead of counting faces.
                if(std::min({u,v,w})<=edge_tolerance)result.ambiguous=true;
                else result.odd=!result.odd;
            }
        }
        return result;
    }
public:
    BasinBoundary(SurfacePoint nucleus,std::span<const SurfacePoint> points,std::span<const Triangle> triangles,
        StableAtomId atom=0,uint64_t generation=0,bool require_closed=true,double tolerance=1e-10,
        bool ignore_zero_area=false)
        :nucleus_(nucleus),atom_(atom),generation_(generation),tolerance_(tolerance),checked_closed_(require_closed) {
        using namespace integration_detail;
        if(!finite(nucleus)||!std::isfinite(tolerance)||tolerance<=0||points.empty()||triangles.empty()||triangles.size()>=invalid_surface_index)
            throw std::invalid_argument("QTAIM: invalid integration boundary");
        for(auto p:points)if(!finite(p))throw std::invalid_argument("QTAIM: nonfinite integration vertex");
        struct Edge {SurfaceIndex a,b;int sign;};std::vector<Edge> edges;Sum volume;
        for(auto triangle:triangles){for(auto v:triangle)if(v>=points.size())throw std::invalid_argument("QTAIM: integration triangle index");
            if(require_closed)for(size_t k=0;k<3;++k){const auto x=triangle[k],y=triangle[(k+1)%3];edges.push_back({std::min(x,y),std::max(x,y),x<y?1:-1});}
            const auto a=points[triangle[0]]-nucleus,b=points[triangle[1]]-nucleus,c=points[triangle[2]]-nucleus;
            const auto e1=b-a,e2=c-a,n=cross(e1,e2);const double norm=n.r();
            // A flat facet keeps its topological edges but contributes no rays or volume.
            if(ignore_zero_area&&n[0]==0.&&n[1]==0.&&n[2]==0.){faces_.push_back({});continue;}
            if(!(norm>0)||!std::isfinite(norm))throw std::invalid_argument("QTAIM: degenerate integration triangle");
            // An origin on the boundary is not a valid radial integration centre.
            if(std::abs(dot(n,a))<=tolerance*norm){const double uu=dot(e1,e1),uv=dot(e1,e2),vv=dot(e2,e2),den=uu*vv-uv*uv;
                if(den>0){const double u=(-dot(a,e1)*vv+dot(a,e2)*uv)/den,v=(-dot(a,e2)*uu+dot(a,e1)*uv)/den;
                    if(u>=-1e-12&&v>=-1e-12&&u+v<=1+1e-12)throw std::invalid_argument("QTAIM: nucleus on integration boundary");}}
            SurfacePoint low,high;for(size_t k=0;k<3;++k){low[k]=std::min({a[k],b[k],c[k]});high[k]=std::max({a[k],b[k],c[k]});}
            order_.push_back(static_cast<SurfaceIndex>(faces_.size()));
            faces_.push_back({a,e1,e2,low,high});volume.add(dot(a,cross(b,c))/6);}
        if(require_closed){std::sort(edges.begin(),edges.end(),[](auto a,auto b){return std::tie(a.a,a.b)<std::tie(b.a,b.b);});
            for(size_t i=0;i<edges.size();){size_t j=i+1;while(j<edges.size()&&edges[i].a==edges[j].a&&edges[i].b==edges[j].b)++j;
                if(j-i!=2||edges[i].sign+edges[i+1].sign!=0)throw std::invalid_argument("QTAIM: integration shell is not closed and oriented");i=j;}}
        if(order_.empty()||!std::isfinite(volume.value))throw std::invalid_argument("QTAIM: empty or nonfinite integration boundary");
        signed_volume_=volume.value;build(0,order_.size());
    }
    const SurfacePoint& nucleus()const noexcept{return nucleus_;}
    StableAtomId atom()const noexcept{return atom_;}
    uint64_t generation()const noexcept{return generation_;}
    double signedMeshVolume()const noexcept{return signed_volume_;}
    bool hasValidatedClosure()const noexcept{return checked_closed_;}
    // The ray is followed beyond the shell, where the point is known to be outside.
    BasinPointLocation locateFromExterior(const SurfacePoint& point)const {
        if(!checked_closed_||!integration_detail::finite(point))
            throw std::invalid_argument("QTAIM: point parity requires a validated closed shell and a finite query");
        const auto offset=point-nucleus_;
        constexpr std::array<std::array<double,3>,8> directions{{
            {1,.371,.193},{-.473,1,.281},{.613,-.317,1},{-1,.629,-.191},
            {.127,1,-.719},{-.911,-.221,1},{1,-.853,-.439},{-.179,-1,-.761}}};
        for(const auto& xyz:directions) {
            const SurfacePoint direction{xyz[0],xyz[1],xyz[2]};
            const auto hits=countCrossings(offset,direction/direction.r(),INFINITY,0);
            if(hits.at_probe)return BasinPointLocation::Boundary;
            if(!hits.ambiguous)return hits.odd?BasinPointLocation::Inside:BasinPointLocation::Outside;
        }
        throw std::runtime_error("QTAIM: ambiguous point parity in all test directions");
    }
    BasinPointLocation locateAlongNucleusSegment(const SurfacePoint& point,bool nucleus_inside)const {
        if(!checked_closed_||!integration_detail::finite(point))
            throw std::invalid_argument("QTAIM: point parity requires a validated closed shell and a finite query");
        const auto offset=point-nucleus_;
        const double length=offset.r();
        if(length<=tolerance_)return nucleus_inside?BasinPointLocation::Inside:BasinPointLocation::Outside;
        const auto hits=countCrossings({},offset/length,length,length);
        if(hits.at_probe)return BasinPointLocation::Boundary;
        if(hits.ambiguous)return locateFromExterior(point);
        return nucleus_inside!=hits.odd?BasinPointLocation::Inside:BasinPointLocation::Outside;
    }
    BoundaryHit firstIntersection(const SurfacePoint& direction,size_t max_tests=std::numeric_limits<size_t>::max())const {
        using namespace integration_detail;
        if(!finite(direction)||std::abs(direction.r()-1)>1e-10)throw std::invalid_argument("QTAIM: ray direction must be unit length");
        BoundaryHit hit;double nearest=INFINITY;std::array<size_t,64> stack{};size_t count=1;stack[0]=0;
        while(count){const auto& node=nodes_[stack[--count]];if(!box(node,direction,nearest))continue;
            if(node.left){if(count+2>stack.size())throw std::logic_error("QTAIM: integration BVH depth");stack[count++]=node.left;stack[count++]=node.right;continue;}
            for(size_t i=node.begin;i<node.end;++i){if(hit.triangle_tests==max_tests){hit.status=BoundaryHitStatus::BudgetExceeded;hit.radius=std::numeric_limits<double>::quiet_NaN();return hit;}++hit.triangle_tests;
                const auto tid=order_[i];const auto& f=faces_[tid];const auto h=cross(direction,f.e2);const double det=dot(f.e1,h);
                if(std::abs(det)<=64*std::numeric_limits<double>::epsilon()*f.e1.r()*f.e2.r())continue;
                const auto s=-f.a,q=cross(s,f.e1);const double u=dot(s,h)/det,v=dot(direction,q)/det,r=dot(f.e2,q)/det;
                if(u>=-1e-12&&v>=-1e-12&&u+v<=1+1e-12&&r>tolerance_&&(r<nearest||(r==nearest&&tid<hit.triangle))){nearest=r;hit.triangle=tid;}}
        }
        if(std::isfinite(nearest)){hit.status=BoundaryHitStatus::Hit;hit.radius=nearest;}return hit;
    }
};

enum class IntegrationStatus { Success, MissingBoundary, RayBudgetExceeded, EvaluationLimit, InvalidField, RadialNotConverged, NucleusOutside };
struct PreparedBasinIntegral {
    StableAtomId atom=0;uint64_t generation=0;SurfacePoint nucleus;
    std::optional<AngularQuadrature> angular; // Immutable nodes are shared across basins and radial levels.
    std::vector<BoundaryHit> rays;
    IntegrationStatus status=IntegrationStatus::Success;size_t triangle_tests=0,missing_rays=0;
    double volume=std::numeric_limits<double>::quiet_NaN(),signed_mesh_volume=0;
};
inline PreparedBasinIntegral prepareBasinIntegral(const BasinBoundary& boundary,const AngularQuadrature& angular,
    voronoi::WorkerPool* pool=nullptr,size_t max_triangle_tests=30000000) {
    PreparedBasinIntegral result;result.atom=boundary.atom();result.generation=boundary.generation();result.nucleus=boundary.nucleus();result.signed_mesh_volume=boundary.signedMeshVolume();
    if(boundary.hasValidatedClosure() && boundary.locateFromExterior(result.nucleus)!=BasinPointLocation::Inside) {
        result.status=IntegrationStatus::NucleusOutside;
        return result;
    }
    // Each radial interval runs from the nucleus to the first intersection.
    // A later re-entry does not contribute to this integral.
    result.angular=angular;const auto n=angular.nodes().size();result.rays.resize(n);
    integration_detail::parallel(pool,n,[&](size_t i){result.rays[i]=boundary.firstIntersection(angular.nodes()[i].direction,max_triangle_tests/n+(i<max_triangle_tests%n));},"qtaim.integrate.boundary");
    integration_detail::Sum volume;
    for(size_t i=0;i<n;++i){const auto& ray=result.rays[i];result.triangle_tests+=ray.triangle_tests;
        if(ray.status==BoundaryHitStatus::BudgetExceeded)result.status=IntegrationStatus::RayBudgetExceeded;
        else if(ray.status!=BoundaryHitStatus::Hit){++result.missing_rays;if(result.status==IntegrationStatus::Success)result.status=IntegrationStatus::MissingBoundary;}
        else volume.add(angular.nodes()[i].weight*std::pow(ray.radius,3)/3);}
    if(result.status==IntegrationStatus::Success)result.volume=volume.value;return result;
}
inline PreparedBasinIntegral prepareBasinIntegral(const BasinBoundary& boundary,voronoi::WorkerPool* pool=nullptr,
    size_t max_triangle_tests=30000000) {
    static const auto angular = lebedevQuadrature();
    return prepareBasinIntegral(boundary,angular,pool,max_triangle_tests);
}
struct BasinIntegralResult {
    IntegrationStatus status=IntegrationStatus::Success;size_t evaluations=0,radial_order=0;
    double population=std::numeric_limits<double>::quiet_NaN(),volume=std::numeric_limits<double>::quiet_NaN(),mesh_volume_difference=std::numeric_limits<double>::quiet_NaN();
};
template<class Field> BasinIntegralResult integrateDensity(const PreparedBasinIntegral& prepared,const Field& field,size_t radial_order=default_radial_order,
    voronoi::WorkerPool* pool=nullptr,size_t max_evaluations=10000000) {
    BasinIntegralResult result;result.status=prepared.status;result.radial_order=radial_order;result.volume=prepared.volume;
    if(prepared.status!=IntegrationStatus::Success)return result;
    if(prepared.rays.empty()||!prepared.angular||prepared.angular->nodes().size()!=prepared.rays.size()||!integration_detail::finite(prepared.nucleus)||!std::isfinite(prepared.volume)||!std::isfinite(prepared.signed_mesh_volume))
        throw std::invalid_argument("QTAIM: invalid prepared basin integral");
    for(const auto& ray:prepared.rays)if(ray.status!=BoundaryHitStatus::Hit||!std::isfinite(ray.radius)||ray.radius<=0)
            throw std::invalid_argument("QTAIM: invalid prepared radial sample");
    const auto radial=gaussLegendre01(radial_order);const auto n=prepared.rays.size();
    if(n>max_evaluations/radial_order){result.status=IntegrationStatus::EvaluationLimit;return result;}
    struct RayIntegral {double value=0;size_t evaluations=0;bool valid=true;};std::vector<RayIntegral> values(n);
    integration_detail::parallel(pool,n,[&](size_t i){const auto& angular=prepared.angular->nodes()[i];auto& out=values[i];integration_detail::Sum sum;const double radius=prepared.rays[i].radius;
        for(auto node:radial){const double x=node.x,r=radius*x*x;const auto p=prepared.nucleus+angular.direction*r;const auto value=field(p);++out.evaluations;
            double density;if constexpr(std::is_arithmetic_v<std::remove_cvref_t<decltype(value)>>)density=double(value);else density=double(value.val);
            if(!std::isfinite(density)){out.valid=false;break;}sum.add(node.weight*density*x*x*x*x*x);}
        out.value=angular.weight*2*radius*radius*radius*sum.value;if(!std::isfinite(out.value))out.valid=false;
    },"qtaim.integrate.density");
    integration_detail::Sum total;bool valid=true;for(auto row:values){result.evaluations+=row.evaluations;valid&=row.valid;total.add(row.value);}
    if(!valid||!std::isfinite(total.value)){result.status=IntegrationStatus::InvalidField;return result;}
    result.population=total.value;result.mesh_volume_difference=std::abs(result.volume-std::abs(prepared.signed_mesh_volume));return result;
}
struct RadialConvergenceOptions {std::vector<size_t> orders{8,16,32,64,128};double absolute=1e-7,relative=1e-6;size_t confirmations=2,max_evaluations=10000000;};
struct RadialConvergenceResult {
    IntegrationStatus status=IntegrationStatus::RadialNotConverged;std::vector<BasinIntegralResult> levels;
    double last_difference=std::numeric_limits<double>::quiet_NaN();size_t evaluations=0;
};
template<class Field> RadialConvergenceResult integrateDensityConverged(const PreparedBasinIntegral& prepared,const Field& field,
    const RadialConvergenceOptions& options={},voronoi::WorkerPool* pool=nullptr) {
    if(options.orders.size()<2||!options.confirmations||options.confirmations>=options.orders.size()||!std::isfinite(options.absolute)||options.absolute<0||
        !std::isfinite(options.relative)||options.relative<0||(!options.absolute&&!options.relative))throw std::invalid_argument("QTAIM: invalid radial convergence options");
    for(size_t i=0;i<options.orders.size();++i)if(!options.orders[i]||options.orders[i]>1024||(i&&options.orders[i]<=options.orders[i-1]))throw std::invalid_argument("QTAIM: radial orders must increase");
    RadialConvergenceResult result;size_t confirmed=0;
    for(auto order:options.orders){auto value=integrateDensity(prepared,field,order,pool,options.max_evaluations-result.evaluations);result.evaluations+=value.evaluations;result.levels.push_back(value);
        if(value.status!=IntegrationStatus::Success){result.status=value.status;return result;}
        if(result.levels.size()>1){const auto previous=result.levels[result.levels.size()-2].population;result.last_difference=std::abs(value.population-previous);
            if(result.last_difference<=options.absolute+options.relative*std::abs(value.population))++confirmed;else confirmed=0;
            if(confirmed>=options.confirmations){result.status=IntegrationStatus::Success;return result;}}
    }return result;
}
} // namespace cpplib::qtaim
