// SPDX-License-Identifier: Apache-2.0
#pragma once
#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <numeric>
#include <vector>
#include "QtaimSurface.h"
#include "Voronoi.h"

namespace cpplib::qtaim {
struct GeometryRedistributionOptions {
    size_t iterations=1;
    double step_fraction=.5,strength=.08,minimum_quality=.005; // strength controls longitudinal curves; faces target the neighbor centroid.
    double maximum_edge=std::numeric_limits<double>::infinity();
    double maximum_target_ratio=std::numeric_limits<double>::infinity();
    double maximum_shape_ratio=std::numeric_limits<double>::infinity();
    bool move_curves=true,move_faces=true;
    bool check_quality=true,check_orientation=true,check_edges=true,check_line_order=true,check_volumes=true;
    std::function<void(size_t,const SurfaceState&)> observer;
    // Optional diagnostic validation. False means incomplete validation; the
    // candidate is not published. Bad vertices are rejected locally.
    std::function<bool(size_t,const SurfaceState&,const VertexGeometry&,std::vector<uint8_t>&)> validate_trial;
};
struct GeometryRedistributionResult {
    size_t publications=0,updates=0,rejected=0;
    bool validation_limited=false;
    double maximum_step_fraction=0;
    std::vector<uint8_t> moved;
    std::vector<SurfacePoint> displacement;
};
namespace redistribution_detail {
struct Neighbor {SurfaceIndex owner;PeriodicVertexRef ref;auto operator<=>(const Neighbor&)const=default;};
struct Scratch {};
template<class Fn> void parallel(voronoi::WorkerPool* pool,size_t n,const Fn& fn){
    if(pool)pool->parallel_for<Scratch>(n,[](voronoi::WorkerContext&){return Scratch{};},[&](size_t i,Scratch&){fn(i);},"qtaim.geometry.redistribute");
    else for(size_t i=0;i<n;++i)fn(i);
}
inline double triangleQuality(const SurfacePoint& a,const SurfacePoint& b,const SurfacePoint& c){
    const double den=(a-b).rSq()+(b-c).rSq()+(c-a).rSq();return den>0?2*std::sqrt(3.)*SurfacePoint::Vector(b-a,c-a).r()/den:0;
}
}
// Pure geometry: no density/gradient/Hessian argument or evaluation. Indexed
// arrays and sorted records only; no set/map/unordered containers.
inline GeometryRedistributionResult redistributeGeometry(SurfaceState& state,const GeometryRedistributionOptions& o={},voronoi::WorkerPool* pool=nullptr){
    using namespace redistribution_detail;
    if(state.iterationOpen())throw std::logic_error("QTAIM: redistribution requires a published geometry");
    if(!std::isfinite(o.step_fraction) || o.step_fraction<=0 || o.step_fraction>1 || !std::isfinite(o.strength) || o.strength<0 || o.strength>.25 ||
       !std::isfinite(o.minimum_quality) || o.minimum_quality<0 || o.minimum_quality>=1 || std::isnan(o.maximum_edge) || o.maximum_edge<=0 ||
       std::isnan(o.maximum_target_ratio) || o.maximum_target_ratio<=0 || std::isnan(o.maximum_shape_ratio) || o.maximum_shape_ratio<1)
        throw std::invalid_argument("QTAIM: invalid geometry redistribution options");
    const auto& top=*state.topology();const size_t n=top.vertices.size();GeometryRedistributionResult result;
    result.moved.resize(n);result.displacement.resize(n);if(!o.iterations)return result;
    std::vector<Neighbor> records;records.reserve(2*top.edges.size());
    for(const auto& e:top.edges){records.push_back({e.key.a,{e.key.b,e.key.shift}});records.push_back({e.key.b,{e.key.a,subtractShift({},e.key.shift)}});}
    std::sort(records.begin(),records.end());records.erase(std::unique(records.begin(),records.end(),[](const auto& a,const auto& b){return a==b;}),records.end());
    std::vector<size_t> offsets(n+1);for(auto r:records)++offsets[r.owner+1];std::partial_sum(offsets.begin(),offsets.end(),offsets.begin());
    struct Line {PeriodicVertexRef previous,next;bool valid=false;};std::vector<Line> lines(n);
    for(const auto& line:top.line_samples)for(size_t j=1;j+1<line.vertices.size();++j){const auto r=line.vertices[j];lines[r.vertex]={
        {line.vertices[j-1].vertex,subtractShift(line.vertices[j-1].shift,r.shift)},
        {line.vertices[j+1].vertex,subtractShift(line.vertices[j+1].shift,r.shift)},true};}
    const auto cell=state.cell().fracToCart();
    auto translate=[&](const LatticeShift& s){return cell*SurfacePoint{double(s[0]),double(s[1]),double(s[2])};};
    std::vector<SurfacePoint> delta(n),old_normals(top.triangles.size());std::vector<double> bounds(n);std::vector<uint8_t> keep(n),bad(n);
    VertexGeometry candidate(o.validate_trial?n:0);
    for(size_t iteration=0;iteration<o.iterations;++iteration){
        const auto& old=state.geometry();const auto& h=state.resolution().target_spacing;
        auto position=[&](PeriodicVertexRef r){return old.position(r.vertex)+translate(r.shift);};
        std::fill(bounds.begin(),bounds.end(),INFINITY);
        for(const auto& e:top.edges){const double length=(position({e.key.a,{}})-position({e.key.b,e.key.shift})).r();
            bounds[e.key.a]=std::min(bounds[e.key.a],length);bounds[e.key.b]=std::min(bounds[e.key.b],length);}

        parallel(pool,n,[&](size_t i){delta[i]={};keep[i]=0;const auto kind=top.constraints[i].kind;
            if(kind==VertexKind::JunctionNode || (kind==VertexKind::JunctionCurve&&!o.move_curves) || (kind==VertexKind::FaceInterior&&!o.move_faces) || offsets[i]==offsets[i+1])return;
            const auto p=old.position(i);const double nearest=bounds[i];
            if(!(nearest>0) || !std::isfinite(nearest))return;
            // A small explicit margin makes the requested inequality strict
            // despite rounding when reconstructing Cartesian coordinates.
            const double bound=o.step_fraction*(1-1e-10)*nearest;bounds[i]=bound;SurfacePoint d;
            if(kind==VertexKind::JunctionCurve){const auto line=lines[i];if(!line.valid)return;
                const auto a=position(line.previous),b=position(line.next),axis=b-a;const double la=(p-a).r(),lb=(b-p).r();if(!(axis.r()>0&&la>0&&lb>0))return;
                const double ha=(h[i]+h[line.previous.vertex])/2,hb=(h[i]+h[line.next.vertex])/2;
                const double move=o.strength*h[i]*(lb/hb-la/ha);
                d=axis/axis.r()*std::clamp(move,-std::min(.25*la,o.strength*h[i]),std::min(.25*lb,o.strength*h[i]));
                // Reject an uphill longitudinal redistribution without a field call.
                const double before=la/ha-lb/hb,after=(p+d-a).r()/ha-(b-p-d).r()/hb;
                if(after*after>=before*before)return;
            }else{
                SurfacePoint mean;size_t count=0;
                for(size_t k=offsets[i];k<offsets[i+1];++k){const auto r=records[k].ref;if(r.vertex==i&&r.shift==LatticeShift{})continue;
                    mean+=position(r);++count;}
                if(count<3)return;mean=mean/double(count);geometry::Matrix<double> covariance;
                for(size_t k=offsets[i];k<offsets[i+1];++k){const auto r=records[k].ref;if(r.vertex==i&&r.shift==LatticeShift{})continue;const auto v=position(r)-mean;
                    for(size_t a=0;a<3;++a)for(size_t b=0;b<3;++b)covariance.El(a,b)+=v[a]*v[b];}
                const auto eig=covariance.EigenvaluesAndVectors();if(!(eig.values[1]>0 && eig.values[1]>1e-12*eig.values[0]))return;
                // Unweighted one-ring centroid, projected into the neighbor plane.
                // The only geometric step cap is applied below; there is no
                // hidden 0.08 relaxation factor or target-spacing weighting.
                const auto normal=eig.vectors[2],toward=mean-p;d=toward-normal*SurfacePoint::Scalar(toward,normal);
            }
            if(d.r()>bound)d=d*(bound/d.r());if(d.r()<=1e-14)return;delta[i]=d;keep[i]=1;
        });
        for(size_t t=0;t<top.triangles.size();++t){const auto& tri=top.triangles[t];old_normals[t]=SurfacePoint::Vector(position(tri.vertices[1])-position(tri.vertices[0]),position(tri.vertices[2])-position(tri.vertices[0]));}
        // Validate a complete Jacobi publication. If a point is rejected, repeat
        // with its old coordinate so that the remaining points stay compatible.
        auto trialPosition=[&](PeriodicVertexRef r){return position(r)+(keep[r.vertex]?delta[r.vertex]:SurfacePoint{});};
        for(size_t retry=0;retry<=n;++retry){std::fill(bad.begin(),bad.end(),uint8_t{0});
            for(size_t t=0;t<top.triangles.size();++t){const auto& tri=top.triangles[t];const auto a=trialPosition(tri.vertices[0]),b=trialPosition(tri.vertices[1]),c=trialPosition(tri.vertices[2]);
                const auto normal=SurfacePoint::Vector(b-a,c-a);const double hi=std::max({(a-b).r(),(b-c).r(),(c-a).r()}),lo=std::min({(a-b).r(),(b-c).r(),(c-a).r()});
                if((o.check_orientation&&SurfacePoint::Scalar(normal,old_normals[t])<=0) || (o.check_quality&&triangleQuality(a,b,c)<o.minimum_quality) ||
                   (o.check_edges&&(!(lo>0) || hi>o.maximum_edge*(1+1e-10) || hi>o.maximum_shape_ratio*lo*(1+1e-10))))
                    for(auto r:tri.vertices)if(keep[r.vertex])bad[r.vertex]=1;
            }
            if(o.check_edges)for(const auto& e:top.edges){const double length=(trialPosition({e.key.a,{}})-trialPosition({e.key.b,e.key.shift})).r();
                if(length>o.maximum_target_ratio*std::min(h[e.key.a],h[e.key.b])*(1+1e-10)){if(keep[e.key.a])bad[e.key.a]=1;if(keep[e.key.b])bad[e.key.b]=1;}}
            if(o.check_line_order)for(const auto& line:top.line_samples)for(size_t j=1;j<line.vertices.size();++j){const auto a=line.vertices[j-1],b=line.vertices[j];
                if(SurfacePoint::Scalar(position(b)-position(a),trialPosition(b)-trialPosition(a))<=0){if(keep[a.vertex])bad[a.vertex]=1;if(keep[b.vertex])bad[b.vertex]=1;}}
            if(o.check_volumes){double sum=0;for(const auto& basin:top.basins){SurfacePoint origin;bool first=true;double volume=0;
                    for(const auto& use:basin.surfaces)for(auto tid:top.surfaces[use.surface].triangles){const auto& t=top.triangles[tid];const auto shift=translate(use.shift);
                        const auto a=trialPosition(t.vertices[0])+shift,b=trialPosition(t.vertices[1])+shift,c=trialPosition(t.vertices[2])+shift;if(first){origin=a;first=false;}
                        volume+=int(use.orientation)*SurfacePoint::Scalar(a-origin,SurfacePoint::Vector(b-origin,c-origin))/6.;}
                    sum+=volume;if(!(volume>0) || !std::isfinite(volume))for(const auto& use:basin.surfaces)for(auto tid:top.surfaces[use.surface].triangles)for(auto r:top.triangles[tid].vertices)if(keep[r.vertex])bad[r.vertex]=1;}
                const double expected=std::abs(cell.Det());if(!std::isfinite(sum) || std::abs(sum-expected)>1e-7*std::max(1.,expected))for(size_t i=0;i<n;++i)bad[i]=keep[i];}
            if(o.validate_trial){for(size_t i=0;i<n;++i)candidate.set(i,old.position(i)+(keep[i]?delta[i]:SurfacePoint{}));
                std::vector<uint8_t> rejected_by_diagnostic(n);
                if(!o.validate_trial(iteration+1,state,candidate,rejected_by_diagnostic)){result.validation_limited=true;return result;}
                for(size_t i=0;i<n;++i) bad[i]|=rejected_by_diagnostic[i];}
            size_t removed=0;for(size_t i=0;i<n;++i)if(keep[i]&&bad[i]){keep[i]=0;++removed;}result.rejected+=removed;if(!removed)break;
        }
        state.beginIteration();try{parallel(pool,n,[&](size_t i){state.writeTrial(SurfaceIndex(i),old.position(i)+(keep[i]?delta[i]:SurfacePoint{}));});state.acceptIteration();}catch(...){if(state.iterationOpen())state.rejectIteration();throw;}
        ++result.publications;for(size_t i=0;i<n;++i)if(keep[i]){result.moved[i]=1;result.displacement[i]+=delta[i];++result.updates;
            result.maximum_step_fraction=std::max(result.maximum_step_fraction,delta[i].r()/(bounds[i]/(o.step_fraction*(1-1e-10))));}
        if(o.observer)o.observer(iteration+1,state);
    }
    return result;
}
} // namespace cpplib::qtaim
