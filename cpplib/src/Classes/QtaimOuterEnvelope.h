// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "QtaimStarPreparation.h"

namespace cpplib::qtaim {
struct OuterEnvelopeOptions {
    StarCleanupOptions geometry;
    size_t max_triangle_pairs=10000000,max_fragments=200000,max_generated_points=200000;
    size_t max_reconstruction_checks=10000000;
    void validate()const {geometry.validate();if(!max_triangle_pairs||!max_fragments||!max_generated_points||!max_reconstruction_checks)throw std::invalid_argument("QTAIM: invalid outer envelope budgets");}
};
struct OuterEnvelopeResult : StarCleanupResult {
    size_t removed_triangles=0,clipped_triangles=0,added_points=0,candidate_pairs=0,radial_aliases=0,retained_original_triangles=0;
    size_t reconstruction_checks=0;
    std::vector<SurfaceIndex> removed_source_triangles,clipped_source_triangles;
};
namespace outer_envelope_detail {
using star_preparation_detail::Triangle;using star_preparation_detail::Edge;
using relaxation_detail::dot;using relaxation_detail::cross;
using Polygon=std::vector<SurfacePoint>;
struct AngularTriangle {
    std::array<SurfacePoint,3> points,planes;SurfacePoint inverse_radius,low,high;
    bool valid=false;
};
inline AngularTriangle angularTriangle(std::array<SurfacePoint,3> p,double tolerance) {
    AngularTriangle t;t.points=p;const auto n=cross(p[1]-p[0],p[2]-p[0]);const double d=dot(n,p[0]);
    if(n.r()==0||std::abs(d)<=tolerance*n.r())return t;t.inverse_radius=n/d;
    SurfacePoint center;std::array<SurfacePoint,3> u;
    for(size_t k=0;k<3;++k){if(p[k].r()<=tolerance)return t;u[k]=p[k]/p[k].r();center+=u[k];auto h=cross(p[k],p[(k+1)%3]);
        if(h.r()<=tolerance*tolerance)return t;if(dot(h,p[(k+2)%3])<0)h=-h;t.planes[k]=h/h.r();}
    t.low={-1,-1,-1};t.high={1,1,1};
    if(center.r()>0){center=center/center.r();const double c=std::min({dot(center,u[0]),dot(center,u[1]),dot(center,u[2])});
        // A cap with c>0 contains the entire spherical triangle, including its
        // great-circle edges. Vertex-only Cartesian AABBs would not be conservative.
        if(c>0){const double sine=std::sqrt(std::max(0.,1-c*c));for(size_t k=0;k<3;++k){const double spread=std::sqrt(std::max(0.,1-center[k]*center[k]))*sine;
                t.low[k]=-center[k]>=c?-1:center[k]*c-spread;t.high[k]=center[k]>=c?1:center[k]*c+spread;}}}
    t.valid=true;return t;
}
class AngularIndex {
    struct Node {SurfacePoint low,high;size_t begin=0,end=0,left=0,right=0;};
    const std::vector<AngularTriangle>& triangles_;std::vector<Node> nodes_;std::vector<size_t> order_;
    size_t build(size_t begin,size_t end){const auto id=nodes_.size();nodes_.push_back({{1,1,1},{-1,-1,-1},begin,end});
        for(size_t i=begin;i<end;++i)for(size_t k=0;k<3;++k){nodes_[id].low[k]=std::min(nodes_[id].low[k],triangles_[order_[i]].low[k]);nodes_[id].high[k]=std::max(nodes_[id].high[k],triangles_[order_[i]].high[k]);}
        if(end-begin>8){size_t axis=0;for(size_t k=1;k<3;++k)if(nodes_[id].high[k]-nodes_[id].low[k]>nodes_[id].high[axis]-nodes_[id].low[axis])axis=k;
            const auto middle=(begin+end)/2;std::nth_element(order_.begin()+begin,order_.begin()+middle,order_.begin()+end,[&](auto a,auto b){
                const auto x=triangles_[a].low[axis]+triangles_[a].high[axis],y=triangles_[b].low[axis]+triangles_[b].high[axis];return x==y?a<b:x<y;});
            const auto left=build(begin,middle),right=build(middle,end);nodes_[id].left=left;nodes_[id].right=right;}return id;
    }
    static bool overlaps(const SurfacePoint& low,const SurfacePoint& high,const AngularTriangle& t){for(size_t k=0;k<3;++k)if(high[k]<t.low[k]-1e-12||low[k]>t.high[k]+1e-12)return false;return true;}
public:
    explicit AngularIndex(const std::vector<AngularTriangle>& t):triangles_(t){for(size_t i=0;i<t.size();++i)if(t[i].valid)order_.push_back(i);if(!order_.empty())build(0,order_.size());}
    void query(size_t triangle,std::vector<size_t>& result)const {result.clear();if(nodes_.empty())return;std::array<size_t,64> stack{};size_t count=1;stack[0]=0;
        while(count){const auto& n=nodes_[stack[--count]];if(!overlaps(n.low,n.high,triangles_[triangle]))continue;
            if(n.left){if(count+2>stack.size())throw std::logic_error("QTAIM: angular index depth");stack[count++]=n.left;stack[count++]=n.right;}
            else for(size_t i=n.begin;i<n.end;++i){const auto j=order_[i];if(j!=triangle&&overlaps(triangles_[j].low,triangles_[j].high,triangles_[triangle]))result.push_back(j);}}
        std::sort(result.begin(),result.end());}
};
inline double area(const Polygon& p){if(p.size()<3)return 0;SurfacePoint n;for(size_t i=1;i+1<p.size();++i)n+=cross(p[i]-p[0],p[i+1]-p[0]);return n.r()*.5;}
inline Polygon clip(const Polygon& polygon,SurfacePoint normal,bool positive,double tolerance) {
    Polygon result;if(polygon.empty())return result;if(!positive)normal=-normal;
    auto append=[&](SurfacePoint p){if(result.empty()||(result.back()-p).r()>tolerance)result.push_back(p);};
    auto previous=polygon.back();double a=dot(normal,previous);if(std::abs(a)<=tolerance)a=0;
    for(auto current:polygon){double b=dot(normal,current);if(std::abs(b)<=tolerance)b=0;
        if((a>=0)!=(b>=0)){const double fraction=a/(a-b);append(previous+(current-previous)*fraction);}if(b>=0)append(current);previous=current;a=b;}
    if(result.size()>1&&(result.front()-result.back()).r()<=tolerance)result.pop_back();return result;
}
inline bool subtractShadow(std::vector<Polygon>& fragments,const AngularTriangle& own,const AngularTriangle& other,
    double tolerance,size_t budget) {
    const auto difference=own.inverse_radius-other.inverse_radius;const double scale=own.inverse_radius.r()+other.inverse_radius.r();
    if(difference.r()<=1e-12*scale)return true; // Equal-depth coplanar neighbours do not occlude each other.
    std::array<SurfacePoint,4> planes{other.planes[0],other.planes[1],other.planes[2],difference/difference.r()};
    std::vector<Polygon> result;
    for(auto& polygon:fragments){auto overlap=polygon;for(auto h:planes){overlap=clip(overlap,h,true,tolerance);if(overlap.size()<3)break;}
        if(area(overlap)<=tolerance*tolerance){result.push_back(std::move(polygon));continue;}
        auto inside=std::move(polygon);
        for(auto h:planes){auto outside=clip(inside,h,false,tolerance);if(area(outside)>tolerance*tolerance)result.push_back(std::move(outside));
            inside=clip(inside,h,true,tolerance);if(inside.size()<3)break;}
        if(result.size()>budget)return false;}
    fragments=std::move(result);return true;
}
struct ShellResult {std::vector<SurfacePoint> points;std::vector<SurfaceIndex> sources;std::vector<double> spacing;std::vector<Triangle> triangles;};
inline void countReconstructionCheck(size_t& count,size_t limit) {
    if(count==limit)throw std::length_error("QTAIM: outer envelope reconstruction budget");
    ++count;
}
inline SurfaceIndex insertPoint(ShellResult& shell,SurfacePoint p,double spacing,SurfaceIndex source,
                                const OuterEnvelopeOptions& options,size_t& checks) {
    // Shell-local and used only during reconstruction, never in the hot optimizer.
    for(size_t i=0;i<shell.points.size();++i) {
        countReconstructionCheck(checks,options.max_reconstruction_checks);
        if((shell.points[i]-p).r()<=options.geometry.tolerance)return independent_detail::index(i);
    }
    if(shell.points.size()>=std::min(options.max_generated_points,options.geometry.max_shell_vertices))
        throw std::length_error("QTAIM: outer envelope point budget");
    const auto id=independent_detail::index(shell.points.size());shell.points.push_back(p);shell.sources.push_back(source);shell.spacing.push_back(spacing);return id;
}
inline bool conform(ShellResult& shell,SurfacePoint nucleus,const OuterEnvelopeOptions& options,size_t& checks) {
    const double tolerance=options.geometry.tolerance;std::vector<Triangle> triangles;
    std::vector<uint8_t> used(shell.points.size());for(auto t:shell.triangles)for(auto v:t)used[v]=1;
    for(auto t:shell.triangles){std::vector<SurfaceIndex> boundary;
        for(size_t k=0;k<3;++k){const auto a=t[k],b=t[(k+1)%3];const auto direction=shell.points[b]-shell.points[a];const double length2=dot(direction,direction);if(length2<=tolerance*tolerance)return false;
            std::vector<std::pair<double,SurfaceIndex>> points{{0,a}};
            for(size_t v=0;v<shell.points.size();++v) {
                countReconstructionCheck(checks,options.max_reconstruction_checks);
                if(!used[v]||v==a||v==b)continue;
                const double fraction=dot(shell.points[v]-shell.points[a],direction)/length2;
                if(fraction>0&&fraction<1&&(shell.points[v]-shell.points[a]-direction*fraction).r()<=tolerance)points.push_back({fraction,independent_detail::index(v)});}
            std::sort(points.begin(),points.end());for(auto [fraction,v]:points)boundary.push_back(v);}
        if(boundary.size()==3)triangles.push_back(t);
        else if(!star_preparation_detail::fillHole(boundary,{},shell.points,nucleus,options.geometry.angular_tolerance,triangles))return false;
    }
    shell.triangles=std::move(triangles);return true;
}
inline bool closeHoles(ShellResult& shell,SurfacePoint nucleus,const OuterEnvelopeOptions& options,size_t& patches) {
    struct Use {Edge key;SurfaceIndex a,b;};std::vector<Use> edges;
    for(auto t:shell.triangles)for(size_t k=0;k<3;++k)edges.push_back({star_preparation_detail::edge(t[k],t[(k+1)%3]),t[k],t[(k+1)%3]});
    std::sort(edges.begin(),edges.end(),[](auto a,auto b){return std::tie(a.key,a.a,a.b)<std::tie(b.key,b.a,b.b);});std::vector<Edge> boundary;
    for(size_t i=0;i<edges.size();){size_t j=i+1;while(j<edges.size()&&edges[j].key==edges[i].key)++j;
        if(j-i==1)boundary.emplace_back(edges[i].b,edges[i].a);else if(j-i!=2||edges[i].a!=edges[i+1].b)return false;i=j;}
    std::sort(boundary.begin(),boundary.end());for(size_t i=1;i<boundary.size();++i)if(boundary[i-1].first==boundary[i].first)return false;
    std::vector<uint8_t> seen(boundary.size());
    for(size_t seed=0;seed<boundary.size();++seed)if(!seen[seed]){std::vector<SurfaceIndex> loop;auto current=boundary[seed].first;
        for(size_t k=0;k<=boundary.size();++k){const auto found=std::lower_bound(boundary.begin(),boundary.end(),std::pair{current,SurfaceIndex{0}});
            if(found==boundary.end()||found->first!=current)return false;const auto id=size_t(found-boundary.begin());if(seen[id]){if(current!=loop.front())return false;break;}
            seen[id]=1;loop.push_back(current);current=found->second;}
        if(!star_preparation_detail::fillHole(loop,{},shell.points,nucleus,options.geometry.angular_tolerance,shell.triangles))return false;++patches;}
    return true;
}
inline bool radialFallback(ShellResult& shell,SurfacePoint nucleus,const OuterEnvelopeOptions& options,size_t& aliases,size_t& checks) {
    std::vector<SurfaceIndex> used;for(auto t:shell.triangles)for(auto v:t)used.push_back(v);std::sort(used.begin(),used.end());used.erase(std::unique(used.begin(),used.end()),used.end());
    std::vector<SurfaceIndex> retained;const double angular=std::sqrt(options.geometry.angular_tolerance)*2;
    for(auto v:used){const auto d=shell.points[v]-nucleus;bool duplicate=false;
        for(auto& other:retained){countReconstructionCheck(checks,options.max_reconstruction_checks);const auto e=shell.points[other]-nucleus;if((d/d.r()-e/e.r()).r()<=angular){if(d.r()>e.r()+options.geometry.tolerance)other=v;duplicate=true;++aliases;break;}}
        if(!duplicate)retained.push_back(v);}
    std::vector<Triangle> triangles;
    if(!star_preparation_detail::radialTriangulation(retained,shell.points,nucleus,options.geometry.angular_tolerance*.1,triangles))return false;
    shell.triangles=std::move(triangles);return true;
}
}

// Remove the portions hidden by farther triangles along rays from the nucleus.
// Existing coordinates are never moved. Points are discarded only if no face
// of the repaired outer layer uses them; clipping may add intersection samples.
inline OuterEnvelopeResult cleanOuterEnvelope(IndependentBasins& state,const OuterEnvelopeOptions& options={},voronoi::WorkerPool* pool=nullptr) {
    using namespace outer_envelope_detail;options.validate();OuterEnvelopeResult report;const auto& top=state.topology();const auto& positions=state.positions();
    const auto before=checkIndependentStar(state,options.geometry.tolerance,options.geometry.max_ray_tests,pool);
    report.hidden_before=before.hidden_count;report.ambiguous_before=before.ambiguous_count;report.triangle_tests=before.triangle_tests;
    if(before.limited){report.status=StarCleanupStatus::IncompleteSearch;return report;}
    if(!before.hidden_count&&before.angular_coverage_valid){report.angular_after=true;report.retained_original_triangles=top.triangles.size();report.new_to_old.resize(positions.size());std::iota(report.new_to_old.begin(),report.new_to_old.end(),SurfaceIndex{0});return report;}
    std::vector<ShellResult> outputs(top.shells.size());size_t fragments_total=0;
    try{for(size_t b=0;b<top.shells.size();++b){const auto& original=top.shells[b];auto& out=outputs[b];
        if(original.end_vertex-original.first_vertex>std::min(options.max_generated_points,options.geometry.max_shell_vertices)){
            report.status=StarCleanupStatus::IncompleteSearch;return report;}
        for(size_t i=original.first_vertex;i<original.end_vertex;++i){out.points.push_back(positions[i]);out.sources.push_back(independent_detail::index(i));out.spacing.push_back(top.target_spacing[i]);}
        std::vector<AngularTriangle> triangles;
        for(size_t t=original.first_triangle;t<original.end_triangle;++t){std::array<SurfacePoint,3> points;for(size_t k=0;k<3;++k)points[k]=positions[top.triangles[t].vertices[k]]-original.nucleus;
            triangles.push_back(angularTriangle(points,options.geometry.tolerance));}
        AngularIndex index(triangles);std::vector<size_t> candidates;
        for(size_t t=0;t<triangles.size();++t){const auto& own=triangles[t];if(!own.valid){++report.removed_triangles;report.removed_source_triangles.push_back(independent_detail::index(original.first_triangle+t));continue;}
            std::vector<Polygon> fragments{{own.points[0],own.points[1],own.points[2]}};index.query(t,candidates);
            for(auto other:candidates){if(++report.candidate_pairs>options.max_triangle_pairs){report.status=StarCleanupStatus::IncompleteSearch;return report;}
                if(!subtractShadow(fragments,own,triangles[other],options.geometry.tolerance,options.max_fragments)){report.status=StarCleanupStatus::IncompleteSearch;return report;}
                if(fragments.empty())break;}
            if(fragments.empty()){++report.removed_triangles;report.removed_source_triangles.push_back(independent_detail::index(original.first_triangle+t));continue;}
            if(fragments.size()!=1||fragments[0].size()!=3||fragments[0][0]!=own.points[0]||fragments[0][1]!=own.points[1]||fragments[0][2]!=own.points[2]){
                ++report.clipped_triangles;report.clipped_source_triangles.push_back(independent_detail::index(original.first_triangle+t));}
            const auto& source=top.triangles[original.first_triangle+t];const double spacing=(top.target_spacing[source.vertices[0]]+top.target_spacing[source.vertices[1]]+top.target_spacing[source.vertices[2]])/3;
            for(auto& polygon:fragments){if(++fragments_total>options.max_fragments){report.status=StarCleanupStatus::IncompleteSearch;return report;}
                std::vector<SurfaceIndex> refs;
                for(auto point:polygon) {
                    const auto corner=std::find_if(own.points.begin(),own.points.end(),
                        [&](const auto& candidate){return candidate.a==point.a;});
                    if(corner!=own.points.end())
                        refs.push_back(source.vertices[corner-own.points.begin()]-original.first_vertex);
                    else
                        refs.push_back(insertPoint(out,point+original.nucleus,spacing,invalid_surface_index,options,report.reconstruction_checks));
                }
                for(size_t k=1;k+1<refs.size();++k){Triangle triangle{refs[0],refs[k],refs[k+1]};const auto a=out.points[triangle[0]]-original.nucleus,c=out.points[triangle[1]]-original.nucleus,d=out.points[triangle[2]]-original.nucleus;
                    if(dot(cross(c-a,d-a),a)<0)std::swap(triangle[1],triangle[2]);out.triangles.push_back(triangle);}}
        }
        // Deduplicate coincident fragments before repairing their shared edges.
        std::vector<std::pair<Triangle,Triangle>> keys;for(auto t:out.triangles){auto key=t;std::sort(key.begin(),key.end());if(key[0]!=key[1]&&key[1]!=key[2])keys.push_back({key,t});}
        std::sort(keys.begin(),keys.end());out.triangles.clear();Triangle previous{};bool have=false;
        for(auto [key,t]:keys)if(!have||key!=previous){out.triangles.push_back(t);previous=key;have=true;}
        auto fragments=out.triangles;size_t patches=0;
        if(conform(out,original.nucleus,options,report.reconstruction_checks)&&closeHoles(out,original.nucleus,options,patches)&&
            star_preparation_detail::angular(out.triangles,out.points,original.nucleus,options.geometry.tolerance))report.local_patches+=patches;
        else{out.triangles=std::move(fragments);if(!radialFallback(out,original.nucleus,options,report.radial_aliases,report.reconstruction_checks)){report.status=StarCleanupStatus::InsufficientCoverage;return report;}++report.radial_shells;}
    }}catch(const std::length_error&){report.status=StarCleanupStatus::IncompleteSearch;return report;}
    auto rebuilt=std::make_shared<IndependentTopology>();rebuilt->source_generation=top.source_generation;rebuilt->frame=top.frame;rebuilt->generation=top.generation+1;
    std::vector<SurfacePoint> points;std::vector<uint8_t> retained_source(positions.size());
    for(size_t b=0;b<outputs.size();++b){const auto& out=outputs[b];auto shell=top.shells[b];shell.first_vertex=points.size();shell.first_triangle=rebuilt->triangles.size();
        std::vector<uint8_t> used(out.points.size());for(auto t:out.triangles)for(auto v:t)used[v]=1;std::vector<SurfaceIndex> mapping(out.points.size(),invalid_surface_index);
        for(size_t i=0;i<out.points.size();++i)if(used[i]){mapping[i]=independent_detail::index(points.size());points.push_back(out.points[i]);const auto source=out.sources[i];report.new_to_old.push_back(source);
            rebuilt->origins.push_back(source==invalid_surface_index?PeriodicVertexRef{}:top.origins[source]);rebuilt->owners.push_back(independent_detail::index(b));rebuilt->target_spacing.push_back(out.spacing[i]);
            if(source==invalid_surface_index)++report.added_points;else retained_source[source]=1;}
        for(auto t:out.triangles){for(auto& v:t)v=mapping[v];rebuilt->triangles.push_back({t,invalid_surface_index});}
        shell.end_vertex=points.size();shell.end_triangle=rebuilt->triangles.size();rebuilt->shells.push_back(shell);}
    independent_detail::adjacency(*rebuilt);
    std::vector<Triangle> original_keys;for(const auto& t:top.triangles){auto key=t.vertices;std::sort(key.begin(),key.end());original_keys.push_back(key);}std::sort(original_keys.begin(),original_keys.end());
    for(const auto& t:rebuilt->triangles){auto key=t.vertices;bool original=true;for(auto& v:key){v=report.new_to_old[v];original&=v!=invalid_surface_index;}
        if(original){std::sort(key.begin(),key.end());report.retained_original_triangles+=std::binary_search(original_keys.begin(),original_keys.end(),key);}}
    try{IndependentBasins candidate(rebuilt,std::move(points));const auto after=checkIndependentStar(candidate,options.geometry.tolerance,options.geometry.max_ray_tests,pool);
        report.hidden_after=after.hidden_count;report.angular_after=after.angular_coverage_valid;report.triangle_tests+=after.triangle_tests;
        if(after.limited){report.status=StarCleanupStatus::IncompleteSearch;return report;}
        if(after.hidden_count||!after.angular_coverage_valid){report.status=StarCleanupStatus::InvalidCavity;return report;}
        for(size_t i=0;i<positions.size();++i)if(!retained_source[i])report.removed_source_vertices.push_back(independent_detail::index(i));report.removed=report.removed_source_vertices.size();
        state=std::move(candidate);report.status=StarCleanupStatus::Repaired;
    }catch(const std::invalid_argument&){report.status=StarCleanupStatus::InvalidCavity;}
    return report;
}
} // namespace cpplib::qtaim
