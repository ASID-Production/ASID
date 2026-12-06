// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "QtaimIndependentBasins.h"

namespace cpplib::qtaim {
struct StarCleanupOptions {
    double tolerance=1e-9,angular_tolerance=1e-12;
    size_t max_ray_tests=30000000,max_shell_vertices=20000;
    void validate()const {
        if(!(tolerance>0)||!std::isfinite(tolerance)||!(angular_tolerance>0)||!std::isfinite(angular_tolerance)||
           !max_ray_tests||max_shell_vertices<4)throw std::invalid_argument("QTAIM: invalid star cleanup options");
    }
};
enum class StarCleanupStatus { Unchanged, Repaired, IncompleteSearch, InsufficientCoverage, InvalidCavity };
struct StarCleanupResult {
    StarCleanupStatus status=StarCleanupStatus::Unchanged;
    size_t hidden_before=0,hidden_after=0,ambiguous_before=0,removed=0,local_patches=0,radial_shells=0,triangle_tests=0;
    bool angular_after=false;
    std::vector<SurfaceIndex> removed_source_vertices,new_to_old;
    bool usable()const {return status==StarCleanupStatus::Unchanged||status==StarCleanupStatus::Repaired;}
};
namespace star_preparation_detail {
using relaxation_detail::dot;using relaxation_detail::cross;
using Triangle=std::array<SurfaceIndex,3>;
using Edge=std::pair<SurfaceIndex,SurfaceIndex>;
inline Edge edge(SurfaceIndex a,SurfaceIndex b){return std::minmax(a,b);}
inline SurfacePoint direction(SurfacePoint p,SurfacePoint nucleus) {const auto d=p-nucleus;return d/d.r();}

// Gnomonic hole coordinates preserve radial visibility, unlike an arbitrary
// Cartesian best-fit plane. The patch must lie in an open hemisphere.
inline bool fillHole(const std::vector<SurfaceIndex>& boundary,const std::vector<SurfaceIndex>& interior,
    std::span<const SurfacePoint> positions,SurfacePoint nucleus,double eps,std::vector<Triangle>& output) {
    if(boundary.size()<3)return false;std::vector<SurfaceIndex> refs=boundary;refs.insert(refs.end(),interior.begin(),interior.end());
    SurfacePoint normal;for(auto v:boundary){if((positions[v]-nucleus).r()<=eps)return false;normal+=direction(positions[v],nucleus);}
    if(normal.r()<=eps)return false;normal=normal/normal.r();auto ex=cross(normal,std::abs(normal[0])<.8?SurfacePoint{1,0,0}:SurfacePoint{0,1,0});ex=ex/ex.r();const auto ey=cross(normal,ex);
    using P=regular_grid::P;std::vector<P> xy;
    for(auto v:refs){const auto u=direction(positions[v],nucleus);const double den=dot(u,normal);if(den<=eps)return false;xy.push_back({dot(u,ex)/den,dot(u,ey)/den});}
    auto turn=[&](size_t a,size_t b,size_t c){return regular_grid::turn(xy[a],xy[b],xy[c]);};
    auto crossing=[&](size_t a,size_t b,size_t c,size_t d){return turn(a,b,c)*turn(a,b,d)<0&&turn(c,d,a)*turn(c,d,b)<0;};
    for(size_t i=0;i<boundary.size();++i)for(size_t j=i+1;j<boundary.size();++j){const auto a=i,b=(i+1)%boundary.size(),c=j,d=(j+1)%boundary.size();
        if(a!=c&&a!=d&&b!=c&&b!=d&&crossing(a,b,c,d))return false;}
    std::vector<size_t> polygon(boundary.size());std::iota(polygon.begin(),polygon.end(),0);std::vector<std::array<size_t,3>> triangles;
    while(polygon.size()>3){bool found=false;
        for(size_t j=0;j<polygon.size();++j){const auto a=polygon[(j+polygon.size()-1)%polygon.size()],b=polygon[j],c=polygon[(j+1)%polygon.size()];if(turn(a,b,c)<=eps)continue;
            bool occupied=false;for(auto v:polygon)if(v!=a&&v!=b&&v!=c&&turn(a,b,v)>=-eps&&turn(b,c,v)>=-eps&&turn(c,a,v)>=-eps){occupied=true;break;}
            if(occupied)continue;triangles.push_back({a,b,c});polygon.erase(polygon.begin()+j);found=true;break;}
        if(!found)return false;}
    if(turn(polygon[0],polygon[1],polygon[2])<=eps)return false;triangles.push_back({polygon[0],polygon[1],polygon[2]});
    for(size_t v=boundary.size();v<refs.size();++v){bool inserted=false;
        for(size_t i=0;i<triangles.size();++i){const auto t=triangles[i];std::array<long double,3> sides{turn(t[0],t[1],v),turn(t[1],t[2],v),turn(t[2],t[0],v)};
            if(*std::min_element(sides.begin(),sides.end())<=eps)continue; // Edge/duplicate directions use the radial fallback.
            triangles[i]={t[0],t[1],v};triangles.push_back({t[1],t[2],v});triangles.push_back({t[2],t[0],v});inserted=true;break;}
        if(!inserted)return false;}
    for(auto t:triangles)output.push_back({refs[t[0]],refs[t[1]],refs[t[2]]});return true;
}

inline bool localRepair(const IndependentTopology& top,const IndependentShell& shell,std::span<const SurfacePoint> p,
    std::span<const uint8_t> remove,double eps,std::vector<Triangle>& result,size_t& patches) {
    struct Link {Edge edge;size_t triangle;};std::vector<Link> links;std::vector<uint8_t> affected(shell.end_triangle-shell.first_triangle);
    for(size_t t=shell.first_triangle;t<shell.end_triangle;++t){const auto& v=top.triangles[t].vertices;for(auto x:v)affected[t-shell.first_triangle]|=remove[x];
        for(size_t k=0;k<3;++k)links.push_back({edge(v[k],v[(k+1)%3]),t-shell.first_triangle});}
    std::sort(links.begin(),links.end(),[](auto a,auto b){return std::tie(a.edge,a.triangle)<std::tie(b.edge,b.triangle);});
    std::vector<std::vector<size_t>> adjacent(affected.size());
    for(size_t i=0;i<links.size();i+=2){if(i+1==links.size()||links[i].edge!=links[i+1].edge)return false;
        adjacent[links[i].triangle].push_back(links[i+1].triangle);adjacent[links[i+1].triangle].push_back(links[i].triangle);}
    for(size_t t=0;t<affected.size();++t)if(!affected[t])result.push_back(top.triangles[t+shell.first_triangle].vertices);
    std::vector<uint8_t> seen(affected.size());
    for(size_t seed=0;seed<affected.size();++seed)if(affected[seed]&&!seen[seed]){std::vector<size_t> component{seed};seen[seed]=1;
        for(size_t i=0;i<component.size();++i)for(auto next:adjacent[component[i]])if(affected[next]&&!seen[next]){seen[next]=1;component.push_back(next);}
        std::vector<std::pair<SurfaceIndex,SurfaceIndex>> boundary;std::vector<SurfaceIndex> retained;
        for(auto tid:component){const auto& v=top.triangles[tid+shell.first_triangle].vertices;for(auto x:v)if(!remove[x])retained.push_back(x);
            for(size_t k=0;k<3;++k){const auto e=edge(v[k],v[(k+1)%3]);const auto found=std::lower_bound(links.begin(),links.end(),e,[](auto l,auto x){return l.edge<x;});
                const auto other=found->triangle==tid?(found+1)->triangle:found->triangle;
                if(!affected[other])boundary.emplace_back(v[k],v[(k+1)%3]);}}
        if(boundary.size()<3)return false;std::sort(boundary.begin(),boundary.end());
        for(size_t i=1;i<boundary.size();++i)if(boundary[i-1].first==boundary[i].first)return false;
        std::vector<SurfaceIndex> loop;auto current=boundary.front().first;
        for(size_t i=0;i<boundary.size();++i){if(std::find(loop.begin(),loop.end(),current)!=loop.end())return false;loop.push_back(current);
            const auto found=std::lower_bound(boundary.begin(),boundary.end(),std::pair{current,SurfaceIndex{0}});if(found==boundary.end()||found->first!=current)return false;current=found->second;}
        if(current!=loop.front())return false;
        std::sort(retained.begin(),retained.end());retained.erase(std::unique(retained.begin(),retained.end()),retained.end());std::vector<SurfaceIndex> interior;
        for(auto x:retained)if(std::find(loop.begin(),loop.end(),x)==loop.end())interior.push_back(x);
        if(!fillHole(loop,interior,p,shell.nucleus,eps,result))return false;++patches;
    }return true;
}

// Fallback for a non-disk cavity, a folded angular contour or faces whose
// interiors fold despite visible vertices. Hull only unit ray directions, never
// Cartesian positions: concave radial density surfaces remain concave.
inline bool radialTriangulation(std::span<const SurfaceIndex> refs,std::span<const SurfacePoint> p,SurfacePoint nucleus,
    double eps,std::vector<Triangle>& result) {
    if(refs.size()<4)return false;std::vector<SurfacePoint> u;for(auto v:refs){if((p[v]-nucleus).r()<=eps)return false;u.push_back(direction(p[v],nucleus));}
    auto distance=[](const SurfacePoint& a,const SurfacePoint& b){return dot(a-b,a-b);};
    const size_t a=0;size_t b=1;for(size_t i=2;i<u.size();++i)if(distance(u[a],u[i])>distance(u[a],u[b]))b=i;
    size_t c=a;double largest=0;for(size_t i=0;i<u.size();++i){const double s=cross(u[b]-u[a],u[i]-u[a]).r();if(s>largest){largest=s;c=i;}}
    if(largest<=eps)return false;size_t d=a;largest=0;const auto normal=cross(u[b]-u[a],u[c]-u[a]);
    for(size_t i=0;i<u.size();++i){const double s=std::abs(dot(normal,u[i]-u[a]));if(s>largest){largest=s;d=i;}}
    if(largest<=eps)return false;const auto center=(u[a]+u[b]+u[c]+u[d])*.25;
    using Face=std::array<size_t,3>;std::vector<Face> faces;
    auto oriented=[&](Face f){if(dot(cross(u[f[1]]-u[f[0]],u[f[2]]-u[f[0]]),center-u[f[0]])>0)std::swap(f[1],f[2]);return f;};
    faces={oriented({a,b,c}),oriented({a,d,b}),oriented({b,d,c}),oriented({c,d,a})};
    for(size_t i=0;i<u.size();++i)if(i!=a&&i!=b&&i!=c&&i!=d){std::vector<uint8_t> visible(faces.size());size_t count=0;
        for(size_t j=0;j<faces.size();++j){const auto f=faces[j];const auto n=cross(u[f[1]]-u[f[0]],u[f[2]]-u[f[0]]);
            visible[j]=dot(n,u[i]-u[f[0]])>eps*n.r();count+=visible[j];}
        if(!count)return false; // Coincident or numerically unresolved directions cannot be silently discarded.
        std::vector<std::pair<size_t,size_t>> horizon;
        for(size_t j=0;j<faces.size();++j)if(visible[j])for(size_t k=0;k<3;++k)horizon.emplace_back(faces[j][k],faces[j][(k+1)%3]);
        std::sort(horizon.begin(),horizon.end());std::vector<Face> next;
        for(size_t j=0;j<faces.size();++j)if(!visible[j])next.push_back(faces[j]);
        for(auto e:horizon)if(!std::binary_search(horizon.begin(),horizon.end(),std::pair{e.second,e.first}))next.push_back(oriented({e.first,e.second,i}));
        faces=std::move(next);
    }
    std::vector<uint8_t> used(refs.size());
    for(auto f:faces){const auto n=cross(u[f[1]]-u[f[0]],u[f[2]]-u[f[0]]);if(dot(n,u[f[0]])<=eps*n.r())return false;
        for(auto i:f)used[i]=1;result.push_back({refs[f[0]],refs[f[1]],refs[f[2]]});}
    return std::find(used.begin(),used.end(),uint8_t(0))==used.end();
}
inline bool angular(const std::vector<Triangle>& triangles,std::span<const SurfacePoint> p,SurfacePoint nucleus,double tolerance) {
    double omega=0;
    for(auto t:triangles){const auto a=p[t[0]]-nucleus,b=p[t[1]]-nucleus,c=p[t[2]]-nucleus;const auto n=cross(b-a,c-a);
        if(n.r()==0||dot(n,a)<=tolerance*n.r())return false;
        omega+=2*std::atan2(dot(a,cross(b,c)),a.r()*b.r()*c.r()+dot(a,b)*c.r()+dot(b,c)*a.r()+dot(c,a)*b.r());}
    return std::abs(omega-4*std::numbers::pi)<1e-6;
}
}

inline StarCleanupResult cleanIndependentStar(IndependentBasins& state,const StarCleanupOptions& options={},voronoi::WorkerPool* pool=nullptr) {
    options.validate();StarCleanupResult report;const auto& old=state.topology();const auto& p=state.positions();
    const auto initial=checkIndependentStar(state,options.tolerance,options.max_ray_tests,pool);
    report.hidden_before=initial.hidden_count;report.ambiguous_before=initial.ambiguous_count;report.triangle_tests=initial.triangle_tests;
    if(initial.limited){report.status=StarCleanupStatus::IncompleteSearch;return report;}
    if(!initial.hidden_count&&!initial.ambiguous_count&&initial.angular_coverage_valid){report.angular_after=true;report.new_to_old.resize(p.size());std::iota(report.new_to_old.begin(),report.new_to_old.end(),SurfaceIndex{0});return report;}
    std::vector<uint8_t> remove(p.size());
    for(size_t i=0;i<p.size();++i)if(initial.hidden[i]&&!initial.ambiguous[i]){remove[i]=1;report.removed_source_vertices.push_back(independent_detail::index(i));}
    std::vector<std::vector<star_preparation_detail::Triangle>> triangles(old.shells.size());
    for(size_t b=0;b<old.shells.size();++b){const auto& shell=old.shells[b];std::vector<SurfaceIndex> retained;
        for(size_t v=shell.first_vertex;v<shell.end_vertex;++v)if(!remove[v])retained.push_back(independent_detail::index(v));
        if(retained.size()>options.max_shell_vertices||retained.size()<4){report.status=StarCleanupStatus::InsufficientCoverage;return report;}
        size_t patches=0;
        const bool local=star_preparation_detail::localRepair(old,shell,p,remove,options.angular_tolerance,triangles[b],patches);
        if(local&&star_preparation_detail::angular(triangles[b],p,shell.nucleus,options.tolerance))report.local_patches+=patches;
        else{triangles[b].clear();if(!star_preparation_detail::radialTriangulation(retained,p,shell.nucleus,options.angular_tolerance,triangles[b])){
                report.status=StarCleanupStatus::InsufficientCoverage;return report;}++report.radial_shells;}
    }
    auto top=std::make_shared<IndependentTopology>();top->source_generation=old.source_generation;top->frame=old.frame;top->generation=old.generation+1;
    std::vector<SurfacePoint> positions;std::vector<SurfaceIndex> mapping(p.size(),invalid_surface_index);
    for(size_t b=0;b<old.shells.size();++b){auto shell=old.shells[b];shell.first_vertex=positions.size();shell.first_triangle=top->triangles.size();
        for(size_t i=old.shells[b].first_vertex;i<old.shells[b].end_vertex;++i)if(!remove[i]){mapping[i]=independent_detail::index(positions.size());positions.push_back(p[i]);
            report.new_to_old.push_back(independent_detail::index(i));top->origins.push_back(old.origins[i]);top->owners.push_back(independent_detail::index(b));top->target_spacing.push_back(old.target_spacing[i]);}
        for(auto tri:triangles[b]){for(auto& v:tri)v=mapping[v];top->triangles.push_back({tri,invalid_surface_index});}
        shell.end_vertex=positions.size();shell.end_triangle=top->triangles.size();top->shells.push_back(shell);}
    independent_detail::adjacency(*top);
    try{
        IndependentBasins candidate(top,std::move(positions));const auto checked=checkIndependentStar(candidate,options.tolerance,options.max_ray_tests,pool);
        report.triangle_tests+=checked.triangle_tests;report.hidden_after=checked.hidden_count;report.angular_after=checked.angular_coverage_valid;
        if(checked.limited){report.status=StarCleanupStatus::IncompleteSearch;return report;}
        if(checked.hidden_count||checked.ambiguous_count||!checked.angular_coverage_valid){report.status=StarCleanupStatus::InvalidCavity;return report;}
        report.removed=report.removed_source_vertices.size();state=std::move(candidate);report.status=StarCleanupStatus::Repaired;
    }catch(const std::invalid_argument&){report.status=StarCleanupStatus::InvalidCavity;}
    return report;
}

struct StarPreparationOptions {StarCleanupOptions cleanup;size_t max_rounds=8;IndependentRelaxationOptions relaxation;};
enum class StarPreparationStatus { Ready, RoundLimit, CleanupFailed, OptimizationFailed };
enum class StarPreparationStage { Cleanup, Optimization };
struct StarPreparationRound {size_t round=0;StarCleanupResult cleanup;IndependentRelaxationResult optimization;};
struct StarPreparationResult {StarPreparationStatus status=StarPreparationStatus::RoundLimit;std::vector<StarPreparationRound> rounds;};
template<class Field> StarPreparationResult prepareStarForFusion(IndependentBasins& state,const Field& field,const StarPreparationOptions& options={},
    voronoi::WorkerPool* pool=nullptr,const std::function<void(size_t,StarPreparationStage,const IndependentBasins&)>& observer={}) {
    if(!options.max_rounds)throw std::invalid_argument("QTAIM: empty star preparation budget");StarPreparationResult result;
    auto relaxation=options.relaxation;
    relaxation.alpha.initial=0;
    relaxation.max_iterations=1;
    relaxation.mesh.enabled=false;
    relaxation.check_final_star=false;
    relaxation.mesh_spacing_on_first_zero.reset();
    relaxation.validate();
    for(size_t k=1;k<=options.max_rounds;++k){StarPreparationRound round;round.round=k;round.cleanup=cleanIndependentStar(state,options.cleanup,pool);
        if(!round.cleanup.usable()){result.rounds.push_back(round);result.status=StarPreparationStatus::CleanupFailed;return result;}
        if(round.cleanup.status==StarCleanupStatus::Unchanged){result.status=StarPreparationStatus::Ready;return result;}
        if(observer)observer(k,StarPreparationStage::Cleanup,state);
        round.optimization=relaxSurface(state,field,relaxation,pool);result.rounds.push_back(round);
        if(observer)observer(k,StarPreparationStage::Optimization,state);
        const auto status=round.optimization.status;
        if(round.optimization.iterations!=1||(status!=RelaxationStatus::Converged&&status!=RelaxationStatus::IterationLimit&&
            status!=RelaxationStatus::Stopped&&status!=RelaxationStatus::Stalled)){
            result.status=StarPreparationStatus::OptimizationFailed;return result;}
        const auto checked=checkIndependentStar(state,options.cleanup.tolerance,options.cleanup.max_ray_tests,pool);
        if(!checked.limited&&!checked.hidden_count&&!checked.ambiguous_count&&checked.angular_coverage_valid){result.status=StarPreparationStatus::Ready;return result;}
    }return result;
}
} // namespace cpplib::qtaim
