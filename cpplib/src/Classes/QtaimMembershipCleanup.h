// SPDX-License-Identifier: Apache-2.0
#pragma once
#include <chrono>
#include <numbers>
#include <span>
#include "QtaimPointCollapse.h"

namespace cpplib::qtaim {
enum class MembershipCleanupScope { Changed, ChangedAndNeighbors, All };
enum class MembershipIssueKind { RankBelowTwo, NoClosedShell, AmbiguousShell, RayAmbiguous };
// Provisional topology data. Geometry and reciprocal triangle interfaces are
// deliberately not published until the later surface reconstruction accepts it.
struct SurfaceMemberships {
    std::shared_ptr<const SurfaceTopology> source;
    uint64_t frame=0;
    std::vector<std::vector<BasinImage>> basins;
    std::vector<VertexKind> kinds;
    std::shared_ptr<const std::vector<SurfacePoint>> sampled_positions;
};
struct MembershipRemoval {SurfaceIndex vertex;BasinImage basin;auto operator<=>(const MembershipRemoval&)const=default;};
struct MembershipIssue {SurfaceIndex vertex;BasinImage basin;MembershipIssueKind kind;size_t rank;auto operator<=>(const MembershipIssue&)const=default;};
struct MembershipCleanupOptions {
    MembershipCleanupScope scope=MembershipCleanupScope::ChangedAndNeighbors;
    double absolute_tolerance=1e-9,relative_tolerance=1e-9;
    size_t max_triangle_tests=10000000;
    bool require_star_shaped=true;
};
struct MembershipCleanupResult {
    std::vector<MembershipRemoval> removed;
    std::vector<MembershipIssue> issues;
    std::vector<SurfaceIndex> changed_vertices,demoted_vertices;
    size_t checked_vertices=0,checked_memberships=0,shells_built=0,peeled_triangles=0,triangle_tests=0;
    bool limited=false,requires_surface_reconstruction=false; // Retained for source compatibility; ordinary cleanup never requires retriangulation.
    double elapsed_seconds=0;
};
namespace membership_detail {
using point_collapse_detail::unique;
using adaptation_detail::add;
inline SurfacePoint translation(const geometry::Cell<double>& cell,LatticeShift s){return cell.fracToCart()*SurfacePoint{double(s[0]),double(s[1]),double(s[2])};}
struct PlacedEdge {SurfaceIndex edge;LatticeShift shift;auto operator<=>(const PlacedEdge&)const=default;};
struct ShellTriangle {
    std::array<SurfacePoint,3> points;
    std::array<PeriodicVertexRef,3> refs;
    std::array<PlacedEdge,3> edges;
    std::array<size_t,3> edge_ids;
    std::array<int,3> signs;
    SurfaceIndex source_triangle=invalid_surface_index;
};
enum class ShellStatus {Unbuilt, Ready, Missing, Ambiguous};
struct Shell {ShellStatus status=ShellStatus::Unbuilt;SurfacePoint center;std::vector<ShellTriangle> triangles;};
inline double solidAngle(const std::array<SurfacePoint,3>& points,const SurfacePoint& center){
    const auto a=points[0]-center,b=points[1]-center,c=points[2]-center;
    return 2*std::atan2(SurfacePoint::Scalar(a,SurfacePoint::Vector(b,c)),a.r()*b.r()*c.r()+SurfacePoint::Scalar(a,b)*c.r()+SurfacePoint::Scalar(b,c)*a.r()+SurfacePoint::Scalar(c,a)*b.r());
}
inline Shell selectNucleusShell(std::vector<ShellTriangle> triangles,const SurfacePoint& center,
                                const MembershipCleanupOptions& options,MembershipCleanupResult& report){
    ++report.shells_built;Shell shell;shell.center=center;
    struct EdgeUse {PlacedEdge key;size_t triangle,side;auto operator<=>(const EdgeUse&)const=default;};std::vector<EdgeUse> records;
    records.reserve(triangles.size()*3);
    for(size_t i=0;i<triangles.size();++i)for(size_t side=0;side<3;++side)
        records.push_back({triangles[i].edges[side],i,side});
    if(triangles.empty()){shell.status=ShellStatus::Missing;return shell;}
    std::sort(records.begin(),records.end());std::vector<std::vector<size_t>> uses;std::vector<size_t> counts;
    for(size_t i=0;i<records.size();){size_t j=i;uses.push_back({});const auto edge=uses.size()-1;while(j<records.size()&&records[j].key==records[i].key){const auto r=records[j++];triangles[r.triangle].edge_ids[r.side]=edge;uses.back().push_back(r.triangle);}counts.push_back(j-i);i=j;}
    // Peel open sheets/flaps. A flap attached to a valid shell temporarily
    // raises its attachment-edge valence to three, but its other open edges
    // identify it without deleting either genuine shell triangle.
    std::vector<uint8_t> alive(triangles.size(),1);std::vector<size_t> queue;for(size_t i=0;i<counts.size();++i)if(counts[i]==1)queue.push_back(i);
    for(size_t head=0;head<queue.size();++head){const auto edge=queue[head];if(counts[edge]!=1)continue;
        for(auto id:uses[edge])if(alive[id]){alive[id]=0;++report.peeled_triangles;for(auto e:triangles[id].edge_ids)if(--counts[e]==1)queue.push_back(e);break;}}
    std::vector<uint8_t> visited(triangles.size());size_t containing=0;bool uncertain=false;
    for(size_t first=0;first<triangles.size();++first)if(alive[first]&&!visited[first]){
        std::vector<size_t> component{first};visited[first]=1;bool closed=true,radial=true;double angle=0;
        for(size_t head=0;head<component.size();++head){const auto id=component[head];const auto& tri=triangles[id];
            for(auto e:tri.edge_ids){int sign=0;if(counts[e]!=2)closed=false;for(auto other:uses[e])if(alive[other]){
                    const auto& t=triangles[other];for(size_t j=0;j<3;++j)if(t.edge_ids[j]==e)sign+=t.signs[j];
                    if(!visited[other]){visited[other]=1;component.push_back(other);}}
                if(sign!=0)closed=false;}
            const auto n=SurfacePoint::Vector(tri.points[1]-tri.points[0],tri.points[2]-tri.points[0]);const double length=n.r();
            const double scale=std::max({(tri.points[0]-center).r(),(tri.points[1]-center).r(),(tri.points[2]-center).r()});
            radial&=length>0&&SurfacePoint::Scalar(n,tri.points[0]-center)>length*(options.absolute_tolerance+options.relative_tolerance*scale);
            const double a=solidAngle(tri.points,center);angle+=a;if(!std::isfinite(a))closed=false;
        }
        if(!closed){uncertain=true;continue;}
        constexpr double sphere=4*std::numbers::pi;const double error=1e-7*std::max(1.,double(component.size())/1000.);
        if(std::abs(angle)<error)continue; // A disconnected closed bubble outside the nucleus.
        if(std::abs(angle-sphere)>error||(options.require_star_shaped&&!radial)){uncertain=true;continue;}
        // Reject pinched/disconnected vertex fans even when edge valence is two.
        struct VertexUse {PeriodicVertexRef center,from,to;auto operator<=>(const VertexUse&)const=default;};std::vector<VertexUse> vertex_uses;
        for(auto id:component)for(size_t j=0;j<3;++j){const auto& refs=triangles[id].refs;const auto c=refs[j];vertex_uses.push_back({c,{refs[(j+1)%3].vertex,subtractShift(refs[(j+1)%3].shift,c.shift)},{refs[(j+2)%3].vertex,subtractShift(refs[(j+2)%3].shift,c.shift)}});}
        std::sort(vertex_uses.begin(),vertex_uses.end());bool fans=true;
        for(size_t i=0;i<vertex_uses.size()&&fans;){size_t j=i;std::vector<point_collapse_detail::Link> links;while(j<vertex_uses.size()&&vertex_uses[j].center==vertex_uses[i].center){const auto& v=vertex_uses[j++];links.push_back({0,{},v.from,v.to});}fans=point_collapse_detail::validLinks(links,true);i=j;}
        if(!fans){uncertain=true;continue;}
        ++containing;for(auto id:component)shell.triangles.push_back(triangles[id]);
    }
    shell.status=uncertain||containing>1?ShellStatus::Ambiguous:containing==1?ShellStatus::Ready:ShellStatus::Missing;
    if(shell.status!=ShellStatus::Ready)shell.triangles.clear();return shell;
}
inline Shell buildShell(const SurfaceState& state,SurfaceIndex basin,const SurfacePoint& center,const MembershipCleanupOptions& options,MembershipCleanupResult& report){
    const auto& top=*state.topology();std::vector<ShellTriangle> triangles;
    for(auto use:top.basins[basin].surfaces)for(auto id:top.surfaces[use.surface].triangles){
        const auto& tri=top.triangles[id];ShellTriangle t;const auto offset=translation(state.cell(),use.shift);
        t.source_triangle=id;
        for(size_t j=0;j<3;++j){t.points[j]=state.position(tri.vertices[j])+offset;t.refs[j]=tri.vertices[j];t.refs[j].shift=add(t.refs[j].shift,use.shift);
            t.edges[j]={tri.edges[j].edge,add(tri.edges[j].shift,use.shift)};t.signs[j]=int(tri.edges[j].orientation)*int(use.orientation);}
        if(use.orientation==Orientation::Reverse){std::swap(t.points[1],t.points[2]);std::swap(t.refs[1],t.refs[2]);}triangles.push_back(t);
    }
    return selectNucleusShell(std::move(triangles),center,options,report);
}
enum class Location {InsideOrBoundary, Outside, Ambiguous, Limited};
inline Location locate(const Shell& shell,const SurfacePoint& point,const MembershipCleanupOptions& options,MembershipCleanupResult& report){
    const auto direction=point-shell.center;const double length=direction.r();const double tolerance=options.absolute_tolerance+options.relative_tolerance*length;
    if(length<=tolerance)return Location::InsideOrBoundary;const auto ray=direction/length;std::vector<double> hits;
    for(const auto& tri:shell.triangles){if(report.triangle_tests>=options.max_triangle_tests){report.limited=true;return Location::Limited;}++report.triangle_tests;
        const auto a=tri.points[0],b=tri.points[1],c=tri.points[2],n=SurfacePoint::Vector(b-a,c-a);const double den=SurfacePoint::Scalar(n,ray);
        if(std::abs(den)<=1e-14*n.r())continue;const double distance=SurfacePoint::Scalar(n,a-shell.center)/den;if(distance<=0)continue;
        const auto q=shell.center+ray*distance;bool inside=true;
        for(size_t j=0;j<3;++j){const auto edge=tri.points[(j+1)%3]-tri.points[j];const double side=SurfacePoint::Scalar(n,SurfacePoint::Vector(edge,q-tri.points[j]));if(side<-(options.absolute_tolerance+options.relative_tolerance*distance)*n.r()*edge.r()){inside=false;break;}}
        if(inside)hits.push_back(distance);
    }
    std::sort(hits.begin(),hits.end());size_t distinct=0;double previous=0;
    for(double hit:hits)if(!distinct||hit-previous>options.absolute_tolerance+options.relative_tolerance*std::max(hit,previous)){++distinct;previous=hit;}
    if(distinct!=1)return Location::Ambiguous;return length>hits.front()+options.absolute_tolerance+options.relative_tolerance*std::max(length,hits.front())?Location::Outside:Location::InsideOrBoundary;
}
inline void validate(const SurfaceState& state,const SurfaceMemberships& memberships){
    if(state.iterationOpen())throw std::logic_error("QTAIM: membership cleanup requires published coordinates");
    if(memberships.source!=state.topology()||memberships.frame!=state.frame()||memberships.basins.size()!=state.geometry().size()||memberships.kinds.size()!=state.geometry().size())throw std::invalid_argument("QTAIM: stale membership topology/frame");
    if(!memberships.sampled_positions || memberships.sampled_positions->size()!=state.geometry().size())
        throw std::invalid_argument("QTAIM: missing membership geometry");
    for (size_t i = 0; i < state.geometry().size(); ++i)
        if ((*memberships.sampled_positions)[i].a != state.geometry().position(i).a)
            throw std::invalid_argument("QTAIM: stale membership geometry");
}
} // namespace membership_detail

inline SurfaceMemberships collectSurfaceMemberships(const SurfaceState& state){
    if(state.iterationOpen())throw std::logic_error("QTAIM: cannot collect memberships during an iteration");
    SurfaceMemberships out;out.source=state.topology();out.frame=state.frame();const auto& top=*state.topology();out.basins.resize(top.vertices.size());
    auto sampled_positions = std::make_shared<std::vector<SurfacePoint>>();
    sampled_positions->reserve(state.geometry().size());
    for (size_t i = 0; i < state.geometry().size(); ++i)
        sampled_positions->push_back(state.geometry().position(i));
    out.sampled_positions = std::move(sampled_positions);
    for(auto c:top.constraints)out.kinds.push_back(c.kind);
    if(!top.point_basins.empty()){out.basins=top.point_basins;for(size_t i=0;i<out.basins.size();++i)if(out.basins[i].size()>=2)out.kinds[i]=out.basins[i].size()==2?VertexKind::FaceInterior:VertexKind::JunctionNode;return out;}
    for(const auto& tri:top.triangles){const auto& key=top.surfaces[tri.surface].key;for(auto ref:tri.vertices){out.basins[ref.vertex].push_back({key.a,subtractShift({},ref.shift)});out.basins[ref.vertex].push_back({key.b,subtractShift(key.shift,ref.shift)});}}
    if(top.skeleton)for(size_t i=0;i<top.constraints.size();++i){const auto c=top.constraints[i];if(c.kind==VertexKind::JunctionNode){const auto& b=top.skeleton->nodes.at(c.owner).basins;out.basins[i].insert(out.basins[i].end(),b.begin(),b.end());}}
    for(size_t i=0;i<out.basins.size();++i){membership_detail::unique(out.basins[i]);if(out.basins[i].size()>2)out.kinds[i]=VertexKind::JunctionNode;}return out;
}
inline std::vector<SurfaceIndex> membershipCleanupSeeds(const PointCollapseResult& collapse){
    std::vector<SurfaceIndex> ids;for(auto ref:collapse.old_to_new)ids.push_back(ref.vertex);std::sort(ids.begin(),ids.end());std::vector<SurfaceIndex> out;
    for(size_t i=0;i<ids.size();){size_t j=i+1;while(j<ids.size()&&ids[j]==ids[i])++j;if(j-i>1)out.push_back(ids[i]);i=j;}return out;
}
// Mutates the provisional membership table, never the accepted mesh. A later
// reconstruction must reconcile changed labels with reciprocal interfaces.
inline MembershipCleanupResult cleanupBasinMemberships(const SurfaceState& state,SurfaceMemberships& memberships,std::span<const BasinCenter> centers,std::span<const SurfaceIndex> changed,const MembershipCleanupOptions& options={}){
    using namespace membership_detail;validate(state,memberships);const auto begin=std::chrono::steady_clock::now();MembershipCleanupResult result;
    if(!std::isfinite(options.absolute_tolerance)||options.absolute_tolerance<=0||!std::isfinite(options.relative_tolerance)||options.relative_tolerance<0||!options.max_triangle_tests)throw std::invalid_argument("QTAIM: invalid membership cleanup options");
    if(options.scope!=MembershipCleanupScope::Changed&&options.scope!=MembershipCleanupScope::ChangedAndNeighbors&&options.scope!=MembershipCleanupScope::All)throw std::invalid_argument("QTAIM: invalid membership cleanup scope");
    const auto& top=*state.topology();std::vector<BasinCenter> sorted(centers.begin(),centers.end());std::sort(sorted.begin(),sorted.end(),[](const auto& a,const auto& b){return a.atom<b.atom;});
    for(size_t i=0;i<sorted.size();++i){if(i&&sorted[i].atom==sorted[i-1].atom)throw std::invalid_argument("QTAIM: duplicate nucleus ID");for(size_t j=0;j<3;++j)if(!std::isfinite(sorted[i].position[j]))throw std::invalid_argument("QTAIM: nonfinite nucleus");}
    std::vector<std::pair<StableAtomId,SurfaceIndex>> basin_ids;for(size_t i=0;i<top.basins.size();++i)basin_ids.push_back({top.basins[i].atom,SurfaceIndex(i)});std::sort(basin_ids.begin(),basin_ids.end());
    std::vector<uint8_t> selected(top.vertices.size());for(auto v:changed){if(v>=selected.size())throw std::out_of_range("QTAIM: invalid changed membership vertex");selected[v]=1;}
    if(options.scope==MembershipCleanupScope::All)std::fill(selected.begin(),selected.end(),1);
    else if(options.scope==MembershipCleanupScope::ChangedAndNeighbors){const auto seeds=selected;for(const auto& edge:top.edges)if(seeds[edge.key.a]||seeds[edge.key.b])selected[edge.key.a]=selected[edge.key.b]=1;}
    for(size_t v=0;v<selected.size();++v)if(selected[v]){const auto& labels=memberships.basins[v];if(!std::is_sorted(labels.begin(),labels.end())||std::adjacent_find(labels.begin(),labels.end())!=labels.end())throw std::invalid_argument("QTAIM: memberships must be unique/sorted");
        for(auto label:labels){const auto b=std::lower_bound(basin_ids.begin(),basin_ids.end(),std::pair{label.atom,SurfaceIndex(0)});const auto c=std::lower_bound(sorted.begin(),sorted.end(),label.atom,[](const auto& a,auto atom){return a.atom<atom;});
            if(b==basin_ids.end()||b->first!=label.atom||c==sorted.end()||c->atom!=label.atom)throw std::invalid_argument("QTAIM: membership has no basin/nucleus");}}
    std::vector<Shell> shells(top.basins.size());
    for(SurfaceIndex v=0;v<selected.size();++v)if(selected[v]){++result.checked_vertices;auto labels=memberships.basins[v];std::vector<BasinImage> kept;bool point_limited=false;
        for(auto label:labels){++result.checked_memberships;const auto b=std::lower_bound(basin_ids.begin(),basin_ids.end(),std::pair{label.atom,SurfaceIndex(0)})->second;auto& shell=shells[b];
            if(shell.status==ShellStatus::Unbuilt){const auto c=std::lower_bound(sorted.begin(),sorted.end(),label.atom,[](const auto& a,auto atom){return a.atom<atom;});shell=buildShell(state,b,c->position,options,result);}
            if(shell.status!=ShellStatus::Ready){kept.push_back(label);result.issues.push_back({v,label,shell.status==ShellStatus::Missing?MembershipIssueKind::NoClosedShell:MembershipIssueKind::AmbiguousShell,labels.size()});continue;}
            bool on_shell=false;const PeriodicVertexRef placed{v,subtractShift({},label.shift)};
            for(const auto& tri:shell.triangles)if(std::find(tri.refs.begin(),tri.refs.end(),placed)!=tri.refs.end()){on_shell=true;break;}
            if(on_shell){kept.push_back(label);continue;}
            const auto location=locate(shell,state.geometry().position(v)-translation(state.cell(),label.shift),options,result);
            if(location==Location::Limited){point_limited=true;break;}
            if(location==Location::Outside)continue;kept.push_back(label);if(location==Location::Ambiguous)result.issues.push_back({v,label,MembershipIssueKind::RayAmbiguous,labels.size()});
        }
        if(point_limited)break; // Never commit an incomplete decision for this point.
        for(auto label:labels)if(!std::binary_search(kept.begin(),kept.end(),label))result.removed.push_back({v,label});
        if(kept!=labels){memberships.basins[v]=kept;result.changed_vertices.push_back(v);}
        if(kept.size()<2){result.issues.push_back({v,{},MembershipIssueKind::RankBelowTwo,kept.size()});continue;}
        const auto kind=kept.size()==2?VertexKind::FaceInterior:VertexKind::JunctionNode;
        if(memberships.kinds[v]!=kind){if(kind==VertexKind::FaceInterior)result.demoted_vertices.push_back(v);if(kept==labels)result.changed_vertices.push_back(v);memberships.kinds[v]=kind;}
    }
    std::sort(result.issues.begin(),result.issues.end());result.elapsed_seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();return result;
}
// Publishes labels/classes only. Mesh edges, triangle corners, coordinates and
// ordered network links are retained byte-for-byte; no surface is retriangulated.
class SurfaceMembershipEditor {
public:
    static bool apply(SurfaceState& state,const SurfaceMemberships& memberships){
        membership_detail::validate(state,memberships);
        for(const auto& labels:memberships.basins)if(labels.size()<2)return false;
        const auto old_memberships = collectSurfaceMemberships(state);
        auto top=std::make_shared<SurfaceTopology>(*state.topology());
        if(top->generation==UINT64_MAX)throw std::overflow_error("QTAIM: topology generation overflow");++top->generation;
        auto skeleton=top->skeleton?std::make_shared<SurfaceSkeleton>(*top->skeleton):std::make_shared<SurfaceSkeleton>();
        if(skeleton->version==UINT64_MAX)throw std::overflow_error("QTAIM: skeleton version overflow");++skeleton->version;
        top->point_basins=memberships.basins;
        for(size_t i=0;i<top->constraints.size();++i){auto& c=top->constraints[i];const auto& labels=memberships.basins[i];
            if(c.kind==VertexKind::JunctionNode&&c.owner<skeleton->nodes.size())skeleton->nodes[c.owner].basins=labels;
            if(labels.size()==2){
                // A real existing interface is sufficient; links to other points remain.
                const auto canonical=canonicalInterface(labels[0].atom,labels[1].atom,subtractShift(labels[1].shift,labels[0].shift));
                const auto face=std::find_if(top->surfaces.begin(),top->surfaces.end(),[&](const auto& f){return f.key==canonical.key;});
                if(face==top->surfaces.end())return false;const auto id=SurfaceIndex(face-top->surfaces.begin());
                const auto origin=canonical.orientation==Orientation::Forward?labels[0].shift:labels[1].shift;bool present=false;
                for(auto tid:face->triangles)for(auto ref:top->triangles[tid].vertices)present|=ref.vertex==i&&ref.shift==subtractShift({},origin);
                if(!present)return false;
                auto patch=std::find_if(skeleton->patches.begin(),skeleton->patches.end(),[&](const auto& p){return p.surface==id;});
                if(patch==skeleton->patches.end()){skeleton->patches.push_back({id,{}, {}});c={VertexKind::FaceInterior,SurfaceIndex(skeleton->patches.size()-1)};}
                else c={VertexKind::FaceInterior,SurfaceIndex(patch-skeleton->patches.begin())};
            }else if(c.kind==VertexKind::FaceInterior){c={VertexKind::JunctionNode,SurfaceIndex(skeleton->nodes.size())};skeleton->nodes.push_back({labels,{}, {}});}
            // Old curve tags/line IDs remain as storage compatibility metadata;
            // the optimizer handles both tags with the same geometric rule.
        }
        top->skeleton=std::move(skeleton);
        auto correction=state.correction();
        for(size_t i=0;i<correction.size();++i) {
            const auto before=state.topology()->constraints[i], after=top->constraints[i];
            if(before.kind==after.kind && before.owner==after.owner &&
                old_memberships.basins[i]==memberships.basins[i]) continue;
            correction[i].last_tangential={};
            correction[i].mode=memberships.basins[i].size()==2?CorrectionMode::MeshNormal:CorrectionMode::Joint;
        }
        auto geometry=state.geometry();SurfaceState candidate(top,state.cell(),std::move(geometry),state.frame(),state.resolution(),std::move(correction));state=std::move(candidate);return true;
    }
};
inline bool applyBasinMembershipCleanup(SurfaceState& state,const SurfaceMemberships& memberships){return SurfaceMembershipEditor::apply(state,memberships);}
struct MembershipCleanupComparison {
    std::array<SurfaceMemberships,3> states;
    std::array<MembershipCleanupResult,3> results;
    std::array<bool,3> matches_all{};
    std::array<std::vector<MembershipRemoval>,3> missed_removals;
};
inline MembershipCleanupComparison compareMembershipCleanup(const SurfaceState& state,const SurfaceMemberships& initial,std::span<const BasinCenter> centers,std::span<const SurfaceIndex> changed,MembershipCleanupOptions options={}){
    MembershipCleanupComparison comparison;constexpr std::array scopes{MembershipCleanupScope::Changed,MembershipCleanupScope::ChangedAndNeighbors,MembershipCleanupScope::All};
    for(size_t i=0;i<3;++i){comparison.states[i]=initial;options.scope=scopes[i];comparison.results[i]=cleanupBasinMemberships(state,comparison.states[i],centers,changed,options);}
    for(size_t i=0;i<3;++i){comparison.matches_all[i]=comparison.states[i].basins==comparison.states[2].basins&&comparison.states[i].kinds==comparison.states[2].kinds&&comparison.results[i].issues==comparison.results[2].issues&&!comparison.results[i].limited&&!comparison.results[2].limited;
        for(auto removal:comparison.results[2].removed)if(std::binary_search(comparison.states[i].basins[removal.vertex].begin(),comparison.states[i].basins[removal.vertex].end(),removal.basin))comparison.missed_removals[i].push_back(removal);}
    return comparison;
}
} // namespace cpplib::qtaim
