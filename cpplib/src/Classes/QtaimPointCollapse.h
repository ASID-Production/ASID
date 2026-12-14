// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "QtaimRemeshing.h"

namespace cpplib::qtaim::point_collapse_detail {
using namespace adaptation_detail;
template<class T> inline void unique(std::vector<T>& v){std::sort(v.begin(),v.end());v.erase(std::unique(v.begin(),v.end()),v.end());}
struct TriangleKey {
    SurfaceIndex surface;
    std::array<PeriodicVertexRef,3> vertices;
    auto operator<=>(const TriangleKey&)const=default;
};
inline TriangleKey triangleKey(const SurfaceTriangle& t){
    auto v=t.vertices;std::sort(v.begin(),v.end());const auto base=v[0].shift;
    for(auto& r:v)r.shift=subtractShift(r.shift,base);
    return {t.surface,v};
}
struct BasinUse {SurfaceIndex basin;LatticeShift shift;int orientation;};
struct Link {
    SurfaceIndex basin;LatticeShift placement;PeriodicVertexRef from,to;
    auto operator<=>(const Link&)const=default;
};
// A vertex link is one cycle in a closed basin, or one path/cycle in an open
// diagnostic patch. Checking degrees alone would allow a pinched double fan.
inline bool validLinks(std::vector<Link>& links,bool closed){
    std::sort(links.begin(),links.end());
    for(size_t first=0;first<links.size();){
        size_t last=first+1;while(last<links.size()&&links[last].basin==links[first].basin&&links[last].placement==links[first].placement)++last;
        std::vector<PeriodicVertexRef> vertices;for(size_t i=first;i<last;++i){vertices.push_back(links[i].from);vertices.push_back(links[i].to);}unique(vertices);
        std::vector<size_t> in(vertices.size()),out(vertices.size()),parent(vertices.size());std::iota(parent.begin(),parent.end(),0);
        auto root=[&](size_t i){while(parent[i]!=i)i=parent[i];return i;};
        for(size_t i=first;i<last;++i){const size_t a=std::lower_bound(vertices.begin(),vertices.end(),links[i].from)-vertices.begin(),b=std::lower_bound(vertices.begin(),vertices.end(),links[i].to)-vertices.begin();
            if(a==b||++out[a]>1||++in[b]>1)return false;parent[root(b)]=root(a);}
        size_t starts=0,ends=0;for(size_t i=0;i<vertices.size();++i){if(root(i)!=root(0))return false;if(!in[i])++starts;if(!out[i])++ends;}
        if(closed?(starts||ends):!((starts==0&&ends==0)||(starts==1&&ends==1)))return false;
        first=last;
    }
    return true;
}

// Rebuild the sampled junction network from actual shared mesh edges. Preserve
// surviving old line edges too (useful for diagnostic patches with one face).
// Every promoted point becomes a real skeleton node; interior curve samples
// remain curve samples. No stale original node/line IDs survive publication.
inline void rebuildSkeleton(SurfaceTopology& t,const std::vector<EdgeKey>& old_line_edges){
    const size_t n=t.vertices.size();auto skeleton=std::make_shared<SurfaceSkeleton>();
    if(t.skeleton){if(t.skeleton->version==UINT64_MAX)throw std::overflow_error("QTAIM: skeleton version overflow");skeleton->version=t.skeleton->version+1;}
    std::vector<std::vector<SurfaceIndex>> junction(n),edge_surfaces(t.edges.size());
    std::vector<uint8_t> active(t.edges.size()),used(t.edges.size());
    for(size_t i=0;i<t.edges.size();++i){const auto& e=t.edges[i];auto& faces=edge_surfaces[i];for(auto id:e.triangles)faces.push_back(t.triangles[id].surface);unique(faces);
        active[i]=faces.size()>1||std::binary_search(old_line_edges.begin(),old_line_edges.end(),e.key);
        if(active[i]){junction[e.key.a].push_back(SurfaceIndex(i));junction[e.key.b].push_back(SurfaceIndex(i));}}
    for(size_t i=0;i<n;++i){if(!junction[i].empty()){
            if(t.constraints[i].kind==VertexKind::FaceInterior||junction[i].size()!=2||edge_surfaces[junction[i][0]]!=edge_surfaces[junction[i][1]])t.constraints[i].kind=VertexKind::JunctionNode;
            else if(t.constraints[i].kind!=VertexKind::JunctionNode)t.constraints[i].kind=VertexKind::JunctionCurve;
        }else if(t.vertices[i].surfaces.size()>1)t.constraints[i].kind=VertexKind::JunctionNode;}
    // An all-curve periodic loop needs one explicit endpoint node for the
    // existing ordered-line representation. Choose its lowest mesh ID.
    std::vector<uint8_t> seen(n);
    for(SurfaceIndex i=0;i<n;++i)if(!seen[i]&&!junction[i].empty()){
        std::vector<SurfaceIndex> stack{i},component;bool node=false;seen[i]=1;
        while(!stack.empty()){const auto v=stack.back();stack.pop_back();component.push_back(v);node|=t.constraints[v].kind==VertexKind::JunctionNode;
            for(auto eid:junction[v]){const auto& e=t.edges[eid].key;const auto w=e.a==v?e.b:e.a;if(!seen[w]){seen[w]=1;stack.push_back(w);}}}
        if(!node)t.constraints[*std::min_element(component.begin(),component.end())].kind=VertexKind::JunctionNode;
    }
    std::vector<SurfaceIndex> node_id(n,invalid_surface_index);
    for(size_t i=0;i<n;++i)if(t.constraints[i].kind==VertexKind::JunctionNode){node_id[i]=SurfaceIndex(skeleton->nodes.size());skeleton->nodes.push_back({});t.constraints[i].owner=node_id[i];}
    skeleton->patches.resize(t.surfaces.size());for(size_t i=0;i<t.surfaces.size();++i)skeleton->patches[i].surface=SurfaceIndex(i);
    t.line_samples.clear();
    for(SurfaceIndex start=0;start<n;++start)if(node_id[start]!=invalid_surface_index)for(auto first:junction[start])if(!used[first]){
        const auto line_id=SurfaceIndex(skeleton->lines.size());LineSampling samples;PeriodicVertexRef current{start,{}};samples.vertices.push_back(current);auto eid=first;
        while(true){if(used[eid])throw std::logic_error("QTAIM: inconsistent junction traversal");used[eid]=1;const auto& e=t.edges[eid].key;
            const bool forward=e.a==current.vertex;current={forward?e.b:e.a,add(current.shift,forward?e.shift:subtractShift({},e.shift))};samples.vertices.push_back(current);
            if(node_id[current.vertex]!=invalid_surface_index)break;
            t.constraints[current.vertex]={VertexKind::JunctionCurve,line_id};const auto& next=junction[current.vertex];
            if(next.size()!=2)throw std::logic_error("QTAIM: broken junction chain");eid=next[0]==eid?next[1]:next[0];
        }
        SkeletonLine line;line.nodes={node_id[start],node_id[current.vertex],current.shift};
        const auto& e=t.edges[first].key;const auto placement=e.a==start?LatticeShift{}:subtractShift({},e.shift);
        for(auto tid:t.edges[first].triangles){const auto& tri=t.triangles[tid];size_t side=0;while(tri.edges[side].edge!=first)++side;
            const auto shift=subtractShift(placement,tri.edges[side].shift);const auto& face=t.surfaces[tri.surface].key;
            line.patches.push_back(tri.surface);line.basins.push_back({face.a,shift});line.basins.push_back({face.b,add(face.shift,shift)});
            const bool direction=(tri.edges[side].orientation==Orientation::Forward)==(e.a==start);
            skeleton->patches[tri.surface].lines.push_back({line_id,direction?Orientation::Forward:Orientation::Reverse,subtractShift({},shift)});
        }
        unique(line.patches);unique(line.basins);
        for(auto v:{start,current.vertex})skeleton->nodes[node_id[v]].lines.push_back(line_id);
        skeleton->lines.push_back(std::move(line));t.line_samples.push_back(std::move(samples));
    }
    for(const auto& tri:t.triangles)for(auto r:tri.vertices)if(node_id[r.vertex]!=invalid_surface_index){auto& node=skeleton->nodes[node_id[r.vertex]];const auto& face=t.surfaces[tri.surface].key;
        node.patches.push_back(tri.surface);node.basins.push_back({face.a,subtractShift({},r.shift)});node.basins.push_back({face.b,subtractShift(face.shift,r.shift)});}
    for(auto& node:skeleton->nodes){unique(node.lines);unique(node.patches);unique(node.basins);}
    // Patch boundary records use node IDs; order them by oriented line uses.
    for(auto& patch:skeleton->patches){auto remaining=patch.lines;patch.lines.clear();
        while(!remaining.empty()){auto use=remaining.front();remaining.erase(remaining.begin());
            while(true){patch.lines.push_back(use);const auto& line=skeleton->lines[use.line];
                const auto a=use.orientation==Orientation::Forward?PeriodicVertexRef{line.nodes.a,use.shift}:PeriodicVertexRef{line.nodes.b,add(use.shift,line.nodes.shift)};
                const auto b=use.orientation==Orientation::Forward?PeriodicVertexRef{line.nodes.b,add(use.shift,line.nodes.shift)}:PeriodicVertexRef{line.nodes.a,use.shift};patch.boundary.push_back(a);
                const auto next=std::find_if(remaining.begin(),remaining.end(),[&](const auto& candidate){const auto& l=skeleton->lines[candidate.line];return (candidate.orientation==Orientation::Forward?PeriodicVertexRef{l.nodes.a,candidate.shift}:PeriodicVertexRef{l.nodes.b,add(candidate.shift,l.nodes.shift)})==b;});
                if(next==remaining.end())break;use=*next;remaining.erase(next);
            }
        }
    }
    for(size_t i=0;i<n;++i)if(t.constraints[i].kind==VertexKind::FaceInterior)t.constraints[i].owner=t.vertices[i].surfaces.front();
    if(!t.point_basins.empty())for(size_t i=0;i<n;++i)if(node_id[i]!=invalid_surface_index)skeleton->nodes[node_id[i]].basins=t.point_basins[i];
    t.skeleton=std::move(skeleton);
}
} // namespace cpplib::qtaim::point_collapse_detail

namespace cpplib::qtaim {
inline PointCollapseResult SurfaceMeshEditor::collapsePoints(SurfaceState& s,const PointCollapseOptions& o){
    using namespace point_collapse_detail;
    if(s.iterationOpen())throw std::logic_error("QTAIM: point collapse requires a published geometry");
    if(!std::isfinite(o.distance_fraction)||o.distance_fraction<0||!std::isfinite(o.distance)||o.distance<0||!std::isfinite(o.minimum_quality)||o.minimum_quality<=0||o.minimum_quality>=1||!o.max_operations||!o.max_spatial_entries)
        throw std::invalid_argument("QTAIM: invalid point collapse options");
    const size_t n=s.geometry().size();PointCollapseResult result;result.old_to_new.resize(n);for(size_t i=0;i<n;++i)result.old_to_new[i]={SurfaceIndex(i),{}};
    const double distance=o.distance>0?o.distance:o.distance_fraction*s.resolution().bulk_spacing;
    if(!std::isfinite(distance)||distance<0||(o.distance_fraction>0&&o.distance==0&&!(s.resolution().bulk_spacing>0)))throw std::invalid_argument("QTAIM: point collapse needs hm or an absolute distance");
    if(distance==0||n<2)return result;
    bool limited=false;const auto pairs=spatialPairs(s,0,o.max_spatial_entries,limited,distance);result.limited=limited;result.candidates=pairs.size();if(limited||pairs.empty())return result;
    for(size_t i=0;i<n;++i)
        if(s.topology()->constraints[i].kind==VertexKind::FaceInterior && s.topology()->vertices[i].surfaces.empty())
            throw std::invalid_argument("QTAIM: cannot collapse a mesh with an unused face vertex");
    Draft d(s);std::vector<SurfaceIndex> parent(n);std::iota(parent.begin(),parent.end(),0);std::vector<LatticeShift> rebase(n);
    auto resolve=[&](PeriodicVertexRef r){while(parent[r.vertex]!=r.vertex){r.shift=add(r.shift,rebase[r.vertex]);r.vertex=parent[r.vertex];}return r;};
    const auto cart=s.cell().fracToCart();auto translation=[&](LatticeShift shift){return cart*SurfacePoint{double(shift[0]),double(shift[1]),double(shift[2])};};
    std::vector<std::vector<PeriodicVertexRef>> members(n);std::vector<std::vector<SurfaceIndex>> stars(n);
    for(size_t i=0;i<n;++i)members[i].push_back({SurfaceIndex(i),{}});
    for(size_t id=0;id<d.top.triangles.size();++id)for(auto r:d.top.triangles[id].vertices)stars[r.vertex].push_back(SurfaceIndex(id));
    for(auto& star:stars)unique(star);
    std::vector<uint8_t> alive(d.top.triangles.size(),1),promoted(n);
    std::vector<std::vector<BasinUse>> basin_uses(d.top.surfaces.size());for(size_t b=0;b<d.top.basins.size();++b)for(auto use:d.top.basins[b].surfaces)basin_uses[use.surface].push_back({SurfaceIndex(b),use.shift,int(use.orientation)});
    for(const auto& request:pairs){
        if(result.merged_vertices>=o.max_operations){result.limited=true;break;}
        auto a=resolve({request.placement.a,{}}),b=resolve({request.placement.b,request.placement.shift});if(a.vertex==b.vertex)continue;
        auto shift=subtractShift(b.shift,a.shift);if(a.vertex>b.vertex){std::swap(a,b);shift=subtractShift({},shift);}const auto keep=a.vertex,drop=b.vertex;
        auto combined=members[keep];for(auto ref:members[drop]){ref.shift=add(ref.shift,shift);combined.push_back(ref);}
        // Both groups already satisfy the diameter bound. Test only new
        // cross-pairs, not every old pair again at every incremental merge.
        bool extent=true;for(auto left:members[keep]){for(auto right:members[drop])
            if((s.geometry().position(left.vertex)+translation(left.shift)-s.geometry().position(right.vertex)-translation(add(right.shift,shift))).r()>distance*(1+1e-12)){extent=false;break;}
            if(!extent)break;}
        if(!extent){++result.rejected_extent;continue;}
        SurfacePoint center;for(auto ref:combined)center+=s.geometry().position(ref.vertex)+translation(ref.shift);center=center/double(combined.size());
        auto affected=stars[keep];affected.insert(affected.end(),stars[drop].begin(),stars[drop].end());unique(affected);
        std::vector<SurfaceTriangle> trial;std::vector<uint8_t> retained;std::vector<SurfaceIndex> vertices,faces;
        bool geometry_ok=true;
        for(auto id:affected){auto tri=d.top.triangles[id];if(!alive[id]){trial.push_back(tri);retained.push_back(0);continue;}
            for(auto ref:tri.vertices)vertices.push_back(ref.vertex);faces.push_back(tri.surface);const auto old=tri;
            for(auto& ref:tri.vertices)if(ref.vertex==drop){ref.vertex=keep;ref.shift=subtractShift(ref.shift,shift);}
            const bool retain=tri.vertices[0]!=tri.vertices[1]&&tri.vertices[1]!=tri.vertices[2]&&tri.vertices[2]!=tri.vertices[0];trial.push_back(tri);retained.push_back(retain);
            if(!retain)continue;
            std::array<SurfacePoint,3> before,after;for(size_t j=0;j<3;++j){before[j]=d.positions[old.vertices[j].vertex]+translation(old.vertices[j].shift);after[j]=(tri.vertices[j].vertex==keep?center:d.positions[tri.vertices[j].vertex])+translation(tri.vertices[j].shift);}
            if(SurfacePoint::Scalar(SurfacePoint::Vector(before[1]-before[0],before[2]-before[0]),SurfacePoint::Vector(after[1]-after[0],after[2]-after[0]))<=0||redistribution_detail::triangleQuality(after[0],after[1],after[2])<o.minimum_quality)geometry_ok=false;
        }
        if(!geometry_ok){++result.rejected_geometry;continue;}unique(vertices);unique(faces);
        auto candidateTriangle=[&](SurfaceIndex id)->const SurfaceTriangle&{const auto it=std::lower_bound(affected.begin(),affected.end(),id);return it!=affected.end()&&*it==id?trial[it-affected.begin()]:d.top.triangles[id];};
        auto candidateAlive=[&](SurfaceIndex id){const auto it=std::lower_bound(affected.begin(),affected.end(),id);return it!=affected.end()&&*it==id?bool(retained[it-affected.begin()]):bool(alive[id]);};
        // Validate only changed vertex stars, separately for each placed basin.
        bool topology_ok=true;
        for(auto v:vertices){if(v==drop)continue;auto ids=stars[v];if(v==keep){ids.insert(ids.end(),stars[drop].begin(),stars[drop].end());unique(ids);}
            std::vector<Link> links;std::vector<TriangleKey> keys;size_t used=0;
            for(auto id:ids)if(candidateAlive(id)){const auto& tri=candidateTriangle(id);keys.push_back(triangleKey(tri));for(size_t j=0;j<3;++j)if(tri.vertices[j].vertex==v){++used;const auto c=tri.vertices[j];
                const PeriodicVertexRef from{tri.vertices[(j+1)%3].vertex,subtractShift(tri.vertices[(j+1)%3].shift,c.shift)},to{tri.vertices[(j+2)%3].vertex,subtractShift(tri.vertices[(j+2)%3].shift,c.shift)};
                for(auto use:basin_uses[tri.surface])links.push_back({use.basin,add(c.shift,use.shift),use.orientation>0?from:to,use.orientation>0?to:from});}}
            std::sort(keys.begin(),keys.end());if(!used||std::adjacent_find(keys.begin(),keys.end())!=keys.end()||!validLinks(links,o.require_closed_basins)){topology_ok=false;break;}
        }
        if(!topology_ok){++result.rejected_topology;continue;}
        for(size_t j=0;j<affected.size();++j){d.top.triangles[affected[j]]=trial[j];alive[affected[j]]=retained[j];}
        parent[drop]=keep;rebase[drop]=subtractShift({},shift);d.positions[keep]=center;members[keep]=std::move(combined);members[drop].clear();stars[keep]=std::move(affected);stars[drop].clear();
        const bool node=faces.size()>1||d.top.constraints[keep].kind==VertexKind::JunctionNode||d.top.constraints[drop].kind==VertexKind::JunctionNode;
        if(node){d.top.constraints[keep]={VertexKind::JunctionNode,invalid_surface_index};promoted[keep]=1;}
        else if(d.top.constraints[keep].kind==VertexKind::FaceInterior&&d.top.constraints[drop].kind==VertexKind::JunctionCurve)d.top.constraints[keep]=d.top.constraints[drop];
        d.resolution.target_spacing[keep]=std::min(d.resolution.target_spacing[keep],d.resolution.target_spacing[drop]);d.correction[keep]={};d.correction[keep].mode=node?CorrectionMode::Joint:CorrectionMode::MeshNormal;d.correction[keep].reason=SwitchReason::LostAccuracy;
        if(!d.top.point_basins.empty()){auto& labels=d.top.point_basins[keep];for(auto image:d.top.point_basins[drop]){image.shift=add(image.shift,shift);labels.push_back(image);}unique(labels);}
        ++result.merged_vertices;
    }
    if(!result.changed())return result;
    std::vector<SurfaceIndex> compact(n,invalid_surface_index);std::vector<SurfacePoint> positions;ResolutionState resolution=d.resolution;resolution.target_spacing.clear();std::vector<VertexConstraint> constraints;std::vector<VertexCorrectionState> correction;
    // Keep node IDs equal to leading mesh IDs, as expected by existing skeleton consumers.
    for(bool nodes:{true,false})for(size_t i=0;i<n;++i)if(parent[i]==i&&(d.top.constraints[i].kind==VertexKind::JunctionNode)==nodes){compact[i]=SurfaceIndex(positions.size());positions.push_back(d.positions[i]);constraints.push_back(d.top.constraints[i]);correction.push_back(d.correction[i]);resolution.target_spacing.push_back(d.resolution.target_spacing[i]);if(members[i].size()>1){++result.groups;
            bool was_node=false;for(auto ref:members[i])was_node|=s.topology()->constraints[ref.vertex].kind==VertexKind::JunctionNode;result.promoted_nodes+=promoted[i]&&!was_node;}}
    auto remap=[&](PeriodicVertexRef r){r=resolve(r);r.vertex=compact[r.vertex];return r;};for(size_t i=0;i<n;++i)result.old_to_new[i]=remap({SurfaceIndex(i),{}});
    std::vector<EdgeKey> old_line_edges;for(const auto& line:d.top.line_samples)for(size_t j=1;j<line.vertices.size();++j){const auto a=remap(line.vertices[j-1]),b=remap(line.vertices[j]);if(a!=b)old_line_edges.push_back(key(a,b));}unique(old_line_edges);
    std::vector<SurfaceTriangle> triangles;for(size_t id=0;id<d.top.triangles.size();++id)if(alive[id]){auto tri=d.top.triangles[id];for(auto& ref:tri.vertices)ref=remap(ref);triangles.push_back(tri);}
    if(!d.top.point_basins.empty()){std::vector<std::vector<BasinImage>> labels(positions.size());for(size_t i=0;i<n;++i)if(parent[i]==i)labels[compact[i]]=std::move(d.top.point_basins[i]);d.top.point_basins=std::move(labels);}
    d.positions=std::move(positions);d.resolution=std::move(resolution);d.correction=std::move(correction);d.top.constraints=std::move(constraints);d.top.triangles=std::move(triangles);
    incidence(d.top);rebuildSkeleton(d.top,old_line_edges);
    // Network reconstruction can promote additional curve endpoints. Compact
    // nodes first again so skeleton node IDs also name the leading mesh points.
    std::vector<SurfaceIndex> order;order.reserve(d.positions.size());
    for(bool nodes:{true,false})for(size_t i=0;i<d.positions.size();++i)if((d.top.constraints[i].kind==VertexKind::JunctionNode)==nodes)order.push_back(SurfaceIndex(i));
    std::vector<SurfaceIndex> permutation(order.size());for(size_t i=0;i<order.size();++i)permutation[order[i]]=SurfaceIndex(i);
    auto reorder=[&](auto& values){auto old=std::move(values);values.resize(order.size());for(size_t i=0;i<order.size();++i)values[i]=std::move(old[order[i]]);};
    reorder(d.positions);if(!d.top.point_basins.empty())reorder(d.top.point_basins);reorder(d.top.constraints);reorder(d.resolution.target_spacing);reorder(d.correction);
    for(auto& tri:d.top.triangles)for(auto& ref:tri.vertices)ref.vertex=permutation[ref.vertex];
    for(auto& line:d.top.line_samples)for(auto& ref:line.vertices)ref.vertex=permutation[ref.vertex];
    for(auto& ref:result.old_to_new)ref.vertex=permutation[ref.vertex];
    for(auto& correction:d.correction)correction.last_tangential={};
    incidence(d.top);
    if(d.top.generation==UINT64_MAX)throw std::overflow_error("QTAIM: topology generation overflow");++d.top.generation;
    VertexGeometry geometry(d.positions.size());for(size_t i=0;i<d.positions.size();++i)geometry.set(i,d.positions[i]);auto top=std::make_shared<const SurfaceTopology>(std::move(d.top));
    SurfaceState candidate(top,s.cell(),std::move(geometry),s.frame(),std::move(d.resolution),std::move(d.correction));s=std::move(candidate);return result;
}
inline PointCollapseResult collapseNearbySurfacePoints(SurfaceState& state,const PointCollapseOptions& options={}){return SurfaceMeshEditor::collapsePoints(state,options);}
} // namespace cpplib::qtaim
