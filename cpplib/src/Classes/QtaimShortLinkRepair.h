// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "QtaimRelaxation.h"
#include "QtaimMembershipCleanup.h"

namespace cpplib::qtaim {
struct SharedRepairTriangle {
    InterfaceKey interface;
    std::array<PeriodicVertexRef,3> vertices;
};

struct SharedRepairMesh {
    geometry::Cell<double> cell;
    std::vector<SurfacePoint> positions;
    std::vector<std::vector<BasinImage>> memberships;
    std::vector<SharedRepairTriangle> triangles;
    // Also retains contacts that no longer have an incident surface triangle.
    std::vector<EdgeKey> contacts;
};

struct ShortLinkRepairOptions {
    double cutoff;
    double minimum_quality=.005;
    double maximum_edge_ratio=5.;
    bool flip_diagonals=true;
    bool remove_rank_zero=true;
    bool collapse_links=true;
};

struct ShortLinkCleanupIssue {
    SurfaceIndex vertex;
    size_t rank_with_surface;
};

struct ShortLinkQuality {
    size_t excessive_ratio=0, below_quality=0, bad=0, zero_area=0;
    double minimum_quality=1.;
};

struct ShortLinkRepairReport {
    size_t short_links=0, merged_vertices=0, merged_groups=0;
    size_t collapsed_triangles=0, duplicate_triangles=0;
    size_t checked_memberships=0, removed_memberships=0, unsupported_memberships=0;
    size_t removed_rank_zero_vertices=0, removed_rank_zero_contacts=0;
    size_t removed_rank_zero_triangles=0, ambiguous_cleanup_basins=0;
    size_t flips=0, flip_contacts_rejected=0;
    std::vector<ShortLinkCleanupIssue> cleanup_issues;
    ShortLinkQuality before_flips, after_flips;
    double search_seconds=0, merge_seconds=0, cleanup_seconds=0, quality_seconds=0, flip_seconds=0;
};

struct ShortLinkRepairResult {
    SharedRepairMesh mesh;
    // The shift places an old vertex in its surviving vertex's frame.
    std::vector<PeriodicVertexRef> old_to_new;
    ShortLinkRepairReport report;
};

namespace short_link_detail {
using adaptation_detail::key;
using mesh_detail::add;
using mesh_detail::translation;
using relaxation_detail::cross;
using relaxation_detail::dot;
using XYZ=std::array<SurfacePoint,3>;
using Clock=std::chrono::steady_clock;

inline double seconds(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now()-start).count();
}

template<class T> void sortUnique(std::vector<T>& values) {
    std::sort(values.begin(),values.end());
    values.erase(std::unique(values.begin(),values.end()),values.end());
}

inline SurfacePoint position(const SharedRepairMesh& mesh,PeriodicVertexRef vertex) {
    return mesh.positions[vertex.vertex]+translation(mesh.cell,vertex.shift);
}

inline XYZ positions(const SharedRepairMesh& mesh,const SharedRepairTriangle& triangle) {
    const auto& v=triangle.vertices;
    return {position(mesh,v[0]),position(mesh,v[1]),position(mesh,v[2])};
}

inline double edgeLengthSquared(const SharedRepairMesh& mesh,EdgeKey edge) {
    return (position(mesh,{edge.b,edge.shift})-mesh.positions[edge.a]).rSq();
}

struct Shape {
    SurfacePoint normal;
    double q_squared,lo,hi;
    bool badRatio(double limit_squared) const {return hi>limit_squared*lo;}
};

inline Shape shape(const XYZ& p) {
    const auto a=p[1]-p[0],b=p[2]-p[0],c=p[2]-p[1];
    const double x=a.rSq(),y=b.rSq(),z=c.rSq(),sum=x+y+z;
    const auto normal=cross(a,b);
    return {normal,sum>0?12*normal.rSq()/(sum*sum):0.,
            std::min(x,std::min(y,z)),std::max(x,std::max(y,z))};
}

inline ShortLinkQuality quality(const SharedRepairMesh& mesh,const ShortLinkRepairOptions& options) {
    ShortLinkQuality result;
    const double q2=options.minimum_quality*options.minimum_quality;
    const double ratio2=options.maximum_edge_ratio*options.maximum_edge_ratio;
    double minimum=1;
    for(const auto& triangle:mesh.triangles) {
        const auto s=shape(positions(mesh,triangle));
        const bool ratio=s.badRatio(ratio2),low=s.q_squared<q2;
        result.excessive_ratio+=ratio;
        result.below_quality+=low;
        result.bad+=ratio||low;
        result.zero_area+=s.normal.rSq()==0.;
        minimum=std::min(minimum,s.q_squared);
    }
    result.minimum_quality=std::sqrt(minimum);
    return result;
}

struct EdgeUse {
    EdgeKey edge;
    SurfaceIndex triangle;
    uint8_t side;
    auto operator<=>(const EdgeUse&) const = default;
};

inline std::vector<EdgeUse> edgeUses(std::span<const SharedRepairTriangle> triangles) {
    std::vector<EdgeUse> uses;
    uses.reserve(triangles.size()*3);
    for(size_t t=0;t<triangles.size();++t) {
        const auto& v=triangles[t].vertices;
        for(uint8_t j=0;j<3;++j)uses.push_back({key(v[j],v[(j+1)%3]),static_cast<SurfaceIndex>(t),j});
    }
    std::sort(uses.begin(),uses.end());
    return uses;
}

inline void addTriangleContacts(SharedRepairMesh& mesh) {
    mesh.contacts.reserve(mesh.contacts.size()+3*mesh.triangles.size());
    for(const auto& triangle:mesh.triangles) {
        const auto& v=triangle.vertices;
        for(size_t i=0;i<3;++i)mesh.contacts.push_back(key(v[i],v[(i+1)%3]));
    }
    sortUnique(mesh.contacts);
}

struct ShortNeighbor {
    SurfaceIndex from;
    PeriodicVertexRef to;
    auto operator<=>(const ShortNeighbor&) const = default;
};

inline std::vector<ShortNeighbor> shortNeighbors(const SharedRepairMesh& mesh,double cutoff2) {
    std::vector<ShortNeighbor> neighbors;
    for(const auto& e:mesh.contacts) {
        if(edgeLengthSquared(mesh,e)>=cutoff2)continue;
        if(e.a==e.b)throw std::invalid_argument("QTAIM: short link joins distinct images of the same vertex");
        neighbors.push_back({e.a,{e.b,e.shift}});
        neighbors.push_back({e.b,{e.a,subtractShift({},e.shift)}});
    }
    std::sort(neighbors.begin(),neighbors.end());
    return neighbors;
}

inline void collapseGroups(std::span<const ShortNeighbor> neighbors,std::vector<PeriodicVertexRef>& remap,
                           ShortLinkRepairReport& report) {
    std::vector<SurfaceIndex> group;
    std::vector<uint8_t> seen(remap.size());
    for(const auto& start:neighbors) {
        const auto root=start.from;
        if(seen[root])continue;
        group.clear();
        group.push_back(root);
        seen[root]=1;
        for(size_t i=0;i<group.size();++i) {
            const auto v=group[i];
            auto j=std::lower_bound(neighbors.begin(),neighbors.end(),v,
                [](const ShortNeighbor& link,SurfaceIndex vertex){return link.from<vertex;});
            for(;j!=neighbors.end()&&j->from==v;++j) {
                const auto w=j->to.vertex;
                const auto shift=add(remap[v].shift,j->to.shift);
                if(seen[w]) {
                    if(remap[w]!=PeriodicVertexRef{root,shift})
                        throw std::invalid_argument("QTAIM: short-link component winds around the cell");
                } else {
                    seen[w]=1;
                    remap[w]={root,shift};
                    group.push_back(w);
                }
            }
        }
        ++report.merged_groups;
        report.merged_vertices+=group.size()-1;
    }
}

inline void remapContacts(std::vector<EdgeKey>& contacts,std::span<const PeriodicVertexRef> mapping) {
    size_t next=0;
    for(const auto edge:contacts) {
        const auto a=mapping[edge.a],b=mapping[edge.b];
        const auto shift=add(edge.shift,subtractShift(a.shift,b.shift));
        if(a.vertex!=b.vertex||shift!=LatticeShift{})
            contacts[next++]=key({a.vertex,{}},{b.vertex,shift});
    }
    contacts.resize(next);
    sortUnique(contacts);
}

struct TriangleRecord {
    InterfaceKey interface;
    std::array<PeriodicVertexRef,3> ordered;
    size_t index;
    bool reverse;
};

inline void remapTriangles(SharedRepairMesh& mesh,std::span<const PeriodicVertexRef> mapping,
                           ShortLinkRepairReport& report) {
    std::vector<TriangleRecord> records;
    records.reserve(mesh.triangles.size());
    std::vector<uint8_t> keep(mesh.triangles.size());
    for(size_t i=0;i<mesh.triangles.size();++i) {
        auto& t=mesh.triangles[i];
        for(auto& v:t.vertices) {
            const auto mapped=mapping[v.vertex];
            v={mapped.vertex,subtractShift(v.shift,mapped.shift)};
        }
        const auto& v=t.vertices;
        if(v[0]==v[1]||v[0]==v[2]||v[1]==v[2]) {
            ++report.collapsed_triangles;
            continue;
        }
        auto sorted=v;
        std::sort(sorted.begin(),sorted.end());
        const bool reverse=((v[0]>v[1])+(v[0]>v[2])+(v[1]>v[2]))%2;
        const auto origin=sorted[0].shift;
        for(auto& ref:sorted)ref.shift=subtractShift(ref.shift,origin);
        records.push_back({t.interface,sorted,i,reverse});
    }
    std::sort(records.begin(),records.end(),[](const auto& a,const auto& b) {
        return std::tie(a.interface,a.ordered,a.index)<std::tie(b.interface,b.ordered,b.index);
    });
    for(size_t i=0;i<records.size();) {
        size_t j=i;
        std::ptrdiff_t oriented=0;
        std::array<size_t,2> first{mesh.triangles.size(),mesh.triangles.size()};
        for(;j<records.size()&&records[j].interface==records[i].interface&&records[j].ordered==records[i].ordered;++j) {
            const auto& r=records[j];
            oriented+=r.reverse?-1:1;
            first[r.reverse]=std::min(first[r.reverse],r.index);
        }
        if(oriented)keep[first[oriented<0]]=1;
        report.duplicate_triangles+=j-i-size_t(oriented!=0);
        i=j;
    }
    size_t next=0;
    for(size_t i=0;i<keep.size();++i)if(keep[i])mesh.triangles[next++]=mesh.triangles[i];
    mesh.triangles.resize(next);
}

inline std::vector<uint8_t> collapse(ShortLinkRepairResult& result,double cutoff2) {
    auto& mesh=result.mesh;
    auto& report=result.report;
    const size_t count=mesh.positions.size();
    auto& mapping=result.old_to_new;
    mapping.resize(count);
    for(size_t i=0;i<count;++i)mapping[i]={static_cast<SurfaceIndex>(i),{}};
    addTriangleContacts(mesh);
    for(;;) {
        auto start=Clock::now();
        const auto candidates=shortNeighbors(mesh,cutoff2);
        report.search_seconds+=seconds(start);
        if(candidates.empty())break;
        if(!report.short_links)report.short_links=candidates.size()/2;
        start=Clock::now();
        std::vector<PeriodicVertexRef> pass(count);
        for(size_t i=0;i<count;++i)pass[i]={static_cast<SurfaceIndex>(i),{}};
        collapseGroups(candidates,pass,report);
        for(auto& ref:mapping) {
            const auto next=pass[ref.vertex];
            ref={next.vertex,add(ref.shift,next.shift)};
        }
        remapContacts(mesh.contacts,pass);
        report.merge_seconds+=seconds(start);
    }
    if(!report.merged_vertices)return std::vector<uint8_t>(count);
    const auto start=Clock::now();
    remapTriangles(mesh,mapping,report);
    std::vector<SurfaceIndex> compact(count,invalid_surface_index);
    std::vector<SurfacePoint> points;
    points.reserve(count-report.merged_vertices);
    for(size_t i=0;i<count;++i)if(mapping[i].vertex==i) {
        compact[i]=static_cast<SurfaceIndex>(points.size());
        points.push_back(mesh.positions[i]);
    }
    std::vector<std::vector<BasinImage>> inherited(points.size());
    std::vector<uint8_t> changed(points.size());
    for(size_t i=0;i<count;++i) {
        auto& ref=mapping[i];
        const auto original_root=ref.vertex;
        ref.vertex=compact[original_root];
        changed[ref.vertex]|=original_root!=i;
        auto& labels=inherited[ref.vertex];
        for(auto label:mesh.memberships[i]) {
            label.shift=add(label.shift,ref.shift);
            labels.push_back(label);
        }
    }
    for(auto& labels:inherited)sortUnique(labels);
    for(auto& e:mesh.contacts){e.a=compact[e.a];e.b=compact[e.b];}
    for(auto& triangle:mesh.triangles)for(auto& v:triangle.vertices)v.vertex=compact[v.vertex];
    mesh.positions=std::move(points);
    mesh.memberships=std::move(inherited);
    report.merge_seconds+=seconds(start);
    return changed;
}

inline std::vector<uint8_t> protectedTriangles(const SharedRepairMesh& mesh,std::span<const uint8_t> selected,
                                               std::span<const BasinCenter> centers,ShortLinkRepairReport& report) {
    std::vector<StableAtomId> affected;
    for(size_t i=0;i<selected.size();++i)if(selected[i])
        for(const auto& label:mesh.memberships[i])affected.push_back(label.atom);
    sortUnique(affected);
    struct BasinTriangles {
        std::vector<membership_detail::ShellTriangle> triangles;
        std::vector<SurfaceIndex> ids;
    };
    std::vector<BasinTriangles> basin_uses(affected.size());
    std::vector<uint8_t> keep(mesh.triangles.size());
    for(size_t id=0;id<mesh.triangles.size();++id) {
        const auto& t=mesh.triangles[id];
        for(bool reverse:{false,true}) {
            const auto atom=reverse?t.interface.b:t.interface.a;
            const auto found=std::lower_bound(affected.begin(),affected.end(),atom);
            if(found==affected.end()||*found!=atom) {
                keep[id]=1;
                continue;
            }
            auto& basin=basin_uses[found-affected.begin()];
            membership_detail::ShellTriangle use;
            use.source_triangle=static_cast<SurfaceIndex>(id);
            use.refs=t.vertices;
            if(reverse) {
                std::swap(use.refs[1],use.refs[2]);
                for(auto& ref:use.refs)ref.shift=subtractShift(ref.shift,t.interface.shift);
            }
            for(size_t j=0;j<3;++j) {
                const auto a=use.refs[j],b=use.refs[(j+1)%3];
                use.points[j]=position(mesh,a);
                const auto edge=key(a,b);
                const auto index=std::lower_bound(mesh.contacts.begin(),mesh.contacts.end(),edge);
                if(index==mesh.contacts.end()||*index!=edge)throw std::logic_error("QTAIM: missing shell contact");
                const bool forward=a.vertex==edge.a&&subtractShift(b.shift,a.shift)==edge.shift;
                use.edges[j]={static_cast<SurfaceIndex>(index-mesh.contacts.begin()),forward?a.shift:b.shift};
                use.signs[j]=forward?1:-1;
            }
            basin.triangles.push_back(use);
            basin.ids.push_back(static_cast<SurfaceIndex>(id));
        }
    }
    MembershipCleanupOptions options;
    options.require_star_shaped=false;
    MembershipCleanupResult diagnostic;
    for(size_t i=0;i<affected.size();++i) {
        const auto center=std::find_if(centers.begin(),centers.end(),[&](const auto& c){return c.atom==affected[i];});
        auto& basin=basin_uses[i];
        if(center!=centers.end()) {
            const auto shell=membership_detail::selectNucleusShell(std::move(basin.triangles),center->position,options,diagnostic);
            if(shell.status==membership_detail::ShellStatus::Ready) {
                for(const auto& t:shell.triangles)keep[t.source_triangle]=1;
                continue;
            }
        }
        ++report.ambiguous_cleanup_basins;
        for(auto id:basin.ids)keep[id]=1;
    }
    return keep;
}

inline void cleanup(ShortLinkRepairResult& result,std::span<const uint8_t> changed,bool remove_rank_zero,
                    std::span<const BasinCenter> centers) {
    auto& mesh=result.mesh;
    auto& report=result.report;
    std::vector<uint8_t> selected(changed.begin(),changed.end());
    for(const auto& e:mesh.contacts)if(changed[e.a]||changed[e.b])selected[e.a]=selected[e.b]=1;
    if(std::none_of(selected.begin(),selected.end(),[](auto chosen){return chosen!=0;}))return;
    std::vector<uint8_t> remove(mesh.positions.size());
    const auto protected_triangles=centers.empty()?std::vector<uint8_t>(mesh.triangles.size(),1):
        protectedTriangles(mesh,selected,centers,report);
    if(remove_rank_zero) {
        auto on_shell=std::vector<uint8_t>(mesh.positions.size());
        for(size_t i=0;i<mesh.triangles.size();++i)if(protected_triangles[i])
            for(const auto v:mesh.triangles[i].vertices)on_shell[v.vertex]=1;
        for(size_t v=0;v<remove.size();++v)remove[v]=selected[v]&&!on_shell[v];
        size_t next=0;
        for(size_t i=0;i<mesh.triangles.size();++i) {
            const auto& t=mesh.triangles[i];
            if(std::any_of(t.vertices.begin(),t.vertices.end(),[&](const auto v){return remove[v.vertex]!=0;})) {
                if(protected_triangles[i])throw std::logic_error("QTAIM: removing a required shell triangle");
                ++report.removed_rank_zero_triangles;
            } else mesh.triangles[next++]=t;
        }
        mesh.triangles.resize(next);
    }
    std::vector<std::vector<BasinImage>> supported(mesh.positions.size());
    for(const auto& triangle:mesh.triangles)for(const auto v:triangle.vertices)if(selected[v.vertex]) {
        auto& labels=supported[v.vertex];
        labels.push_back({triangle.interface.a,subtractShift({},v.shift)});
        labels.push_back({triangle.interface.b,subtractShift(triangle.interface.shift,v.shift)});
    }
    for(size_t i=0;i<selected.size();++i)if(selected[i]) {
        auto& labels=mesh.memberships[i];
        auto& support=supported[i];
        sortUnique(support);
        if(!std::includes(labels.begin(),labels.end(),support.begin(),support.end()))
            throw std::invalid_argument("QTAIM: incident interface is absent from vertex membership");
        report.checked_memberships+=labels.size();
        report.unsupported_memberships+=labels.size()-support.size();
        if(remove[i]) {
            ++report.removed_rank_zero_vertices;
            report.removed_memberships+=labels.size();
            continue;
        }
        if(support.size()<2) {
            report.cleanup_issues.push_back({static_cast<SurfaceIndex>(i),support.size()});
            continue;
        }
        report.removed_memberships+=labels.size()-support.size();
        labels=std::move(support);
    }
    if(!report.removed_rank_zero_vertices)return;

    std::vector<SurfaceIndex> compact(mesh.positions.size(),invalid_surface_index);
    size_t count=0;
    for(size_t i=0;i<remove.size();++i)if(!remove[i]) {
        compact[i]=static_cast<SurfaceIndex>(count);
        if(count!=i) {
            mesh.positions[count]=mesh.positions[i];
            mesh.memberships[count]=std::move(mesh.memberships[i]);
        }
        ++count;
    }
    mesh.positions.resize(count);
    mesh.memberships.resize(count);
    for(auto& t:mesh.triangles)for(auto& v:t.vertices) {
        if(remove[v.vertex])throw std::logic_error("QTAIM: rank-zero point has a surface triangle");
        v.vertex=compact[v.vertex];
    }
    std::erase_if(mesh.contacts,[&](const EdgeKey& e) {
        if(!remove[e.a]&&!remove[e.b])return false;
        ++report.removed_rank_zero_contacts;
        return true;
    });
    for(auto& e:mesh.contacts){e.a=compact[e.a];e.b=compact[e.b];}
    for(auto& v:result.old_to_new) {
        const auto mapped=compact[v.vertex];
        if(mapped==invalid_surface_index)v={};
        else v.vertex=mapped;
    }
}

inline constexpr double contact_tolerance=1e-9;

inline bool coplanarOverlap(const XYZ& a,const XYZ& b,const SurfacePoint& normal) {
    for(const auto* triangle:{&a,&b})for(size_t i=0;i<3;++i) {
        const auto axis=cross(normal,(*triangle)[(i+1)%3]-(*triangle)[i]);
        const auto length=axis.r();
        if(!length)continue;
        const auto limits=[&](const XYZ& xyz) {
            std::array<double,3> projected;
            for(size_t j=0;j<3;++j)projected[j]=dot(xyz[j]-a[0],axis);
            return std::pair{*std::min_element(projected.begin(),projected.end()),
                             *std::max_element(projected.begin(),projected.end())};
        };
        const auto [alo,ahi]=limits(a);
        const auto [blo,bhi]=limits(b);
        if(std::min(ahi,bhi)-std::max(alo,blo)<=contact_tolerance*length)return false;
    }
    return true;
}

inline bool crossesOppositeEdge(const XYZ& a,size_t common,const XYZ& b,const SurfacePoint& normal) {
    const auto& p=a[(common+1)%3];
    const auto& q=a[(common+2)%3];
    const double dp=dot(p-b[0],normal),dq=dot(q-b[0],normal);
    if(std::abs(dp-dq)<=contact_tolerance)return false;
    const double t=dp/(dp-dq);
    if(t<0||t>1)return false;
    const auto hit=p+(q-p)*t;
    if((hit-a[common]).r()<=contact_tolerance)return false;
    for(size_t i=0;i<3;++i) {
        const auto edge=b[(i+1)%3]-b[i];
        if(dot(cross(edge,hit-b[i]),normal)<-contact_tolerance*edge.r())return false;
    }
    return true;
}

inline bool unwantedContact(const SharedRepairMesh& mesh,const SharedRepairTriangle& a,
                            const SharedRepairTriangle& b,const XYZ& pa,XYZ pb,LatticeShift shift) {
    const auto offset=translation(mesh.cell,shift);
    for(auto& p:pb)p+=offset;
    auto na=cross(pa[1]-pa[0],pa[2]-pa[0]),nb=cross(pb[1]-pb[0],pb[2]-pb[0]);
    const double la=na.r(),lb=nb.r();
    if(!la||!lb)return false;
    na=na/la;nb=nb/lb;
    const auto inPlane=[](const XYZ& p,const SurfacePoint& origin,const SurfacePoint& normal) {
        return std::all_of(p.begin(),p.end(),[&](const auto& x){return std::abs(dot(x-origin,normal))<=contact_tolerance;});
    };
    if(inPlane(pa,pb[0],nb)&&inPlane(pb,pa[0],na))return coplanarOverlap(pa,pb,na);
    size_t common=0,ia=0,ib=0;
    for(size_t i=0;i<3;++i)for(size_t j=0;j<3;++j)
        if(a.vertices[i].vertex==b.vertices[j].vertex&&a.vertices[i].shift==add(b.vertices[j].shift,shift)) {
            ++common;ia=i;ib=j;
        }
    if(common>=2)return false; // Distinct planes already meet on their intended shared edge.
    if(!common)return relaxation_detail::intersects(pa,pb);
    return crossesOppositeEdge(pa,ia,pb,nb)||crossesOppositeEdge(pb,ib,pa,na);
}

struct BoxImage {
    SurfaceIndex triangle;
    LatticeShift shift;
    SurfacePoint lo,hi;
};

class ContactIndex {
    const SharedRepairMesh& mesh_;
    const std::vector<XYZ>& coordinates_;
    std::vector<BoxImage> fixed_,updated_;
    SurfacePoint margin_;
    double max_width_=0.;

    void addImages(const XYZ& p,SurfaceIndex id,std::vector<BoxImage>& out) const {
        const auto& inverse=mesh_.cell.cartToFrac();
        SurfacePoint lo{INFINITY,INFINITY,INFINITY},hi{-INFINITY,-INFINITY,-INFINITY};
        for(const auto& x:p) {
            const auto f=inverse*x;
            for(size_t k=0;k<3;++k) {
                lo[k]=std::min(lo[k],f[k]-margin_[k]);
                hi[k]=std::max(hi[k],f[k]+margin_[k]);
            }
        }
        LatticeShift first,last;
        for(size_t k=0;k<3;++k) {
            const auto lower=std::ceil(-hi[k]),upper=std::floor(1-lo[k]);
            constexpr double bound=std::numeric_limits<int32_t>::max()-1.;
            if(!(std::abs(lower)<bound&&std::abs(upper)<bound))
                throw std::overflow_error("QTAIM: repair triangle image overflow");
            first[k]=static_cast<int32_t>(lower);
            last[k]=static_cast<int32_t>(upper);
        }
        for(auto x=first[0];x<=last[0];++x)for(auto y=first[1];y<=last[1];++y)for(auto z=first[2];z<=last[2];++z) {
            const SurfacePoint shift{double(x),double(y),double(z)};
            out.push_back({id,{x,y,z},lo+shift,hi+shift});
        }
    }

    static bool overlaps(const BoxImage& a,const BoxImage& b) {
        for(size_t k=0;k<3;++k)if(a.lo[k]>b.hi[k]||b.lo[k]>a.hi[k])return false;
        return true;
    }

public:
    ContactIndex(const SharedRepairMesh& mesh,const std::vector<XYZ>& coords)
        :mesh_(mesh),coordinates_(coords) {
        const auto& inverse=mesh.cell.cartToFrac();
        for(size_t k=0;k<3;++k)
            margin_[k]=contact_tolerance*SurfacePoint{inverse.El(k,0),inverse.El(k,1),inverse.El(k,2)}.r();
        fixed_.reserve(coords.size());
        for(size_t i=0;i<coords.size();++i)addImages(coords[i],static_cast<SurfaceIndex>(i),fixed_);
        std::sort(fixed_.begin(),fixed_.end(),[](const auto& a,const auto& b){return a.lo[0]<b.lo[0];});
        for(const auto& box:fixed_)max_width_=std::max(max_width_,box.hi[0]-box.lo[0]);
    }

    bool admit(const std::array<SurfaceIndex,2>& ids,const std::array<SharedRepairTriangle,2>& proposed,
               const std::array<XYZ,2>& coords,std::span<const uint8_t> changed) {
        std::vector<BoxImage> images;
        for(size_t i=0;i<2;++i)addImages(coords[i],ids[i],images);
        for(size_t i=0;i<images.size();++i) {
            const auto& a=images[i];
            const size_t k=a.triangle==ids[0]?0:1;
            const auto hits=[&](const BoxImage& b) {
                return b.triangle!=ids[0]&&b.triangle!=ids[1]&&overlaps(a,b)&&
                    unwantedContact(mesh_,proposed[k],mesh_.triangles[b.triangle],
                                    coords[k],coordinates_[b.triangle],subtractShift(b.shift,a.shift));
            };
            const auto begin=std::lower_bound(fixed_.begin(),fixed_.end(),a.lo[0]-max_width_-1e-12,
                [](const BoxImage& b,double x){return b.lo[0]<x;});
            for(auto j=begin;j!=fixed_.end()&&j->lo[0]<=a.hi[0];++j)
                if(!changed[j->triangle]&&hits(*j))return false;
            if(std::any_of(updated_.begin(),updated_.end(),hits))return false;
            for(size_t j=0;j<i;++j) {
                const auto& b=images[j];
                const size_t l=b.triangle==ids[0]?0:1;
                if(overlaps(a,b)&&unwantedContact(mesh_,proposed[k],proposed[l],coords[k],coords[l],
                                                subtractShift(b.shift,a.shift)))return false;
            }
        }
        updated_.insert(updated_.end(),images.begin(),images.end());
        return true;
    }
};

inline void flipDiagonals(SharedRepairMesh& mesh,const ShortLinkRepairOptions& options,ShortLinkRepairReport& report) {
    const double q2=options.minimum_quality*options.minimum_quality;
    const double ratio2=options.maximum_edge_ratio*options.maximum_edge_ratio;
    const auto bad=[&](const Shape& s){return s.q_squared<q2||s.badRatio(ratio2);};
    std::vector<XYZ> coords;
    std::vector<Shape> shapes;
    coords.reserve(mesh.triangles.size());
    shapes.reserve(mesh.triangles.size());
    for(const auto& triangle:mesh.triangles) {
        coords.push_back(positions(mesh,triangle));
        shapes.push_back(shape(coords.back()));
    }
    const auto uses=edgeUses(mesh.triangles);
    std::vector<std::pair<double,size_t>> requests;
    for(size_t i=0;i<uses.size();) {
        size_t j=i+1;
        while(j<uses.size()&&uses[j].edge==uses[i].edge)++j;
        if(j-i==2) {
            const auto& a=shapes[uses[i].triangle];
            const auto& b=shapes[uses[i+1].triangle];
            if(bad(a)||bad(b))requests.emplace_back(std::min(a.q_squared,b.q_squared),i);
        }
        i=j;
    }
    std::sort(requests.begin(),requests.end(),[&](const auto& a,const auto& b) {
        return std::tie(a.first,uses[a.second].edge)<std::tie(b.first,uses[b.second].edge);
    });
    std::vector<EdgeKey> added;
    std::vector<uint8_t> changed(mesh.triangles.size());
    std::optional<ContactIndex> index;
    for(const auto& [priority,i]:requests) {
        const auto& l=uses[i];
        const auto& r=uses[i+1];
        if(changed[l.triangle]||changed[r.triangle])continue;
        const auto& left=mesh.triangles[l.triangle];
        const auto& right=mesh.triangles[r.triangle];
        if(left.interface!=right.interface)continue;
        const auto a=left.vertices[l.side],b=left.vertices[(l.side+1)%3],c=left.vertices[(l.side+2)%3];
        const auto e=right.vertices[r.side],f=right.vertices[(r.side+1)%3];
        auto d=right.vertices[(r.side+2)%3];
        const auto rebase=subtractShift(b.shift,e.shift);
        if(e.vertex!=b.vertex||f.vertex!=a.vertex||add(f.shift,rebase)!=a.shift)continue;
        d.shift=add(d.shift,rebase);
        if(c.vertex==d.vertex)continue;
        const auto diagonal=key(c,d);
        if(edgeLengthSquared(mesh,diagonal)<options.cutoff*options.cutoff)continue;
        const auto existing=std::lower_bound(uses.begin(),uses.end(),diagonal,
            [](const EdgeUse& use,EdgeKey edge){return use.edge<edge;});
        if((existing!=uses.end()&&existing->edge==diagonal)||
           std::find(added.begin(),added.end(),diagonal)!=added.end())continue;
        const std::array trial{SharedRepairTriangle{left.interface,{c,d,b}},SharedRepairTriangle{left.interface,{d,c,a}}};
        const std::array xyz{positions(mesh,trial[0]),positions(mesh,trial[1])};
        const auto p=shape(xyz[0]),q=shape(xyz[1]);
        const auto& old_a=shapes[l.triangle];
        const auto& old_b=shapes[r.triangle];
        if(std::min(p.q_squared,q.q_squared)<=priority*(1+2e-10)||
           int(bad(p))+int(bad(q))>int(bad(old_a))+int(bad(old_b))||
           dot(p.normal,old_a.normal)<=0||dot(p.normal,old_b.normal)<=0||
           dot(q.normal,old_a.normal)<=0||dot(q.normal,old_b.normal)<=0)continue;
        if(!index)index.emplace(mesh,coords);
        const std::array ids{l.triangle,r.triangle};
        if(!index->admit(ids,trial,xyz,changed)) {
            ++report.flip_contacts_rejected;
            continue;
        }
        for(size_t j=0;j<2;++j) {
            mesh.triangles[ids[j]]=trial[j];
            coords[ids[j]]=xyz[j];
            changed[ids[j]]=1;
        }
        added.push_back(diagonal);
        ++report.flips;
    }
    mesh.contacts.insert(mesh.contacts.end(),added.begin(),added.end());
    sortUnique(mesh.contacts);
}
} // namespace short_link_detail

inline ShortLinkRepairResult repairShortMeshLinks(SharedRepairMesh mesh,const ShortLinkRepairOptions& options,
                                                  std::span<const BasinCenter> centers={}) {
    using namespace short_link_detail;
    if(!std::isfinite(options.cutoff)||options.cutoff<=0||
       !std::isfinite(options.maximum_edge_ratio)||options.maximum_edge_ratio<=1||
       !std::isfinite(options.minimum_quality)||options.minimum_quality<=0||options.minimum_quality>1||
       mesh.positions.empty()||mesh.positions.size()>=invalid_surface_index||
       mesh.triangles.empty()||mesh.triangles.size()>=invalid_surface_index||
       mesh.memberships.size()!=mesh.positions.size())
        throw std::invalid_argument("QTAIM: invalid short-link repair input");
    const auto& cell=mesh.cell.fracToCart();
    if(!std::isfinite(cell.Det())||cell.Det()==0)
        throw std::invalid_argument("QTAIM: invalid repair cell");
    for(size_t i=0;i<mesh.positions.size();++i) {
        const auto& p=mesh.positions[i];
        if(!std::isfinite(p[0])||!std::isfinite(p[1])||!std::isfinite(p[2]))
            throw std::invalid_argument("QTAIM: invalid repair vertex position");
        sortUnique(mesh.memberships[i]);
        if(mesh.memberships[i].size()<2)
            throw std::invalid_argument("QTAIM: repair vertex has fewer than two memberships");
    }
    for(const auto& triangle:mesh.triangles) {
        const auto& face=triangle.interface;
        if(canonicalInterface(face.a,face.b,face.shift).key!=face)
            throw std::invalid_argument("QTAIM: repair interface must use canonical orientation");
        for(const auto& v:triangle.vertices)if(v.vertex>=mesh.positions.size())
            throw std::invalid_argument("QTAIM: invalid repair triangle vertex");
    }
    for(auto& edge:mesh.contacts) {
        if(std::max(edge.a,edge.b)>=mesh.positions.size()||(edge.a==edge.b&&edge.shift==LatticeShift{}))
            throw std::invalid_argument("QTAIM: invalid repair contact");
        edge=key({edge.a,{}},{edge.b,edge.shift});
    }
    ShortLinkRepairResult result{std::move(mesh),{},{}};
    auto& report=result.report;
    std::vector<uint8_t> changed;
    if(options.collapse_links)changed=collapse(result,options.cutoff*options.cutoff);
    else {
        result.old_to_new.resize(result.mesh.positions.size());
        for(size_t i=0;i<result.old_to_new.size();++i)
            result.old_to_new[i]={static_cast<SurfaceIndex>(i),{}};
    }
    auto start=Clock::now();
    if(!changed.empty())cleanup(result,changed,options.remove_rank_zero,centers);
    report.cleanup_seconds=seconds(start);
    start=Clock::now();
    report.before_flips=quality(result.mesh,options);
    report.quality_seconds=seconds(start);
    if(options.flip_diagonals&&report.before_flips.bad) {
        start=Clock::now();
        flipDiagonals(result.mesh,options,report);
        report.flip_seconds=seconds(start);
    }
    report.after_flips=report.flips?quality(result.mesh,options):report.before_flips;
    return result;
}

struct SharedRepairEdgeIssue {
    StableAtomId basin;
    PeriodicVertexRef a,b;
    size_t incidence;
    int64_t orientation;
};

struct SharedRepairFanIssue {
    StableAtomId basin;
    PeriodicVertexRef vertex;
};

struct SharedRepairTopologyAudit {
    std::vector<SharedRepairEdgeIssue> edges;
    std::vector<SharedRepairFanIssue> fans;
};

// Reports edge incidence and vertex links separately in each placed basin.
inline SharedRepairTopologyAudit auditShortLinkMesh(const SharedRepairMesh& mesh,bool check_fans=true) {
    struct Use {
        StableAtomId basin;
        PeriodicVertexRef a,b;
        int orientation;
        auto operator<=>(const Use&) const = default;
    };
    struct Fan {
        StableAtomId basin;
        PeriodicVertexRef center,from,to;
        auto operator<=>(const Fan&) const = default;
    };
    std::vector<Use> edges;
    std::vector<Fan> fans;
    edges.reserve(mesh.triangles.size()*6);
    if(check_fans)fans.reserve(mesh.triangles.size()*6);
    for(const auto& triangle:mesh.triangles)for(bool reverse:{false,true}) {
        auto v=triangle.vertices;
        const auto basin=reverse?triangle.interface.b:triangle.interface.a;
        if(reverse) {
            std::swap(v[1],v[2]);
            for(auto& r:v)r.shift=subtractShift(r.shift,triangle.interface.shift);
        }
        for(size_t i=0;i<3;++i) {
            const auto a=v[i],b=v[(i+1)%3],c=v[(i+2)%3];
            edges.push_back({basin,std::min(a,b),std::max(a,b),a<b?1:-1});
            if(check_fans)fans.push_back({basin,a,b,c});
        }
    }
    std::sort(edges.begin(),edges.end());
    std::sort(fans.begin(),fans.end());
    SharedRepairTopologyAudit report;
    for(size_t i=0;i<edges.size();) {
        const auto& first=edges[i];
        size_t j=i;
        int64_t orientation=0;
        for(;j<edges.size()&&edges[j].basin==first.basin&&edges[j].a==first.a&&edges[j].b==first.b;++j)
            orientation+=edges[j].orientation;
        if(j-i!=2||orientation)report.edges.push_back({first.basin,first.a,first.b,j-i,orientation});
        i=j;
    }
    for(size_t i=0;i<fans.size();) {
        const auto& first=fans[i];
        size_t j=i+1;
        while(j<fans.size()&&fans[j].basin==first.basin&&fans[j].center==first.center)++j;
        bool valid=j-i>=3;
        for(size_t k=i+1;k<j&&valid;++k)valid=fans[k].from!=fans[k-1].from;
        auto current=first.from;
        for(size_t k=i;k<j&&valid;++k) {
            const auto to=std::lower_bound(fans.begin()+i,fans.begin()+j,current,
                [](const Fan& fan,PeriodicVertexRef vertex){return fan.from<vertex;});
            if(to==fans.begin()+j||to->from!=current) {
                valid=false;
                break;
            }
            current=to->to;
            if(current==first.from&&k+1<j)valid=false;
        }
        if(!valid||current!=first.from)report.fans.push_back({first.basin,first.center});
        i=j;
    }
    return report;
}
} // namespace cpplib::qtaim
