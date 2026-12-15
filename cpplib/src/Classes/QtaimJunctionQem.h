// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "QtaimShortLinkRepair.h"
#include <type_traits>

namespace cpplib::qtaim {

struct JunctionQemOptions {
    double spacing;
    size_t max_rounds=100;
    bool short_only=false;
    bool short_pass=false;
};

struct JunctionQemReport {
    size_t short_collapses=0,collapses=0,candidates=0,rounds=0;
    bool round_limit_reached=false;
    double short_seconds=0.,qem_seconds=0.,largest_length=0.;
};

namespace junction_qem_detail {
using namespace short_link_detail;

struct EdgeTriangle {
    EdgeKey edge;
    BasinImage a,b;
    auto operator<=>(const EdgeTriangle&) const=default;
};

struct RoundMesh {
    std::vector<std::vector<size_t>> rings;
    std::vector<std::vector<PeriodicVertexRef>> junctions;
    std::vector<std::vector<BasinImage>> owners;
    std::vector<EdgeKey> edges,junction_edges;
    std::vector<size_t> regular;
    std::vector<XYZ> geometry;
    std::vector<SurfacePoint> normals;
    std::vector<double> areas;
};

inline RoundMesh describe(const SharedRepairMesh& mesh,bool allow_zero_area) {
    RoundMesh round;
    const auto count=mesh.positions.size();
    round.rings.resize(count);
    round.junctions.resize(count);
    round.owners.resize(count);
    round.regular.resize(count);
    round.geometry.reserve(mesh.triangles.size());
    round.normals.reserve(mesh.triangles.size());
    round.areas.reserve(mesh.triangles.size());
    std::vector<EdgeTriangle> uses;
    uses.reserve(mesh.triangles.size()*3);
    for(size_t id=0;id<mesh.triangles.size();++id) {
        const auto& t=mesh.triangles[id];
        const auto p=positions(mesh,t);
        const auto n=cross(p[1]-p[0],p[2]-p[0]);
        const double area=n.r();
        if(!allow_zero_area&&!(area>0.))throw std::invalid_argument("QTAIM: zero-area junction QEM input");
        round.geometry.push_back(p);
        round.normals.push_back(area>0.?n/area:SurfacePoint{});
        round.areas.push_back(area);
        for(size_t i=0;i<3;++i) {
            const auto v=t.vertices[i],w=t.vertices[(i+1)%3];
            round.rings[v.vertex].push_back(id);
            auto& owners=round.owners[v.vertex];
            owners.push_back({t.interface.a,subtractShift({},v.shift)});
            owners.push_back({t.interface.b,subtractShift(t.interface.shift,v.shift)});
            const auto [e,use]=mesh_detail::edge(v,w);
            uses.push_back({e,{t.interface.a,subtractShift({},use.shift)},
                              {t.interface.b,subtractShift(t.interface.shift,use.shift)}});
        }
    }
    for(auto& ring:round.rings)ring.erase(std::unique(ring.begin(),ring.end()),ring.end());
    for(auto& labels:round.owners)sortUnique(labels);
    std::sort(uses.begin(),uses.end());
    std::vector<BasinImage> labels;
    for(size_t i=0;i<uses.size();) {
        const auto edge=uses[i].edge;
        labels.clear();
        do {
            labels.push_back(uses[i].a);
            labels.push_back(uses[i].b);
            ++i;
        }while(i<uses.size()&&uses[i].edge==edge);
        round.edges.push_back(edge);
        sortUnique(labels);
        if(labels.size()<3)continue;
        round.junction_edges.push_back(edge);
        const auto a=edge.a,b=edge.b;
        round.junctions[a].push_back({b,edge.shift});
        round.junctions[b].push_back({a,subtractShift({},edge.shift)});
        round.regular[a]+=labels==round.owners[a];
        for(auto& label:labels)label.shift=subtractShift(label.shift,edge.shift);
        round.regular[b]+=labels==round.owners[b];
    }
    for(size_t i=0;i<count;++i)round.regular[i]=round.regular[i]==2&&round.junctions[i].size()==2;
    return round;
}

struct ExteriorSide {
    StableAtomId basin;
    PeriodicVertexRef a,b;
    auto operator<=>(const ExteriorSide&) const=default;
};

struct Arc {
    BasinImage basin;
    PeriodicVertexRef from,to;
    auto operator<=>(const Arc&) const=default;
};

// Temporary storage lives for one simplify call and belongs to one worker.
struct CandidateScratch {
    std::vector<ExteriorSide> before, after;
    std::vector<Arc> arcs;
    std::vector<SurfaceIndex> orbit_touched;
};

struct Replacement {
    size_t index;
    SharedRepairTriangle triangle;
    std::array<PeriodicVertexRef,3> ordered;
    bool reverse;
};

struct Proposal {
    EdgeKey edge;
    SurfaceIndex keep,drop;
    LatticeShift shift;
    SurfacePoint point;
    double error=0.;
    std::vector<size_t> affected;
    std::vector<SurfaceIndex> touched;
    std::vector<Replacement> replacements;
    std::vector<EdgeKey> junction_contacts;
};

inline void sides(const SharedRepairTriangle& triangle,SurfaceIndex u,SurfaceIndex v,
                  std::vector<ExteriorSide>& exterior,std::vector<Arc>* arcs=nullptr) {
    for(bool reverse:{false,true}) {
        auto refs=triangle.vertices;
        const auto atom=reverse?triangle.interface.b:triangle.interface.a;
        if(reverse) {
            std::swap(refs[1],refs[2]);
            for(auto& r:refs)r.shift=subtractShift(r.shift,triangle.interface.shift);
        }
        for(size_t k=0;k<3;++k) {
            const auto a=refs[k],b=refs[(k+1)%3];
            if(a.vertex!=u&&a.vertex!=v&&b.vertex!=u&&b.vertex!=v)
                exterior.push_back({atom,a,b});
            if(arcs&&a.vertex==u)
                arcs->push_back({{atom,subtractShift({},a.shift)},
                    {b.vertex,subtractShift(b.shift,a.shift)},
                    {refs[(k+2)%3].vertex,subtractShift(refs[(k+2)%3].shift,a.shift)}});
        }
    }
}

inline bool validFans(std::vector<Arc>& arcs) {
    std::sort(arcs.begin(),arcs.end());
    size_t owners=0;
    for(size_t i=0;i<arcs.size();) {
        const auto& first=arcs[i];
        size_t j=i+1;
        while(j<arcs.size()&&arcs[j].basin==first.basin)++j;
        if(j-i<3)return false;
        for(size_t k=i+1;k<j;++k)if(arcs[k].from==arcs[k-1].from)return false;
        auto vertex=first.from;
        for(size_t k=i;k<j;++k) {
            const auto next=std::lower_bound(arcs.begin()+i,arcs.begin()+j,vertex,
                [](const Arc& arc,PeriodicVertexRef ref){return arc.from<ref;});
            if(next==arcs.begin()+j||next->from!=vertex)return false;
            vertex=next->to;
            if(vertex==first.from&&k+1<j)return false;
        }
        if(vertex!=first.from)return false;
        ++owners;
        i=j;
    }
    return owners>=2;
}

inline void cancelDuplicates(std::vector<Replacement>& replacements) {
    const auto compare=[](const Replacement& a,const Replacement& b) {
        return std::tie(a.triangle.interface,a.ordered,a.index)<std::tie(b.triangle.interface,b.ordered,b.index);
    };
    std::sort(replacements.begin(),replacements.end(),compare);
    size_t n=0;
    for(size_t i=0;i<replacements.size();) {
        size_t j=i;
        std::ptrdiff_t positive=0;
        std::array<size_t,2> first{replacements.size(),replacements.size()};
        do {
            const bool reverse=replacements[j].reverse;
            positive+=reverse?-1:1;
            first[reverse]=std::min(first[reverse],j++);
        }while(j<replacements.size()&&replacements[j].ordered==replacements[i].ordered&&
               replacements[j].triangle.interface==replacements[i].triangle.interface);
        if(positive)replacements[n++]=replacements[first[positive<0]];
        i=j;
    }
    replacements.resize(n);
}

inline bool movesSafely(const SharedRepairMesh& mesh,const RoundMesh& round,const Proposal& proposal,
                         const SurfacePoint& point,bool short_only) {
    for(const auto& item:proposal.replacements) {
        if(short_only&&round.areas[item.index]==0.)continue;
        XYZ p=positions(mesh,item.triangle);
        for(size_t k=0;k<3;++k)if(item.triangle.vertices[k].vertex==proposal.keep)
            p[k]+=point-mesh.positions[proposal.keep];
        const auto n=cross(p[1]-p[0],p[2]-p[0]);
        if(dot(n,round.normals[item.index])<=std::max(1e-14,.05*round.areas[item.index]))return false;
    }
    return true;
}

struct ImagePlacement {
    SurfaceIndex keep;
    SurfacePoint point;
};

template<bool Image=false>
inline std::optional<Proposal> propose(const SharedRepairMesh& mesh,const RoundMesh& round,EdgeKey edge,bool short_only,
                                      CandidateScratch& scratch,const ImagePlacement* placement=nullptr) {
    if(edge.a==edge.b)return {};
    Proposal candidate{edge,edge.a,edge.b,edge.shift,mesh.positions[edge.a]};
    const bool reverse=[&] {
        if constexpr(Image)return placement->keep==edge.b;
        else return !short_only&&round.regular[edge.a]&&!round.regular[edge.b];
    }();
    if(reverse) {
        std::swap(candidate.keep,candidate.drop);
        candidate.shift=subtractShift({},edge.shift);
    }
    const auto u=candidate.keep,v=candidate.drop;
    const auto base=mesh.positions[u];
    const auto vector=position(mesh,{v,candidate.shift})-base;
    std::set_union(round.rings[u].begin(),round.rings[u].end(),round.rings[v].begin(),round.rings[v].end(),
                   std::back_inserter(candidate.affected));
    auto& before=scratch.before;
    auto& after=scratch.after;
    auto& arcs=scratch.arcs;
    before.clear();
    after.clear();
    arcs.clear();
    double a=0.,b=0.,c=0.,weights=0.;
    for(size_t id:candidate.affected) {
        const auto& original=mesh.triangles[id];
        auto t=original;
        size_t at=0,keep_at=0,drop_at=0,kept=0,dropped=0;
        for(size_t k=0;k<3;++k) {
            auto& ref=t.vertices[k];
            candidate.touched.push_back(ref.vertex);
            if(ref.vertex==u){++kept;at=keep_at=k;}
            if(ref.vertex==v){++dropped;at=drop_at=k;ref={u,subtractShift(ref.shift,candidate.shift)};}
        }
        if(kept>1||dropped>1)return {};
        if(kept&&dropped&&t.vertices[keep_at]!=t.vertices[drop_at])return {};
        if(!Image&&!short_only) {
            const auto plane=round.geometry[id][0]-translation(mesh.cell,t.vertices[at].shift);
            const auto& normal=round.normals[id];
            const double offset=dot(normal,base-plane),slope=dot(normal,vector),weight=round.areas[id];
            a+=weight*slope*slope;b+=weight*offset*slope;c+=weight*offset*offset;weights+=weight;
        }
        sides(original,u,v,before);
        if(kept&&dropped)continue;
        auto ordered=t.vertices;
        const auto& r=t.vertices;
        const bool reverse=((r[0]>r[1])+(r[0]>r[2])+(r[1]>r[2]))%2;
        std::sort(ordered.begin(),ordered.end());
        candidate.replacements.push_back({id,t,ordered,reverse});
    }
    cancelDuplicates(candidate.replacements);
    for(const auto& item:candidate.replacements)sides(item.triangle,u,v,after,&arcs);
    std::sort(before.begin(),before.end());
    std::sort(after.begin(),after.end());
    if(before!=after||!validFans(arcs))return {};
    const auto inherited=[&](BasinImage label) {
        if(std::binary_search(round.owners[u].begin(),round.owners[u].end(),label))return true;
        label.shift=subtractShift(label.shift,candidate.shift);
        return std::binary_search(round.owners[v].begin(),round.owners[v].end(),label);
    };
    if(std::any_of(arcs.begin(),arcs.end(),[&](const Arc& arc){return !inherited(arc.basin);}))return {};
    const auto optimal=a>1e-30?std::clamp(-b/a,0.,1.):.5;
    const std::array parameters{optimal,.5,0.,1.};
    const bool pin=short_only||(!round.regular[u]&&round.regular[v]);
    for(size_t i=0;i<(Image||pin?1u:parameters.size());++i) {
        const double t=pin?0.:parameters[i];
        const auto point=[&] {
            if constexpr(Image)return placement->point;
            else return base+vector*t;
        }();
        if(!movesSafely(mesh,round,candidate,point,short_only))continue;
        candidate.point=point;
        candidate.error=weights>0.?std::sqrt(std::max(0.,(a*t*t+2*b*t+c)/weights)):0.;
        sortUnique(candidate.touched);
        for(auto from:{u,v})for(auto ref:round.junctions[from])if(ref.vertex!=u&&ref.vertex!=v) {
            if(from==v)ref.shift=add(ref.shift,candidate.shift);
            candidate.junction_contacts.push_back(key({u,{}},ref));
        }
        return candidate;
    }
    return {};
}

inline void compactMesh(SharedRepairMesh& mesh,std::vector<PeriodicVertexRef>* mapping) {
    std::vector<SurfaceIndex> index(mesh.positions.size(),invalid_surface_index);
    for(const auto& t:mesh.triangles)for(auto ref:t.vertices)index[ref.vertex]=1;
    for (const auto& contact : mesh.contacts)
        for (auto vertex : {contact.a, contact.b})
            if (index[vertex] == invalid_surface_index) index[vertex] = 0;
    auto old_memberships = std::move(mesh.memberships);
    mesh.memberships.clear();
    mesh.memberships.reserve(old_memberships.size());
    size_t next=0;
    for(size_t i=0;i<index.size();++i)if(index[i]!=invalid_surface_index) {
        const bool contact_only = index[i] == 0;
        index[i]=static_cast<SurfaceIndex>(next);
        mesh.positions[next++]=mesh.positions[i];
        if (contact_only && i < old_memberships.size())
            mesh.memberships.push_back(std::move(old_memberships[i]));
        else
            mesh.memberships.emplace_back();
    }
    mesh.positions.resize(next);
    if(mapping)for(auto& r:*mapping)r.vertex=index[r.vertex];
    for(auto& t:mesh.triangles)for(auto& r:t.vertices) {
        r.vertex=index[r.vertex];
        auto& owners=mesh.memberships[r.vertex];
        owners.push_back({t.interface.a,subtractShift({},r.shift)});
        owners.push_back({t.interface.b,subtractShift(t.interface.shift,r.shift)});
    }
    for(auto& owners:mesh.memberships)sortUnique(owners);
    for(auto& edge:mesh.contacts){edge.a=index[edge.a];edge.b=index[edge.b];}
    sortUnique(mesh.contacts);
    std::vector<EdgeKey> backed;
    backed.reserve(mesh.triangles.size()*3);
    for(const auto& t:mesh.triangles)for(size_t i=0;i<3;++i)
        backed.push_back(key(t.vertices[i],t.vertices[(i+1)%3]));
    sortUnique(backed);
    std::erase_if(mesh.contacts,[&](EdgeKey edge) {
        return std::binary_search(backed.begin(),backed.end(),edge);
    });
}

template<bool Faces=false,class Symmetry=std::nullptr_t>
inline JunctionQemReport simplify(SharedRepairMesh& mesh,const JunctionQemOptions& options,
                                  voronoi::WorkerPool* pool,std::vector<PeriodicVertexRef>* mapping,
                                  const Symmetry& symmetry=nullptr) {
    constexpr bool symmetric=!std::is_same_v<Symmetry,std::nullptr_t>;
    using Candidate=std::conditional_t<symmetric,std::vector<Proposal>,Proposal>;
    const auto firstProposal=[](const Candidate& candidate)->const Proposal& {
        if constexpr(symmetric)return candidate.front();
        else return candidate;
    };
    if(!(options.spacing>0.)||!std::isfinite(options.spacing)||!options.max_rounds)
        throw std::invalid_argument("QTAIM: invalid junction QEM options");
    JunctionQemReport report;
    const auto count=mesh.positions.size();
    if(!count||count>=invalid_surface_index||mesh.triangles.empty())
        throw std::invalid_argument("QTAIM: invalid junction QEM mesh size");
    for(const auto& p:mesh.positions)for(size_t k=0;k<3;++k)
        if(!std::isfinite(p[k]))throw std::invalid_argument("QTAIM: nonfinite junction position");
    for(const auto& t:mesh.triangles) {
        const auto& f=t.interface;
        if(canonicalInterface(f.a,f.b,f.shift).key!=f)
            throw std::invalid_argument("QTAIM: invalid junction QEM interface orientation");
        for(const auto ref:t.vertices)if(ref.vertex>=count)
            throw std::invalid_argument("QTAIM: invalid junction QEM vertex index");
    }
    for(const auto edge:mesh.contacts)if(std::max(edge.a,edge.b)>=count)
        throw std::invalid_argument("QTAIM: invalid junction QEM contact");
    if(mapping) {
        mapping->resize(count);
        for(size_t i=0;i<count;++i)(*mapping)[i]={static_cast<SurfaceIndex>(i),{}};
    }
    struct CandidateEdge {EdgeKey edge;double length2;};
    const double limit=options.spacing*options.spacing;
    std::vector<CandidateScratch> scratch(pool ? pool->size() : 1);
    const auto run=[&](bool short_only) {
        for(size_t iteration=0;iteration<options.max_rounds;++iteration) {
            const auto round=describe(mesh,short_only);
            const auto& edges=Faces||short_only?round.edges:round.junction_edges;
            const double length_limit=short_only?.0001*limit:limit;
            std::vector<CandidateEdge> eligible;
            for(const auto& edge:edges) {
                if(edge.a==edge.b)continue;
                const double length2=edgeLengthSquared(mesh,edge);
                if(short_only?length2>=length_limit:length2>length_limit)continue;
                if constexpr(symmetric)if(!symmetry.isRepresentative(edge))continue;
                eligible.push_back({edge,length2});
            }
            if(eligible.empty())break;
            if(!short_only)report.candidates+=eligible.size();
            std::vector<std::optional<Candidate>> proposals(eligible.size());
            const auto evaluate=[&](size_t i,CandidateScratch& local) {
                if constexpr(symmetric)
                    proposals[i]=symmetry.proposeOrbit(mesh,round,eligible[i].edge,short_only,length_limit,local);
                else proposals[i]=propose(mesh,round,eligible[i].edge,short_only,local);
            };
            if(pool) {
                pool->parallel_for<CandidateScratch*>(eligible.size(),
                    [&](voronoi::WorkerContext& context) {return &scratch[context.index];},
                    [&](size_t i,CandidateScratch* local) {evaluate(i,*local);},
                    "qtaim.junction-qem.candidates");
            } else {
                for(size_t i=0;i<eligible.size();++i)evaluate(i,scratch.front());
            }
            std::vector<size_t> order;
            for(size_t i=0;i<eligible.size();++i)if(proposals[i])order.push_back(i);
            std::sort(order.begin(),order.end(),[&](size_t a,size_t b) {
                const auto& x=firstProposal(*proposals[a]);
                const auto& y=firstProposal(*proposals[b]);
                return std::tie(x.error,x.keep,x.drop,a)<std::tie(y.error,y.keep,y.drop,b);
            });
            std::vector<uint8_t> used(count),drop(mesh.triangles.size());
            std::vector<PeriodicVertexRef> remap(count);
            for(size_t i=0;i<count;++i)remap[i]={static_cast<SurfaceIndex>(i),{}};
            size_t accepted=0;
            for(size_t i:order) {
                const auto& candidate=*proposals[i];
                const auto touchesUsed=[&](const Proposal& proposal) {
                    return std::any_of(proposal.touched.begin(),proposal.touched.end(),
                        [&](auto v){return used[v]!=0;});
                };
                const auto apply=[&](const Proposal& proposal) {
                    if(!short_only) {
                        const double length2=[&] {
                            if constexpr(symmetric)return edgeLengthSquared(mesh,proposal.edge);
                            else return eligible[i].length2;
                        }();
                        report.largest_length=std::max(report.largest_length,std::sqrt(length2));
                    }
                    for(auto v:proposal.touched)used[v]=1;
                    for(auto id:proposal.affected)drop[id]=1;
                    for(const auto& item:proposal.replacements) {
                        mesh.triangles[item.index]=item.triangle;
                        drop[item.index]=0;
                    }
                    const auto u=proposal.keep,v=proposal.drop;
                    mesh.positions[u]=proposal.point;
                    remap[v]={u,proposal.shift};
                    mesh.contacts.insert(mesh.contacts.end(),proposal.junction_contacts.begin(),proposal.junction_contacts.end());
                    ++accepted;
                };
                if constexpr(symmetric) {
                    if(std::any_of(candidate.begin(),candidate.end(),touchesUsed))continue;
                    for(const auto& proposal:candidate)apply(proposal);
                } else {
                    if(touchesUsed(candidate))continue;
                    apply(candidate);
                }
            }
            if(!accepted)break;
            remapContacts(mesh.contacts,remap);
            if(mapping)for(auto& r:*mapping) {
                const auto next=remap[r.vertex];
                r={next.vertex,add(r.shift,next.shift)};
            }
            size_t next=0;
            for(size_t i=0;i<drop.size();++i)if(!drop[i])mesh.triangles[next++]=mesh.triangles[i];
            mesh.triangles.resize(next);
            if(short_only)report.short_collapses+=accepted;
            else {report.collapses+=accepted;++report.rounds;}
            report.round_limit_reached|=iteration+1==options.max_rounds;
        }
    };
    auto start=Clock::now();
    if(options.short_pass||options.short_only)run(true);
    report.short_seconds=seconds(start);
    start=Clock::now();
    if(!options.short_only)run(false);
    compactMesh(mesh,mapping);
    report.qem_seconds=seconds(start);
    return report;
}

} // namespace junction_qem_detail

inline JunctionQemReport simplifySharedJunctions(SharedRepairMesh& mesh,const JunctionQemOptions& options,
                                         voronoi::WorkerPool* pool=nullptr,
                                         std::vector<PeriodicVertexRef>* mapping=nullptr) {
    return junction_qem_detail::simplify(mesh,options,pool,mapping);
}

} // namespace cpplib::qtaim
