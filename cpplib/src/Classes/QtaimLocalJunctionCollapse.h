// SPDX-License-Identifier: Apache-2.0
#pragma once

#include <set>

#include "QtaimSymmetricJunctionQem.h"

namespace cpplib::qtaim::junction_qem_detail {

class LocalJunctionMesh {
public:
    explicit LocalJunctionMesh(SharedRepairMesh& mesh)
        : mesh_(mesh), round_(describe(mesh,false)),
          edges_(round_.junction_edges.begin(),round_.junction_edges.end()),
          alive_(mesh.triangles.size(),1), remap_(mesh.positions.size()) {
        for(SurfaceIndex i=0;i<remap_.size();++i)remap_[i]={i,{}};
    }

    const RoundMesh& round() const { return round_; }
    const std::set<EdgeKey>& edges() const { return edges_; }

    void apply(std::span<const Proposal> proposals) {
        touched_.clear();
        for(const auto& proposal:proposals) {
            for(auto id:proposal.affected) {
                for(auto ref:mesh_.triangles[id].vertices)std::erase(round_.rings[ref.vertex],id);
                alive_[id]=0;
            }
            mesh_.positions[proposal.keep]=proposal.point;
            remap_[proposal.drop]={proposal.keep,proposal.shift};
            for(const auto& item:proposal.replacements) {
                const auto id=item.index;
                mesh_.triangles[id]=item.triangle;
                alive_[id]=1;
                for(auto ref:item.triangle.vertices) {
                    auto& ring=round_.rings[ref.vertex];
                    const auto at=std::lower_bound(ring.begin(),ring.end(),id);
                    if(at==ring.end()||*at!=id)ring.insert(at,id);
                }
                const auto p=positions(mesh_,item.triangle);
                const auto n=cross(p[1]-p[0],p[2]-p[0]);
                round_.geometry[id]=p;
                round_.areas[id]=n.r();
                round_.normals[id]=n/round_.areas[id];
            }
            mesh_.contacts.insert(mesh_.contacts.end(),proposal.junction_contacts.begin(),proposal.junction_contacts.end());
            touched_.insert(touched_.end(),proposal.touched.begin(),proposal.touched.end());
        }
        sortUnique(touched_);
        for(auto v:touched_)
            for(auto ref:round_.junctions[v])edges_.erase(key({v,{}},ref));
        for(auto v:touched_)refresh(v);
    }

    void finish() {
        for(SurfaceIndex i=0;i<remap_.size();++i) {
            auto joined=remap_[i];
            while(remap_[joined.vertex].vertex!=joined.vertex) {
                const auto next=remap_[joined.vertex];
                joined={next.vertex,add(joined.shift,next.shift)};
            }
            remap_[i]=joined;
        }
        remapContacts(mesh_.contacts,remap_);
        size_t next=0;
        for(size_t i=0;i<alive_.size();++i)if(alive_[i])mesh_.triangles[next++]=mesh_.triangles[i];
        mesh_.triangles.resize(next);
        compactMesh(mesh_,nullptr);
    }

private:
    void refresh(SurfaceIndex v) {
        auto& owners=round_.owners[v];
        auto& junctions=round_.junctions[v];
        owners.clear();
        junctions.clear();
        edge_owners_.clear();
        for(auto id:round_.rings[v]) {
            const auto& t=mesh_.triangles[id];
            for(size_t i=0;i<3;++i) {
                const auto ref=t.vertices[i];
                if(ref.vertex!=v)continue;
                const BasinImage a{t.interface.a,subtractShift({},ref.shift)};
                const BasinImage b{t.interface.b,subtractShift(t.interface.shift,ref.shift)};
                owners.push_back(a);
                owners.push_back(b);
                for(size_t j=1;j<=2;++j) {
                    auto neighbor=t.vertices[(i+j)%3];
                    neighbor.shift=subtractShift(neighbor.shift,ref.shift);
                    edge_owners_.emplace_back(neighbor,a);
                    edge_owners_.emplace_back(neighbor,b);
                }
            }
        }
        sortUnique(owners);
        sortUnique(edge_owners_);
        size_t matching=0;
        for(size_t first=0;first<edge_owners_.size();) {
            const auto ref=edge_owners_[first].first;
            size_t last=first+1;
            while(last<edge_owners_.size()&&edge_owners_[last].first==ref)++last;
            if(last-first>=3) {
                junctions.push_back(ref);
                edges_.insert(key({v,{}},ref));
                matching+=std::equal(edge_owners_.begin()+first,edge_owners_.begin()+last,
                    owners.begin(),owners.end(),[](const auto& entry,BasinImage owner){return entry.second==owner;});
            }
            first=last;
        }
        round_.regular[v]=matching==2&&junctions.size()==2;
    }

    SharedRepairMesh& mesh_;
    RoundMesh round_;
    std::set<EdgeKey> edges_;
    std::vector<uint8_t> alive_;
    std::vector<PeriodicVertexRef> remap_;
    std::vector<SurfaceIndex> touched_;
    std::vector<std::pair<PeriodicVertexRef,BasinImage>> edge_owners_;
};

inline JunctionQemReport simplifyLocalSymmetricJunctions(SharedRepairMesh& mesh,double spacing,
        std::span<const JunctionQemSymmetryOperation> operations) {
    const auto start=Clock::now();
    const JunctionOrbits<false,true> symmetry(mesh,operations);
    const double limit=spacing*spacing;
    JunctionQemReport report;
    LocalJunctionMesh local(mesh);
    CandidateScratch scratch;
    std::vector<EdgeKey> scan;
    constexpr size_t max_passes=100;
    for(size_t pass=0;pass<max_passes;++pass) {
        const auto before=report.collapses;
        scan.assign(local.edges().begin(),local.edges().end());
        for(const auto& edge:scan) {
            if(edge.a==edge.b||!local.edges().contains(edge))continue;
            const auto length2=edgeLengthSquared(mesh,edge);
            if(length2>limit||!symmetry.isRepresentative(edge))continue;
            ++report.candidates;
            auto orbit=symmetry.proposeOrbit(mesh,local.round(),edge,false,limit,scratch);
            if(!orbit)continue;
            for(const auto& proposal:*orbit)
                report.largest_length=std::max(report.largest_length,std::sqrt(edgeLengthSquared(mesh,proposal.edge)));
            report.collapses+=orbit->size();
            local.apply(*orbit);
        }
        if(report.collapses==before)break;
        ++report.rounds;
        report.round_limit_reached=pass+1==max_passes;
    }
    local.finish();
    report.qem_seconds=seconds(start);
    return report;
}

} // namespace cpplib::qtaim::junction_qem_detail
