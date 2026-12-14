// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "QtaimRepartition.h"
#include "QtaimSymmetricJunctionQem.h"

namespace cpplib::qtaim {
namespace symmetric_shared_detail {

using Orbit=junction_qem_detail::JunctionOrbits<>;
using short_link_detail::add;
using short_link_detail::translation;
using repartition_detail::latticeRound;

inline SurfacePoint fractionalShift(LatticeShift shift) {
    return {double(shift[0]),double(shift[1]),double(shift[2])};
}

struct AmbiguousPeriodicImage : std::invalid_argument {
    AmbiguousPeriodicImage() : std::invalid_argument("QTAIM: ambiguous periodic symmetry image") {}
};

class PeriodicPositions {
    using Bin=std::array<int,3>;
public:
    PeriodicPositions(const geometry::Cell<double>& cell,std::span<const SurfacePoint> positions,double tolerance)
        :cell_(cell),tolerance_(tolerance) {
        const auto inverse=cell.cartToFrac();
        for(size_t k=0;k<3;++k) {
            const auto width=tolerance*std::hypot(inverse.El(k,0),inverse.El(k,1),inverse.El(k,2));
            bins_[k]=static_cast<int>(std::clamp(std::floor(1./width),1.,1e6));
        }
        coordinates_.reserve(positions.size());
        entries_.reserve(positions.size());
        for(size_t i=0;i<positions.size();++i) {
            coordinates_.push_back(inverse*positions[i]);
            entries_.emplace_back(bin(coordinates_.back()),static_cast<SurfaceIndex>(i));
        }
        std::sort(entries_.begin(),entries_.end());
    }

    template<class Accept>
    PeriodicVertexRef image(const geometry::Symm<double>& op,SurfaceIndex vertex,Accept accept) const {
        const auto target=op.GenSymm(coordinates_[vertex]);
        const auto center=bin(target);
        PeriodicVertexRef found;
        std::array<Bin,27> visited{};
        size_t count=0;
        for(int x=-1;x<=1;++x)for(int y=-1;y<=1;++y)for(int z=-1;z<=1;++z) {
            const Bin key{(center[0]+x+bins_[0])%bins_[0],(center[1]+y+bins_[1])%bins_[1],
                          (center[2]+z+bins_[2])%bins_[2]};
            if(std::find(visited.begin(),visited.begin()+count,key)!=visited.begin()+count)continue;
            visited[count++]=key;
            auto it=std::lower_bound(entries_.begin(),entries_.end(),std::pair{key,SurfaceIndex{0}});
            for(;it!=entries_.end()&&it->first==key;++it) {
                const auto delta=target-coordinates_[it->second];
                const auto shift=latticeRound(delta);
                if((cell_.fracToCart()*(delta-fractionalShift(shift))).rSq()>tolerance_*tolerance_||
                   !accept(it->second,shift))continue;
                if(found.vertex!=invalid_surface_index)
                    throw AmbiguousPeriodicImage();
                found={it->second,shift};
            }
        }
        if(found.vertex==invalid_surface_index)throw std::invalid_argument("QTAIM: missing periodic symmetry image");
        return found;
    }

private:
    Bin bin(SurfacePoint p) const {
        Bin result{};
        for(size_t k=0;k<3;++k)result[k]=static_cast<int>((p[k]-std::floor(p[k]))*bins_[k])%bins_[k];
        return result;
    }
    const geometry::Cell<double>& cell_;
    double tolerance_;
    Bin bins_{};
    std::vector<SurfacePoint> coordinates_;
    std::vector<std::pair<Bin,SurfaceIndex>> entries_;
};

struct TriangleKey {
    InterfaceKey interface;
    std::array<PeriodicVertexRef,3> vertices;
    auto operator<=>(const TriangleKey&) const=default;
};

inline TriangleKey triangleKey(InterfaceKey key,std::array<PeriodicVertexRef,3> refs) {
    std::rotate(refs.begin(),std::min_element(refs.begin(),refs.end()),refs.end());
    return {key,refs};
}

class SharedMeshSymmetry {
public:
    SharedMeshSymmetry(const geometry::Cell<double>& cell,std::span<const BasinCenter> centers,
        std::span<const geometry::Symm<double>> operations)
        :operations_(operations.begin(),operations.end()) {
        if(operations_.empty()||centers.empty()||centers.size()>=invalid_surface_index)
            throw std::invalid_argument("QTAIM: missing shared mesh symmetry data");
        std::vector<SurfacePoint> centers_positions;
        for(size_t i=0;i<centers.size();++i) {
            centers_positions.push_back(centers[i].position);
            atom_indices_.emplace_back(centers[i].atom,i);
        }
        std::sort(atom_indices_.begin(),atom_indices_.end());
        const PeriodicPositions index(cell,centers_positions,tolerance);
        for(const auto& op:operations_) {
            auto& images=atom_images_.emplace_back();
            for(size_t i=0;i<centers.size();++i) {
                const auto ref=index.image(op,static_cast<SurfaceIndex>(i),[](auto,auto){return true;});
                images.push_back({centers[ref.vertex].atom,ref.shift});
            }
        }
    }

    std::vector<JunctionQemSymmetryOperation> describe(const SharedRepairMesh& mesh) {
        if(mesh.positions.empty()||mesh.positions.size()>=invalid_surface_index||
           mesh.memberships.size()!=mesh.positions.size())
            throw std::invalid_argument("QTAIM: invalid shared mesh for symmetry");
        const PeriodicPositions index(mesh.cell,mesh.positions,tolerance);
        vertex_images_.clear();
        vertex_images_.resize(operations_.size());
        std::vector<JunctionQemSymmetryOperation> result;
        for(size_t i=0;i<operations_.size();++i) {
            const auto& op=operations_[i];
            auto& images=vertex_images_[i];
            images.reserve(mesh.positions.size());
            std::vector<BasinImage> expected;
            for(size_t vertex=0;vertex<mesh.positions.size();++vertex) {
                expected.clear();
                for(const auto owner:mesh.memberships[vertex])expected.push_back(atomImage(i,owner));
                std::sort(expected.begin(),expected.end());
                images.push_back(index.image(op,static_cast<SurfaceIndex>(vertex),[&](auto candidate,LatticeShift shift) {
                    const auto& owners=mesh.memberships[candidate];
                    return expected.size()==owners.size()&&std::equal(expected.begin(),expected.end(),owners.begin(),
                        [&](BasinImage a,BasinImage b){return a.atom==b.atom&&a.shift==add(b.shift,shift);});
                }));
            }
            result.push_back({op.mat,images});
        }
        return result;
    }

    void validateTriangles(const SharedRepairMesh& mesh,std::span<const JunctionQemSymmetryOperation> images) const {
        std::vector<TriangleKey> triangles;
        triangles.reserve(mesh.triangles.size());
        for(const auto& t:mesh.triangles)triangles.push_back(triangleKey(t.interface,t.vertices));
        std::sort(triangles.begin(),triangles.end());
        for(size_t i=0;i<images.size();++i)for(const auto& t:mesh.triangles) {
            const auto a=atomImage(i,{t.interface.a,{}});
            const auto b=atomImage(i,{t.interface.b,t.interface.shift});
            const auto transformed=canonicalInterface(a.atom,b.atom,subtractShift(b.shift,a.shift));
            auto refs=t.vertices;
            const auto rebase=subtractShift(transformed.rebase,a.shift);
            for(auto& ref:refs) {
                ref=Orbit::image(images[i],ref);
                ref.shift=add(ref.shift,rebase);
            }
            if((images[i].fractional_rotation.Det()<0.)!=(transformed.orientation==Orientation::Reverse))
                std::swap(refs[1],refs[2]);
            if(!std::binary_search(triangles.begin(),triangles.end(),triangleKey(transformed.key,refs)))
                throw std::invalid_argument("QTAIM: missing periodic symmetry image of shared triangle");
        }
    }

private:
    BasinImage atomImage(size_t op,BasinImage source) const {
        const auto it=std::lower_bound(atom_indices_.begin(),atom_indices_.end(),std::pair{source.atom,size_t{0}});
        if(it==atom_indices_.end()||it->first!=source.atom)
            throw std::invalid_argument("QTAIM: unknown shared mesh symmetry basin");
        auto image=atom_images_[op][it->second];
        image.shift=add(image.shift,latticeRound(operations_[op].mat*fractionalShift(source.shift)));
        return image;
    }

    static constexpr double tolerance=1e-6;
    std::vector<geometry::Symm<double>> operations_;
    std::vector<std::pair<StableAtomId,size_t>> atom_indices_;
    std::vector<std::vector<BasinImage>> atom_images_;
    std::vector<std::vector<PeriodicVertexRef>> vertex_images_;
};

template<class Field>
shared_stage_detail::DensityRefinementReport refineDensity(SharedRepairMesh& mesh,const Field& field,
    double threshold,SharedMeshSymmetry& symmetry,voronoi::WorkerPool* pool) {
    using namespace short_link_detail;
    using namespace shared_stage_detail;
    DensityRefinementReport report;
    const IndependentMeshOptions limits;
    std::vector<double> density;
    for(size_t round=0;round<=limits.rounds;++round) {
        const auto operations=symmetry.describe(mesh);
        const Orbit orbits(mesh,operations);
        symmetry.validateTriangles(mesh,operations);
        if(round==limits.rounds)break;
        const auto first=density.size();
        density.resize(mesh.positions.size());
        std::vector<SurfaceIndex> representatives;
        for(size_t i=first;i<mesh.positions.size();++i)
            if(std::none_of(operations.begin(),operations.end(),[&](const auto& op){return op.images[i].vertex<i;}))
                representatives.push_back(static_cast<SurfaceIndex>(i));
        relaxation_detail::parallel(pool,representatives.size(),[&](size_t k,auto&) {
            const auto i=representatives[k];
            const auto p=mesh.positions[i];
            if constexpr(requires {field.density(p);})density[i]=field.density(p);
            else density[i]=field(p).val;
            if(!std::isfinite(density[i]))throw std::runtime_error("QTAIM: nonfinite shared-mesh density");
        },"qtaim.symmetric.shared-density");
        for(const auto i:representatives)for(const auto& op:operations)density[op.images[i].vertex]=density[i];
        report.samples+=representatives.size();
        const auto uses=edgeUses(mesh.triangles);
        struct EdgeRange {size_t start,end;};
        std::vector<EdgeRange> edges;
        std::vector<std::pair<double,size_t>> candidates;
        for(size_t i=0;i<uses.size();) {
            size_t end=i+1;
            while(end<uses.size()&&uses[i].edge==uses[end].edge)++end;
            const auto edge=uses[i].edge;
            const auto score=edgeLengthSquared(mesh,edge)*std::max(density[edge.a],density[edge.b]);
            if(score>threshold&&orbits.isRepresentative(edge))candidates.emplace_back(-score,edges.size());
            edges.push_back({i,end});
            i=end;
        }
        std::sort(candidates.begin(),candidates.end());
        std::vector<uint8_t> used(mesh.triangles.size());
        std::vector<std::pair<EdgeKey,SurfaceIndex>> split_edges;
        std::vector<EdgeKey> group;
        std::vector<EdgeRange> ranges;
        std::vector<SurfaceIndex> touched;
        for(const auto& candidate:candidates) {
            const auto edge=uses[edges[candidate.second].start].edge;
            group.assign(1,edge);
            for(const auto& op:operations)group.push_back(Orbit::imageEdge(op,edge));
            sortUnique(group);
            if(report.splits+group.size()>limits.max_operations||mesh.positions.size()+group.size()>limits.max_vertices||
               mesh.positions.size()+group.size()>=invalid_surface_index)continue;
            ranges.clear();
            touched.clear();
            for(const auto image:group) {
                const auto it=std::lower_bound(edges.begin(),edges.end(),image,
                    [&](EdgeRange range,EdgeKey key){return uses[range.start].edge<key;});
                if(it==edges.end()||uses[it->start].edge!=image)
                    throw std::invalid_argument("QTAIM: missing periodic symmetry image of shared edge");
                ranges.push_back(*it);
                for(size_t i=it->start;i<it->end;++i)touched.push_back(uses[i].triangle);
            }
            if(mesh.triangles.size()+touched.size()>=invalid_surface_index)continue;
            std::sort(touched.begin(),touched.end());
            if(std::adjacent_find(touched.begin(),touched.end())!=touched.end()||
               std::any_of(touched.begin(),touched.end(),[&](auto t){return used[t]!=0;}))continue;
            for(const auto range:ranges) {
                const auto midpoint=splitDensityEdge(mesh,std::span(uses).subspan(range.start,range.end-range.start),used);
                split_edges.emplace_back(uses[range.start].edge,midpoint);
            }
            report.splits+=ranges.size();
        }
        if(split_edges.empty())break;
        updateSplitContacts(mesh,split_edges);
    }
    return report;
}

} // namespace symmetric_shared_detail

struct SymmetricSharedMeshReport {
    JunctionQemReport faces,junctions;
    shared_stage_detail::DensityRefinementReport refinement;
};

template<class Field>
SymmetricSharedMeshReport prepareSymmetricSharedMesh(SharedRepairMesh& mesh,std::span<const BasinCenter> centers,
    std::span<const geometry::Symm<double>> operations,double hm,double he,double mean_density,const Field& field,
    voronoi::WorkerPool* pool=nullptr) {
    if(!(hm>0.)||!(he>0.)||!(mean_density>0.)||!std::isfinite(hm)||!std::isfinite(he)||!std::isfinite(mean_density))
        throw std::invalid_argument("QTAIM: invalid symmetric shared mesh parameters");
    symmetric_shared_detail::SharedMeshSymmetry symmetry(mesh.cell,centers,operations);
    auto images=symmetry.describe(mesh);
    symmetry.validateTriangles(mesh,images);
    SymmetricSharedMeshReport result;
    result.faces=simplifySymmetricSharedFaces(mesh,hm,hm/2.,images,pool);
    repartition_detail::validateBasins(mesh,centers,hm);
    images=symmetry.describe(mesh);
    symmetry.validateTriangles(mesh,images);
    result.junctions=simplifySymmetricSharedJunctions(mesh,{he},images,pool);
    repartition_detail::validateBasins(mesh,centers,hm);
    result.refinement=symmetric_shared_detail::refineDensity(mesh,field,
        IndependentDensityRefinement{mean_density,hm}.threshold(hm),symmetry,pool);
    repartition_detail::validateBasins(mesh,centers,hm);
    return result;
}

} // namespace cpplib::qtaim
