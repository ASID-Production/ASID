// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "QtaimJunctionQem.h"

namespace cpplib::qtaim {

// Each operation maps the full periodic mesh to itself. For vertex i, images[i]
// places its transformed coordinate in the target vertex's periodic image.
struct JunctionQemSymmetryOperation {
    geometry::Matrix<double> fractional_rotation;
    std::span<const PeriodicVertexRef> images;
};

namespace junction_qem_detail {

template<bool Faces=false,bool Local=false>
class JunctionOrbits {
public:
    JunctionOrbits(const SharedRepairMesh& mesh,std::span<const JunctionQemSymmetryOperation> operations,
                   double face_tolerance=0.)
        :operations_(operations),face_tolerance_(face_tolerance) {
        if(operations.empty())throw std::invalid_argument("QTAIM: missing junction symmetry operations");
        for(const auto& op:operations) {
            if(op.images.size()!=mesh.positions.size())
                throw std::invalid_argument("QTAIM: incomplete junction symmetry vertex map");
            std::vector<uint8_t> seen(op.images.size());
            for(const auto ref:op.images) {
                if(ref.vertex>=seen.size()||seen[ref.vertex])
                    throw std::invalid_argument("QTAIM: junction symmetry vertex map is not a permutation");
                seen[ref.vertex]=1;
            }
            const auto rotation=mesh.cell.fracToCart()*op.fractional_rotation*mesh.cell.cartToFrac();
            for(size_t i=0;i<9;++i) {
                const double value=op.fractional_rotation[i];
                if(!std::isfinite(value)||std::abs(value-std::round(value))>1e-8)
                    throw std::invalid_argument("QTAIM: invalid junction symmetry rotation");
            }
            rotations_.push_back(rotation);
        }
    }

    bool isRepresentative(const EdgeKey& edge) const {
        return std::none_of(operations_.begin(),operations_.end(),[&](const auto& op) {
            return imageEdge(op,edge)<edge;
        });
    }

    static EdgeKey imageEdge(const JunctionQemSymmetryOperation& op,EdgeKey edge) {
        return key(op.images[edge.a],image(op,{edge.b,edge.shift}));
    }

    static PeriodicVertexRef image(const JunctionQemSymmetryOperation& op,PeriodicVertexRef ref) {
        const auto shift=op.fractional_rotation*SurfacePoint{double(ref.shift[0]),double(ref.shift[1]),double(ref.shift[2])};
        LatticeShift rotated{};
        for(size_t k=0;k<3;++k) {
            const double value=std::round(shift[k]);
            if(value<INT32_MIN||value>INT32_MAX)
                throw std::overflow_error("QTAIM: junction symmetry lattice shift overflow");
            rotated[k]=static_cast<int32_t>(value);
        }
        const auto target=op.images[ref.vertex];
        return {target.vertex,add(target.shift,rotated)};
    }

    std::optional<std::vector<Proposal>> proposeOrbit(const SharedRepairMesh& mesh,const RoundMesh& round,
                                                     EdgeKey edge,bool short_only,double length_limit,
                                                     CandidateScratch& scratch) const {
        if constexpr(Faces)if(!faceInterior(round,edge))return {};
        auto representative=propose<false,Local>(mesh,round,edge,short_only,scratch);
        if(!representative)return {};
        if constexpr(Faces)if(representative->error>face_tolerance_)return {};
        const auto displacement=representative->point-mesh.positions[representative->keep];
        std::vector<Proposal> group;
        group.push_back(std::move(*representative));
        auto& touched=scratch.orbit_touched;
        const auto& representative_touched=group.front().touched;
        touched.assign(representative_touched.begin(),representative_touched.end());
        const auto& eligible=Faces||short_only?round.edges:round.junction_edges;
        for(size_t i=0;i<operations_.size();++i) {
            const auto& op=operations_[i];
            const auto keep=op.images[group.front().keep];
            const auto drop=image(op,{group.front().drop,group.front().shift});
            const auto mapped=key(keep,drop);
            const auto point=mesh.positions[keep.vertex]+rotations_[i]*displacement;
            const auto duplicate=std::find_if(group.begin(),group.end(),[&](const auto& proposal) {
                return proposal.edge==mapped;
            });
            if(duplicate!=group.end()) {
                // A stabilizer must preserve the survivor and its proposed position.
                if(duplicate->keep!=keep.vertex||(duplicate->point-point).rSq()>1e-20)return {};
                continue;
            }
            if constexpr(Local) {
                const auto& neighbors=round.junctions[mapped.a];
                if(std::find(neighbors.begin(),neighbors.end(),PeriodicVertexRef{mapped.b,mapped.shift})==neighbors.end())
                    return {};
            } else if(!std::binary_search(eligible.begin(),eligible.end(),mapped))return {};
            if constexpr(Faces)if(!faceInterior(round,mapped))return {};
            const double length2=edgeLengthSquared(mesh,mapped);
            if(short_only?length2>=length_limit:length2>length_limit)return {};
            const ImagePlacement placement{keep.vertex,point};
            auto copy=propose<true,Local>(mesh,round,mapped,short_only,scratch,&placement);
            if(!copy||std::any_of(copy->touched.begin(),copy->touched.end(),[&](auto v) {
                return std::binary_search(touched.begin(),touched.end(),v);
            }))return {};
            touched.insert(touched.end(),copy->touched.begin(),copy->touched.end());
            sortUnique(touched);
            group.push_back(std::move(*copy));
        }
        return group;
    }

private:
    static bool faceInterior(const RoundMesh& round,EdgeKey edge) {
        const auto& a=round.owners[edge.a];
        const auto& b=round.owners[edge.b];
        return a.size()==2&&b.size()==2&&std::equal(a.begin(),a.end(),b.begin(),[&](BasinImage x,BasinImage y) {
            return x.atom==y.atom&&x.shift==add(y.shift,edge.shift);
        });
    }

    std::span<const JunctionQemSymmetryOperation> operations_;
    std::vector<geometry::Matrix<double>> rotations_;
    double face_tolerance_;
};

} // namespace junction_qem_detail

// Supply the operations of the symmetry group of the coordinates, triangles
// and basin memberships. The identity can be omitted. Vertex numbering is
// stable until the final compaction.
inline JunctionQemReport simplifySymmetricSharedJunctions(SharedRepairMesh& mesh,const JunctionQemOptions& options,
    std::span<const JunctionQemSymmetryOperation> operations,voronoi::WorkerPool* pool=nullptr,
    std::vector<PeriodicVertexRef>* mapping=nullptr) {
    return junction_qem_detail::simplify(mesh,options,pool,mapping,junction_qem_detail::JunctionOrbits<>(mesh,operations));
}

inline JunctionQemReport simplifySymmetricSharedFaces(SharedRepairMesh& mesh,double spacing,double tolerance,
    std::span<const JunctionQemSymmetryOperation> operations,voronoi::WorkerPool* pool=nullptr) {
    if(!std::isfinite(tolerance)||tolerance<0.)
        throw std::invalid_argument("QTAIM: invalid symmetric face QEM tolerance");
    return junction_qem_detail::simplify<true>(mesh,{spacing},pool,nullptr,
        junction_qem_detail::JunctionOrbits<true>(mesh,operations,tolerance));
}

} // namespace cpplib::qtaim
