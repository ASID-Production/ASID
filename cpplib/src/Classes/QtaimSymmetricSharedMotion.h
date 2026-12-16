// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "QtaimSymmetricSharedMesh.h"

namespace cpplib::qtaim {
namespace symmetric_shared_detail {

class SharedMotionOrbits {
public:
    SharedMotionOrbits(const SharedRepairMesh& mesh,std::span<const JunctionQemSymmetryOperation> images,
        std::span<const geometry::Symm<double>> operations) {
        const auto inverse=mesh.cell.cartToFrac();
        const auto lattice=mesh.cell.fracToCart();
        const auto identity=std::find_if(operations.begin(),operations.end(),[](const auto& op){return op.is_Eq();});
        for(const auto& op:images)rotations_.push_back(lattice*op.fractional_rotation*inverse);
        std::vector<uint8_t> assigned(mesh.positions.size());
        for(size_t i=0;i<mesh.positions.size();++i) {
            if(assigned[i])continue;
            auto& orbit=orbits_.emplace_back();
            orbit.representative=static_cast<SurfaceIndex>(i);
            assigned[i]=1;
            for(size_t op=0;op<images.size();++op) {
                const auto ref=images[op].images[i];
                if(ref.vertex==i) {
                    if(operations.begin()+op!=identity)orbit.stabilizers.push_back(op);
                    continue;
                }
                if(assigned[ref.vertex]) {
                    if(std::none_of(orbit.copies.begin(),orbit.copies.end(),
                        [&](const auto& copy){return copy.vertex==ref.vertex;}))
                        throw std::invalid_argument("QTAIM: overlapping shared motion orbits");
                    continue;
                }
                assigned[ref.vertex]=1;
                // Keep the triangle's periodic frame fixed across publications.
                const auto origin=lattice*(operations[op].point-fractionalShift(ref.shift));
                orbit.copies.push_back({ref.vertex,op,origin});
            }
        }
    }

    size_t size() const {return orbits_.size();}
    SurfaceIndex representative(size_t orbit) const {return orbits_[orbit].representative;}
    size_t multiplicity(size_t orbit) const {return 1+orbits_[orbit].copies.size();}

    void place(size_t index,const VertexGeometry& geometry,std::span<SurfacePoint> next) const {
        const auto& orbit=orbits_[index];
        auto& target=next[orbit.representative];
        if(!orbit.stabilizers.empty()) {
            const auto base=geometry.position(orbit.representative);
            const auto displacement=target-base;
            auto projected=displacement;
            for(const auto op:orbit.stabilizers)projected+=rotations_[op]*displacement;
            target=base+projected/double(orbit.stabilizers.size()+1);
        }
        for(const auto& copy:orbit.copies)next[copy.vertex]=rotations_[copy.operation]*target+copy.origin;
    }

private:
    struct Copy {
        SurfaceIndex vertex;
        size_t operation;
        SurfacePoint origin;
    };
    struct VertexOrbit {
        SurfaceIndex representative;
        std::vector<Copy> copies;
        std::vector<size_t> stabilizers;
    };
    std::vector<geometry::Matrix<double>> rotations_;
    std::vector<VertexOrbit> orbits_;
};

} // namespace symmetric_shared_detail

// The mesh has already been simplified and refined by prepareSymmetricSharedMesh.
// Run the four motion substeps, leaving the topology available for later repair.
template<class Field>
SharedStageStep advanceSymmetricSharedBasinsOneStep(SharedRepairMesh& mesh,std::span<const BasinCenter> centers,
    std::span<const geometry::Symm<double>> operations,const Field& field,double spacing,
    voronoi::WorkerPool* pool=nullptr,const SharedStageSubstepObserver& observe_substep={}) {
    using namespace symmetric_shared_detail;
    SharedMeshSymmetry symmetry(mesh.cell,centers,operations);
    const auto images=symmetry.describe(mesh,pool);
    symmetry.validateTriangles(mesh,images);
    const SharedMotionOrbits motion(mesh,images,operations);
    return shared_stage_detail::advanceSharedBasins(mesh,centers,field,{spacing,1,true},pool,
        static_cast<const Field*>(nullptr),{},{},motion,observe_substep).steps.front();
}

} // namespace cpplib::qtaim
