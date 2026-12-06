// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "QtaimIndependentBasins.h"

namespace cpplib::qtaim {

// For general positions every representative has the same multiplicity.
// The global alpha compensation is then unchanged by using representatives.
struct CrystalSymmetryOrbits {
    struct Image {
        size_t representative=0;
        geometry::Matrix<double> rotation;
    };
    std::vector<uint8_t> selected;
    std::vector<Image> images;
    std::vector<geometry::Symm<double>> operations;
    size_t multiplicity=0;
    std::vector<std::vector<size_t>> stabilizers;
    std::vector<size_t> orbit_sizes;

    bool hasSpecialPositions() const {
        return std::any_of(stabilizers.begin(),stabilizers.end(),[](const auto& group){return group.size()>1;});
    }
};

inline CrystalSymmetryOrbits makeCrystalSymmetryOrbits(
    const geometry::Cell<double>& cell,const std::vector<SurfacePoint>& fractional,
    std::span<const uint32_t> profiles,std::span<const geometry::Symm<double>> operations) {
    constexpr double tolerance=1e-8;
    if(fractional.empty()||fractional.size()!=profiles.size()||operations.empty())
        throw std::invalid_argument("QTAIM: invalid crystal symmetry inputs");
    const auto& cartesian=cell.fracToCart();
    const auto& inverse=cell.cartToFrac();
    const auto close_fractional=[](SurfacePoint delta) {
        for(size_t j=0;j<3;++j)delta[j]-=std::round(delta[j]);
        return delta.rSq()<tolerance*tolerance;
    };
    const auto same_rotation=[](const auto& a,const auto& b) {
        for(size_t j=0;j<9;++j)if(!(std::abs(a[j]-b[j])<tolerance))return false;
        return true;
    };
    std::vector<geometry::Matrix<double>> rotations;
    for(const auto& op:operations) {
        if(!integration_detail::finite(op.point))throw std::invalid_argument("QTAIM: invalid symmetry translation");
        const auto rotation=cartesian*op.mat*inverse;
        for(size_t j=0;j<9;++j)
            if(!(std::abs(op.mat[j]-std::round(op.mat[j]))<tolerance))
                throw std::invalid_argument("QTAIM: noninteger fractional symmetry rotation");
        for(size_t i=0;i<3;++i)for(size_t j=0;j<3;++j) {
            double dot=0;
            for(size_t k=0;k<3;++k)dot+=rotation.El(k,i)*rotation.El(k,j);
            if(!(std::abs(dot-double(i==j))<tolerance))
                throw std::invalid_argument("QTAIM: symmetry operation changes the cell metric");
        }
        rotations.push_back(rotation);
    }
    if(std::none_of(operations.begin(),operations.end(),[](const auto& op){return op.is_Eq();}))
        throw std::invalid_argument("QTAIM: symmetry identity is missing");
    for (size_t i = 0; i < operations.size(); ++i)
        for (size_t j = 0; j < i; ++j)
            if (same_rotation(operations[i].mat, operations[j].mat) &&
                close_fractional(operations[i].point - operations[j].point))
                throw std::invalid_argument("QTAIM: duplicate periodic symmetry operation");
    for(const auto& a:operations)for(const auto& b:operations) {
        const auto rotation=a.mat*b.mat;
        const auto translation=a.GenSymm(b.point);
        if(std::none_of(operations.begin(),operations.end(),[&](const auto& candidate){
            return same_rotation(rotation,candidate.mat)&&close_fractional(translation-candidate.point);
        }))throw std::invalid_argument("QTAIM: symmetry operations are not closed");
    }
    CrystalSymmetryOrbits result;
    result.multiplicity=operations.size();
    result.operations.assign(operations.begin(),operations.end());
    result.selected.resize(fractional.size());
    result.images.resize(fractional.size());
    result.stabilizers.resize(fractional.size());
    result.orbit_sizes.resize(fractional.size());
    std::vector<uint8_t> assigned(fractional.size());
    for(size_t representative=0;representative<fractional.size();++representative) {
        if(assigned[representative])continue;
        result.selected[representative]=1;
        for(size_t operation=0;operation<operations.size();++operation) {
            const auto mapped=operations[operation].GenSymm(fractional[representative]);
            size_t match=fractional.size();
            for(size_t i=0;i<fractional.size();++i)if(profiles[i]==profiles[representative]&&
                close_fractional(mapped-fractional[i])) {
                if(match!=fractional.size())throw std::invalid_argument("QTAIM: ambiguous symmetry image");
                match=i;
            }
            if(match==fractional.size())throw std::invalid_argument("QTAIM: symmetry does not preserve atom positions or profiles");
            if(match==representative)result.stabilizers[representative].push_back(operation);
            if(assigned[match]) {
                if(result.images[match].representative!=representative)
                    throw std::invalid_argument("QTAIM: overlapping atomic symmetry orbits");
                if(operations[operation].is_Eq())result.images[match].rotation=rotations[operation];
                continue;
            }
            assigned[match]=1;
            ++result.orbit_sizes[representative];
            result.images[match]={representative,rotations[operation]};
        }
    }
    return result;
}

inline IndependentBasins initializeSymmetricIndependentBasins(
    const std::vector<SurfacePoint>& fractional,const geometry::Cell<double>& cell,
    const std::vector<StableAtomId>& ids,std::span<const BasinCenter> centers,
    const CrystalSymmetryOrbits& orbits,const SamplingConfig& sampling={},uint64_t frame=0,
    voronoi::WorkerPool* pool=nullptr,const IndependentInitializationOptions& options={}) {
    if(fractional.size()!=orbits.selected.size()||fractional.size()!=ids.size()||
       !std::isfinite(options.cutoff)||options.cutoff<=0)
        throw std::invalid_argument("QTAIM: inconsistent symmetry representatives");
    auto sites=fractional;
    for(auto& site:sites)for(size_t j=0;j<3;++j)site[j]-=std::floor(site[j]);
    voronoi::VoronoiPipeline pipeline;
    pipeline.pool=pool;
    if(options.pair_density) {
        auto policy=*options.pair_density;
        pipeline.buildWithPlanePolicy(sites,cell,options.cutoff,policy,&orbits.selected);
    } else {
        pipeline.build(sites,cell,options.cutoff,true,&orbits.selected);
    }
    return independent_detail::initializeCellShells<true>(pipeline.context,cell,ids,centers,sampling,frame,pool,
                                                           options,nullptr,orbits.selected);
}

// Materialize full shells only at an output boundary. Reflections reverse winding.
inline IndependentBasins expandSymmetricIndependentBasins(const IndependentBasins& representatives,
    std::span<const BasinCenter> centers,const CrystalSymmetryOrbits& orbits) {
    if(centers.size()!=orbits.images.size()||centers.size()!=orbits.selected.size())
        throw std::invalid_argument("QTAIM: inconsistent symmetry images");
    const auto& original=representatives.topology();
    auto topology=std::make_shared<IndependentTopology>();
    topology->source_generation=original.source_generation;
    topology->frame=original.frame;
    topology->generation=original.generation;
    std::vector<SurfacePoint> positions;
    for(size_t i=0;i<centers.size();++i) {
        const auto& image=orbits.images[i];
        if(image.representative>=centers.size())
            throw std::invalid_argument("QTAIM: symmetry representative index is out of range");
        const auto atom=centers[image.representative].atom;
        const auto source=std::find_if(original.shells.begin(),original.shells.end(),
            [atom](const IndependentShell& shell){return shell.atom==atom;});
        if(source==original.shells.end())
            throw std::invalid_argument("QTAIM: missing representative shell");
        const auto first=positions.size();
        const auto first_triangle=topology->triangles.size();
        const auto owner=independent_detail::index(topology->shells.size());
        for(size_t v=source->first_vertex;v<source->end_vertex;++v) {
            positions.push_back(centers[i].position+image.rotation*(representatives.positions()[v]-source->nucleus));
            topology->target_spacing.push_back(original.target_spacing[v]);
            topology->owners.push_back(owner);
            topology->origins.push_back({independent_detail::index(positions.size()-1),{}});
        }
        const bool reversed=image.rotation.Det()<0;
        for(size_t j=source->first_triangle;j<source->end_triangle;++j) {
            auto vertices=original.triangles[j].vertices;
            for(auto& vertex:vertices)vertex=independent_detail::index(first+vertex-source->first_vertex);
            if(reversed)std::swap(vertices[1],vertices[2]);
            topology->triangles.push_back({vertices,invalid_surface_index});
        }
        topology->shells.push_back({centers[i].atom,centers[i].position,first,positions.size(),first_triangle,
                                   topology->triangles.size()});
    }
    independent_detail::adjacency(*topology);
    return IndependentBasins(std::move(topology),std::move(positions));
}

} // namespace cpplib::qtaim
