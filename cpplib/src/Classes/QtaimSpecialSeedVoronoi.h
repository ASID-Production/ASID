// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "QtaimSymmetricSharedMesh.h"
#include "QtaimSymmetricVoronoi.h"

namespace cpplib::qtaim::crystal_pipeline_detail {

inline repartition_detail::Tessellation cutSpecialSeedOrbits(const IndependentBasins& state,
    const geometry::Cell<double>& cell,std::span<const BasinCenter> centers,
    std::span<const geometry::Symm<double>> operations,double inset,voronoi::WorkerPool* pool) {
    using namespace repartition_detail;
    using symmetric_shared_detail::PeriodicPositions;
    Seeds seeds;
    std::vector<StableAtomId> atoms;
    std::vector<SurfacePoint> nuclei;
    const auto& topology=state.topology();
    for(size_t i=0;i<state.positions().size();++i) {
        const auto owner=topology.owners[i];
        const auto point=insetSeed(topology.shells[owner].nucleus,state.positions()[i],inset);
        seeds.append(cell.cartToFrac()*point,owner);
    }
    for(const auto& center:centers) {
        atoms.push_back(center.atom);
        nuclei.push_back(center.position);
        seeds.append(cell.cartToFrac()*center.position,nuclei.size()-1);
    }
    if(seeds.fractions.size()>=voronoi::INVALID_ATOM_ID)
        throw std::length_error("QTAIM: too many symmetric Voronoi seeds");
    const PeriodicPositions center_index(cell,nuclei,1e-7);
    std::vector<SurfacePoint> positions;
    for(const auto& f:seeds.fractions)positions.push_back(cell.fracToCart()*f);
    const PeriodicPositions seed_index(cell,positions,1e-7);
    const auto count=positions.size();
    std::vector<std::vector<SurfaceIndex>> images(operations.size());
    relaxation_detail::parallel(pool,operations.size(),[&](size_t op,auto&) {
        auto& table=images[op];
        table.reserve(count);
        std::vector<SurfaceIndex> owners;
        for(size_t i=0;i<nuclei.size();++i)
            owners.push_back(center_index.image(operations[op],SurfaceIndex(i),[](auto,auto){return true;}).vertex);
        for(size_t i=0;i<count;++i) {
            try {
                const auto mapped=seed_index.image(operations[op],SurfaceIndex(i),[&](auto candidate,auto) {
                    return seeds.owners[candidate]==owners[seeds.owners[i]];
                });
                table.push_back(mapped.vertex);
            } catch (const symmetric_shared_detail::AmbiguousPeriodicImage&) {
                throw CoincidentSeedImages();
            }
        }
    },"qtaim.symmetric.seed-orbits");
    std::vector<SurfaceIndex> representative(count,invalid_surface_index);
    std::vector<size_t> transform(count);
    std::vector<uint8_t> selected(count);
    for(size_t i=0;i<count;++i)if(representative[i]==invalid_surface_index) {
        selected[i]=1;
        representative[i]=static_cast<SurfaceIndex>(i);
        for(size_t op=0;op<operations.size();++op) {
            const auto j=images[op][i];
            if(representative[j]==representative[i])continue;
            if(representative[j]!=invalid_surface_index)
                throw std::invalid_argument("QTAIM: overlapping symmetric seed orbits");
            representative[j]=representative[i];
            transform[j]=op;
        }
    }
    voronoi::VoronoiPipeline pipeline;
    pipeline.pool=pool;
    for(double cutoff:{1.5,2.5,3.5,4.5}) {
        pipeline.buildPeriodicWithCutCycles(seeds.fractions,cell,cutoff,&selected);
        bool valid=true;
        double radius2=0.;
        for(size_t i=0;i<count;++i)if(selected[i]) {
            const auto& c=pipeline.context.cells[i];
            valid&=c.active&&c.topo.face.size()>0;
            for(size_t f=0;f<c.topo.face.size();++f)valid&=!(c.topo.face.data()[f]._pad&1);
            for(size_t v=0;v<c.topo.vert.size();++v)
                radius2=std::max(radius2,(c.topo.vert.data()[v].pos-c.meta.center).rSq());
        }
        if(!valid||4.*radius2>=cutoff*cutoff)continue;
        std::vector<voronoi::VoronoiCell> cells;
        cells.reserve(count);
        for(size_t i=0;i<count;++i) {
            const auto& source=pipeline.context.cells[representative[i]];
            if(selected[i])cells.push_back(source);
            else {
                const auto op=transform[i];
                cells.push_back(transformVoronoiCell(source,cell,seeds.fractions,representative[i],i,operations[op],
                    [&](size_t neighbor){return images[op][neighbor];}));
            }
        }
        auto raw=partitionPolygons(cells,std::move(seeds),atoms,cell,cutoff);
        raw.center_fans=true;
        return raw;
    }
    throw std::runtime_error("QTAIM: special seed Voronoi cannot certify the neighbor range");
}

} // namespace cpplib::qtaim::crystal_pipeline_detail
