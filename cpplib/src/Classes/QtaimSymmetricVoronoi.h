// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "QtaimSymmetry.h"

namespace cpplib::qtaim {

struct SymmetricVoronoiSeeds {
    std::vector<SurfacePoint> fractional;
    std::vector<uint8_t> selected;
    std::vector<size_t> owners;
    std::vector<LatticeShift> wraps;
    std::vector<size_t> compose;
    std::vector<geometry::Symm<double>> operations;
    size_t identity=0,anchors=0;
};

inline SymmetricVoronoiSeeds makeSymmetricVoronoiSeeds(const IndependentBasins& representatives,
    const geometry::Cell<double>& cell,std::span<const BasinCenter> centers,
    const CrystalSymmetryOrbits& orbits,double inset=.5,double floor_radius=.1) {
    if(centers.size()!=orbits.images.size()||orbits.operations.empty()||
       !std::isfinite(inset)||inset<0||!std::isfinite(floor_radius)||!(floor_radius>0))
        throw std::invalid_argument("QTAIM: invalid symmetric Voronoi seed options");
    if(orbits.hasSpecialPositions())
        throw std::invalid_argument("QTAIM: representative Voronoi seeds require general atomic positions");
    SymmetricVoronoiSeeds seeds;
    seeds.operations=orbits.operations;
    const size_t order=seeds.operations.size();
    seeds.compose.resize(order*order);
    for(size_t a=0;a<order;++a)for(size_t b=0;b<order;++b) {
        const auto rotation=seeds.operations[a].mat*seeds.operations[b].mat;
        const auto translation=seeds.operations[a].GenSymm(seeds.operations[b].point);
        const auto found=std::find_if(seeds.operations.begin(),seeds.operations.end(),[&](const auto& op){
            for(size_t j=0;j<9;++j)if(std::abs(op.mat[j]-rotation[j])>1e-8)return false;
            auto delta=op.point-translation;
            for(size_t j=0;j<3;++j)delta[j]-=std::round(delta[j]);
            return delta.rSq()<1e-16;
        });
        if(found==seeds.operations.end())throw std::invalid_argument("QTAIM: invalid symmetry composition for seeds");
        seeds.compose[a*order+b]=found-seeds.operations.begin();
        if(seeds.operations[a].is_Eq())seeds.identity=a;
    }

    const auto& inverse=cell.cartToFrac();
    for(const auto& shell:representatives.topology().shells) {
        const auto center=std::find_if(centers.begin(),centers.end(),[&](const auto& c){return c.atom==shell.atom;});
        if(center==centers.end())throw std::invalid_argument("QTAIM: missing seed owner");
        const size_t representative=center-centers.begin();
        std::vector<size_t> images(order,centers.size());
        for(size_t i=0;i<centers.size();++i) if(orbits.images[i].representative==representative) {
            const auto mapped=inverse*centers[i].position;
            for(size_t op=0;op<order;++op) {
                auto delta=seeds.operations[op].GenSymm(inverse*center->position)-mapped;
                for(size_t d=0;d<3;++d)delta[d]-=std::round(delta[d]);
                if(delta.rSq()<1e-16)images[op]=i;
            }
        }
        if(std::find(images.begin(),images.end(),centers.size())!=images.end())
            throw std::invalid_argument("QTAIM: incomplete basin orbit for seeds");
        const auto append=[&](const SurfacePoint& radial) {
            if(seeds.fractional.size()+order>=voronoi::INVALID_ATOM_ID)
                throw std::length_error("QTAIM: too many symmetric seeds");
            for(size_t op=0;op<order;++op) {
                const size_t i=images[op];
                auto f=inverse*(centers[i].position+orbits.images[i].rotation*radial);
                LatticeShift wrap{};
                for(size_t d=0;d<3;++d) {
                    wrap[d]=static_cast<int32_t>(std::floor(f[d]));
                    f[d]-=wrap[d];
                }
                seeds.fractional.push_back(f);
                seeds.selected.push_back(op==seeds.identity);
                seeds.owners.push_back(i);
                seeds.wraps.push_back(wrap);
            }
        };
        for(size_t i=shell.first_vertex;i<shell.end_vertex;++i) {
            const auto radial=representatives.positions()[i]-shell.nucleus;
            const double length=radial.r();
            if(!(length>0)||!std::isfinite(length))throw std::invalid_argument("QTAIM: seed has no radial direction");
            const double guard=8*std::numeric_limits<double>::epsilon()*std::max(1.,shell.nucleus.r());
            append(radial*(std::max(length-inset,floor_radius+guard)/length));
        }
        append({});
        seeds.anchors+=order;
    }
    return seeds;
}

inline void buildSymmetricVoronoiCells(voronoi::VoronoiPipeline& pipeline,
    const geometry::Cell<double>& cell,const SymmetricVoronoiSeeds& seeds,double cutoff) {
    pipeline.buildPeriodicWithCutCycles(seeds.fractional,cell,cutoff,&seeds.selected);
}

// Generate one cell image on demand. Lattice shifts and neighbor labels go
// through the same operation as the geometry, including the wrap of its seed.
template<class MapNeighbor>
inline voronoi::VoronoiCell transformVoronoiCell(const voronoi::VoronoiCell& original,
    const geometry::Cell<double>& cell,std::span<const SurfacePoint> fractional,
    size_t representative,size_t image,const geometry::Symm<double>& op,const MapNeighbor& map_neighbor) {
    const auto& lattice=cell.fracToCart();
    const auto rotation=lattice*op.mat*cell.cartToFrac();
    const auto center=lattice*fractional[image];
    const auto home_wrap=op.GenSymm(fractional[representative])-fractional[image];
    voronoi::VoronoiCell result=original;
    result.meta.center=center;
    for(size_t v=0;v<result.topo.vert.size();++v) {
        auto& vertex=result.topo.vert.data()[v];
        vertex.pos=center+rotation*(vertex.pos-original.meta.center);
    }
    for(size_t f=0;f<result.topo.face.size();++f) {
        auto& face=result.topo.face.data()[f];
        if(face._pad&1)continue;
        const size_t neighbor=face.other_cell;
        const size_t mapped=map_neighbor(neighbor);
        const auto offset=face.other_shift.get_shift();
        const auto mapped_shift=op.GenSymm(fractional[neighbor]+
            SurfacePoint{double(offset[0]),double(offset[1]),double(offset[2])})-fractional[mapped]-home_wrap;
        geometry::ShiftCode::ShiftPoint shift;
        for(size_t j=0;j<3;++j) {
            const double x=std::round(mapped_shift[j]);
            // Both the home and neighboring placements passed the 1e-8 check
            // independently, so their relative error can be twice as large.
            if(std::abs(mapped_shift[j]-x)>2e-8||std::abs(x)>1)
                throw std::runtime_error("QTAIM: symmetric neighbor shift is outside the Voronoi encoding");
            shift[j]=int8_t(x);
        }
        face.other_cell=static_cast<voronoi::AtomId>(mapped);
        face.other_shift=shift;
    }
    if(rotation.Det()<0) {
        for(size_t i=0;i<original.topo.face.size();++i) {
            const auto first=original.topo.face.data()[i].first_edge_id;
            auto edge=first;
            do {
                const auto next=original.topo.edge.get_by_id(edge).next_edge_id;
                auto& reversed=result.topo.edge.get_by_id(next);
                reversed.next_edge_id=edge;
                const auto origin=original.topo.edge.get_by_id(next).origin_vertex_id;
                result.topo.edge.get_by_id(edge).origin_vertex_id=origin;
                result.topo.vert.get_by_id(origin).edge_hint=edge;
                edge=next;
            }while(edge!=first);
        }
    }
    return result;
}

inline voronoi::VoronoiCell symmetricVoronoiCellImage(const voronoi::VoronoiContext& context,
    const geometry::Cell<double>& cell,const SymmetricVoronoiSeeds& seeds,size_t image) {
    const size_t order=seeds.operations.size(),operation=image%order;
    const size_t representative=image-operation+seeds.identity;
    const auto& original=context.cells.at(representative);
    if(!original.active)throw std::logic_error("QTAIM: missing representative Voronoi cell");
    if(operation==seeds.identity)return original;
    return transformVoronoiCell(original,cell,seeds.fractional,representative,image,seeds.operations[operation],
        [&](size_t neighbor){return neighbor-neighbor%order+seeds.compose[operation*order+neighbor%order];});
}

inline bool symmetricVoronoiInterbasinFace(const SymmetricVoronoiSeeds& seeds,size_t cell,
    const voronoi::Polygon& face) {
    if(face._pad&1)return false;
    const size_t other=face.other_cell;
    const auto shift=face.other_shift.get_shift();
    return seeds.owners[cell]!=seeds.owners[other]||
        LatticeShift{shift[0],shift[1],shift[2]}!=subtractShift(seeds.wraps[other],seeds.wraps[cell]);
}

template<class Visit>
void forEachSymmetricVoronoiInterface(const voronoi::VoronoiContext& context,
    const geometry::Cell<double>& cell,const SymmetricVoronoiSeeds& seeds,Visit visit) {
    for(size_t i=0;i<seeds.fractional.size();++i) {
        const auto image=symmetricVoronoiCellImage(context,cell,seeds,i);
        for(size_t f=0;f<image.topo.face.size();++f) {
            const auto& face=image.topo.face.data()[f];
            if(!symmetricVoronoiInterbasinFace(seeds,i,face))continue;
            const size_t j=face.other_cell;
            const auto code=face.other_shift.get_code();
            if(i>j||(i==j&&code<=geometry::ShiftCode::inverse(code)))continue;
            const auto shift=face.other_shift.get_shift();
            const auto relative=subtractShift({shift[0],shift[1],shift[2]},subtractShift(seeds.wraps[j],seeds.wraps[i]));
            visit(seeds.owners[i],seeds.owners[j],relative,seeds.wraps[i],image.topo,face);
        }
    }
}

} // namespace cpplib::qtaim
