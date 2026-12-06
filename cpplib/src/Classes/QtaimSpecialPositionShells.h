// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "QtaimSymmetry.h"
#include "QtaimRepartition.h"

namespace cpplib::qtaim {

// Triangulate each orbit of center?midpoint?corner sectors once. A common
// subdivision count within the shell makes the sector and facet seams conform.
inline IndependentBasins initializeSpecialPositionShells(
    const std::vector<SurfacePoint>& fractional,const geometry::Cell<double>& cell,
    const std::vector<StableAtomId>& ids,std::span<const BasinCenter> centers,
    const CrystalSymmetryOrbits& orbits,const SamplingConfig& sampling,
    voronoi::WorkerPool* pool,const IndependentInitializationOptions& options) {
    const auto h=std::min(sampling.hm,sampling.he);
    if(!(h>0.)||!std::isfinite(h)||ids.size()!=fractional.size()||centers.size()!=ids.size()||
       orbits.selected.size()!=ids.size()||orbits.stabilizers.size()!=ids.size())
        throw std::invalid_argument("QTAIM: invalid symmetric shell inputs");
    voronoi::VoronoiPipeline pipeline;
    pipeline.pool=pool;
    if(options.pair_density) {
        auto policy=*options.pair_density;
        pipeline.buildWithPlanePolicy(fractional,cell,options.cutoff,policy,&orbits.selected);
    } else pipeline.build(fractional,cell,options.cutoff,true,&orbits.selected);
    auto top=std::make_shared<IndependentTopology>();
    std::vector<SurfacePoint> points;
    const auto& ops=orbits.operations;
    using relaxation_detail::cross;
    using relaxation_detail::dot;
    std::vector<size_t> selected;
    for (size_t atom = 0; atom < ids.size(); ++atom)
        if (orbits.selected[atom]) selected.push_back(atom);
    std::sort(selected.begin(), selected.end(), [&](auto a, auto b) { return ids[a] < ids[b]; });
    for(size_t atom : selected) {
        const auto nucleus=centers[atom].position;
        const auto& raw=pipeline.context.cells[atom];
        if(!raw.active||raw.topo.face.size()<4)
            throw std::invalid_argument("QTAIM: incomplete symmetric Voronoi shell");
        using Sector=std::array<SurfacePoint,3>;
        std::vector<Sector> sectors;
        double longest=0.;
        for(size_t f=0;f<raw.topo.face.size();++f) {
            const auto& polygon = raw.topo.face.data()[f];
            if (polygon._pad & 1)
                throw std::invalid_argument("QTAIM: unclipped seed face in symmetric shell");
            const auto face=repartition_detail::faceVertices(raw,polygon);
            SurfacePoint center{};
            for(const auto& p:face)center+=p/double(face.size());
            for(size_t k=0;k<face.size();++k) {
                const auto mid=(face[k]+face[(k+1)%face.size()])*.5;
                for(const auto p:{face[k],face[(k+1)%face.size()]}) {
                    sectors.push_back({center,mid,p});
                    longest=std::max({longest,(center-mid).r(),(center-p).r(),(mid-p).r()});
                }
            }
        }
        const auto divisions=std::ceil(longest/h);
        if(!(divisions>=1.)||divisions*divisions>double(sampling.max_vertices))
            throw std::length_error("QTAIM: symmetric shell sector exceeds the vertex budget");
        const auto n=static_cast<size_t>(divisions);
        const auto first=points.size(),first_triangle=top->triangles.size();
        std::vector<uint8_t> visited(sectors.size());
        for(size_t representative=0;representative<sectors.size();++representative) {
            if(visited[representative])continue;
            const auto& source=sectors[representative];
            std::vector<std::vector<SurfacePoint>> grid(n+1);
            for(size_t i=0;i<=n;++i)for(size_t j=0;i+j<=n;++j)
                grid[i].push_back(source[0]+(source[1]-source[0])*(double(i)/n)+(source[2]-source[0])*(double(j)/n));
            for(size_t op:orbits.stabilizers[atom]) {
                const auto rotation=cell.fracToCart()*ops[op].mat*cell.cartToFrac();
                const auto transform=[&](const SurfacePoint& p){return nucleus+rotation*(p-nucleus);};
                Sector target{transform(source[0]),transform(source[1]),transform(source[2])};
                const auto match=std::find_if(sectors.begin(),sectors.end(),[&](const auto& candidate) {
                    for(size_t k=0;k<3;++k)if((target[k]-candidate[k]).rSq()>1e-14)return false;
                    return true;
                });
                if(match==sectors.end())throw std::runtime_error("missing image of raw facet sector");
                if(visited[match-sectors.begin()])continue;
                visited[match-sectors.begin()]=1;
                const auto add=[&](const SurfacePoint& p) {
                    const auto existing=std::find_if(points.begin()+first,points.end(),[&](const auto& q){
                        return (p-q).rSq()<1e-20;
                    });
                    if(existing!=points.end())return SurfaceIndex(existing-points.begin());
                    if(points.size()>=sampling.max_vertices)
                        throw std::length_error("QTAIM: symmetric shell exceeds the vertex budget");
                    points.push_back(p);
                    return independent_detail::index(points.size()-1);
                };
                std::vector<std::vector<SurfaceIndex>> vertices(n+1);
                for(size_t i=0;i<=n;++i)for(const auto& p:grid[i])vertices[i].push_back(add(transform(p)));
                const auto triangle=[&](SurfaceIndex a,SurfaceIndex b,SurfaceIndex c) {
                    if(dot(cross(points[b]-points[a],points[c]-points[a]),points[a]-nucleus)<0.)std::swap(b,c);
                    top->triangles.push_back({{a,b,c},invalid_surface_index});
                };
                for(size_t i=0;i<n;++i)for(size_t j=0;i+j<n;++j) {
                    triangle(vertices[i][j],vertices[i+1][j],vertices[i][j+1]);
                    if(i+j+1<n)triangle(vertices[i+1][j],vertices[i+1][j+1],vertices[i][j+1]);
                }
            }
        }
        for(size_t v=first;v<points.size();++v) {
            top->origins.push_back({independent_detail::index(v),{}});
            top->owners.push_back(independent_detail::index(top->shells.size()));
            top->target_spacing.push_back(h);
        }
        top->shells.push_back({ids[atom],nucleus,first,points.size(),first_triangle,top->triangles.size()});
    }
    independent_detail::adjacency(*top);
    IndependentBasins result(top,std::move(points));
    for(const auto& shell:top->shells) {
        const auto boundary=makeBasinBoundary(result,shell.atom);
        if(boundary.locateFromExterior(shell.nucleus)!=BasinPointLocation::Inside)
            throw std::invalid_argument("QTAIM: nucleus outside symmetric initial shell");
    }
    return result;
}

} // namespace cpplib::qtaim
