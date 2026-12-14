// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "QtaimIntegration.h"
#include "QtaimIndependentBasins.h"

namespace cpplib::qtaim {
inline BasinBoundary makeBasinBoundary(const IndependentBasins& state,StableAtomId atom) {
    const auto& top=state.topology();const auto found=std::find_if(top.shells.begin(),top.shells.end(),[&](const auto& shell){return shell.atom==atom;});
    if(found==top.shells.end())throw std::invalid_argument("QTAIM: unknown integration basin");
    std::vector<BasinBoundary::Triangle> triangles;for(size_t i=found->first_triangle;i<found->end_triangle;++i){auto t=top.triangles[i].vertices;for(auto& v:t)v-=SurfaceIndex(found->first_vertex);triangles.push_back(t);}
    const auto positions=std::span<const SurfacePoint>(state.positions()).subspan(found->first_vertex,found->end_vertex-found->first_vertex);
    return BasinBoundary(found->nucleus,positions,triangles,atom,top.generation);
}
inline BasinBoundary makeBasinBoundary(const SurfaceState& state,BasinCenter center,bool ignore_zero_area=false) {
    if(state.iterationOpen())throw std::logic_error("QTAIM: integration requires a published surface");const auto& top=*state.topology();
    const auto found=std::find_if(top.basins.begin(),top.basins.end(),[&](const auto& basin){return basin.atom==center.atom;});
    if(found==top.basins.end())throw std::invalid_argument("QTAIM: unknown integration basin");
    std::vector<PeriodicVertexRef> refs;std::vector<std::array<PeriodicVertexRef,3>> placed;
    for(auto use:found->surfaces)for(auto tid:top.surfaces[use.surface].triangles){auto v=top.triangles[tid].vertices;
        for(auto& r:v){r.shift=mesh_detail::add(r.shift,use.shift);refs.push_back(r);}if(use.orientation==Orientation::Reverse)std::swap(v[1],v[2]);placed.push_back(v);}
    std::sort(refs.begin(),refs.end());refs.erase(std::unique(refs.begin(),refs.end()),refs.end());std::vector<SurfacePoint> points;for(auto r:refs)points.push_back(state.position(r));
    std::vector<BasinBoundary::Triangle> triangles;for(auto t:placed){BasinBoundary::Triangle v;for(size_t k=0;k<3;++k)v[k]=independent_detail::index(std::lower_bound(refs.begin(),refs.end(),t[k])-refs.begin());triangles.push_back(v);}
    return BasinBoundary(center.position,points,triangles,center.atom,top.generation,true,1e-10,ignore_zero_area);
}
} // namespace cpplib::qtaim
