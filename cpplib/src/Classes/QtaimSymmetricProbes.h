// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "QtaimSymmetry.h"
#include "QtaimIntegrationAdapters.h"
#include <random>

namespace cpplib::qtaim {

class SymmetricActiveProbes {
    using Cell=geometry::Cell<double>;
    using Matrix=geometry::Matrix<double>;
    struct PlacedShell {
        size_t representative;
        const Matrix* rotation;
        SurfacePoint low,high,center;
    };

public:
    SymmetricActiveProbes(const Cell& cell,std::span<const BasinCenter> centers,
        const CrystalSymmetryOrbits& orbits,double radius,size_t fresh_count,uint64_t seed=43,
        voronoi::WorkerPool* pool=nullptr)
        :cell_(cell),centers_(centers.begin(),centers.end()),orbits_(orbits),
         radius_(radius),fresh_count_(fresh_count),random_(seed),pool_(pool) {
        if(centers_.size()!=orbits_.images.size()||orbits_.operations.empty()||
           !(radius_>0)||!std::isfinite(radius_)||!fresh_count_)
            throw std::invalid_argument("QTAIM: invalid symmetric active probe options");
    }

    SurfacePoint fold(const SurfacePoint& fractional) const {
        auto best=orbits_.operations.front().GenSymmNorm(fractional);
        for(const auto& op:std::span(orbits_.operations).subspan(1)) {
            const auto mapped=op.GenSymmNorm(fractional);
            if(std::tuple(mapped[0],mapped[1],mapped[2])<std::tuple(best[0],best[1],best[2]))best=mapped;
        }
        return best;
    }

    void appendOrbit(const SurfacePoint& fractional,std::vector<SurfacePoint>& output) const {
        const size_t first=output.size();
        for(const auto& op:orbits_.operations) {
            const auto mapped=op.GenSymmNorm(fractional);
            const auto added=std::span(output).subspan(first);
            if(std::none_of(added.begin(),added.end(),[&](const auto& other){
                auto delta=mapped-other;
                for(size_t j=0;j<3;++j)delta[j]-=std::round(delta[j]);
                return delta.rSq()<1e-24;
            }))output.push_back(mapped);
        }
    }

    void appendActiveOrbits(std::vector<SurfacePoint>& output) const {
        for (const auto& probe : active_) appendOrbit(probe, output);
    }

    IndependentActiveProbeReport operator()(const IndependentBasins& state,std::span<SurfacePoint> next,
        std::span<SurfacePoint> void_movement) {
        const size_t retained=active_.size();
        active_.resize(retained+fresh_count_);
        for(auto& point:std::span(active_).subspan(retained)) {
            SurfacePoint sample;
            for(size_t k=0;k<3;++k)sample[k]=double(random_()>>11)*0x1p-53;
            point=fold(sample);
        }
        return apply(state,active_,retained,next,void_movement);
    }

    // Probes are already folded. Keep the active subset for the next iteration.
    IndependentActiveProbeReport apply(const IndependentBasins& state,std::vector<SurfacePoint>& probes,
        size_t retained,std::span<SurfacePoint> next,std::span<SurfacePoint> void_movement={}) const {
        if(retained>probes.size()||next.size()!=state.positions().size())
            throw std::invalid_argument("QTAIM: invalid symmetric active probe buffers");
        const auto population=membership(state,probes);
        IndependentActiveProbeReport report;
        size_t active=0;
        std::vector<SurfacePoint> images;
        std::vector<uint8_t> void_images;
        for(size_t i=0;i<probes.size();++i) {
            if(population[i]==1)continue;
            const bool is_void=population[i]==0;
            report.void_probes+=is_void;
            report.overlap_probes+=!is_void;
            report.retained_probes+=i<retained;
            probes[active++]=probes[i];
            appendOrbit(probes[i],images);
            if(!void_movement.empty())void_images.resize(images.size(),is_void);
        }
        probes.resize(active);
        // Covariance lets us transform the active probes, then visit only representative vertices.
        independent_detail::pullTowardActiveProbes(cell_,radius_,state.positions(),images,next,pool_,
                                                   void_images,void_movement);
        return report;
    }

    std::vector<size_t> membership(const IndependentBasins& state,std::span<const SurfacePoint> probes) const {
        const auto& shells=state.topology().shells;
        std::vector<BasinBoundary> boundaries;
        std::vector<uint8_t> nucleus_inside;
        for(const auto& shell:shells) {
            boundaries.push_back(makeBasinBoundary(state,shell.atom));
            const auto& b=boundaries.back();
            nucleus_inside.push_back(b.locateFromExterior(b.nucleus())==BasinPointLocation::Inside);
        }
        const auto boxes=placeShells(state);
        std::vector<size_t> count(probes.size());
        constexpr size_t batch=64;
        integration_detail::parallel(pool_,(probes.size()+batch-1)/batch,[&](size_t block){
            for(size_t i=block*batch;i<std::min(probes.size(),(block+1)*batch);++i) {
                const auto p=probes[i];
                const auto cartesian=cell_.fracToCart()*p;
                for(const auto& box:boxes) {
                    if(p[0]<box.low[0]||p[0]>box.high[0]||p[1]<box.low[1]||p[1]>box.high[1]||
                       p[2]<box.low[2]||p[2]>box.high[2])continue;
                    const auto& b=boundaries[box.representative];
                    const auto query=b.nucleus()+box.rotation->TransposeMultiply(cartesian-box.center);
                    count[i]+=b.locateAlongNucleusSegment(query,nucleus_inside[box.representative])
                        !=BasinPointLocation::Outside;
                }
            }
        },"qtaim.symmetric.probes");
        return count;
    }

private:
    std::vector<PlacedShell> placeShells(const IndependentBasins& state) const {
        const auto& shells=state.topology().shells;
        const auto& inverse=cell_.cartToFrac();
        const auto& lattice=cell_.fracToCart();
        std::vector<std::array<SurfacePoint,8>> corners;
        for(const auto& shell:shells) {
            SurfacePoint low{INFINITY,INFINITY,INFINITY},high{-INFINITY,-INFINITY,-INFINITY};
            for(size_t v=shell.first_vertex;v<shell.end_vertex;++v) {
                const auto p=state.positions()[v]-shell.nucleus;
                for(size_t j=0;j<3;++j) {
                    low[j]=std::min(low[j],p[j]);high[j]=std::max(high[j],p[j]);
                }
            }
            std::array<SurfacePoint,8> box;
            for(size_t i=0;i<8;++i)for(size_t j=0;j<3;++j)box[i][j]=(i&(1<<j))?high[j]:low[j];
            corners.push_back(box);
        }
        std::vector<PlacedShell> placed;
        for(size_t i=0;i<orbits_.images.size();++i) {
            const auto& image=orbits_.images[i];
            const auto atom=centers_.at(image.representative).atom;
            const auto found=std::find_if(shells.begin(),shells.end(),
                [atom](const auto& shell){return shell.atom==atom;});
            if(found==shells.end())
                throw std::invalid_argument("QTAIM: missing symmetric probe shell");
            const size_t representative=found-shells.begin();
            const auto center=centers_[i].position;
            SurfacePoint low{INFINITY,INFINITY,INFINITY},high{-INFINITY,-INFINITY,-INFINITY};
            for(const auto& corner:corners[representative]) {
                const auto p=inverse*(center+image.rotation*corner);
                for(size_t j=0;j<3;++j) {
                    low[j]=std::min(low[j],p[j]);high[j]=std::max(high[j],p[j]);
                }
            }
            for(size_t j=0;j<3;++j){low[j]-=1e-12;high[j]+=1e-12;}
            for(int x=int(std::ceil(-high[0]));x<=int(std::floor(1-low[0]));++x)
                for(int y=int(std::ceil(-high[1]));y<=int(std::floor(1-low[1]));++y)
                    for(int z=int(std::ceil(-high[2]));z<=int(std::floor(1-low[2]));++z) {
                        const SurfacePoint shift{double(x),double(y),double(z)};
                        placed.push_back({representative,&image.rotation,low+shift,high+shift,center+lattice*shift});
                    }
        }
        return placed;
    }

    Cell cell_;
    std::vector<BasinCenter> centers_;
    CrystalSymmetryOrbits orbits_;
    double radius_;
    size_t fresh_count_;
    std::mt19937_64 random_;
    voronoi::WorkerPool* pool_;
    std::vector<SurfacePoint> active_;
};

} // namespace cpplib::qtaim
