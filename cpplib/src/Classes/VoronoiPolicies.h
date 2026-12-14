// SPDX-License-Identifier: Apache-2.0
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <iterator>
#include <memory_resource>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <tuple>
#include <vector>

#include "Splines.h"
#include "PairDensityLookup.h"
#include "WorkerPool.h"

namespace cpplib::voronoi {

struct PairMinimumScratch {
    using Key=std::tuple<uint32_t,uint32_t,double>;
    std::pmr::vector<double> cuts;
    std::pmr::vector<std::pair<Key,PairMinimum>> cache;
    explicit PairMinimumScratch(std::pmr::memory_resource* memory=std::pmr::get_default_resource())
        :cuts(memory),cache(memory) {}
};

// The pair sum is cubic between the combined radial breakpoints. Compare
// stationary points, breakpoints and endpoints to select the global minimum.
inline PairMinimum findPairMinimum(const CubicSpline<>& a,const CubicSpline<>& b,
                                   double d,PairMinimumScratch& scratch,
                                   std::optional<double> prediction=std::nullopt) {
    PairMinimum result;
    if(!std::isfinite(d)||d<=0||a.radius()<=0||b.radius()<=0) return result;
    auto& cuts=scratch.cuts;
    cuts.clear();
    cuts.push_back(0);
    cuts.push_back(d);
    for(double r:a.knots()) if(r>0&&r<d) cuts.push_back(r);
    for(double r:b.knots()) if(d-r>0&&d-r<d) cuts.push_back(d-r);
    std::sort(cuts.begin(),cuts.end());
    cuts.erase(std::unique(cuts.begin(),cuts.end()),cuts.end());

    bool invalid=false;
    auto evaluate=[&](double s) {
        double fa,ga,ha,fb,gb,hb;
        a.eval(s,fa,ga,ha);
        b.eval(d-s,fb,gb,hb);
        result.evaluations+=2;
        if(!std::isfinite(fa+fb)||!std::isfinite(ga-gb)) invalid=true;
        return std::pair{fa+fb,ga-gb};
    };
    constexpr double eps=128*std::numeric_limits<double>::epsilon();
    const double middle=d*.5;
    double best=std::numeric_limits<double>::infinity(),position=0;
    auto consider=[&](double s) {
        const double value=evaluate(s).first;
        if(!std::isfinite(value)) return;
        const double tie=eps*std::max(std::abs(value),std::abs(best));
        if(!std::isfinite(best)||value<best-tie||
           (std::abs(value-best)<=tie&&std::abs(s-middle)<std::abs(position-middle))) {
            best=value;
            position=s;
        }
    };
    for(double s:cuts) consider(s);
    for(size_t i=0;i+1<cuts.size();++i) {
        const double lo=cuts[i],hi=cuts[i+1],length=hi-lo;
        if(length<=eps*d) continue;
        const double g0=evaluate(std::lerp(lo,hi,.25)).second;
        const double gm=evaluate(std::lerp(lo,hi,.50)).second;
        const double g1=evaluate(std::lerp(lo,hi,.75)).second;
        const double scale=std::max({std::abs(g0),std::abs(gm),std::abs(g1)});
        if(scale==0) {
            consider(std::midpoint(lo, hi));
            const double candidate=std::clamp(middle,std::nextafter(lo,hi),std::nextafter(hi,lo));
            consider(candidate);
            continue;
        }
        if(!std::isfinite(scale)) break;
        // Truncating a spline can make the two one-sided values different.
        // With nonzero endpoint values, include the adjacent representable points.
        if(lo==a.radius()||lo==d-b.radius()) consider(std::nextafter(lo,hi));
        if(hi==a.radius()||hi==d-b.radius()) consider(std::nextafter(hi,lo));
        const double q0=g0/scale,qm=gm/scale,q1=g1/scale;
        const double aa=8*(q1-2*qm+q0),bb=2*(q1-q0)-aa,cc=qm-.25*aa-.5*bb;
        auto root=[&](double u) {
            if(!std::isfinite(u)||u<=0||u>=1||2*aa*u+bb<=0) return;
            // Lookup interpolation only initializes guarded refinement.
            if(prediction&&*prediction>lo&&*prediction<hi) {
                double v=(*prediction-lo)/length;
                for(int k=0;k<6;++k) {
                    const double slope=2*aa*v+bb;
                    if(slope<=0) break;
                    const double next=v-std::fma(std::fma(aa,v,bb),v,cc)/slope;
                    if(next<=0||next>=1||!std::isfinite(next)) break;
                    v=next;
                }
                const auto residual=[&](double x){return std::abs(std::fma(std::fma(aa,x,bb),x,cc));};
                if(std::abs(u-v)<=eps&&residual(v)<residual(u)) u=v;
            }
            consider(std::lerp(lo,hi,u));
        };
        if(std::abs(aa)<=eps) {
            if(std::abs(bb)>eps) root(-cc/bb);
        } else {
            const double discriminant=std::fma(bb,bb,-4*aa*cc);
            if(discriminant>0) {
                const double q=-.5*(bb+std::copysign(std::sqrt(discriminant),bb));
                if(q!=0) {root(q/aa);root(cc/q);}
            }
        }
    }
    if(invalid||!std::isfinite(best)) return result;
    // Extremely short distances from a nucleus cannot be resolved by the clipper.
    const double guard=eps*d;
    result.status=position>guard&&position<d-guard ? PairMinimumStatus::Unique : PairMinimumStatus::Missing;
    result.distance=position;
    return result;
}

class PairDensityPlanePolicy {
public:
    static constexpr bool midpoint=false;
    using Scratch=PairMinimumScratch;
    static double orderKey(double plane_distance) noexcept { return plane_distance; }
    static bool canStop(double plane_distance,double squared_radius) noexcept {
        return plane_distance>0 && plane_distance*plane_distance>squared_radius;
    }
    // Immutable spline container must outlive the policy and pipeline.
    PairDensityPlanePolicy(const std::vector<RadialSpline>& splines,
                           std::vector<uint32_t> atom_profiles)
        : splines_(&splines),ids_(std::move(atom_profiles)) {
        validate(ids_.size());

    }
    PairDensityPlanePolicy(std::vector<RadialSpline>&&,std::vector<uint32_t>)=delete;
    size_t max_cached_distances=256; // Per worker, cleared at the memory bound.
    PairLookupConfig lookup_config;

    const std::shared_ptr<const PairLookupSnapshot>& lookupSnapshot() const noexcept {return snapshot_;}
    const LookupPreparationDiagnostics& preparationDiagnostics() const noexcept {return preparation_;}
    void reuseLookup(std::shared_ptr<const PairLookupSnapshot> snapshot) {
        if (snapshot && snapshot->profile_token!=splines_)
            throw std::invalid_argument("Voronoi: lookup belongs to another profile dataset");
        snapshot_=std::move(snapshot);
    }

    // This phase finishes before any cell-clipping workers are started.
    // SG visitation records only pair/bin bits, never an O(N*k) neighbor array.
    template<class Grid,class Pool>
    void prepareLookup(const Grid& grid,Pool* pool,const std::vector<uint8_t>* selected=nullptr) {
        preparation_={};
        if (!lookup_config.enabled || ids_.empty()) return;
        LogDistanceGrid log_grid(lookup_config);
        if (snapshot_ && snapshot_->bytes()>lookup_config.max_snapshot_bytes) snapshot_.reset();
        const bool reuse=snapshot_ && snapshot_->profile_token==splines_ &&
            snapshot_->grid.matches(lookup_config);
        std::vector<uint32_t> active=reuse ? snapshot_->profiles : std::vector<uint32_t>{};
        std::vector<uint32_t> compact(splines_->size(),PairLookupSnapshot::absent);
        for (size_t i=0;i<active.size();++i) compact[active[i]]=static_cast<uint32_t>(i);
        for (auto id:ids_) if (compact[id]==PairLookupSnapshot::absent) {
            compact[id]=static_cast<uint32_t>(active.size()); active.push_back(id);
        }
        const size_t m=active.size();
        if (m && m+1>std::numeric_limits<size_t>::max()/m)
            throw std::length_error("Voronoi: profile-pair address overflow");
        const size_t pairs=m*(m+1)/2;
        if (pairs>lookup_config.max_snapshot_bytes/sizeof(std::shared_ptr<const PairLookupRow>)) {
            preparation_.memory_limited_rows=1;
            preparation_.snapshot_bytes=reuse ? snapshot_->bytes() : 0;
            return;
        }
        const size_t words_per_pair=(log_grid.size()+63)/64;
        if (pairs>std::numeric_limits<size_t>::max()/words_per_pair)
            throw std::length_error("Voronoi: lookup mask size overflow");
        const size_t workers=pool ? pool->size() : 1;
        const size_t mask_words=pairs*words_per_pair;
        if (workers>lookup_config.max_mask_bytes/sizeof(uint64_t) ||
            mask_words>lookup_config.max_mask_bytes/sizeof(uint64_t)/workers) {
            preparation_.memory_limited_rows=1;
            preparation_.snapshot_bytes=reuse ? snapshot_->bytes() : 0;
            return;
        }
        // One reduction output; per-worker masks live in the reusable arena.
        std::vector<uint64_t> merged(mask_words);uint64_t candidates=0;
        struct MaskScratch {
            std::pmr::vector<uint64_t> mask;
            uint64_t count=0;
            std::vector<uint64_t>& merged;
            uint64_t& total;
            MaskScratch(std::pmr::memory_resource* memory,size_t words,std::vector<uint64_t>& out,uint64_t& total)
                :mask(words,0,memory),merged(out),total(total) {}
            MaskScratch(const MaskScratch&)=delete;
            MaskScratch(MaskScratch&&)=delete;
            ~MaskScratch() {
                // Scratch destruction is sequential after join, before reset.
                for(size_t k=0;k<mask.size();++k) merged[k]|=mask[k];
                total+=count;
            }
        };
        auto scan=[&](size_t atom,MaskScratch& scratch) {
            if (selected && !(*selected)[atom]) return;
            grid.for_each_neighbor(static_cast<uint32_t>(atom),[&](const auto& neighbor) {
                if (neighbor.idx==atom && neighbor.shiftcode.get_code()==13) return;
                ++scratch.count;
                if (ids_[atom]==ids_[neighbor.idx]) return;
                const auto bin=log_grid.intervalSquared(neighbor.dist_sq);
                if (!bin) return;
                const auto row=PairLookupSnapshot::slot(compact[ids_[atom]],compact[ids_[neighbor.idx]],m);
                scratch.mask[row*words_per_pair+*bin/64] |= uint64_t{1}<<(*bin%64);
            });
        };
        if (pool) {
            pool->template parallel_for<MaskScratch>(ids_.size(),[&](WorkerContext& worker) {
                return MaskScratch(worker.memory,mask_words,merged,candidates);
            },scan,"lookup.scan");
        } else {
            MaskScratch scratch(std::pmr::get_default_resource(),mask_words,merged,candidates);
            for (size_t atom=0;atom<ids_.size();++atom) scan(atom,scratch);
        }
        preparation_.candidates=candidates;
        auto next=std::make_shared<PairLookupSnapshot>(lookup_config);
        next->profile_token=splines_; next->profiles=active; next->compact=compact;
        next->rows.resize(pairs);
        for (size_t i=0;i<m;++i) for (size_t j=i+1;j<m;++j)
            if (reuse) {
                const auto ai=snapshot_->compact[active[i]],bi=snapshot_->compact[active[j]];
                if (ai!=PairLookupSnapshot::absent && bi!=PairLookupSnapshot::absent)
                    next->rows[PairLookupSnapshot::slot(i,j,m)]=
                        snapshot_->rows[PairLookupSnapshot::slot(ai,bi,snapshot_->profiles.size())];
            }
        size_t bytes=next->bytes();
        if (bytes>lookup_config.max_snapshot_bytes) {
            preparation_.memory_limited_rows=1;
            preparation_.snapshot_bytes=reuse ? snapshot_->bytes() : 0;
            return;
        }
        struct Job {
            PairLookupRow* row; uint32_t a,b; size_t index; bool node;
            uint64_t evaluations=0;
        };
        struct ChangedRow {PairLookupRow* row; std::vector<size_t> bins;};
        std::vector<Job> jobs;
        std::vector<ChangedRow> changed;
        if (profile_bounds_.empty()) profile_bounds_.resize(splines_->size());
        for (size_t i=0;i<m;++i) for (size_t j=i+1;j<m;++j) {
            const auto index=PairLookupSnapshot::slot(i,j,m);
            const auto& old=next->rows[index];
            std::vector<size_t> needed;
            for (size_t k=0;k<log_grid.size();++k) {
                if (!(merged[index*words_per_pair+k/64]&(uint64_t{1}<<(k%64)))) continue;
                ++preparation_.requested_intervals;
                if (old && old->bins[k].ready) ++preparation_.reused_intervals;
                else needed.push_back(k);
            }
            if (needed.empty()) continue;
            const size_t new_bytes=sizeof(PairLookupRow)+(log_grid.size()+1)*sizeof(PairLookupNode)+
                log_grid.size()*sizeof(PairLookupInterval);
            if (new_bytes>lookup_config.max_snapshot_bytes ||
                bytes-(old ? old->bytes() : 0)>lookup_config.max_snapshot_bytes-new_bytes) {
                ++preparation_.memory_limited_rows; continue;
            }
            auto row=old ? std::make_shared<PairLookupRow>(*old) : std::make_shared<PairLookupRow>(log_grid.size());
            bytes=bytes-(old ? old->bytes() : 0)+row->bytes();
            uint32_t a=active[i],b=active[j]; if (a>b) std::swap(a,b);
            for (auto id:{a,b}) if (!profile_bounds_[id].ready) {
                profile_bounds_[id]=boundProfileDerivatives((*splines_)[id].spline);
                preparation_.profile_evaluations+=profile_bounds_[id].evaluations;
            }
            std::vector<uint8_t> nodes(log_grid.size()+1);
            for (auto bin:needed) {
                nodes[bin]=nodes[bin+1]=1;
                jobs.push_back({row.get(),a,b,bin,false});
            }
            for (size_t k=0;k<nodes.size();++k)
                if (nodes[k] && !row->nodes[k].ready) jobs.push_back({row.get(),a,b,k,true});
            changed.push_back({row.get(),std::move(needed)});
            next->rows[index]=std::move(row);
        }
        auto build=[&](size_t index,Scratch& scratch) {
            auto& job=jobs[index];
            if (job.node) {
                const auto r=solveProfiles(job.a,job.b,log_grid.edge(job.index),scratch,std::nullopt);
                job.row->nodes[job.index]={r.distance,r.status,true};
                job.evaluations=r.evaluations;
            } else {
                job.row->bins[job.index]=boundPairInterval(profile_bounds_[job.a],profile_bounds_[job.b],
                    log_grid.edge(job.index),log_grid.edge(job.index+1));
            }
        };
        if (pool) pool->template parallel_for<Scratch>(jobs.size(),[](WorkerContext& worker){return Scratch{worker.memory};},build,"lookup.prepare");
        else {Scratch scratch;for(size_t k=0;k<jobs.size();++k) build(k,scratch);}
        for (const auto& job:jobs) {
            preparation_.profile_evaluations+=job.evaluations;
            if (job.node) ++preparation_.computed_nodes;
        }
        for (const auto& row:changed) for (auto bin:row.bins) {
            auto& entry=row.row->bins[bin];
            entry.certified=entry.certified && row.row->nodes[bin].status==PairMinimumStatus::Unique &&
                row.row->nodes[bin+1].status==PairMinimumStatus::Unique;
            ++preparation_.built_intervals;
        }
        preparation_.snapshot_bytes=next->bytes();
        snapshot_=std::move(next); // Publish only after all workers have joined.
    }

    std::optional<double> lowerBound(uint32_t atom_a,uint32_t atom_b,double d2) const noexcept {
        if (ids_[atom_a]==ids_[atom_b])
            return std::isfinite(d2)&&d2>0 ? std::optional<double>{std::sqrt(d2)*.5} : std::nullopt;
        const auto cell=lookupCell(ids_[atom_a],ids_[atom_b],d2);
        if (!cell.row || !cell.row->bins[cell.bin].ready || !cell.row->bins[cell.bin].certified)
            return std::nullopt;
        const auto& entry=cell.row->bins[cell.bin];
        return ids_[atom_a]<=ids_[atom_b] ? entry.lower_a : entry.lower_b;
    }

    void validate(size_t atoms) const {
        if (ids_.size()!=atoms) throw std::invalid_argument("Voronoi: profile count mismatch");
        for (auto id:ids_)
            if (id>=splines_->size() || !std::isfinite((*splines_)[id].spline.radius()) ||
                (*splines_)[id].spline.radius()<=0)
                throw std::invalid_argument("Voronoi: missing pair density profile");
    }

    PairMinimum locate(uint32_t atom_a,uint32_t atom_b,double d,Scratch& scratch) const {
        if (!std::isfinite(d) || d<=0) return {};
        uint32_t a=ids_[atom_a], b=ids_[atom_b];
        // Equal profiles use a prescribed midpoint cut, including periodic self-images.
        if (a==b) return {PairMinimumStatus::Unique,d*.5,0,MinimumSource::Midpoint};
        const bool reverse=a>b;
        if (reverse) std::swap(a,b);
        const auto key=std::make_tuple(a,b,d);
        auto orient=[&](PairMinimum r) {
            if (reverse && r.status==PairMinimumStatus::Unique) r.distance=d-r.distance;
            return r;
        };
        const auto found=std::lower_bound(scratch.cache.begin(),scratch.cache.end(),key,
            [](const auto& item,const auto& value){return item.first<value;});
        if (found!=scratch.cache.end() && found->first==key) {
            auto r=found->second; r.evaluations=0; r.source=MinimumSource::Cache;
            return orient(r);
        }
        std::optional<double> prediction;
        if (const auto cell=lookupCell(a,b,d*d);cell.row) {
            const auto& lo=cell.row->nodes[cell.bin];
            const auto& hi=cell.row->nodes[cell.bin+1];
            if (lo.ready && d==snapshot_->grid.edge(cell.bin))
                return orient({lo.status,lo.position,0,MinimumSource::Table});
            if (hi.ready && d==snapshot_->grid.edge(cell.bin+1))
                return orient({hi.status,hi.position,0,MinimumSource::Table});
            if (lo.ready && hi.ready && lo.status==PairMinimumStatus::Unique && hi.status==PairMinimumStatus::Unique)
                prediction=std::lerp(lo.position,hi.position,(d-snapshot_->grid.edge(cell.bin))/
                    (snapshot_->grid.edge(cell.bin+1)-snapshot_->grid.edge(cell.bin)));
        }
        auto r=solveProfiles(a,b,d,scratch,prediction);
        if(max_cached_distances) {
            if(scratch.cache.size()>=max_cached_distances) {
                scratch.cache.clear();
                scratch.cache.emplace_back(key,r);
            } else {
                scratch.cache.emplace(found,key,r);
            }
        }
        return orient(r);
    }
private:
    struct LookupCell {const PairLookupRow* row=nullptr;size_t bin=0;};
    LookupCell lookupCell(uint32_t a,uint32_t b,double d2) const noexcept {
        const auto* table=snapshot_.get(); // No reference-count updates in queries.
        if (!lookup_config.enabled || !table || !table->grid.matches(lookup_config)) return {};
        const auto bin=table->grid.intervalSquared(d2);
        if (!bin) return {};
        return {table->row(a,b),*bin};
    }
    PairMinimum solveProfiles(uint32_t a,uint32_t b,double d,Scratch& scratch,
                              std::optional<double> prediction) const {
        return findPairMinimum((*splines_)[a].spline,(*splines_)[b].spline,d,scratch,prediction);
    }
    const std::vector<RadialSpline>* splines_;
    std::vector<uint32_t> ids_;
    std::vector<ProfileDerivativeBounds> profile_bounds_;
    std::shared_ptr<const PairLookupSnapshot> snapshot_;
    LookupPreparationDiagnostics preparation_;
};

} // namespace cpplib::voronoi
