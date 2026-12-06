// SPDX-License-Identifier: Apache-2.0
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <memory>
#include <optional>
#include <stdexcept>
#include <vector>

#include "Splines.h"

namespace cpplib::voronoi {

enum class PairMinimumStatus { Unique, Missing, Multiple, Flat, Invalid };
enum class MinimumSource { Search, Table, Cache, Midpoint };
struct PairMinimum {
    PairMinimumStatus status=PairMinimumStatus::Invalid;
    double distance=0;
    uint64_t evaluations=0;
    MinimumSource source=MinimumSource::Search;
    bool convex_fast_path=false;
    bool hasInteriorCut(double separation) const noexcept {
        return status!=PairMinimumStatus::Missing && status!=PairMinimumStatus::Invalid &&
            distance>0 && distance<separation && std::isfinite(distance);
    }
};

struct PairLookupConfig {
    bool enabled=true;
    double min_distance=1, max_distance=8; // Angstrom; never extrapolated.
    size_t intervals=64;
    size_t max_snapshot_bytes=64*1024*1024;
    size_t max_mask_bytes=64*1024*1024; // Combined worker bit-array payload.
};

class LogDistanceGrid {
public:
    explicit LogDistanceGrid(const PairLookupConfig& config)
        : minimum_(config.min_distance),maximum_(config.max_distance),count_(config.intervals) {
        if (!std::isfinite(minimum_) || !std::isfinite(maximum_) || minimum_<=0 ||
            maximum_<=minimum_ || !count_ || count_>4096 || minimum_*minimum_==0 ||
            !std::isfinite(maximum_*maximum_))
            throw std::invalid_argument("Voronoi: invalid logarithmic lookup grid");
        log_min_sq_=std::log(minimum_*minimum_);
        inverse_step_=double(count_)/(2*(std::log(maximum_)-std::log(minimum_)));
        if (!std::isfinite(inverse_step_) || inverse_step_<=0)
            throw std::invalid_argument("Voronoi: logarithmic grid range is not resolvable");
        edges_.resize(count_+1);
        for (size_t i=0;i<=count_;++i)
            edges_[i]=std::exp(std::log(minimum_)+double(i)/count_*(std::log(maximum_)-std::log(minimum_)));
        edges_.front()=minimum_; edges_.back()=maximum_;
        for (size_t i=1;i<edges_.size();++i)
            if (!(edges_[i]>edges_[i-1]))
                throw std::invalid_argument("Voronoi: logarithmic grid edges are not distinct");
    }
    bool matches(const PairLookupConfig& c) const noexcept {
        return minimum_==c.min_distance && maximum_==c.max_distance && count_==c.intervals;
    }
    size_t size() const noexcept { return count_; }
    double edge(size_t i) const noexcept { return edges_[i]; }
    size_t storageBytes() const noexcept { return edges_.size()*sizeof(double); }
    std::optional<size_t> intervalSquared(double d2) const noexcept {
        if (!std::isfinite(d2) || d2<minimum_*minimum_ || d2>maximum_*maximum_) return std::nullopt;
        size_t i=std::min(count_-1,static_cast<size_t>(std::max(0.,
            std::floor((std::log(d2)-log_min_sq_)*inverse_step_))));
        // Correct the rounding of logarithms at an exact interval boundary.
        if (i && d2<edges_[i]*edges_[i]) --i;
        else if (i+1<count_ && d2>=edges_[i+1]*edges_[i+1]) ++i;
        return i;
    }
private:
    double minimum_,maximum_,log_min_sq_=0,inverse_step_=0;
    size_t count_;
    std::vector<double> edges_;
};

struct ProfileDerivativeInterval {
    double lo=0,hi=0,g_min=0,g_max=0,h_max=0;
};
struct ProfileDerivativeJump {
    double radius=0,g_min=0,g_max=0;
};
struct ProfileDerivativeBounds {
    bool ready=false,valid=true;
    uint64_t evaluations=0;
    std::vector<ProfileDerivativeInterval> intervals;
    std::vector<ProfileDerivativeJump> jumps;
};

// Quadratic first derivative: extrema are the endpoints and any zero of its
// linear second derivative. Ranges include rounding guards, not sampled s(D).
inline ProfileDerivativeBounds boundProfileDerivatives(const CubicSpline<>& spline) {
    ProfileDerivativeBounds out;
    out.ready=true;
    const auto knots=spline.knots();
    if (knots.size()<2 || !(spline.radius()>0)) {out.valid=false;return out;}
    if (knots.front()>0) out.intervals.push_back({0,knots.front(),0,0,0});
    constexpr double eps=256*std::numeric_limits<double>::epsilon();
    for (size_t i=0;i+1<knots.size();++i) {
        const double lo=knots[i],hi=knots[i+1],right=std::nextafter(hi,lo);
        double f,gl,hl,gr,hr;
        spline.eval(lo,f,gl,hl); spline.eval(right,f,gr,hr); out.evaluations+=2;
        if (!std::isfinite(gl) || !std::isfinite(gr) || !std::isfinite(hl) ||
            !std::isfinite(hr) || !(hi>lo)) {out.valid=false;return out;}
        double low=std::min(gl,gr), high=std::max(gl,gr);
        if ((hl<0 && hr>0) || (hl>0 && hr<0)) {
            const double scale=std::max(std::abs(hl),std::abs(hr));
            const double r=lo-(hl/scale)*(right-lo)/(hr/scale-hl/scale);
            double g,h; spline.eval(r,f,g,h); ++out.evaluations;
            if (!std::isfinite(g)) {out.valid=false;return out;}
            low=std::min(low,g); high=std::max(high,g);
        }
        const double h_scale=std::max(std::abs(hl),std::abs(hr));
        const double error=eps*(std::max(std::abs(low),std::abs(high))+
            h_scale*std::max(std::abs(lo),std::abs(hi)))+std::numeric_limits<double>::denorm_min();
        out.intervals.push_back({lo,hi,
            std::nextafter(low-error,-std::numeric_limits<double>::infinity()),
            std::nextafter(high+error,std::numeric_limits<double>::infinity()),
            std::nextafter(std::max(hl,hr)+eps*h_scale,std::numeric_limits<double>::infinity())});
    }
    out.intervals.push_back({spline.radius(),std::numeric_limits<double>::infinity(),0,0,0});
    // An upward derivative jump can also contain a nonsmooth minimum. Include
    // all upward one-sided jumps, including numerical uncertainty at knots.
    for (size_t i=0;i<knots.size();++i) {
        double f,left=0,right=0,h;
        if (i) {spline.eval(std::nextafter(knots[i],knots[i-1]),f,left,h);++out.evaluations;}
        if (i+1<knots.size()) {spline.eval(knots[i],f,right,h);++out.evaluations;}
        if (right>left) {
            const double error=eps*std::max(std::abs(left),std::abs(right))+
                std::numeric_limits<double>::denorm_min();
            out.jumps.push_back({knots[i],left-error,right+error});
        }
    }
    return out;
}

struct PairLookupNode {
    double position=0;
    PairMinimumStatus status=PairMinimumStatus::Invalid;
    bool ready=false;
};
struct PairLookupInterval {
    double lower_a=0,lower_b=0;
    bool ready=false,certified=false;
};

inline PairLookupInterval boundPairInterval(const ProfileDerivativeBounds& a,
                                           const ProfileDerivativeBounds& b,
                                           double d_lo,double d_hi) {
    PairLookupInterval result;
    result.ready=true;
    if (!a.valid || !b.valid) return result;
    const double guard=1e-8*std::max(1.,d_hi);
    const double lo=std::max(0.,d_lo-guard),hi=d_hi+guard;
    double lower_a=hi,lower_b=hi;
    bool found=false;
    auto include=[&](double x,double y) {
        lower_a=std::min(lower_a,std::max(0.,x));
        lower_b=std::min(lower_b,std::max(0.,y)); found=true;
    };
    for (const auto& x:a.intervals) {
        if (x.lo>hi) break;
        const double begin=std::max(0.,lo-x.hi),end=hi-x.lo;
        auto start=std::lower_bound(b.intervals.begin(),b.intervals.end(),begin,
            [](const auto& interval,double r){return interval.hi<r;});
        for (auto p=start;p!=b.intervals.end() && p->lo<=end;++p) {
            const auto& y=*p;
            if (x.g_max<y.g_min || y.g_max<x.g_min || x.h_max+y.h_max<=0) continue;
            include(std::max(x.lo,lo-y.hi),std::max(y.lo,lo-x.hi));
        }
    }
    auto jumps=[&](const auto& first,const auto& second,bool reverse) {
        for (const auto& jump:first.jumps) {
            if (jump.radius>hi) break;
            const double begin=std::max(0.,lo-jump.radius),end=hi-jump.radius;
            auto p=std::lower_bound(second.intervals.begin(),second.intervals.end(),begin,
                [](const auto& interval,double r){return interval.hi<r;});
            for (;p!=second.intervals.end() && p->lo<=end;++p) {
                if (jump.g_max<p->g_min || p->g_max<jump.g_min) continue;
                const double other=std::max(p->lo,begin);
                if (reverse) include(other,jump.radius); else include(jump.radius,other);
            }
        }
    };
    jumps(a,b,false); jumps(b,a,true);
    if (found) {
        result.lower_a=std::max(0.,lower_a-guard);
        result.lower_b=std::max(0.,lower_b-guard);
        result.certified=true;
    }
    return result;
}

struct PairLookupRow {
    explicit PairLookupRow(size_t intervals) : nodes(intervals+1),bins(intervals) {}
    std::vector<PairLookupNode> nodes;
    std::vector<PairLookupInterval> bins;
    size_t bytes() const noexcept {
        return sizeof(*this)+nodes.size()*sizeof(PairLookupNode)+bins.size()*sizeof(PairLookupInterval);
    }
};

struct PairLookupSnapshot {
    explicit PairLookupSnapshot(const PairLookupConfig& config) : grid(config) {}
    static constexpr uint32_t absent=std::numeric_limits<uint32_t>::max();
    const std::vector<RadialSpline>* profile_token=nullptr;
    LogDistanceGrid grid;
    std::vector<uint32_t> profiles,compact;
    std::vector<std::shared_ptr<const PairLookupRow>> rows;
    static size_t slot(size_t i,size_t j,size_t count) noexcept {
        if (i>j) std::swap(i,j);
        return i*(2*count-i+1)/2+(j-i);
    }
    const PairLookupRow* row(uint32_t a,uint32_t b) const noexcept {
        if (a>=compact.size() || b>=compact.size() || compact[a]==absent || compact[b]==absent) return nullptr;
        return rows[slot(compact[a],compact[b],profiles.size())].get();
    }
    size_t bytes() const noexcept {
        size_t count=sizeof(*this)+grid.storageBytes()+profiles.size()*sizeof(uint32_t)+compact.size()*sizeof(uint32_t)+
            rows.size()*sizeof(std::shared_ptr<const PairLookupRow>);
        for (const auto& row:rows) if (row) count+=row->bytes();
        return count;
    }
};

struct LookupPreparationDiagnostics {
    uint64_t candidates=0,requested_intervals=0,built_intervals=0,reused_intervals=0;
    uint64_t computed_nodes=0,profile_evaluations=0,memory_limited_rows=0;
    size_t snapshot_bytes=0;
};

} // namespace cpplib::voronoi
