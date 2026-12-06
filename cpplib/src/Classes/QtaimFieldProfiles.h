// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "QtaimDiagnostics.h"
#include "QtaimIntegration.h"
#include <numeric>
#include <ostream>
#include <random>

namespace cpplib::qtaim {
struct Cutoff {
    double start = 0, end = 0, end_squared = 0;
};

class TaperedSplineField {
public:
    TaperedSplineField(const cpplib::geometry::Cell<double>& cell, const std::vector<Point>& atoms,
                 const std::vector<uint32_t>& elements, const std::vector<cpplib::RadialSpline>& splines,
                 const std::vector<double>& radii)
        : lattice_(cell.fracToCart()), inverse_(cell.cartToFrac()), splines_(splines), radii_(radii.size()) {
        if (atoms.size() != elements.size())
            throw std::invalid_argument("QTAIM field: site and element counts differ");
        if (atoms.empty()) return;
        double largest = 0;
        for (auto element : elements) {
            const double start = radii.at(element);
            if (!(start > 0) || !std::isfinite(start))
                throw std::invalid_argument("Missing taper radius for element " + std::to_string(element));
            const double end = std::min(start + 1, splines.at(element).spline.radius());
            radii_[element] = {start, end, end * end};
            largest = std::max(largest, end);
        }
        auto wrapped=atoms;
        for(auto& p:wrapped)for(size_t j=0;j<3;++j) p[j]-=std::floor(p[j]);
        images_.initializeWithPeriodicImages(wrapped, elements, lattice_, inverse_, largest);
    }

    TaperedSplineField(const cpplib::geometry::Cell<double>&, const std::vector<Point>&,
        const std::vector<uint32_t>&, const std::vector<cpplib::RadialSpline>&&,
        const std::vector<double>&) = delete;

    size_t imageCount() const { return images_.x.size(); }

    template<class Visitor> void visit(const Point& query,Visitor visitor) const {
        auto fractional = inverse_ * query;
        for (size_t j = 0; j < 3; ++j) fractional[j] -= std::floor(fractional[j]);
        const auto point = lattice_ * fractional;
        images_.forEachNeighborCell(point, [&](uint32_t cell) {
            for (auto at = images_.offset_sh[cell]; at < images_.offset_sh[cell + 1]; ++at) {
                const auto i = images_.ids_sh[at];
                const auto z = images_.spline_ids[i];
                const auto& cutoff = radii_[z];
                const Point delta{point[0] - images_.x[i], point[1] - images_.y[i], point[2] - images_.z[i]};
                if (delta.rSq() > cutoff.end_squared) continue;
                const double r = std::hypot(delta[0], delta[1], delta[2]);
                if (r > cutoff.end) continue;
                visitor(z, cutoff, delta, r);
            }
        });
    }
    double density(const Point& query,bool hard=false) const {
        double result=0;
        visit(query,[&](auto z,const auto& cutoff,const auto&,double r){
            if(hard&&r>cutoff.start)return;
            const double t=std::max(0.,r-cutoff.start),u=1-t;
            result+=splines_[z].spline.value(r)*u*u*u*(1+3*t+6*t*t);
        });
        return result;
    }
    TripleDouble operator()(const Point& query) const {
        TripleDouble result;
        visit(query,[&](auto z,const auto& cutoff,const auto& delta,double r){
                auto value = splines_[z].evaluateWithRadius(delta, r);
                if (r > cutoff.start) {
                    const double t = r - cutoff.start, u = 1 - t;
                    const double weight = u*u*u * (1 + 3*t + 6*t*t);
                    const double first = -30*t*t*u*u, second = -60*t*u*(1 - 2*t);
                    const auto n = delta / r;
                    const auto grad = value.grad;
                    const double rho = value.val;
                    value.val = weight * rho;
                    value.grad = grad * weight + n * (rho * first);
                    for (size_t a = 0; a < 3; ++a) for (size_t b = 0; b < 3; ++b) {
                        const double nn = n[a] * n[b];
                        value.hess.El(a,b) = weight * value.hess.El(a,b) +
                            first * (n[a]*grad[b] + grad[a]*n[b]) +
                            rho * (second*nn + (first/r)*(double(a == b) - nn));
                    }
                }
                result += value;
        });
        return result;
    }

private:
    cpplib::geometry::Matrix<double> lattice_, inverse_;
    const std::vector<cpplib::RadialSpline>& splines_;
    std::vector<Cutoff> radii_;
    cpplib::PointsSoA<double> images_;
};

struct FieldTolerances {
    double working=1e-3,final=1e-3;
    bool specified=false;
};

inline FieldTolerances parseFieldTolerances(int& argc,char** argv) {
    constexpr std::string_view working_prefix="--field-tolerance=",final_prefix="--final-field-tolerance=";
    std::optional<double> working,final;
    while(argc>1) {
        const std::string_view arg(argv[argc-1]);
        const bool is_final=arg.starts_with(final_prefix);
        if(!is_final&&!arg.starts_with(working_prefix))break;
        auto& value=is_final?final:working;
        if(value)throw std::invalid_argument("Duplicate QTAIM field tolerance");
        const std::string raw(arg.substr(is_final?final_prefix.size():working_prefix.size()));
        size_t used=0;
        value=std::stod(raw,&used);
        if(used!=raw.size()||!std::isfinite(*value)||*value<=0||*value>=1)
            throw std::invalid_argument("QTAIM field tolerance must be in (0,1)");
        --argc;
    }
    const double work=working.value_or(1e-3),finish=final.value_or(work);
    if(finish>work)throw std::invalid_argument("Final field tolerance must not exceed working tolerance");
    return {work,finish,working.has_value()||final.has_value()};
}

struct FieldRadii {std::vector<double> working,final;};

inline void reportFieldRadii(std::ostream& out,const FieldRadii& radii) {
    for(size_t z=0;z<radii.working.size();++z)if(radii.working[z]>0)
        out<<"FIELD RADII Z="<<z<<" working="<<radii.working[z]<<" final="<<radii.final[z]<<'\n';
}

namespace field_profile_detail {
// A cubic lies within the range of its four Bernstein control values.
template<class Spline>
double tailBound(const Spline& spline,double radius) {
    if(radius>=spline.radius())return 0;
    const auto knots=spline.knots();
    const auto start=std::upper_bound(knots.begin(),knots.end(),radius);
    double bound=0;
    for(auto at=start;at!=knots.end();++at) {
        const double left=at==knots.begin()?radius:std::max(radius,*(at-1));
        double a,da,b,db,unused;
        spline.eval(left,a,da,unused);
        spline.eval(*at,b,db,unused);
        const double third=(*at-left)/3;
        bound=std::max({bound,std::abs(a),std::abs(a+da*third),std::abs(b-db*third),std::abs(b)});
    }
    return bound;
}

struct ImageTail {std::vector<double> distances,suffix;};

inline std::vector<ImageTail> imageTails(const geometry::Cell<double>& cell,const std::vector<Point>& atoms,
    const std::vector<uint32_t>& elements,const std::vector<RadialSpline>& splines) {
    const auto inverse=cell.cartToFrac(),lattice=cell.fracToCart();
    std::array<double,3> reciprocal{},lengths{};
    bool orthogonal=true;
    for(size_t j=0;j<3;++j) {
        reciprocal[j]=Point{inverse.El(j,0),inverse.El(j,1),inverse.El(j,2)}.r();
        lengths[j]=Point{lattice.El(0,j),lattice.El(1,j),lattice.El(2,j)}.r();
        for(size_t k=0;k<j;++k) {
            double dot=0;for(size_t i=0;i<3;++i)dot+=lattice.El(i,j)*lattice.El(i,k);
            orthogonal&=std::abs(dot)<1e-12;
        }
    }
    std::vector<ImageTail> tails(splines.size());
    for(size_t i=0;i<atoms.size();++i) {
        const auto z=elements[i];
        const double support=splines.at(z).spline.radius();
        auto p=atoms[i];
        std::array<int,3> reach{};
        for(size_t j=0;j<3;++j){p[j]-=std::floor(p[j]);reach[j]=int(std::ceil(support*reciprocal[j]));}
        for(int x=-reach[0];x<=reach[0];++x)for(int y=-reach[1];y<=reach[1];++y)for(int k=-reach[2];k<=reach[2];++k) {
            const auto image=p+Point{double(x),double(y),double(k)};
            Point scaled;
            double axis=0;
            for(size_t j=0;j<3;++j) {
                const double outside=std::max({0.,-image[j],image[j]-1});
                scaled[j]=outside*lengths[j];
                axis=std::max(axis,outside/reciprocal[j]);
            }
            const double distance=orthogonal?scaled.r():axis;
            if(distance<support)tails[z].distances.push_back(distance);
        }
    }
    for(size_t z=0;z<tails.size();++z) {
        auto& [distances,suffix]=tails[z];
        std::sort(distances.begin(),distances.end());
        suffix.resize(distances.size()+1);
        for(size_t j=distances.size();j-->0;)
            suffix[j]=suffix[j+1]+tailBound(splines[z].spline,distances[j]);
    }
    return tails;
}
}

inline FieldRadii calibrateFieldRadii(const geometry::Cell<double>& cell,const std::vector<Point>& atoms,
    const std::vector<uint32_t>& elements,const std::vector<RadialSpline>& splines,const FieldTolerances& tolerances,
    voronoi::WorkerPool* pool=nullptr) {
    if(atoms.empty()||atoms.size()!=elements.size())throw std::invalid_argument("Invalid field calibration sites");
    const auto tails=field_profile_detail::imageTails(cell,atoms,elements,splines);
    const auto species=std::count_if(tails.begin(),tails.end(),[](const auto& tail){return !tail.distances.empty();});
    if(!species)throw std::invalid_argument("No usable atomic field profiles");
    const double mean=std::accumulate(elements.begin(),elements.end(),0.)/std::abs(cell.fracToCart().Det());
    const auto choose=[&](double minimum,double tolerance){
        const double budget=tolerance*std::clamp(minimum,0.,mean)/species;
        std::vector<double> radii(splines.size());
        for(size_t z=0;z<tails.size();++z)if(!tails[z].distances.empty()) {
            const auto& [distances,suffix]=tails[z];
            const auto& spline=splines[z].spline;
            const double support=spline.radius();
            int low=40,high=std::max(low,int(std::ceil(10*support)));
            while(low<high) {
                const int mid=(low+high)/2;
                const double r=mid/10.;
                const size_t count=std::lower_bound(distances.begin(),distances.end(),r)-distances.begin();
                const double bound=count*field_profile_detail::tailBound(spline,r)+suffix[count];
                if(bound<=budget)high=mid;else low=mid+1;
            }
            radii[z]=std::min(support,low/10.);
        }
        return radii;
    };
    std::vector<Point> probes(8192);
    std::mt19937_64 random(42);
    for(auto& p:probes) {
        for(size_t j=0;j<3;++j)p[j]=double(random()>>11)*0x1p-53;
        p=cell.fracToCart()*p;
    }
    const auto sample=[&](const TaperedSplineField& field,bool hard){
        std::vector<double> values(probes.size());
        integration_detail::parallel(pool,probes.size(),[&](size_t i){values[i]=field.density(probes[i],hard);},
            "qtaim.field-calibration");
        return *std::min_element(values.begin(),values.end());
    };
    const TaperedSplineField coarse(cell,atoms,elements,splines,std::vector<double>(splines.size(),4.));
    const double first=sample(coarse,true);
    const TaperedSplineField refined(cell,atoms,elements,splines,choose(first,tolerances.working));
    const double minimum=std::max(first,sample(refined,false));
    auto working=choose(minimum,tolerances.working);
    auto final=tolerances.final<tolerances.working?choose(minimum,tolerances.final):working;
    return {std::move(working),std::move(final)};
}
}
