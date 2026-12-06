// SPDX-License-Identifier: Apache-2.0
#include "gtest/gtest.h"
#include "../../src/Classes/QtaimDiagnostics.h"

#include <numbers>

namespace {
using namespace cpplib;
using namespace cpplib::qtaim;
constexpr double pi = std::numbers::pi;

void compareValues(const TripleDouble& a, const TripleDouble& b, double tol) {
    EXPECT_NEAR(a.val, b.val, tol);
    for (int i = 0; i < 3; ++i) {
        EXPECT_NEAR(a.grad[i], b.grad[i], tol);
        for (int j = 0; j < 3; ++j) EXPECT_NEAR(a.hess.El(i,j), b.hess.El(i,j), tol);
    }
}

template<class Field>
void finiteDifferences(const Field& field, const Point& p, double tol) {
    const auto v = field(p);
    constexpr double h = 1e-5;
    for (int i = 0; i < 3; ++i) {
        auto a=p, b=p;
        a[i] += h; b[i] -= h;
        const auto va=field(a), vb=field(b);
        EXPECT_NEAR(v.grad[i], (va.val-vb.val)/(2*h), tol);
        for (int j = 0; j < 3; ++j)
            EXPECT_NEAR(v.hess.El(j,i), (va.grad[j]-vb.grad[j])/(2*h), tol);
    }
}

// Period 4 A. epsilon=0 has the exact planar separator x=2 mod 2.
// Nonzero coupling bends the separator; maxima remain at (1,2,2), (3,2,2).
struct AnalyticField {
    double epsilon = 0;
    TripleDouble operator()(const Point& p) const {
        const double x=pi*p[0], y=pi/2*(p[1]-2), z=pi/2*(p[2]-2);
        const double sx=std::sin(x), cx=std::cos(x), sy=std::sin(y), cy=std::cos(y);
        TripleDouble v(5-std::cos(x)+cy+std::cos(z)+epsilon*sx*sy);
        v.grad={pi*sx+epsilon*pi*cx*sy,
                -pi/2*sy+epsilon*pi/2*sx*cy, -pi/2*std::sin(z)};
        v.hess.El(0,0)=pi*pi*cx-epsilon*pi*pi*sx*sy;
        v.hess.El(1,1)=-pi*pi/4*cy-epsilon*pi*pi/4*sx*sy;
        v.hess.El(2,2)=-pi*pi/4*std::cos(z);
        v.hess.El(0,1)=v.hess.El(1,0)=epsilon*pi*pi/2*cx*cy;
        return v;
    }
};

struct CubicCellCapture {
    std::vector<Point> centers;
    double period=4, radius=.025;
    std::optional<AttractorLabel> operator()(const Point& p) const {
        for (size_t atom=0; atom<centers.size(); ++atom) {
            Point delta=p-centers[atom];
            AttractorLabel label{atom,{}};
            for (int i=0; i<3; ++i) {
                label.image[i]=static_cast<int64_t>(std::llround(delta[i]/period));
                delta[i]-=period*label.image[i];
            }
            if (delta.r()<radius) return label;
        }
        return std::nullopt;
    }
};

// Independent finite image sum. The bounds cover support for the cells below;
// no spatial buckets or PeriodicSplineField wrapping are used.
TripleDouble directSum(const Point& p, const geometry::Cell<double>& cell,
                       const std::vector<Point>& atoms, const std::vector<uint32_t>& ids,
                       const std::vector<RadialSpline>& splines, int extent) {
    TripleDouble result;
    for (int i=-extent; i<=extent; ++i)
        for (int j=-extent; j<=extent; ++j)
            for (int k=-extent; k<=extent; ++k)
                for (size_t a=0; a<atoms.size(); ++a)
                    result+=splines[ids[a]].evaluate(p-cell.fracToCart()*
                        (atoms[a]+Point{double(i),double(j),double(k)}));
    return result;
}
}

TEST(QtaimDiagnosticsTest, PeriodicFieldMatchesDirectImageSumIncludingSkewCell) {
    const std::vector<cpplib::RadialSpline> splines{
        {0.05,2.8,3,{8,4,1,0}}, {0.04,1.9,3,{5,3,.5,0}}};
    const std::vector<Point> atoms{{.01,.12,.98},{.73,.99,.04}};
    const std::vector<uint32_t> ids{0,1};
    for (const auto& cell : {cpplib::geometry::Cell<double>(2.7,3.4,4.1,90,90,90),
                            cpplib::geometry::Cell<double>(2.7,3.4,4.1,65,77,50)}) {
        const PeriodicSplineField field(cell,atoms,ids,splines);
        EXPECT_GT(field.imageCount(), atoms.size());
        for (const Point f : {Point{.001,.999,.02}, Point{.999,.001,.98},
                              Point{.41,.37,.63}, Point{0,0,0}}) {
            const auto p=cell.fracToCart()*f;
            const auto direct=directSum(p,cell,atoms,ids,splines,4);
            compareValues(direct,directSum(p,cell,atoms,ids,splines,5),1e-12);
            compareValues(field(p),direct,1e-10);
            compareValues(field(p+cell.fracToCart()*Point{2,-3,1}),direct,1e-9);
        }
        finiteDifferences(field,cell.fracToCart()*Point{.41,.37,.63},2e-6);
        auto shifted=atoms;
        shifted[0]=shifted[0]+Point{2,-1,3};
        const PeriodicSplineField equivalent(cell,shifted,ids,splines);
        compareValues(field({.7,.8,.9}),equivalent({.7,.8,.9}),1e-10);
    }
}

TEST(QtaimDiagnosticsTest, AnalyticPlanarAndCurvedPeriodicFieldsHaveConsistentDerivatives) {
    for (double epsilon : {0.,.25})
        finiteDifferences(AnalyticField{epsilon},{1.7,2.3,1.9},1e-8);
    for (double y : {1.3,2.2,2.7}) {
        EXPECT_NEAR(AnalyticField{}({2,y,1.8}).grad[0],0,1e-14);
        EXPECT_GT(std::abs(AnalyticField{.25}({2,y,1.8}).grad[0]),.1);
    }
}

TEST(QtaimDiagnosticsTest, TracesReachExpectedBasinsAndPreservePeriodicImages) {
    const CubicCellCapture capture{{{1,2,2},{3,2,2}}};
    for (double epsilon : {0.,.25}) {
        for (size_t atom : {size_t{0},size_t{1}}) {
            Point p{atom==0 ? 1.7 : 2.3,2.3,1.9};
            TraceOptions fine;
            fine.position_tolerance=1e-9;
            const auto reference=traceGradient(AnalyticField{epsilon},p,capture,fine);
            const auto result=traceGradient(AnalyticField{epsilon},p,capture);
            ASSERT_EQ(reference.status,TraceStatus::ReachedAttractor);
            ASSERT_EQ(result.status,TraceStatus::ReachedAttractor);
            ASSERT_TRUE(result.attractor);
            EXPECT_EQ(result.attractor->atom,atom);
            EXPECT_EQ(result.attractor,reference.attractor);
            EXPECT_GT(result.evaluations,0u);
            EXPECT_GT(result.accepted_steps,0u);
            EXPECT_GE(result.elapsed_seconds,0);
            const auto translated=traceGradient(AnalyticField{epsilon},p+Point{8,-4,4},capture);
            ASSERT_EQ(translated.status,TraceStatus::ReachedAttractor);
            EXPECT_EQ(translated.attractor->atom,atom);
            EXPECT_EQ(translated.attractor->image,(std::array<int64_t,3>{2,-1,1}));
        }
    }
}

TEST(QtaimDiagnosticsTest, ReportsUnresolvedPathsInsteadOfAssigningNearestAtom) {
    const CubicCellCapture capture{{{1,2,2},{3,2,2}}};
    const auto saddle=traceGradient(AnalyticField{},Point{2,2,2},capture);
    EXPECT_EQ(saddle.status,TraceStatus::Stationary);
    EXPECT_FALSE(saddle.attractor);
    TraceOptions options;
    options.max_evaluations=1;
    const auto exhausted=traceGradient(AnalyticField{},Point{1.7,2.3,1.9},capture,options);
    EXPECT_EQ(exhausted.status,TraceStatus::BudgetExceeded);
    EXPECT_EQ(exhausted.evaluations,1u);
    EXPECT_FALSE(exhausted.attractor);
    options={}; options.min_step=1;
    EXPECT_EQ(traceGradient(AnalyticField{},Point{},capture,options).status,TraceStatus::InvalidInput);
    const auto invalid=[](const Point&) {
        cpplib::TripleDouble v;
        v.grad[0]=std::numeric_limits<double>::quiet_NaN();
        return v;
    };
    EXPECT_EQ(traceGradient(invalid,Point{},capture).status,TraceStatus::NonFinite);
    const auto inconsistent=[](const Point& p) {
        cpplib::TripleDouble v(-p[0]); v.grad={1,0,0}; return v;
    };
    options={}; options.initial_step=.01; options.min_step=.001;
    const auto rejected=traceGradient(inconsistent,Point{},capture,options);
    EXPECT_EQ(rejected.status,TraceStatus::StepUnderflow);
    EXPECT_GT(rejected.rejected_steps,0u);
    EXPECT_FALSE(rejected.attractor);
}

TEST(QtaimDiagnosticsTest, AcceptsStationaryEndpointOnlyThroughCaptureAndHonorsStepBudget) {
    const auto field=[](const Point& p) {
        cpplib::TripleDouble v(2-(p[0]-1)*(p[0]-1));
        v.grad={2*(1-p[0]),0,0}; v.hess.El(0,0)=-2; return v;
    };
    const auto capture=[](const Point& p)->std::optional<AttractorLabel> {
        if (std::abs(p[0]-1)<1e-10) return AttractorLabel{};
        return std::nullopt;
    };
    TraceOptions options;
    options.initial_step=options.max_step=1;
    const auto reached=traceGradient(field,Point{},capture,options);
    EXPECT_EQ(reached.status,TraceStatus::ReachedAttractor);
    EXPECT_EQ(reached.accepted_steps,1u);
    const auto no_capture=[](const Point&)->std::optional<AttractorLabel> {return std::nullopt;};
    const auto unresolved=traceGradient(field,Point{},no_capture,options);
    EXPECT_EQ(unresolved.status,TraceStatus::Stationary);
    EXPECT_FALSE(unresolved.attractor);
    options.initial_step=options.max_step=.1;
    options.max_steps=1;
    const auto limited=traceGradient(field,Point{},capture,options);
    EXPECT_EQ(limited.status,TraceStatus::BudgetExceeded);
    EXPECT_EQ(limited.accepted_steps,1u);
}

TEST(QtaimDiagnosticsTest, RejectsUnpreparedFieldInputs) {
    const cpplib::geometry::Cell<double> cell(4,4,4,90,90,90);
    const std::vector<cpplib::RadialSpline> splines{{.05,2,1,{1,0}}};
    EXPECT_THROW((void)PeriodicSplineField(cell,{}, {},splines),std::invalid_argument);
    EXPECT_THROW((void)PeriodicSplineField(cell,{{0,0,0}}, {1},splines),std::invalid_argument);
    const PeriodicSplineField field(cell,{{0,0,0}},{0},splines);
    EXPECT_THROW((void)field({std::numeric_limits<double>::infinity(),0,0}),std::invalid_argument);
}

TEST(QtaimDiagnosticsTest, CurvedZeroFluxSurfaceDoesNotRequireHessianEigenNormal) {
    // Local analytic annulus benchmark, not a global periodic density:
    // rho=4+z/r+(r-1)^2/2. The unit sphere has exactly zero normal flux.
    const auto field=[](const Point& p) {
        const double r=p.r(), z=p[2];
        cpplib::TripleDouble v(4+z/r+(r-1)*(r-1)/2);
        for (int i=0;i<3;++i) {
            v.grad[i]=(i==2 ? 1/r : 0)-z*p[i]/(r*r*r)+(r-1)*p[i]/r;
            for (int j=0;j<3;++j)
                v.hess.El(i,j)=-((i==2 ? p[j] : 0)+(j==2 ? p[i] : 0)+
                    (i==j ? z : 0))/(r*r*r)+3*z*p[i]*p[j]/std::pow(r,5)+
                    p[i]*p[j]/(r*r)+(r-1)/r*((i==j ? 1. : 0)-p[i]*p[j]/(r*r));
        }
        return v;
    };
    const Point p{.6,.8,0};
    finiteDifferences(field,p,1e-8);
    const auto v=field(p);
    EXPECT_NEAR(Point::Scalar(v.grad,p),0,1e-14);
    EXPECT_NEAR((v.hess*p)[2],-1,1e-14); // Nonzero tangent component of H*n
}

TEST(QtaimDiagnosticsTest, LoadedHydrogenCrystalMatchesDirectSumAndTraces) {
    const auto splines=cpplib::DensityParser::parse_file("ED.txt");
    ASSERT_GT(splines.size(),1u);
    const cpplib::geometry::Cell<double> cell(8,8,8,90,90,90);
    const std::vector<Point> atoms{{.35,.5,.5},{.65,.5,.5}};
    const std::vector<uint32_t> ids{1,1};
    const PeriodicSplineField field(cell,atoms,ids,splines);
    const Point p{3.5,4.1,4.05};
    const auto indexed_begin=std::chrono::steady_clock::now();
    const auto indexed=field(p);
    const auto indexed_seconds=std::chrono::duration<double>(
        std::chrono::steady_clock::now()-indexed_begin).count();
    const auto direct_begin=std::chrono::steady_clock::now();
    const auto direct=directSum(p,cell,atoms,ids,splines,5);
    const auto direct_seconds=std::chrono::duration<double>(
        std::chrono::steady_clock::now()-direct_begin).count();
    compareValues(indexed,direct,1e-11);
    finiteDifferences(field,p,1e-7);
    const CubicCellCapture capture{{{2.8,4,4},{5.2,4,4}},8,.04};
    const auto result=traceGradient(field,p,capture);
    ASSERT_EQ(result.status,TraceStatus::ReachedAttractor);
    ASSERT_TRUE(result.attractor);
    EXPECT_EQ(result.attractor->atom,0u);
    RecordProperty("field_evaluations",static_cast<int>(result.evaluations));
    RecordProperty("accepted_steps",static_cast<int>(result.accepted_steps));
    RecordProperty("trace_seconds",std::to_string(result.elapsed_seconds));
    RecordProperty("indexed_field_seconds",std::to_string(indexed_seconds));
    RecordProperty("direct_field_seconds",std::to_string(direct_seconds));
    RecordProperty("prepared_images",static_cast<int>(field.imageCount()));
}

TEST(QtaimDiagnosticsTest, LoadedAtomicProfilesHaveConvergedPhysicalNormalization) {
    const auto splines=cpplib::DensityParser::parse_file("ED.txt");
    for (size_t z : {size_t{1},size_t{6},size_t{8}}) {
        ASSERT_GT(splines.size(),z);
        const auto& spline=splines[z];
        const double lo=spline.spline.r0(), hi=spline.spline.radius();
        auto integrate=[&](size_t n) {
            const double dt=std::log(hi/lo)/n;
            double q=4*pi/3*spline.evaluate({0,0,0}).val*lo*lo*lo;
            for (size_t k=0;k<n;++k) {
                const double r=lo*std::exp((k+.5)*dt);
                q+=4*pi*dt*spline.evaluate({r,0,0}).val*r*r*r;
            }
            return q;
        };
        const double coarse=integrate(8192), fine=integrate(16384);
        EXPECT_NEAR(coarse,fine,1e-6);
        EXPECT_NEAR(fine,double(z),1e-3);
        RecordProperty("population_Z"+std::to_string(z),std::to_string(fine));
    }
}
