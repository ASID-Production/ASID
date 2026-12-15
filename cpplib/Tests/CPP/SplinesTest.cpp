#include "gtest/gtest.h"
#include "../../src/Classes/Splines.h"
#include "../../src/Classes/Reader.h"
#include <limits>

using cpplib::CubicSpline;
namespace {
double cubic(double r) { const auto t=r-1; return t*t*t-3*t+2; }
void checkCubic(const CubicSpline<>& spline, double r) {
    double f,g,h; spline.eval(r,f,g,h);
    EXPECT_NEAR(f,cubic(r),1e-11);
    EXPECT_NEAR(g,3*(r-1)*(r-1)-3,1e-10);
    EXPECT_NEAR(h,6*(r-1),1e-10);
}
}
// Inputs to the numeric kernel are trusted. File validation is covered by
// DensityParserTest; construction/evaluation here test the agreed HPC contract.
TEST(SplinesTest, TrustedConstructionPreservesBoundaryValues) {
    CubicSpline<> spline(1,2,1,{2,0});
    checkCubic(spline,1);
    checkCubic(spline,2);
}
TEST(SplinesTest, ConstantCoreHasZeroDerivatives) {
    CubicSpline<> spline(1,2,1,{2,0});
    for(double r:{0.0,1e-200,0.5,std::nextafter(1.0,0.0)}) {
        double f,g,h; spline.eval(r,f,g,h);
        EXPECT_DOUBLE_EQ(f,2); EXPECT_DOUBLE_EQ(g,0); EXPECT_DOUBLE_EQ(h,0);
    }
    double f,g,h; spline.eval(1,f,g,h);
    EXPECT_DOUBLE_EQ(f,2); // value is continuous; derivative uses the first interval
    EXPECT_NE(g,0);
}
TEST(SplinesTest, ArbitraryGridsReproduceCubicAndDerivatives) {
    for (const auto& knots : std::vector<std::vector<double>>{{1,2},{1,1.1,1.7,2},{1,1.25,1.5,1.75,2}}) {
        std::vector<double> values; for (double r:knots) values.push_back(cubic(r));
        CubicSpline<> spline(knots,values);
        for (double r:knots) checkCubic(spline,r);
        for (double r:{1.01,1.3,1.9,1.999999}) checkCubic(spline,r);
    }
}
TEST(SplinesTest, LogarithmicGridAndFinalIntervalSearch) {
    std::vector<double> values; for (int i=0;i<=4;++i) values.push_back(cubic(std::pow(2.0,i/4.0)));
    CubicSpline<> spline(1,2,4,values);
    checkCubic(spline,1.8);
    const double target=cubic(1.99);
    EXPECT_NEAR(spline.find_value(1,target),1.99,1e-12);
    double f,g,h; spline.eval(3,f,g,h); EXPECT_EQ(f,0); EXPECT_EQ(g,0); EXPECT_EQ(h,0);
}
TEST(SplinesTest, RadialHessianAndCenterLimit) {
    cpplib::RadialSpline spline(1,2,1,{2,0});
    auto center=spline.evaluate({0,0,0});
    EXPECT_DOUBLE_EQ(center.val,2);
    for (int i=0;i<3;++i) {
        EXPECT_EQ(center.grad[i],0);
        for (int j=0;j<3;++j) EXPECT_DOUBLE_EQ(center.hess.El(i,j),0);
    }
    const cpplib::RadialSpline::PointType p(1.1,0.4,0.2);
    const auto value=spline.evaluate(p);
    const double step=1e-5;
    for (int i=0;i<3;++i) {
        auto plus=p,minus=p; plus[i]+=step; minus[i]-=step;
        const auto vp=spline.evaluate(plus), vm=spline.evaluate(minus);
        EXPECT_NEAR(value.grad[i],(vp.val-vm.val)/(2*step),1e-8);
        for (int j=0;j<3;++j) {
            EXPECT_NEAR(value.hess.El(j,i),(vp.grad[j]-vm.grad[j])/(2*step),1e-8);
            EXPECT_NEAR(value.hess.El(i,j),value.hess.El(j,i),1e-12);
        }
    }
}
TEST(SplinesTest, ExplicitZeroNodeHasSmoothRadialCenter) {
    cpplib::RadialSpline radial;
    radial.spline.create({0,1,2},{2,1,0});
    const auto center=radial.evaluate({0,0,0});
    EXPECT_EQ(center.val,2);
    EXPECT_LT(center.hess.El(0,0),0);
    EXPECT_EQ(center.hess.El(0,0),center.hess.El(1,1));
    EXPECT_EQ(center.hess.El(1,1),center.hess.El(2,2));
}

TEST(SplinesTest, TinyRadiusDoesNotUnderflowToCenter) {
    cpplib::RadialSpline radial;
    radial.spline.create({0,1,2},{2,1,0});
    const auto value=radial.evaluate({1e-200,0,0});
    EXPECT_TRUE(std::isfinite(value.val));
    EXPECT_TRUE(std::isfinite(value.hess.El(0,0)));
    const auto center=radial.evaluate({0,0,0});
    for(int i=0;i<3;++i) EXPECT_NEAR(value.hess.El(i,i),center.hess.El(i,i),1e-12);
    EXPECT_NEAR(value.grad[0] / 1e-200, center.hess.El(0,0), 1e-12);
}


TEST(SplinesTest, IntervalLookupEvaluatesTheSamePolynomialAtAndBetweenKnots) {
    CubicSpline<> spline(1e-6, 20, 576, std::vector<double>(577, 0.));
    const auto logarithmic_knots = std::vector<double>(spline.knots().begin(), spline.knots().end());
    auto values = std::vector<double>{};
    const auto verify = [&](const std::vector<double>& knots) {
        values.clear();
        for (size_t i = 0; i < knots.size(); ++i)
            values.push_back(1. / (i + 1));
        spline.create(knots, values);
        const auto compare = [&](double r) {
            double value, derivative, curvature, indexed_value, indexed_derivative, indexed_curvature;
            spline.eval(r, value, derivative, curvature);
            spline.eval<true>(r, indexed_value, indexed_derivative, indexed_curvature);
            EXPECT_EQ(indexed_value, value) << r;
            EXPECT_EQ(indexed_derivative, derivative) << r;
            EXPECT_EQ(indexed_curvature, curvature) << r;
        };
        for (const auto r : knots) {
            compare(r);
            compare(std::nextafter(r, -std::numeric_limits<double>::infinity()));
            compare(std::nextafter(r, std::numeric_limits<double>::infinity()));
        }
        for (size_t i = 0; i < 8192; ++i) compare(knots.back() * (i / 8192.));
    };
    verify(logarithmic_knots);
    verify({0, 0.01, 0.012, 0.013, 1.5, 1.5001, 2.5, 7.3});
    verify({1, 2}); // Rebuilding with one interval must disable the old table.
}


TEST(SplinesTest, CompactHessianPreservesLinearAlgebra) {
    static_assert(sizeof(cpplib::TripleDouble::hess_type) == 6 * sizeof(double));
    const cpplib::SymmetricHessian packed{{1, 2, 3, 4, 5, 6}};
    using Matrix = cpplib::geometry::Matrix<double>;
    const Matrix full(Matrix::array_type{1, 2, 3, 2, 4, 5, 3, 5, 6});
    const cpplib::geometry::Point<double> v{.125, -.75, 1.5};
    EXPECT_EQ((packed * v).a, (full * v).a);
    for (size_t i = 0; i < 3; ++i)
        for (size_t j = 0; j < 3; ++j)
            EXPECT_EQ(packed.El(i,j), full.El(i,j));
    EXPECT_EQ(packed.EigenvaluesAndVectors().values, full.EigenvaluesAndVectors().values);
    cpplib::TripleDouble sample;
    sample.hess = packed;
    const auto sum = sample + sample;
    sample += sample;
    EXPECT_EQ(sample.hess.upper, sum.hess.upper);
    EXPECT_EQ(sample.hess.El(2,1), 10.);
}
