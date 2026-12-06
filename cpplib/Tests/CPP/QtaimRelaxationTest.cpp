// SPDX-License-Identifier: Apache-2.0
#include "gtest/gtest.h"
#include "../../src/Classes/QtaimRelaxation.h"
using namespace cpplib;
using namespace cpplib::qtaim;
using Point=SurfacePoint;

TEST(QtaimRelaxationTest, QuinticTwoPointModelRetainsEndpointValueGradientAndCurvature) {
    using namespace relaxation_detail;
    const auto field=[](const Point& p) {
        const double x=p[0];TripleDouble f(5+x*x+x*x*x*x*x);
        f.grad={2*x+5*x*x*x*x,3,4};f.hess.El(0,0)=2+20*x*x*x;return f;
    };
    const FieldCache a{{.1,0,0},field({.1,0,0}),true},b{{.8,0,0},field({.8,0,0}),true};
    for(double t:{0.,.1,.5,.9,1.}) {
        const auto actual=twoPointGradient(a,b,t),expected=field(a.point+(b.point-a.point)*t).grad;
        for(size_t i=0;i<3;++i)EXPECT_NEAR(actual[i],expected[i],1e-11);
    }
}

TEST(QtaimRelaxationTest, TriangleIntersectionPrimitiveDistinguishesCrossingAndSeparatedPatches) {
    using Triangle=std::array<Point,3>;
    const Triangle a{Point{0,0,0},Point{1,0,0},Point{0,1,0}};
    const Triangle cross{Point{.2,.2,-1},Point{.2,.2,1},Point{.7,.2,0}};
    const Triangle away{Point{0,0,2},Point{1,0,2},Point{0,1,2}};
    const Triangle overlap{Point{.1,.1,0},Point{.6,.1,0},Point{.1,.6,0}};
    EXPECT_TRUE(relaxation_detail::intersects(a,cross));EXPECT_TRUE(relaxation_detail::intersects(a,overlap));
    EXPECT_FALSE(relaxation_detail::intersects(a,away));
}

TEST(QtaimRelaxationTest, ScalarMeshNewtonUsesDirectionalAnalyticDerivativesAndDamping) {
    using namespace relaxation_detail;
    RelaxationOptions options;Scratch scratch;TripleDouble value(20);
    value.grad={.45,.4,.3};value.hess.El(0,0)=3;value.hess.El(1,1)=2;value.hess.El(2,2)=1;
    const FieldCache cache{{.15,.2,.3},value,true};const Point normal=Point{1,2,3}/std::sqrt(14.);
    LocalModel model(cache,normal,options,scratch);model.linearize({normal,{},{}},1,scratch);
    const auto expected=normal*(-dot(cache.value.grad,normal)/dot(normal,cache.value.hess*normal));
    bool singular=false;const auto full=model.step(0,singular);EXPECT_FALSE(singular);
    const auto damped=model.step(3,singular);EXPECT_FALSE(singular);
    for(size_t k=0;k<3;++k){EXPECT_NEAR(full[k],expected[k],1e-13);EXPECT_NEAR(damped[k],expected[k]/4,1e-13);}
}
