// SPDX-License-Identifier: Apache-2.0
#include "gtest/gtest.h"
#include "../../src/Classes/QtaimIntegrationAdapters.h"

namespace {
using namespace cpplib;using namespace cpplib::qtaim;
const std::vector<BasinBoundary::Triangle> octa_triangles{{0,2,4},{2,1,4},{1,3,4},{3,0,4},{2,0,5},{1,2,5},{3,1,5},{0,3,5}};
std::vector<SurfacePoint> octaPoints(double radius=1,SurfacePoint center={}) {
    std::vector<SurfacePoint> p{{radius,0,0},{-radius,0,0},{0,radius,0},{0,-radius,0},{0,0,radius},{0,0,-radius}};for(auto& v:p)v+=center;return p;
}
BasinBoundary octaBoundary(SurfacePoint center={}) {const auto p=octaPoints(1,center);return {center,p,octa_triangles,42,7};}

BasinBoundary uBoundary(SurfacePoint nucleus) {
    std::vector<SurfacePoint> points;
    for(int z=0;z<=1;++z) for(int y=0;y<=3;++y) for(int x=0;x<=3;++x)
        points.push_back({double(x),double(y),double(z)});
    const auto filled=[](int x,int y){return x>=0&&x<3&&y>=0&&y<3&&(x!=1||y==0);};
    const auto index=[](int x,int y,int z){return SurfaceIndex(x+4*y+16*z);};
    constexpr int offsets[6][3]={{-1,0,0},{1,0,0},{0,-1,0},{0,1,0},{0,0,-1},{0,0,1}};
    constexpr unsigned corners[6][4]={{0,4,6,2},{1,3,7,5},{0,1,5,4},{2,6,7,3},{0,2,3,1},{4,5,7,6}};
    std::vector<BasinBoundary::Triangle> triangles;
    for(int y=0;y<3;++y)for(int x=0;x<3;++x)if(filled(x,y)) {
        for(size_t side=0;side<6;++side) {
            const auto& d=offsets[side];
            if(d[2]==0&&filled(x+d[0],y+d[1]))continue;
            std::array<SurfaceIndex,4> v{};
            for(size_t j=0;j<v.size();++j) {
                const auto bits=corners[side][j];
                v[j]=index(x+(bits&1),y+((bits>>1)&1),(bits>>2)&1);
            }
            triangles.push_back({v[0],v[1],v[2]});
            triangles.push_back({v[0],v[2],v[3]});
        }
    }
    return {nucleus,points,triangles};
}
}

TEST(QtaimIntegrationTest, SegmentParityReentersANonStarShapedShellAndHandlesBoundary) {
    const auto boundary=uBoundary({.5,1.3,.4});
    EXPECT_EQ(boundary.locateFromExterior(boundary.nucleus()),BasinPointLocation::Inside);
    EXPECT_EQ(boundary.locateAlongNucleusSegment({1.5,1.3,.4},true),BasinPointLocation::Outside);
    EXPECT_EQ(boundary.locateAlongNucleusSegment({2.5,1.3,.4},true),BasinPointLocation::Inside);
    EXPECT_EQ(boundary.locateAlongNucleusSegment({1,1.3,.4},true),BasinPointLocation::Boundary);
    EXPECT_LT(boundary.firstIntersection({1,0,0}).radius,1);
    const auto aligned=uBoundary({.5,1.5,.5});
    EXPECT_EQ(aligned.locateAlongNucleusSegment({2.5,1.5,.5},true),BasinPointLocation::Inside);
    const auto outside=uBoundary({1.5,1.3,.4});
    EXPECT_EQ(outside.locateFromExterior(outside.nucleus()),BasinPointLocation::Outside);
    EXPECT_EQ(outside.locateAlongNucleusSegment({2.5,1.3,.4},false),BasinPointLocation::Inside);
    EXPECT_EQ(octaBoundary().locateFromExterior({1,0,0}),BasinPointLocation::Boundary);
}

TEST(QtaimIntegrationTest, IntegratesToFirstExitAndRequiresTheNucleusInsideAClosedShell) {
    const auto rule = lebedevQuadrature(6);
    const auto prepared = prepareBasinIntegral(uBoundary({.5, 1.3, .4}), rule);
    ASSERT_EQ(prepared.status, IntegrationStatus::Success);
    const auto nodes = rule.nodes();
    const auto exit = std::find_if(nodes.begin(), nodes.end(),
        [](const auto& node) { return node.direction == SurfacePoint{1, 0, 0}; });
    ASSERT_NE(exit, nodes.end());
    EXPECT_NEAR(prepared.rays[exit - nodes.begin()].radius, .5, 1e-12);
    const auto value = integrateDensity(prepared, [](const SurfacePoint&) { return 1.; }, 8);
    EXPECT_EQ(value.status, IntegrationStatus::Success);
    EXPECT_NEAR(value.population, prepared.volume, 1e-12);
    const auto outside = prepareBasinIntegral(uBoundary({1.5, 1.3, .4}), rule);
    EXPECT_EQ(outside.status, IntegrationStatus::NucleusOutside);
    EXPECT_TRUE(std::isnan(outside.volume));
}

TEST(QtaimIntegrationTest, SegmentParityCountsBothSheetsOfAnIntersectingShell) {
    auto points=octaPoints();
    const auto other=octaPoints(1,{1.4,0,0});
    points.insert(points.end(),other.begin(),other.end());
    auto triangles=octa_triangles;
    for(auto t:octa_triangles) {
        for(auto& v:t)v+=6;
        triangles.push_back(t);
    }
    const BasinBoundary boundary({},points,triangles);
    EXPECT_EQ(boundary.locateAlongNucleusSegment({.7,.02,.03},true),BasinPointLocation::Outside);
    EXPECT_EQ(boundary.locateAlongNucleusSegment({1.4,.02,.03},true),BasinPointLocation::Inside);
}

TEST(QtaimIntegrationTest, ClosedBoundaryCanExcludeZeroAreaFacetsFromRays) {
    auto points=octaPoints();
    points.push_back(points[0]);
    auto triangles=octa_triangles;
    triangles[0]={0,6,4};
    triangles[4]={2,6,5};
    triangles.push_back({6,2,4});
    triangles.push_back({6,0,5});
    EXPECT_THROW((BasinBoundary({},points,triangles)),std::invalid_argument);
    const BasinBoundary boundary({},points,triangles,0,0,true,1e-10,true);
    EXPECT_DOUBLE_EQ(boundary.signedMeshVolume(),octaBoundary().signedMeshVolume());
    const SurfacePoint ray{.3,.4,std::sqrt(.75)};
    const auto hit=boundary.firstIntersection(ray);
    EXPECT_EQ(hit.status,BoundaryHitStatus::Hit);
    EXPECT_EQ(hit.triangle,8u);
    EXPECT_DOUBLE_EQ(hit.radius,octaBoundary().firstIntersection(ray).radius);
    triangles.erase(triangles.begin());
    EXPECT_THROW((BasinBoundary({},points,triangles,0,0,true,1e-10,true)),std::invalid_argument);
}

TEST(QtaimIntegrationTest, GaussLegendreIntegratesPolynomialsWithTheMappedWeights) {
    for(size_t order:{size_t{1},size_t{3},size_t{8},size_t{32}}){const auto rule=gaussLegendre01(order);
        for(size_t degree=0;degree<2*order;++degree){double value=0;for(auto n:rule){EXPECT_GT(n.x,0);EXPECT_LT(n.x,1);EXPECT_GT(n.weight,0);value+=n.weight*std::pow(n.x,int(degree));}
            EXPECT_NEAR(value,1./(degree+1),2e-14)<<order<<":"<<degree;}}
}
TEST(QtaimIntegrationTest, LebedevRulesHavePhysicalSolidAngleAndExpectedMoments) {
    const double pi=std::numbers::pi;
    for(size_t count:{size_t{6},size_t{14},size_t{26}}){const auto rule=lebedevQuadrature(count);ASSERT_EQ(rule.nodes().size(),count);double total=0,x2=0,x=0;
        for(auto n:rule.nodes()){total+=n.weight;x2+=n.weight*n.direction[0]*n.direction[0];x+=n.weight*n.direction[0];}
        EXPECT_NEAR(total,4*pi,1e-13);EXPECT_NEAR(x2,4*pi/3,1e-13);EXPECT_NEAR(x,0,1e-14);
        if(count==26){double xyz=0,x6=0;for(auto n:rule.nodes()){xyz+=n.weight*std::pow(n.direction[0]*n.direction[1]*n.direction[2],2);x6+=n.weight*std::pow(n.direction[0],6);}
            EXPECT_NEAR(xyz,4*pi/105,1e-14);EXPECT_NEAR(x6,4*pi/7,1e-13);}}
}

TEST(QtaimIntegrationTest, LebedevRulesIntegrateMixedMomentsAndDefaultToLebedev53Gauss12) {
    const auto prepared = prepareBasinIntegral(octaBoundary());
    ASSERT_EQ(prepared.status, IntegrationStatus::Success);
    EXPECT_EQ(prepared.rays.size(), 974u);
    const auto integral = integrateDensity(prepared, [](const SurfacePoint&) { return 1.; });
    ASSERT_EQ(integral.status, IntegrationStatus::Success);
    EXPECT_EQ(integral.radial_order, 12u);
    EXPECT_EQ(integral.evaluations, 974u * 12u);
    for (const auto [count, degree] : std::array<std::pair<size_t, int>, 7>{{
        {110, 17}, {194, 23}, {302, 29}, {434, 35}, {590, 41}, {770, 47}, {974, 53}}}) {
        const auto rule = lebedevQuadrature(count);
        ASSERT_EQ(rule.nodes().size(), count);
        double even = 0, odd = 0;
        for (const auto& node : rule.nodes()) {
            const auto xyz = node.direction;
            const double term = node.weight * std::pow(xyz[0], degree - 3) * xyz[1] * xyz[1];
            even += term;
            odd += term * xyz[2];
        }
        EXPECT_NEAR(even, 4 * std::numbers::pi / (degree * (degree - 2)), 2e-14) << count;
        EXPECT_NEAR(odd, 0, 2e-14) << count;
    }
}
TEST(QtaimIntegrationTest, ClosestPositiveIntersectionWinsRegardlessOfTriangleOrderAndEdgeTies) {
    auto p=octaPoints(2);const auto inner=octaPoints();p.insert(p.end(),inner.begin(),inner.end());auto triangles=octa_triangles;
    for(auto t:octa_triangles){for(auto& v:t)v+=6;triangles.push_back(t);}const BasinBoundary boundary({},p,triangles);
    for(auto d:std::vector<SurfacePoint>{{1,0,0},{0,-1,0},{1/std::sqrt(3.),1/std::sqrt(3.),1/std::sqrt(3.)}}){const auto hit=boundary.firstIntersection(d);
        ASSERT_EQ(hit.status,BoundaryHitStatus::Hit);EXPECT_NEAR(hit.radius,1/(std::abs(d[0])+std::abs(d[1])+std::abs(d[2])),1e-13);}
    EXPECT_EQ(boundary.firstIntersection({1,0,0},0).status,BoundaryHitStatus::BudgetExceeded);
}
TEST(QtaimIntegrationTest, ConstantPhysicalDensityUsesTheCorrectRadialJacobianAndNoExtraFourPi) {
    const auto prepared=prepareBasinIntegral(octaBoundary(),lebedevQuadrature(26));ASSERT_EQ(prepared.status,IntegrationStatus::Success);
    const auto value=integrateDensity(prepared,[](const SurfacePoint&){return TripleDouble(1/(4*std::numbers::pi));},3);
    ASSERT_EQ(value.status,IntegrationStatus::Success);EXPECT_NEAR(value.population,prepared.volume/(4*std::numbers::pi),1e-14);
    EXPECT_EQ(value.evaluations,26u*3);EXPECT_NEAR(value.volume,prepared.volume,1e-14);
}
TEST(QtaimIntegrationTest, AngularRefinementConvergesToAnalyticPolyhedralVolumeAndPopulation) {
    const SurfacePoint center{11,-7,3};const auto boundary=octaBoundary(center);
    const auto coarse=prepareBasinIntegral(boundary,productSphereQuadrature(16,32));const auto fine=prepareBasinIntegral(boundary,productSphereQuadrature(128,256));
    const auto field=[&](const SurfacePoint& p){const auto d=p-center;return 1+d.rSq();};const auto q=integrateDensity(fine,field,5);
    EXPECT_NEAR(boundary.signedMeshVolume(),4./3,1e-14);EXPECT_LT(std::abs(fine.volume-4./3),std::abs(coarse.volume-4./3));
    EXPECT_NEAR(fine.volume,4./3,1e-3);ASSERT_EQ(q.status,IntegrationStatus::Success);EXPECT_NEAR(q.population,4./3+2./5,1e-3);
    RecordProperty("angular_volume_error",std::to_string(std::abs(fine.volume-4./3)));
}
TEST(QtaimIntegrationTest, MissingRayAndBudgetsNeverReturnAPartialPopulation) {
    auto faces=octa_triangles;faces.erase(faces.begin());const auto p=octaPoints();const BasinBoundary open({},p,faces,0,0,false);
    const double a=1/std::sqrt(3.);const AngularQuadrature directions({{{a,a,a},2*std::numbers::pi},{{-a,-a,-a},2*std::numbers::pi}});
    const auto prepared=prepareBasinIntegral(open,directions);EXPECT_EQ(prepared.status,IntegrationStatus::MissingBoundary);EXPECT_EQ(prepared.missing_rays,1u);
    size_t calls=0;const auto failed=integrateDensity(prepared,[&](const SurfacePoint&){++calls;return 1.;});EXPECT_EQ(calls,0u);EXPECT_TRUE(std::isnan(failed.population));
    const auto valid=prepareBasinIntegral(octaBoundary(),lebedevQuadrature(6));const auto limited=integrateDensity(valid,[](const SurfacePoint&){return 1.;},8,nullptr,47);
    EXPECT_EQ(limited.status,IntegrationStatus::EvaluationLimit);EXPECT_EQ(limited.evaluations,0u);EXPECT_TRUE(std::isnan(limited.population));
    EXPECT_EQ(prepareBasinIntegral(octaBoundary(),lebedevQuadrature(6),nullptr,1).status,IntegrationStatus::RayBudgetExceeded);
    const auto bad=integrateDensity(valid,[](const SurfacePoint&){return std::numeric_limits<double>::quiet_NaN();},3);
    EXPECT_EQ(bad.status,IntegrationStatus::InvalidField);EXPECT_TRUE(std::isnan(bad.population));
}
TEST(QtaimIntegrationTest, RadialConvergenceIsSeparateFromAngularAndReusesTheBoundary) {
    const auto prepared=prepareBasinIntegral(octaBoundary(),lebedevQuadrature(26));RadialConvergenceOptions options;options.orders={3,5,8};options.absolute=1e-12;options.relative=1e-12;
    const auto result=integrateDensityConverged(prepared,[](const SurfacePoint&){return 2.;},options);
    ASSERT_EQ(result.status,IntegrationStatus::Success);EXPECT_EQ(result.levels.size(),3u);EXPECT_NEAR(result.levels.back().population,2*prepared.volume,1e-13);
    options.orders={1,2,3};options.absolute=1e-16;options.relative=0;
    const auto not_converged=integrateDensityConverged(prepared,[](const SurfacePoint& p){return std::exp(p.r());},options);
    EXPECT_EQ(not_converged.status,IntegrationStatus::RadialNotConverged);
}
TEST(QtaimIntegrationTest, SharedAndIndependentAdaptersPreserveSkewPeriodicImages) {
    const geometry::Cell<double> cell(2,2.2,2.4,80,75,70);const SurfacePoint fractional{.97,.13,.91};voronoi::VoronoiPipeline pipeline;
    pipeline.build({fractional},cell,7.,true);SamplingConfig sampling;sampling.hm=sampling.he=.7;
    auto shared=initializeSurface(pipeline.context,cell,{42},sampling,0);const BasinCenter center{42,cell.fracToCart()*fractional};
    const auto independent=makeIndependentBasins(shared,std::vector<BasinCenter>{center});const auto a=makeBasinBoundary(shared,center),b=makeBasinBoundary(independent,42);
    EXPECT_NEAR(a.signedMeshVolume(),cell.fracToCart().Det(),1e-10);const auto rule=productSphereQuadrature(8,16);
    for(auto n:rule.nodes()){const auto x=a.firstIntersection(n.direction),y=b.firstIntersection(n.direction);ASSERT_EQ(x.status,BoundaryHitStatus::Hit);ASSERT_EQ(y.status,BoundaryHitStatus::Hit);EXPECT_NEAR(x.radius,y.radius,1e-12);}
}
TEST(QtaimIntegrationTest, WorkerPoolAndSerialHaveIdenticalReductionAndSnapshotOwnership) {
    const auto boundary=octaBoundary();const auto rule=productSphereQuadrature(12,24);voronoi::WorkerPool pool(4);
    const auto serial=prepareBasinIntegral(boundary,rule),parallel=prepareBasinIntegral(boundary,rule,&pool);
    EXPECT_EQ(serial.angular->nodes().data(),rule.nodes().data());EXPECT_EQ(parallel.angular->nodes().data(),rule.nodes().data());
    EXPECT_DOUBLE_EQ(serial.volume,parallel.volume);const auto field=[](const SurfacePoint& p){return std::exp(-p.rSq());};
    const auto a=integrateDensity(serial,field,12),b=integrateDensity(parallel,field,12,&pool);EXPECT_DOUBLE_EQ(a.population,b.population);EXPECT_EQ(a.evaluations,b.evaluations);
}
TEST(QtaimIntegrationTest, RejectsInvalidQuadratureOpenDefaultBoundaryAndBoundaryCentre) {
    EXPECT_THROW(gaussLegendre01(0),std::invalid_argument);
    EXPECT_THROW(AngularQuadrature(std::vector<AngularNode>{{{1,0,0},1}}),std::invalid_argument);
    EXPECT_THROW(lebedevQuadrature(50),std::invalid_argument);
    auto faces=octa_triangles;faces.pop_back();const auto points=octaPoints();
    EXPECT_THROW((BasinBoundary({},points,faces)),std::invalid_argument);
    EXPECT_THROW((BasinBoundary({1,0,0},points,octa_triangles)),std::invalid_argument);
    EXPECT_THROW(octaBoundary().firstIntersection({2,0,0}),std::invalid_argument);
    auto prepared=prepareBasinIntegral(octaBoundary(),lebedevQuadrature(6));prepared.rays[0].radius=0;
    EXPECT_THROW(integrateDensity(prepared,[](const SurfacePoint&){return 1.;}),std::invalid_argument);
}
