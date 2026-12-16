#include "gtest/gtest.h"
#include "../../src/Classes/BaderOperator.h"
using namespace cpplib;
TEST(BaderRegressionTest, NewtonIsScaleInvariantAndHandlesSingularity) {
    for(double scale:{1e-100,1.0,1e100}) {
        CriticalPoint cp(CriticalPoint::TYPE::B,{0.01,0.02,0.03});
        TripleDouble value;
        value.hess.El(0,0)=2*scale; value.hess.El(1,1)=-3*scale; value.hess.El(2,2)=-4*scale;
        value.grad={0.02*scale,-0.06*scale,-0.12*scale}; cp.UpdateVal(value);
        EXPECT_NEAR(cp.NewtonRaphsonPredict().r(),0,1e-15);
        value.hess.El(2,2)=0; cp.UpdateVal(value);
        EXPECT_EQ(cp.NewtonRaphsonPredict().a,cp.pos_.a);
    }
}
TEST(BaderRegressionTest, RfoFollowsCriticalPointSignature) {
    for(auto type:{CriticalPoint::TYPE::B,CriticalPoint::TYPE::R,CriticalPoint::TYPE::C}) {
        CriticalPoint cp(type,{0,0,0}); TripleDouble value;
        const int positives=static_cast<int>(type);
        for(int i=0;i<3;++i) {value.grad[i]=0.01; value.hess.El(i,i)=i<positives?2:-2;}
        cp.UpdateVal(value); const auto step=cp.FindNextPosition();
        for(int i=0;i<3;++i) EXPECT_LT(step[i]*value.grad[i]*value.hess.El(i,i),0);
        EXPECT_LE(step.r(),CriticalPoint::MAX_STEP);
    }
    CriticalPoint nuclear(CriticalPoint::TYPE::N,{1,2,3});
    EXPECT_EQ(nuclear.FindNextPosition().a,nuclear.pos_.a);
}
TEST(BaderRegressionTest, RefinementConvergesWithIndependentNewtonBudget) {
    std::vector<RadialSpline> splines; splines.emplace_back(1,2,1,std::vector<double>{2,0});
    PointsSoA<double> psoa;
    psoa.cartesians={-3,-3,-3,3,3,3};
    psoa.addPoint({-1.5,0,0},0,0); psoa.addPoint({1.5,0,0},1,0);
    psoa.calculateSpatialIndexes(1);
    // A large RFO stopping threshold forces immediate exit; Newton must still converge.
    for(double stop:{1.0,1e-20}) {
        CriticalPoint cp(CriticalPoint::TYPE::B,{0.02,0.01,0.01});
        cp.UpdateVal(CriticalPoint::CalculateEDinPoint(cp.pos_,psoa,splines));
        EXPECT_TRUE(BaderOperator::OptimizePoint(cp,psoa,splines,stop));
        EXPECT_LT(cp.value_.getGradSq(),1e-12);
        EXPECT_LT(cp.pos_.r(),1e-6);
        EXPECT_EQ(cp.type_,CriticalPoint::TYPE::B);
    }
}
TEST(BaderRegressionTest, FlatFieldIsNotANuclearCriticalPoint) {
    PointsSoA<double> grid;
    CriticalPoint cp(CriticalPoint::TYPE::B, {0, 0, 0});
    EXPECT_FALSE(BaderOperator::OptimizePoint(cp, grid, {}, 1e-12));
}
TEST(BaderRegressionTest, DensityNeighborhoodDoesNotWrapIntoOtherRows) {
    PointsSoA<double> grid;
    grid.cartesians = {0, 0, 0, 1, 1, 1};
    grid.calculateSpatialIndexes(1);
    std::vector<uint32_t> cells;
    grid.forEachNeighborCell({0, 0, 0}, [&](auto cell) { cells.push_back(cell); });
    std::sort(cells.begin(), cells.end());
    EXPECT_EQ(cells, (std::vector<uint32_t>{0,1,2,3,4,5,6,7}));
    grid.cartesians = {0, 0, 0, 2000, 2000, 2000};
    EXPECT_THROW(grid.calculateSpatialIndexes(1), std::length_error);
}

namespace {
struct FindCPFixture {
    std::vector<RadialSpline> splines;
    PointsSoA<double> grid;
    FindCPFixture() {
        splines.emplace_back(1,2,1,std::vector<double>{2,0});
        grid.cartesians={-3,-4,-4,8*70+4,4,4};
        for (size_t i=0; i<70; ++i) {
            const double x=8.*i;
            grid.addPoint({x-1.5,0,0},static_cast<uint32_t>(2*i),0);
            grid.addPoint({x+1.5,0,0},static_cast<uint32_t>(2*i+1),0);
        }
        grid.calculateSpatialIndexes(1);
    }
    std::vector<CriticalPoint> seeds(size_t n) const {
        std::vector<CriticalPoint> points;
        for(size_t i=0;i<n;++i)
            points.emplace_back(CriticalPoint::TYPE::B, CriticalPoint::PointType{8.*(69-i)+.02,.01,.01});
        return points;
    }
};
void expectSamePoints(const std::vector<CriticalPoint>& a,const std::vector<CriticalPoint>& b) {
    ASSERT_EQ(a.size(),b.size());
    for(size_t i=0;i<a.size();++i) {
        EXPECT_EQ(a[i].type_,b[i].type_);
        EXPECT_EQ(a[i].pos_.a,b[i].pos_.a);
        EXPECT_EQ(a[i].value_.val,b[i].value_.val);
        EXPECT_EQ(a[i].value_.grad.a,b[i].value_.grad.a);
        EXPECT_EQ(a[i].value_.hess.upper, b[i].value_.hess.upper);
    }
}
}
TEST(BaderRegressionTest, FindCPWorkersPreserveCandidateAndPathOrder) {
    FindCPFixture fixture;
    auto initial=fixture.seeds(70);
    initial.insert(initial.begin()+10,CriticalPoint(CriticalPoint::TYPE::B,{0,3,0}));
    initial.push_back(initial.front()); // Equal coordinates before deduplication.
    auto expected=initial;
    // Reference the single-threaded loop with the same radius policy and stable compaction.
    size_t write=0;
    for(size_t i=0;i<expected.size();++i) {
        auto& cp=expected[i];
        cp.UpdateVal(CriticalPoint::CalculateEDinPoint<true>(cp.pos_,fixture.grid,fixture.splines));
        if(!BaderOperator::OptimizePoint(cp,fixture.grid,fixture.splines,1e-12)) continue;
        if(write!=i) expected[write]=std::move(cp);
        ++write;
    }
    expected.erase(expected.begin()+write,expected.end());
    ASSERT_EQ(expected.size(),71u);
    auto serial=initial;
    BaderOperator::OptimizeCriticalPoints(serial,fixture.grid,fixture.splines,1e-12);
    expectSamePoints(expected,serial);
    BaderOperator::deleteAllDublicates(expected,.05);
    ASSERT_EQ(expected.size(),70u);
    const auto expected_paths=BaderOperator::CalculateBondPaths<.02>(expected,fixture.grid,fixture.splines);
    ASSERT_EQ(expected_paths.size(),140u);
    size_t reference_index=0;
    for(const auto& cp:expected) {
        auto [a,b]=cp.CalculatePaths<.02>(fixture.grid,fixture.splines);
        for(const auto* path:{&a,&b}) {
            ASSERT_EQ(path->size(),expected_paths[reference_index].size());
            for(size_t k=0;k<path->size();++k) EXPECT_EQ((*path)[k].a,expected_paths[reference_index][k].a);
            ++reference_index;
        }
    }
    for(size_t count : {1u,2u,4u,8u}) {
        voronoi::WorkerPool pool(count);
        auto actual=initial;
        BaderOperator::OptimizeCriticalPoints(actual,fixture.grid,fixture.splines,1e-12,&pool);
        expectSamePoints(serial,actual);
        BaderOperator::deleteAllDublicates(actual,.05);
        expectSamePoints(expected,actual);
        const auto paths=BaderOperator::CalculateBondPaths<.02>(actual,fixture.grid,fixture.splines,&pool);
        ASSERT_EQ(paths.size(),expected_paths.size());
        for(size_t i=0;i<paths.size();++i) {
            ASSERT_EQ(paths[i].size(),expected_paths[i].size());
            for(size_t k=0;k<paths[i].size();++k) EXPECT_EQ(paths[i][k].a,expected_paths[i][k].a);
        }
        const auto report=pool.memoryReport();
        EXPECT_EQ(report.stages.at("findcp.optimize").maximum_active_workers,count);
        EXPECT_EQ(report.stages.at("findcp.paths").maximum_active_workers,count);
    }
}
TEST(BaderRegressionTest, FindCPWorkersHandleEmptySmallAndRejectedBatches) {
    FindCPFixture fixture;
    voronoi::WorkerPool pool(4);
    for(size_t n : {0u,1u,63u,64u,65u}) {
        auto serial=fixture.seeds(n), parallel=serial;
        BaderOperator::OptimizeCriticalPoints(serial,fixture.grid,fixture.splines,1e-12);
        BaderOperator::OptimizeCriticalPoints(parallel,fixture.grid,fixture.splines,1e-12,&pool);
        expectSamePoints(serial,parallel);
        ASSERT_EQ(serial.size(),n);
        const auto paths=BaderOperator::CalculateBondPaths<.02>(parallel,fixture.grid,fixture.splines,&pool);
        EXPECT_EQ(paths.size(),2*n);
    }
    std::vector<CriticalPoint> rejected(64,CriticalPoint(CriticalPoint::TYPE::B,{0,3,0}));
    BaderOperator::OptimizeCriticalPoints(rejected,fixture.grid,fixture.splines,1e-12,&pool);
    EXPECT_TRUE(rejected.empty());
    EXPECT_TRUE(BaderOperator::CalculateBondPaths<.02>(rejected,fixture.grid,fixture.splines,&pool).empty());
}

TEST(BaderRegressionTest, FindCPFastFieldMatchesRobustRadiusAtSplineBoundaries) {
    std::vector<RadialSpline> splines;
    splines.emplace_back(1, 2, 4, std::vector<double>{3, 2, 1, .3, 0});
    PointsSoA<double> grid;
    grid.cartesians = {-3, -3, -3, 3, 3, 3};
    grid.addPoint({0, 0, 0}, 0, 0);
    grid.calculateSpatialIndexes(3);
    const auto compare = [&](const CriticalPoint::PointType& p) {
        const auto expected = CriticalPoint::CalculateEDinPoint(p, grid, splines);
        const auto actual = CriticalPoint::CalculateEDinPoint<true>(p, grid, splines);
        const auto close = [](double a, double b) {
            EXPECT_LE(std::abs(a-b), 1e-10 * std::abs(a));
        };
        close(expected.val, actual.val);
        for (size_t j = 0; j < 3; ++j) close(expected.grad[j], actual.grad[j]);
        for (size_t j = 0; j < expected.hess.upper.size(); ++j)
            close(expected.hess.upper[j], actual.hess.upper[j]);
    };
    for (double knot : splines[0].spline.knots()) {
        compare({std::nextafter(knot, 0.), 0, 0});
        compare({knot, 0, 0});
        compare({std::nextafter(knot, 3.), 0, 0});
    }
    compare({1.1, .4, .2});
    splines[0].spline.create({0, 1, 2}, {2, 1, 0});
    compare({1e-200, 0, 0});
    EXPECT_NE(CriticalPoint::CalculateEDinPoint<true>({1e-200, 0, 0}, grid, splines).grad[0], 0);
    const geometry::Cell<double> cell(2.7, 3.4, 4.1, 65, 77, 50);
    grid = {};
    grid.initializeWithPeriodicImages({{.08, .3, .2}, {.93, .38, .1}},
        std::vector<uint32_t>{0, 0}, cell.fracToCart(), cell.cartToFrac(), 2);
    for (double x : {0., 1e-10, 1. - 1e-10, 1.})
        compare(cell.fracToCart() * CriticalPoint::PointType{x, .31, .19});
}

TEST(BaderRegressionTest, FindCPGradientPathsMatchFullFieldTracing) {
    FindCPFixture fixture;
    auto points = fixture.seeds(1);
    BaderOperator::OptimizeCriticalPoints(points, fixture.grid, fixture.splines, 1e-12);
    ASSERT_EQ(points.size(), 1u);
    const auto& cp = points.front();
    const auto shift = cp.GradientPathInitVector(.02);
    const auto trace = [&](auto point) {
        std::vector<CriticalPoint::PointType> path{point};
        auto grad = CriticalPoint::CalculateEDinPoint(point, fixture.grid, fixture.splines).grad;
        for (size_t i = 0; i < 249; ++i) {
            const auto norm = grad.r();
            if (norm == 0 || !std::isfinite(norm)) break;
            const auto next = point + grad * (1 / norm) * .02;
            const auto next_grad = CriticalPoint::CalculateEDinPoint(next, fixture.grid, fixture.splines).grad;
            if (CriticalPoint::PointType::Scalar(grad, next_grad) <= 0) break;
            path.push_back(next);
            point = next;
            grad = next_grad;
        }
        return path;
    };
    const auto [positive, negative] = cp.CalculatePaths<.02>(fixture.grid, fixture.splines);
    const auto compare = [](const auto& reference, const auto& actual) {
        ASSERT_GT(reference.size(), 1u);
        ASSERT_EQ(reference.size(), actual.size());
        for (size_t i = 0; i < reference.size(); ++i)
            EXPECT_LE((reference[i] - actual[i]).r(), 1e-3);
    };
    compare(trace(cp.pos_ + shift), positive);
    compare(trace(cp.pos_ - shift), negative);
}
