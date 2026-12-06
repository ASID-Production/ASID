// SPDX-License-Identifier: Apache-2.0
#include "gtest/gtest.h"
#include "../../src/Classes/Voronoi.h"
#include "../../src/Classes/VoronoiPolicies.h"

namespace {
using namespace cpplib;
using namespace cpplib::voronoi;
using Point=geometry::Point<double>;
using Cell=geometry::Cell<double>;
}

TEST(VoronoiMidpointTest, IncompletePeriodicRadiusIsRejectedBeforeFusionWhenValidationEnabled) {
    VoronoiPipeline pipeline;pipeline.config.validate_partition=true;
    EXPECT_THROW(pipeline.build(std::vector<Point>{{.1,.2,.3}},Cell(4,4.3,4.7,80,85,75),6.5,true),std::runtime_error);
    EXPECT_FALSE(pipeline.validatePartition().ok());
    EXPECT_EQ(pipeline.diagnostics().partition_failures,1u);
    EXPECT_THROW((void)pipeline.fuse(),std::logic_error);
    pipeline.build(std::vector<Point>{{.1,.2,.3}},Cell(4,4.3,4.7,80,85,75),9.,true);
    EXPECT_TRUE(pipeline.validatePartition().ok());
    EXPECT_NO_THROW((void)pipeline.fuse());
}

TEST(VoronoiMidpointTest, EarlyStoppingMatchesExhaustiveClippingAndRetainsDiagnostics) {
    const Cell cell(4,4,4,90,90,90);
    const std::vector<Point> points{{.12,.23,.34},{.71,.22,.31},{.21,.78,.24},{.3,.42,.83}};
    VoronoiPipeline fast,all;fast.config.collect_diagnostics=all.config.collect_diagnostics=true;
    fast.config.validate_partition=all.config.validate_partition=true;all.config.early_stopping=false;
    fast.build(points,cell,9.,true);all.build(points,cell,9.,true);
    EXPECT_TRUE(fast.validatePartition().ok());EXPECT_TRUE(all.validatePartition().ok());
    for(size_t i=0;i<points.size();++i)EXPECT_NEAR(fast.cell(i).meta.volume,all.cell(i).meta.volume,1e-7);
    EXPECT_GT(fast.diagnostics().clipped,0u);
    EXPECT_LT(fast.diagnostics().candidates,all.diagnostics().candidates);
}

TEST(VoronoiMidpointTest, EqualProfilesUseMidpointsWithoutDensityQueriesOrLookupRows) {
    const Cell cell(6,4,5,90,90,90);
    const std::vector<Point> nuclei{{.1,.5,.5},{.6,.5,.5}};
    const std::vector<RadialSpline> profiles{{1,2,1,{2,0}}};
    PairDensityPlanePolicy policy(profiles,{0,0});
    PairMinimumScratch scratch;
    for (double distance : {1.5, 3., 6.}) {
        const auto cut=policy.locate(0,1,distance,scratch);
        EXPECT_TRUE(cut.hasInteriorCut(distance));
        EXPECT_DOUBLE_EQ(cut.distance,distance*.5);
        EXPECT_EQ(cut.evaluations,0u);
        EXPECT_EQ(cut.source,MinimumSource::Midpoint);
        EXPECT_EQ(policy.lowerBound(0,1,distance*distance),distance*.5);
    }
    EXPECT_TRUE(scratch.cache.empty());

    VoronoiPipeline paired,midpoint;
    paired.buildWithPlanePolicy(nuclei,cell,12.,policy);
    midpoint.build(nuclei,cell,12.,true);
    EXPECT_TRUE(paired.validatePartition().ok());
    EXPECT_EQ(policy.preparationDiagnostics().computed_nodes,0u);
    EXPECT_EQ(policy.preparationDiagnostics().built_intervals,0u);
    EXPECT_EQ(policy.preparationDiagnostics().profile_evaluations,0u);
    for (size_t i=0;i<nuclei.size();++i)
        EXPECT_NEAR(paired.cell(i).meta.volume,midpoint.cell(i).meta.volume,1e-8);
}

TEST(VoronoiMidpointTest, ShiftedSeedRebuildDoesNotReuseTheInitialPairPolicy) {
    const Cell cell(6,4,5,90,90,90);
    const std::vector<Point> nuclei{{.1,.5,.5},{.6,.5,.5}};
    const std::vector<RadialSpline> profiles{{1,2,1,{2,0}},{1,2,1,{8,0}}};
    PairDensityPlanePolicy policy(profiles,{0,1});
    VoronoiPipeline pipeline;
    auto rightmost=[&] {
        const auto& vertices=pipeline.cell(0).topo.vert;
        double x=-INFINITY;
        for(size_t i=0;i<vertices.size();++i) x=std::max(x,vertices.data()[i].pos[0]);
        return x;
    };

    pipeline.buildWithPlanePolicy(nuclei,cell,12.,policy);
    ASSERT_TRUE(policy.lookupSnapshot());
    EXPECT_EQ(policy.lookupSnapshot()->row(0,0),nullptr);
    EXPECT_EQ(policy.lookupSnapshot()->row(1,1),nullptr);
    EXPECT_NE(policy.lookupSnapshot()->row(0,1),nullptr);
    EXPECT_NEAR(rightmost(),.6+(7-std::sqrt(13.))/3,1e-8);
    // These seed coordinates represent a later rebuild, with a 0.50 Å inset.
    const std::vector<Point> seeds{{nuclei[0][0]+.5/6,.5,.5},{nuclei[1][0]-.5/6,.5,.5}};
    pipeline.build(seeds,cell,12.,true);
    EXPECT_NEAR(rightmost(),2.1,1e-8);
    EXPECT_TRUE(pipeline.validatePartition().ok());
}
