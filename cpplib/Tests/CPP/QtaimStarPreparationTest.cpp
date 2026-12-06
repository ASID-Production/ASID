// SPDX-License-Identifier: Apache-2.0
#include "gtest/gtest.h"
#include "../../src/Classes/QtaimStarPreparation.h"

namespace {
using namespace cpplib;using namespace cpplib::qtaim;
IndependentBasins folded(SurfacePoint spike={-.05,.5,.5}) {
    auto top=std::make_shared<IndependentTopology>();top->shells.push_back({0,{},0,7,0,10});
    std::vector<SurfacePoint> p{{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1},spike};
    for(auto tri:std::array<std::array<SurfaceIndex,3>,10>{{{0,2,6},{2,4,6},{4,0,6},{2,1,4},{1,3,4},{3,0,4},{2,0,5},{1,2,5},{3,1,5},{0,3,5}}})top->triangles.push_back({tri,invalid_surface_index});
    for(SurfaceIndex i=0;i<7;++i){top->origins.push_back({i,{}});top->owners.push_back(0);top->target_spacing.push_back(.5);}
    independent_detail::adjacency(*top);return {top,p};
}
}
TEST(QtaimStarPreparationTest, RemovesOccludedVertexWithoutMovingRetainedSamplesAndClosesHole) {
    auto state=folded();const auto before=state.positions();ASSERT_GT(checkIndependentStar(state).hidden_count,0u);
    const auto result=cleanIndependentStar(state);ASSERT_TRUE(result.usable())<<int(result.status);EXPECT_GT(result.removed,0u);
    EXPECT_EQ(result.hidden_after,0u);EXPECT_TRUE(result.angular_after);ASSERT_EQ(result.new_to_old.size(),state.positions().size());
    for(size_t i=0;i<state.positions().size();++i)EXPECT_EQ(state.positions()[i],before[result.new_to_old[i]]);
    EXPECT_TRUE(independent_detail::closed(state.topology(),state.topology().shells[0]));
    const auto checked=checkIndependentStar(state);EXPECT_EQ(checked.hidden_count,0u);EXPECT_TRUE(checked.angular_coverage_valid);
}
TEST(QtaimStarPreparationTest, BudgetFailureDoesNotPublishPartialDeletion) {
    auto state=folded();const auto before=state.positions();StarCleanupOptions options;options.max_ray_tests=1;
    const auto result=cleanIndependentStar(state,options);EXPECT_EQ(result.status,StarCleanupStatus::IncompleteSearch);EXPECT_EQ(state.positions(),before);
}
TEST(QtaimStarPreparationTest, RefusesDeletionWhenRemainingDirectionsDoNotEncloseNucleus) {
    auto state=folded({-.5,-.5,-.5});const auto before=state.positions();const auto result=cleanIndependentStar(state);
    EXPECT_EQ(result.status,StarCleanupStatus::InsufficientCoverage);EXPECT_EQ(state.positions(),before);
}
TEST(QtaimStarPreparationTest, StablePreparationRequiresStarAfterTheFullOptimizationStep) {
    auto state=folded();const auto result=prepareStarForFusion(state,[](const SurfacePoint&){return TripleDouble(1);});
    ASSERT_EQ(result.status,StarPreparationStatus::Ready);ASSERT_EQ(result.rounds.size(),1u);EXPECT_EQ(result.rounds[0].optimization.iterations,1u);
    const auto checked=checkIndependentStar(state);EXPECT_EQ(checked.hidden_count,0u);EXPECT_TRUE(checked.angular_coverage_valid);
}
