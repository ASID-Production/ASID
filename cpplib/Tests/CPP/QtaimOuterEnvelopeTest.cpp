// SPDX-License-Identifier: Apache-2.0
#include "gtest/gtest.h"
#include "../../src/Classes/QtaimOuterEnvelope.h"

namespace {
using namespace cpplib;using namespace cpplib::qtaim;
IndependentBasins outerFixture(SurfacePoint spike) {
    auto top=std::make_shared<IndependentTopology>();top->shells.push_back({0,{},0,7,0,10});
    std::vector<SurfacePoint> p{{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1},spike};
    for(auto tri:std::array<std::array<SurfaceIndex,3>,10>{{{0,2,6},{2,4,6},{4,0,6},{2,1,4},{1,3,4},{3,0,4},{2,0,5},{1,2,5},{3,1,5},{0,3,5}}})top->triangles.push_back({tri,invalid_surface_index});
    for(SurfaceIndex i=0;i<7;++i){top->origins.push_back({i,{}});top->owners.push_back(0);top->target_spacing.push_back(.5);}independent_detail::adjacency(*top);return {top,p};
}
}
TEST(QtaimOuterEnvelopeTest, PreservesFartherSamplesWhenTheNearerFoldHidesThem) {
    auto state=outerFixture({-.5,-.5,-.5});const auto original=state.positions();const auto result=cleanOuterEnvelope(state);
    ASSERT_TRUE(result.usable())<<int(result.status);EXPECT_EQ(result.hidden_after,0u);EXPECT_TRUE(result.angular_after);
    for(SurfaceIndex i=0;i<original.size();++i)EXPECT_NE(std::find(result.new_to_old.begin(),result.new_to_old.end(),i),result.new_to_old.end())<<i;
    for(size_t i=0;i<state.positions().size();++i)if(result.new_to_old[i]!=invalid_surface_index)EXPECT_EQ(state.positions()[i],original[result.new_to_old[i]]);
}
TEST(QtaimOuterEnvelopeTest, DeletesOnlyTheVertexOrphanedByInteriorTriangleRemoval) {
    auto state=outerFixture({-.1,-.1,-.1});const auto result=cleanOuterEnvelope(state);ASSERT_TRUE(result.usable())<<int(result.status);
    EXPECT_NE(std::find(result.removed_source_vertices.begin(),result.removed_source_vertices.end(),6u),result.removed_source_vertices.end());
    for(SurfaceIndex i=0;i<6;++i)EXPECT_NE(std::find(result.new_to_old.begin(),result.new_to_old.end(),i),result.new_to_old.end());
    EXPECT_TRUE(result.angular_after);EXPECT_EQ(result.hidden_after,0u);EXPECT_GT(result.removed_triangles,0u);
}
TEST(QtaimOuterEnvelopeTest, BudgetFailureLeavesOriginalTopologyAndCoordinatesUntouched) {
    auto state=outerFixture({-.5,-.5,-.5});const auto p=state.positions();const auto generation=state.topology().generation;OuterEnvelopeOptions options;options.max_triangle_pairs=1;
    const auto result=cleanOuterEnvelope(state,options);EXPECT_EQ(result.status,StarCleanupStatus::IncompleteSearch);EXPECT_EQ(state.positions(),p);EXPECT_EQ(state.topology().generation,generation);
    options.max_triangle_pairs=10000;options.geometry.max_shell_vertices=6;
    EXPECT_EQ(cleanOuterEnvelope(state,options).status,StarCleanupStatus::IncompleteSearch);EXPECT_EQ(state.positions(),p);EXPECT_EQ(state.topology().generation,generation);
}
