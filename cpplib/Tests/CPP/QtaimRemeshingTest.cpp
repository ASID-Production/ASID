// SPDX-License-Identifier: Apache-2.0
#include "gtest/gtest.h"
#include "../../src/Classes/QtaimInitialization.h"
#include "../../src/Classes/QtaimRemeshing.h"
using namespace cpplib;using namespace cpplib::qtaim;
namespace {
SurfaceState quad(SurfacePoint c,SurfacePoint d,bool periodic=false){
    SurfaceBuilder b({1,2});const auto face=b.addInterface(1,2,{});
    b.addVertex({-1,0,0},{VertexKind::FaceInterior,0},1);b.addVertex({1,0,0},{VertexKind::FaceInterior,0},1);
    b.addVertex(c,{VertexKind::FaceInterior,0},1);b.addVertex(d,{VertexKind::FaceInterior,0},1);
    if(periodic){b.addTriangle(face,{{{0,{}},{1,{-1,0,0}},{2,{}}}});b.addTriangle(face,{{{1,{-1,0,0}},{0,{}},{3,{}}}});}
    else{b.addTriangle(face,{{{0,{}},{1,{}},{2,{}}}});b.addTriangle(face,{{{1,{}},{0,{}},{3,{}}}});}
    return b.finish(geometry::Cell<double>(4,4,4,90,90,90));
}
MeshAdaptationOptions openOptions(){MeshAdaptationOptions o;o.require_closed_partition=false;o.collapse_fraction=0;o.max_rounds=1;return o;}
}

TEST(QtaimRemeshingTest, SpatialHashFindsUnconnectedPairsAndPeriodicSkewImages){
    SurfaceBuilder b({1,2});const geometry::Cell<double> cell(4,4.5,5,75,80,65);const auto cart=cell.fracToCart();
    const std::array<SurfacePoint,5> fractional{{{.99,.2,.3},{.01,.2,.3},{2.98,-.8,.3},{.4,.4,.4},{.4,.401,.4}}};
    for(auto p:fractional)b.addVertex(cart*p,{VertexKind::FaceInterior,0},1.);auto s=b.finish(cell);bool limited=false;const auto pairs=adaptation_detail::spatialPairs(s,.2,10000,limited);ASSERT_FALSE(limited);
    std::vector<EdgeKey> actual,expected;for(auto p:pairs)actual.push_back(p.placement);
    for(SurfaceIndex i=0;i<fractional.size();++i)for(SurfaceIndex j=i+1;j<fractional.size();++j)for(int x=-4;x<=4;++x)for(int y=-4;y<=4;++y)for(int z=-4;z<=4;++z){const LatticeShift shift{x,y,z};if((s.geometry().position(i)-s.position({j,shift})).r()<.2)expected.push_back({i,j,shift});}
    std::sort(actual.begin(),actual.end());std::sort(expected.begin(),expected.end());EXPECT_EQ(actual,expected);EXPECT_GT(actual.size(),0u);EXPECT_TRUE(s.topology()->edges.empty());
    limited=false;EXPECT_TRUE(adaptation_detail::spatialPairs(s,.2,1,limited).empty());EXPECT_TRUE(limited);
}

TEST(QtaimRemeshingTest, PreparationFlipOnlyModeNeverAddsOrMergesPoints){
    auto s=quad({-.99,.001,0},{-.99,-.001,0});auto options=openOptions();options.split_long_edges=false;const auto old=s.topology();const auto result=remeshSurface(s,options);
    EXPECT_EQ(result.splits,0u);EXPECT_EQ(result.collapses,0u);EXPECT_FALSE(result.changed());EXPECT_EQ(s.topology(),old);EXPECT_EQ(s.geometry().size(),4u);
}
TEST(QtaimRemeshingTest, PreparationCanFlipWithSplittingDisabled) {
    auto s=quad({0,.5,0},{0,-.5,0});
    auto options=openOptions();
    options.split_long_edges=false;
    options.maximum_shape_ratio=1.5;
    const auto result=remeshSurface(s,options);
    EXPECT_EQ(result.flips,1u);
    EXPECT_EQ(result.splits,0u);
    EXPECT_EQ(result.collapses,0u);
    EXPECT_EQ(s.geometry().size(),4u);
}
