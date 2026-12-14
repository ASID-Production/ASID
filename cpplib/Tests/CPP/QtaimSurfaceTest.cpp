// SPDX-License-Identifier: Apache-2.0
#include "gtest/gtest.h"
#include "../../src/Classes/QtaimSurface.h"
#include "../../src/Classes/QtaimDiagnostics.h"

#include <thread>
#include <type_traits>

namespace {
using namespace cpplib::qtaim;
using Cell=cpplib::geometry::Cell<double>;

void equalPoint(const SurfacePoint& a,const SurfacePoint& b) {
    for (int i=0;i<3;++i) EXPECT_NEAR(a[i],b[i],1e-12);
}

SurfaceState simpleState() {
    SurfaceBuilder builder({10,20});
    builder.addVertex({1,0,0}); builder.addVertex({1,1,0}); builder.addVertex({1,0,1});
    const auto face=builder.addInterface(10,20,{});
    builder.addTriangle(face,{{{0,{}},{1,{}},{2,{}}}});
    return builder.finish(Cell(4,4,4,90,90,90),7);
}
}

TEST(QtaimSurfaceTest, CanonicalInterfacesPreserveOrientationAndPeriodicFrame) {
    const auto original=canonicalInterface(42,9,{1,-2,0});
    const auto reciprocal=canonicalInterface(9,42,{-1,2,0});
    EXPECT_EQ(original.key,reciprocal.key);
    EXPECT_EQ(original.orientation,Orientation::Reverse);
    EXPECT_EQ(original.rebase,(LatticeShift{-1,2,0}));
    EXPECT_EQ(reciprocal.orientation,Orientation::Forward);
    EXPECT_EQ(reciprocal.rebase,LatticeShift{});
    EXPECT_EQ(canonicalInterface(42,42,{-1,0,0}).key,
              canonicalInterface(42,42,{1,0,0}).key);
    EXPECT_THROW((void)canonicalInterface(42,42,{}),std::invalid_argument);
    EXPECT_THROW((void)canonicalInterface(42,9,{std::numeric_limits<int32_t>::min(),0,0}),
                 std::overflow_error);
    EXPECT_THROW((void)canonicalInterface(9,42,{std::numeric_limits<int32_t>::min(),0,0}),
                 std::overflow_error);
}

TEST(QtaimSurfaceTest, OneInterfaceIsUsedByTwoBasinsIncludingSelfImages) {
    const StableAtomId big=uint64_t{1}<<40;
    SurfaceBuilder builder({big,9});
    const auto id=builder.addInterface(big,9,{1,0,0});
    EXPECT_EQ(id,builder.addInterface(9,big,{-1,0,0}));
    const auto other=builder.addInterface(big,9,{});
    EXPECT_NE(id,other);
    const auto self=builder.addInterface(big,big,{1,0,0});
    EXPECT_EQ(self,builder.addInterface(big,big,{-1,0,0}));
    auto state=builder.finish(Cell(4,4,4,90,90,90));
    const auto& topology=*state.topology();
    ASSERT_EQ(topology.surfaces.size(),3u);
    ASSERT_EQ(topology.basins[0].atom,big);
    ASSERT_EQ(topology.basins[0].surfaces.size(),4u);
    ASSERT_EQ(topology.basins[1].surfaces.size(),2u);
    const auto& a=topology.basins[0].surfaces;
    EXPECT_EQ(a[0].surface,id);
    EXPECT_EQ(a[0].orientation,Orientation::Reverse);
    EXPECT_EQ(a[0].shift,(LatticeShift{1,0,0}));
    EXPECT_EQ(a[2].surface,self); EXPECT_EQ(a[3].surface,self);
    EXPECT_EQ(a[2].orientation,Orientation::Forward);
    EXPECT_EQ(a[3].orientation,Orientation::Reverse);
    EXPECT_EQ(a[2].shift,LatticeShift{});
    EXPECT_EQ(a[3].shift,(LatticeShift{-1,0,0}));
    EXPECT_THROW((void)builder.addVertex({}),std::logic_error);
}

TEST(QtaimSurfaceTest, SharedJunctionsHaveOneVertexAndOneEdge) {
    SurfaceBuilder builder({10,20,30});
    for (const SurfacePoint p : {SurfacePoint{0,0,0},{0,0,1},{1,0,0},{0,1,0},{-1,0,0}})
        builder.addVertex(p);
    const auto ab=builder.addInterface(10,20,{});
    const auto ac=builder.addInterface(10,30,{});
    const auto bc=builder.addInterface(20,30,{});
    builder.addTriangle(ab,{{{0,{}},{1,{}},{2,{}}}});
    builder.addTriangle(ac,{{{1,{}},{0,{}},{3,{}}}});
    builder.addTriangle(bc,{{{0,{}},{1,{}},{4,{}}}});
    const auto state=builder.finish(Cell(4,4,4,90,90,90));
    const auto& topology=*state.topology();
    EXPECT_EQ(topology.vertices.size(),5u);
    EXPECT_EQ(topology.edges.size(),7u);
    const auto shared=topology.triangles[0].edges[0].edge;
    EXPECT_EQ(shared,topology.triangles[1].edges[0].edge);
    EXPECT_EQ(shared,topology.triangles[2].edges[0].edge);
    EXPECT_EQ(topology.edges[shared].triangles.size(),3u);
    EXPECT_EQ(topology.vertices[0].surfaces,(std::vector<SurfaceIndex>{ab,ac,bc}));
    EXPECT_EQ(topology.triangles[0].edges[0].orientation,Orientation::Forward);
    EXPECT_EQ(topology.triangles[1].edges[0].orientation,Orientation::Reverse);
    for (const auto& basin:topology.basins) EXPECT_EQ(basin.surfaces.size(),2u);
}

TEST(QtaimSurfaceTest, PeriodicEdgesDeduplicateAndReconstructInSkewCell) {
    SurfaceBuilder builder({1,2});
    builder.addVertex({.1,.2,.3}); builder.addVertex({.4,.5,.6});
    builder.addVertex({.1,.7,.8}); builder.addVertex({.3,.8,.9});
    const auto face=builder.addInterface(1,2,{1,0,0});
    builder.addTriangle(face,{{{0,{}},{1,{1,0,0}},{2,{}}}});
    builder.addTriangle(face,{{{1,{3,-1,0}},{0,{2,-1,0}},{3,{2,-1,0}}}});
    const Cell cell(3,4,5,65,77,50);
    const auto state=builder.finish(cell);
    const auto& triangles=state.topology()->triangles;
    EXPECT_EQ(triangles[0].edges[0].edge,triangles[1].edges[0].edge);
    EXPECT_EQ(triangles[1].edges[0].shift,(LatticeShift{2,-1,0}));
    const auto& key=state.topology()->edges[triangles[0].edges[0].edge].key;
    EXPECT_EQ(key.shift,(LatticeShift{1,0,0}));
    equalPoint(state.position(triangles[0].vertices[1]),
               SurfacePoint{.4,.5,.6}+cell.fracToCart()*SurfacePoint{1,0,0});
    const auto translated=state.position(triangles[1].vertices[0])-
        state.position(triangles[0].vertices[1]);
    equalPoint(translated,cell.fracToCart()*SurfacePoint{2,-1,0});
}

TEST(QtaimSurfaceTest, TriangleCanUseDifferentImagesOfOneUniqueVertex) {
    SurfaceBuilder builder({5});
    builder.addVertex({0,0,0});
    const auto face=builder.addInterface(5,5,{0,0,1});
    builder.addTriangle(face,{{{0,{}},{0,{1,0,0}},{0,{0,1,0}}}});
    const auto state=builder.finish(Cell(3,4,5,90,90,90));
    EXPECT_EQ(state.topology()->vertices.size(),1u);
    EXPECT_EQ(state.topology()->edges.size(),3u);
    const auto& corners=state.topology()->triangles[0].vertices;
    EXPECT_NE(state.position(corners[0]),state.position(corners[1]));
}

TEST(QtaimSurfaceTest, DoubleBufferAcceptRejectAndIncompleteWrites) {
    auto state=simpleState();
    const auto old=state.geometry().position(0);
    EXPECT_THROW(state.writeTrial(0,{}),std::logic_error);
    state.beginIteration();
    EXPECT_THROW(state.beginIteration(),std::logic_error);
    state.writeTrial(0,{2,0,0},{1,0,0});
    equalPoint(state.geometry().position(0),old);
    EXPECT_THROW(state.writeTrial(0,{}),std::logic_error);
    EXPECT_THROW(state.acceptIteration(),std::logic_error);
    EXPECT_THROW((void)state.copyForFrame(state.cell(),8),std::logic_error);
    state.writeTrial(1,{2,1,0},{1,0,0}); state.writeTrial(2,{2,0,1},{1,0,0});
    state.acceptIteration();
    equalPoint(state.geometry().position(0),{2,0,0});
    equalPoint(state.geometry().normal(0),{1,0,0});
    state.beginIteration();
    state.writeTrial(0,{3,0,0});
    state.rejectIteration();
    equalPoint(state.geometry().position(0),{2,0,0});
    EXPECT_THROW(state.acceptIteration(),std::logic_error);
    state.beginIteration();
    state.writeTrial(0,{std::numeric_limits<double>::quiet_NaN(),0,0});
    state.writeTrial(1,{}); state.writeTrial(2,{});
    EXPECT_THROW(state.acceptIteration(),std::invalid_argument);
    equalPoint(state.geometry().position(0),{2,0,0});
    state.rejectIteration();
}

TEST(QtaimSurfaceTest, FramesShareTopologyButKeepIndependentCoordinates) {
    static_assert(!std::is_copy_constructible_v<SurfaceState>);
    const auto previous=simpleState();
    auto next=previous.copyForFrame(Cell(5,4,4,90,90,90),8);
    EXPECT_EQ(previous.topology(),next.topology());
    EXPECT_EQ(previous.frame(),7u); EXPECT_EQ(next.frame(),8u);
    next.beginIteration();
    for (SurfaceIndex i=0;i<next.geometry().size();++i)
        next.writeTrial(i,next.geometry().position(i)+SurfacePoint{.2,0,0});
    next.acceptIteration();
    equalPoint(previous.geometry().position(0),{1,0,0});
    equalPoint(next.geometry().position(0),{1.2,0,0});
    const PeriodicVertexRef ref{0,{1,0,0}};
    equalPoint(previous.position(ref),{5,0,0}); equalPoint(next.position(ref),{6.2,0,0});
}

TEST(QtaimSurfaceTest, DisjointWorkerWritesUseOneBufferWithoutNestedPool) {
    auto state=simpleState();
    state.beginIteration();
    {
        std::vector<std::jthread> workers;
        for (SurfaceIndex i=0;i<3;++i)
            workers.emplace_back([&,i] {state.writeTrial(i,{double(i),2,3});});
    }
    state.acceptIteration();
    for (SurfaceIndex i=0;i<3;++i) equalPoint(state.geometry().position(i),{double(i),2,3});
}

TEST(QtaimSurfaceTest, InvalidAssemblyIsRejectedBeforePublication) {
    EXPECT_THROW((void)SurfaceBuilder({1,1}),std::invalid_argument);
    EXPECT_THROW((void)SurfaceBuilder({}),std::invalid_argument);
    SurfaceBuilder builder({1,2});
    EXPECT_THROW((void)builder.addInterface(1,3,{}),std::invalid_argument);
    const auto face=builder.addInterface(1,2,{});
    builder.addVertex({0,0,0}); builder.addVertex({1,0,0}); builder.addVertex({0,1,0});
    EXPECT_THROW((void)builder.addTriangle(face,{{{0,{}},{0,{}},{2,{}}}}),std::invalid_argument);
    EXPECT_THROW((void)builder.addTriangle(face,{{{0,{}},{1,{}},{3,{}}}}),std::out_of_range);
    builder.addTriangle(face,{{{0,{}},{1,{}},{2,{}}}});
    const auto state=builder.finish(Cell(4,4,4,90,90,90));
    EXPECT_EQ(state.topology()->triangles.size(),1u);
}
