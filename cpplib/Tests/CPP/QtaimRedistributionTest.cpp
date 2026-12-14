// SPDX-License-Identifier: Apache-2.0
#include "gtest/gtest.h"
#include "../../src/Classes/QtaimInitialization.h"
using namespace cpplib;using namespace cpplib::qtaim;
namespace {
SurfaceState rawRedistributionCube(){const geometry::Cell<double> cell(2,2,2,90,90,90);voronoi::VoronoiPipeline pipeline;pipeline.build({{.5,.5,.5}},cell,3.5,true);
    SamplingConfig config;config.bulk_spacing=.6;config.geometric_preparation_iterations=0;return initializeSurface(pipeline.context,cell,{42},config);}
}
TEST(QtaimRedistributionTest, SinglePublishedGeometryOnlyPassRespectsHalfNeighborBound) {
    auto state=rawRedistributionCube();auto before=state.geometry();const auto topology=state.topology();GeometryRedistributionOptions options;
    options.maximum_edge=.6;options.maximum_shape_ratio=5;size_t seen=0;
    options.observer=[&](size_t micro,const SurfaceState& current){++seen;EXPECT_EQ(micro,seen);EXPECT_FALSE(current.iterationOpen());
        std::vector<double> nearest(current.geometry().size(),INFINITY);for(const auto& e:topology->edges){const auto delta=before.position(e.key.b)+current.cell().fracToCart()*SurfacePoint{double(e.key.shift[0]),double(e.key.shift[1]),double(e.key.shift[2])}-before.position(e.key.a);
            nearest[e.key.a]=std::min(nearest[e.key.a],delta.r());nearest[e.key.b]=std::min(nearest[e.key.b],delta.r());}
        for(size_t i=0;i<current.geometry().size();++i){const double d=(current.geometry().position(i)-before.position(i)).r();if(d>0)EXPECT_LT(d,.5*nearest[i]);
            if(topology->constraints[i].kind==VertexKind::JunctionNode)EXPECT_EQ(current.geometry().position(i),before.position(i));}
        EXPECT_TRUE(validateInitialMesh(current).ok());before=current.geometry();};
    const auto result=redistributeGeometry(state,options);EXPECT_EQ(result.publications,1u);EXPECT_EQ(seen,1u);EXPECT_GT(result.updates,0u);RecordProperty("updates",result.updates);RecordProperty("maximum_step_fraction",result.maximum_step_fraction);EXPECT_LT(result.maximum_step_fraction,.5);EXPECT_EQ(topology,state.topology());
    EXPECT_TRUE(validateInitialMesh(state).ok());EXPECT_LE(validateInitialMesh(state).maximum_triangle_edge_ratio,5*(1+1e-10));
}
TEST(QtaimRedistributionTest, ConstructionPreparesFiveFacePassesAndParallelResultsMatch) {
    const geometry::Cell<double> cell(3,3.2,3.4,85,92,80);voronoi::VoronoiPipeline pipeline;pipeline.build({{.2,.3,.4},{.7,.6,.5}},cell,6.,true);
    SamplingConfig config;config.bulk_spacing=.8;size_t serial_calls=0;config.preparation_observer=[&](size_t i,const SurfaceState& current){EXPECT_EQ(i,++serial_calls);EXPECT_FALSE(current.iterationOpen());};
    const auto serial=initializeSurface(pipeline.context,cell,{1,2},config);EXPECT_EQ(serial_calls,5u);
    size_t parallel_calls=0;config.preparation_observer=[&](size_t i,const SurfaceState&){EXPECT_EQ(i,++parallel_calls);};voronoi::WorkerPool pool(4);
    const auto other=initializeSurface(pipeline.context,cell,{1,2},config,0,&pool);EXPECT_EQ(parallel_calls,5u);ASSERT_EQ(serial.geometry().size(),other.geometry().size());
    for(size_t i=0;i<serial.geometry().size();++i)EXPECT_EQ(serial.geometry().position(i),other.geometry().position(i));
    EXPECT_TRUE(validateInitialMesh(serial).ok());EXPECT_TRUE(validateInitialMesh(other).ok());
}
namespace {
SurfaceState centroidFan(double z=0,bool periodic=false){
    SurfaceBuilder b({1,2});const auto face=b.addInterface(1,2,{});
    const std::array<SurfacePoint,4> outer{{{-1,-1,0},{1,-1,0},{1,1,0},{-1,1,0}}};
    for(size_t i=0;i<4;++i)b.addVertex(outer[i]+(periodic&&i==1?SurfacePoint{-4,0,0}:SurfacePoint{}),{VertexKind::JunctionNode,SurfaceIndex(i)},double(i+1));
    b.addVertex({.2,.1,z},{VertexKind::FaceInterior,0},.25);
    for(SurfaceIndex i=0;i<4;++i){const SurfaceIndex j=(i+1)%4;const auto shift=[&](SurfaceIndex k){return periodic&&k==1?LatticeShift{1,0,0}:LatticeShift{};};b.addTriangle(face,{{{4,{}},{i,shift(i)},{j,shift(j)}}});}
    return b.finish(geometry::Cell<double>(4,4,4,90,90,90));
}
GeometryRedistributionOptions openCentroidOptions(){GeometryRedistributionOptions o;o.check_volumes=false;o.move_curves=false;return o;}
}
TEST(QtaimRedistributionTest, FaceTargetsUnweightedNeighborCentroidRegardlessOfSpacing){
    for(bool periodic:{false,true}){auto s=centroidFan(0,periodic);const auto old=s.geometry();auto options=openCentroidOptions();options.strength=.001;
        const auto result=redistributeGeometry(s,options);ASSERT_EQ(result.updates,1u);EXPECT_LT((s.geometry().position(4)-SurfacePoint{}).r(),1e-13);
        for(size_t i=0;i<4;++i)EXPECT_EQ(s.geometry().position(i),old.position(i));}
}
TEST(QtaimRedistributionTest, CentroidMoveIsTangentialAndStillClipsToConfiguredIncidentEdgeBound){
    auto s=centroidFan(.2);auto options=openCentroidOptions();const auto result=redistributeGeometry(s,options);
    ASSERT_EQ(result.updates,1u);EXPECT_LT((s.geometry().position(4)-SurfacePoint{0,0,.2}).r(),1e-13);
    auto clipped=centroidFan();options.step_fraction=.03;const auto before=clipped.geometry();const auto r=redistributeGeometry(clipped,options);ASSERT_EQ(r.updates,1u);
    double shortest=INFINITY;for(SurfaceIndex j=0;j<4;++j)shortest=std::min(shortest,(before.position(j)-before.position(4)).r());
    const auto delta=clipped.geometry().position(4)-before.position(4);EXPECT_NEAR(delta.r(),.03*shortest*(1-1e-10),1e-13);EXPECT_LT(SurfacePoint::Vector(delta,SurfacePoint{-.2,-.1,0}).r(),1e-13);
}
TEST(QtaimRedistributionTest, ShortOppositeEdgeDoesNotLimitFaceMotion){
    auto s=centroidFan();s.beginIteration();for(SurfaceIndex i=0;i<5;++i)s.writeTrial(i,i==1?s.geometry().position(0)+SurfacePoint{.001,0,0}:s.geometry().position(i));s.acceptIteration();
    const auto before=s.geometry();auto o=openCentroidOptions();o.step_fraction=.03;
    o.check_quality=false;o.check_orientation=false;o.check_edges=false;o.check_line_order=false;
    double nearest=INFINITY;for(SurfaceIndex j=0;j<4;++j)nearest=std::min(nearest,(before.position(j)-before.position(4)).r());
    ASSERT_GT(nearest,1.);const auto result=redistributeGeometry(s,o);ASSERT_EQ(result.updates,1u);
    EXPECT_NEAR((s.geometry().position(4)-before.position(4)).r(),.03*nearest*(1-1e-10),1e-13);
    EXPECT_GT((s.geometry().position(4)-before.position(4)).r(),.03*.001*100);
}
TEST(QtaimRedistributionTest, NeighborCentroidsUseFrozenSnapshotForBothMovingPoints){
    SurfaceBuilder b({1,2});const auto f=b.addInterface(1,2,{});const std::array<SurfacePoint,6> p{{{-1,-1,0},{1,-1,0},{1,1,0},{-1,1,0},{-.3,0,0},{.3,0,0}}};
    for(size_t i=0;i<p.size();++i)b.addVertex(p[i],{i<4?VertexKind::JunctionNode:VertexKind::FaceInterior,0});
    for(auto v:std::array<std::array<SurfaceIndex,3>,6>{{{0,1,4},{1,5,4},{1,2,5},{2,3,5},{3,4,5},{3,0,4}}})b.addTriangle(f,{{{v[0],{}},{v[1],{}},{v[2],{}}}});
    auto s=b.finish(geometry::Cell<double>(4,4,4,90,90,90));const auto result=redistributeGeometry(s,openCentroidOptions());ASSERT_EQ(result.updates,2u);
    EXPECT_LT((s.geometry().position(4)-SurfacePoint{-.175,-.25,0}).r(),1e-13);EXPECT_LT((s.geometry().position(5)-SurfacePoint{.175,.25,0}).r(),1e-13);
}
