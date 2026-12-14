// SPDX-License-Identifier: Apache-2.0
#include "gtest/gtest.h"
#include <map>
#include "../../src/Classes/QtaimInitialization.h"
using namespace cpplib;using namespace cpplib::qtaim;
namespace {
double gridArea(const std::vector<SurfacePoint>& p){SurfacePoint sum;for(size_t i=0;i<p.size();++i)sum+=SurfacePoint::Vector(p[i],p[(i+1)%p.size()]);return sum.r()/2;}
void checkGridFace(const std::vector<SurfacePoint>& boundary,double hm){regular_grid::Options o;o.hm=hm;const auto face=regular_grid::build(boundary,o);double area=0;
    for(const auto& t:face.triangles)area+=SurfacePoint::Vector(face.points[t[1]]-face.points[t[0]],face.points[t[2]]-face.points[t[0]]).r()/2;
    EXPECT_NEAR(area,gridArea(boundary),1e-9);EXPECT_EQ(face.boundary_vertices,boundary.size());for(size_t i=0;i<boundary.size();++i)EXPECT_EQ(face.points[i],boundary[i]);
    std::map<std::pair<size_t,size_t>,std::array<size_t,2>> incidence;
    for (const auto& t : face.triangles)
        for (size_t i = 0; i < 3; ++i) {
            const size_t a=t[i], b=t[(i+1)%3];
            ++incidence[std::minmax(a,b)][a<b ? 0 : 1];
        }
    for (size_t a = 0; a < boundary.size(); ++a) {
        const auto b=(a+1)%boundary.size();
        const auto edge=std::minmax(a,b);
        const auto uses=incidence[edge];
        EXPECT_EQ(uses[0]+uses[1],1u);
        incidence.erase(edge);
    }
    for (const auto& [edge,uses] : incidence) {
        EXPECT_EQ(uses[0],1u);
        EXPECT_EQ(uses[1],1u);
    }
}
}
TEST(QtaimRegularGridTest, DefaultHmHeArePointFiveAndRegularGridIsDefault){SamplingConfig c;EXPECT_EQ(c.hm,.5);EXPECT_EQ(c.he,.5);EXPECT_EQ(c.bulk_spacing,0);EXPECT_EQ(c.method,InitialMeshingMethod::RegularGrid);}
TEST(QtaimRegularGridTest, SquareHasEquilateralCoreAndOneThirdClearance){
    const std::vector<SurfacePoint> b{{0,0,0},{3,0,0},{3,3,0},{0,3,0}};const auto f=regular_grid::build(b);EXPECT_GT(f.regular_triangles,0u);EXPECT_GT(f.lattice_vertices,0u);
    for(size_t i=b.size();i<b.size()+f.lattice_vertices;++i){const auto p=f.points[i];EXPECT_GE(p[0],.5/3-1e-10);EXPECT_LE(p[0],3-.5/3+1e-10);EXPECT_GE(p[1],.5/3-1e-10);EXPECT_LE(p[1],3-.5/3+1e-10);}checkGridFace(b,.5);
}
TEST(QtaimRegularGridTest, NarrowEmptyCoreAndConvexCenterFans){
    checkGridFace({{0,0,0},{3,0,0},{3,.05,0},{0,.05,0}},.5);
    std::vector<SurfacePoint> p;for(size_t i=0;i<5;++i){const double a=2*std::numbers::pi*i/5;p.push_back({.1*std::cos(a),.1*std::sin(a),0});}const auto f=regular_grid::build(p);EXPECT_EQ(f.lattice_vertices,0u);EXPECT_EQ(f.center_vertices,1u);EXPECT_EQ(f.triangles.size(),5u);checkGridFace(p,.5);
}
TEST(QtaimRegularGridTest, CollinearBoundarySamplesAndSkewFaces){
    checkGridFace({{0,0,0},{.1,0,0},{.3,0,0},{1,0,0},{2,0,0},{2,.1,0},{2,2,0},{1,2,0},{0,2,0}},.5);
    checkGridFace({{0,0,0},{3,0,0},{2.9,.06,0},{.2,.1,0}},.5);
    checkGridFace({{0,0,0},{2,0,1},{2.5,2,1.25},{.5,2,.25}},.5);
}
TEST(QtaimRegularGridTest, PeriodicAssemblyPreservesSharedLinesAndIndependentHmHe){
    const geometry::Cell<double> cell(2,2,2,90,90,90);voronoi::VoronoiPipeline p;p.build({{.5,.5,.5}},cell,3.5,true);
    SamplingConfig c;c.geometric_preparation_iterations=0;c.hm=.5;c.he=.4;const auto a=initializeSurface(p.context,cell,{42},c);ASSERT_TRUE(validateInitialMesh(a).ok());
    c.hm=.3;const auto b=initializeSurface(p.context,cell,{42},c);ASSERT_TRUE(validateInitialMesh(b).ok());ASSERT_EQ(a.topology()->line_samples.size(),b.topology()->line_samples.size());
    for(size_t i=0;i<a.topology()->line_samples.size();++i){const auto& x=a.topology()->line_samples[i].vertices;const auto& y=b.topology()->line_samples[i].vertices;ASSERT_EQ(x.size(),y.size());for(size_t j=0;j<x.size();++j)EXPECT_EQ(a.position(x[j]),b.position(y[j]));}
    EXPECT_EQ(a.resolution().bulk_spacing,.5);EXPECT_EQ(a.resolution().edge_spacing,.4);EXPECT_GT(b.geometry().size(),a.geometry().size());
    for(size_t i=0;i<a.geometry().size();++i)if(a.topology()->constraints[i].kind==VertexKind::FaceInterior)EXPECT_DOUBLE_EQ(a.resolution().target_spacing[i],.5);
}
TEST(QtaimRegularGridTest, SkewPartitionAndParallelAssemblyAgree){
    const geometry::Cell<double> cell(3,3.2,3.4,85,92,80);voronoi::VoronoiPipeline p;p.build({{.2,.3,.4},{.7,.6,.5}},cell,6.,true);SamplingConfig c;c.hm=.5;c.he=.5;c.geometric_preparation_iterations=0;
    const auto a=initializeSurface(p.context,cell,{1,2},c);voronoi::WorkerPool pool(4);const auto b=initializeSurface(p.context,cell,{1,2},c,0,&pool);
    ASSERT_TRUE(validateInitialMesh(a).ok());ASSERT_TRUE(validateInitialMesh(b).ok());ASSERT_EQ(a.geometry().size(),b.geometry().size());for(size_t i=0;i<a.geometry().size();++i)EXPECT_EQ(a.geometry().position(i),b.geometry().position(i));
}

TEST(QtaimRegularGridTest, VariedConvexContoursCoverAreaWithoutBoundaryChanges){
    size_t nonconvex=0,bridges=0;
    for(size_t n=3;n<=10;++n)for(size_t shape=0;shape<8;++shape){std::vector<SurfacePoint> p;const double rx=.3+.27*shape,ry=.08+.12*((shape+3)%8),angle=.137*shape;
        for(size_t i=0;i<n;++i){const double a=2*std::numbers::pi*i/n+angle;p.push_back({rx*std::cos(a),ry*std::sin(a),0});}
        const auto f=regular_grid::build(p);nonconvex+=f.nonconvex_regions;bridges+=f.component_bridges;checkGridFace(p,.5);
    }
    RecordProperty("nonconvex_regions",nonconvex);RecordProperty("component_bridges",bridges);
}
TEST(QtaimRegularGridTest, BudgetsAndInvalidIndependentSpacingsAreExplicit){
    SamplingConfig c;c.hm=0;EXPECT_THROW(c.validate(),std::invalid_argument);
    c.hm=.5;c.he=0;EXPECT_THROW(c.validate(),std::invalid_argument);
    regular_grid::Options options;options.maximum_vertices=4;EXPECT_THROW(regular_grid::build({{0,0,0},{3,0,0},{3,3,0},{0,3,0}},options),std::length_error);
}
