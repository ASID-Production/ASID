// SPDX-License-Identifier: Apache-2.0
#include "gtest/gtest.h"
#include "../../src/Classes/QtaimInitialization.h"

namespace {
using namespace cpplib;
using namespace cpplib::qtaim;
using Cell=geometry::Cell<double>;
using Point=SurfacePoint;
SamplingConfig sampling(double h=.6) {SamplingConfig c;c.bulk_spacing=h;return c;}
SurfaceState cube(double beta=SamplingConfig{}.endpoint_bias,InitialMeshingMethod method=SamplingConfig{}.method,bool prepare=true) {
    const Cell cell(2,2,2,90,90,90);
    voronoi::VoronoiPipeline v;v.build({{.5,.5,.5}},cell,3.5,true);
    auto config=sampling();config.endpoint_bias=beta;config.method=method;if(!prepare)config.geometric_preparation_iterations=0;
    return initializeSurface(v.context,cell,{42},config,19);
}
}

TEST(QtaimInitializationTest, RemovedMeshingModeIsNotReinterpretedAsAnotherBuilder) {
    auto config=sampling();config.method=static_cast<InitialMeshingMethod>(1);
    EXPECT_THROW(config.validate(),std::invalid_argument);
}

TEST(QtaimInitializationTest, CubicSelfImagesShareNodesLinesAndInterfaces) {
    auto state=cube();const auto& top=*state.topology();const auto& s=*top.skeleton;
    EXPECT_EQ(s.nodes.size(),1u);EXPECT_EQ(s.lines.size(),3u);EXPECT_EQ(s.patches.size(),3u);
    EXPECT_EQ(s.nodes[0].basins.size(),8u);EXPECT_EQ(s.nodes[0].lines.size(),3u);
    for(const auto& line:s.lines) EXPECT_EQ(line.basins.size(),4u);
    EXPECT_EQ(top.basins[0].surfaces.size(),6u);EXPECT_EQ(state.frame(),19u);
    const auto report=validateInitialMesh(state);
    EXPECT_TRUE(report.ok());EXPECT_NEAR(report.volume,8.,1e-7);
    // Regular-grid transition diagonals can exceed hm; core spacing has its own tests.
    EXPECT_GE(report.minimum_quality,.005);
    size_t nodes=0,curves=0,faces=0;
    for(const auto& c:top.constraints) {
        if(c.kind==VertexKind::JunctionNode) ++nodes;
        else if(c.kind==VertexKind::JunctionCurve) ++curves;else ++faces;
    }
    EXPECT_EQ(nodes,1u);EXPECT_GT(curves,0u);EXPECT_GT(faces,0u);
}

TEST(QtaimInitializationTest, GradedLineSamplesAreOrderedAndKeepTargetDensity) {
    // This checks the initial line sampler before any face-driven adaptation.
    auto biased=cube(SamplingConfig{}.endpoint_bias,InitialMeshingMethod::RegularGrid,false),uniform=cube(0,InitialMeshingMethod::RegularGrid,false);
    const auto& top=*biased.topology();
    for(size_t l=0;l<top.line_samples.size();++l) {
        const auto& refs=top.line_samples[l].vertices;
        ASSERT_GT(refs.size(),4u);
        const auto a=biased.position(refs.front()),b=biased.position(refs.back());
        double last=-1;
        for(const auto ref:refs) {
            const auto p=biased.position(ref);const double t=Point::Scalar(p-a,b-a)/(b-a).rSq();
            EXPECT_GT(t,last);last=t;
        }
        const auto first=(biased.position(refs[1])-a).r();
        const size_t m=refs.size()/2;
        const auto middle=(biased.position(refs[m])-biased.position(refs[m-1])).r();
        EXPECT_LT(first,middle);
        EXPECT_LT(biased.resolution().target_spacing[refs[0].vertex],biased.resolution().target_spacing[refs[m].vertex]);
        const auto& u=uniform.topology()->line_samples[l].vertices;
        const double step=(uniform.position(u[1])-uniform.position(u[0])).r();
        for(size_t i=1;i<u.size();++i) EXPECT_NEAR((uniform.position(u[i])-uniform.position(u[i-1])).r(),step,1e-9);
    }
}

TEST(QtaimInitializationTest, SplitJunctionUpdatesEveryInterfaceWithoutChangingSkeleton) {
    auto state=cube();const auto original_triangles=state.topology()->triangles.size();
    const auto& refs=state.topology()->line_samples[0].vertices;
    const auto key=mesh_detail::edge(refs[0],refs[1]).first;
    const auto& edges=state.topology()->edges;
    const auto it=std::find_if(edges.begin(),edges.end(),[&](const auto& e){return e.key==key;});
    ASSERT_NE(it,edges.end());const auto count=it->triangles.size();EXPECT_GE(count,2u);
    auto split=splitSurfaceEdge(state,static_cast<SurfaceIndex>(it-edges.begin()));
    EXPECT_EQ(split.topology()->skeleton,state.topology()->skeleton);
    EXPECT_EQ(split.topology()->generation,state.topology()->generation+1);
    EXPECT_EQ(split.topology()->vertices.size(),state.topology()->vertices.size()+1);
    EXPECT_EQ(split.topology()->triangles.size(),original_triangles+count);
    EXPECT_EQ(split.topology()->line_samples[0].vertices.size(),refs.size()+1);
    EXPECT_EQ(split.topology()->constraints.back().kind,VertexKind::JunctionCurve);
    EXPECT_TRUE(validateInitialMesh(split).ok());EXPECT_TRUE(validateInitialMesh(state).ok());
    EXPECT_EQ(state.topology()->triangles.size(),original_triangles);
    auto next=split.copyForFrame(split.cell(),20);
    EXPECT_EQ(next.resolution().target_spacing,split.resolution().target_spacing);
}

TEST(QtaimInitializationTest, SplitInteriorKeepsPatchAndOrientation) {
    auto state=cube();const auto& top=*state.topology();
    auto it=std::find_if(top.edges.begin(),top.edges.end(),[&](const auto& e) {
        return e.triangles.size()==2 && top.constraints[e.key.a].kind==VertexKind::FaceInterior &&
            top.constraints[e.key.b].kind==VertexKind::FaceInterior;
    });
    ASSERT_NE(it,top.edges.end());
    auto split=splitSurfaceEdge(state,static_cast<SurfaceIndex>(it-top.edges.begin()));
    EXPECT_EQ(split.topology()->constraints.back().kind,VertexKind::FaceInterior);
    EXPECT_TRUE(validateInitialMesh(split).ok());
    EXPECT_EQ(split.topology()->line_samples[0].vertices,top.line_samples[0].vertices);
}

TEST(QtaimInitializationTest, SkewCellStableIdsAndTranslatedGeometryPreservePartition) {
    const Cell cell(4.1,4.6,4.3,82,91,76);
    std::vector<Point> points{{.1,.2,.3},{.6,.65,.7}};
    voronoi::VoronoiPipeline v;v.build(points,cell,7.,true);
    auto state=initializeSurface(v.context,cell,{9000000000ULL,7},sampling(.85));
    EXPECT_TRUE(validateInitialMesh(state).ok());
    for(size_t i=0;i<points.size();++i) EXPECT_NEAR(validateInitialMesh(state).basin_volumes[i],v.cell(i).meta.volume,1e-7);
    for(auto& p:points) p+=Point{.17,.13,.11};
    voronoi::VoronoiPipeline translated;translated.build(points,cell,7.,true);
    auto other=initializeSurface(translated.context,cell,{9000000000ULL,7},sampling(.85));
    EXPECT_TRUE(validateInitialMesh(other).ok());
    EXPECT_EQ(state.topology()->skeleton->lines.size(),other.topology()->skeleton->lines.size());
}

TEST(QtaimInitializationTest, MidpointPartitionUsesGeometricImporter) {
    const Cell cell(3,3,3,90,90,90);
    voronoi::VoronoiPipeline v;
    v.build({{.5,.5,.5}},cell,5.,true);
    auto state=initializeSurface(v.context,cell,{100},sampling(.8));
    EXPECT_TRUE(validateInitialMesh(state).ok());EXPECT_NEAR(validateInitialMesh(state).volume,27.,1e-7);
}

TEST(QtaimInitializationTest, RejectInvalidConfigurationPartialPartitionsAndBudgets) {
    const Cell cell(2,2,2,90,90,90);
    voronoi::VoronoiPipeline v;v.build({{.5,.5,.5}},cell,3.5,true);
    auto config=sampling();config.endpoint_bias=1;
    EXPECT_THROW(initializeSurface(v.context,cell,{42},config),std::invalid_argument);
    config=sampling();config.max_vertices=2;
    EXPECT_THROW(initializeSurface(v.context,cell,{42},config),std::length_error);
    config=sampling();config.max_face_vertices=4;
    EXPECT_THROW(initializeSurface(v.context,cell,{42},config),std::length_error);
    EXPECT_THROW(initializeSurface(v.context,cell,{},sampling()),std::invalid_argument);
    EXPECT_THROW(initializeSurface(v.context,Cell(3,3,3,90,90,90),{42},sampling()),std::invalid_argument);
    v.context.cells[0].active=false;
    EXPECT_THROW(initializeSurface(v.context,cell,{42},sampling()),std::invalid_argument);
}

TEST(QtaimInitializationTest, ParallelFacePreparationIsDeterministicAndPropagatesErrors) {
    const Cell cell(6,6,6,86,92,81);std::vector<Point> points;std::vector<StableAtomId> ids;
    for(int i=0;i<3;++i) for(int j=0;j<3;++j) for(int k=0;k<3;++k) {
        const int n=int(points.size());points.push_back({(i+.3+.01*std::sin(n))/3,(j+.3+.01*std::cos(2*n))/3,(k+.3+.01*std::sin(3*n))/3});
        ids.push_back(1000+17*n);
    }
    voronoi::WorkerPool pool(4);voronoi::VoronoiPipeline v;v.pool=&pool;v.build(points,cell,5.,true);
    auto a=initializeSurface(v.context,cell,ids,sampling(.9));
    auto b=initializeSurface(v.context,cell,ids,sampling(.9),0,&pool);
    ASSERT_GT(a.topology()->skeleton->patches.size(),64u);
    ASSERT_EQ(a.geometry().size(),b.geometry().size());
    EXPECT_EQ(a.topology()->constraints,b.topology()->constraints);
    EXPECT_EQ(a.resolution().target_spacing,b.resolution().target_spacing);
    ASSERT_EQ(a.topology()->triangles.size(),b.topology()->triangles.size());
    for(size_t i=0;i<a.geometry().size();++i) EXPECT_EQ(a.geometry().position(i),b.geometry().position(i));
    for(size_t i=0;i<a.topology()->triangles.size();++i) EXPECT_EQ(a.topology()->triangles[i].vertices,b.topology()->triangles[i].vertices);
    EXPECT_TRUE(validateInitialMesh(a).ok());EXPECT_TRUE(validateInitialMesh(b).ok());
    auto bad=sampling(.9);bad.max_face_vertices=4;
    EXPECT_THROW(initializeSurface(v.context,cell,ids,bad,0,&pool),std::length_error);
}

TEST(QtaimInitializationTest, SplitRejectsUnfinishedIterationAndValidationDetectsBadLabels) {
    auto state=cube();state.beginIteration();
    EXPECT_THROW(splitSurfaceEdge(state,0),std::logic_error);state.rejectIteration();
    EXPECT_THROW(splitSurfaceEdge(state,invalid_surface_index),std::out_of_range);
    const auto original=state.topology();
    auto corrupted=std::make_shared<SurfaceTopology>(*original);
    corrupted->constraints[0]={VertexKind::JunctionNode,invalid_surface_index};
    // Corruption test uses a new builder; original published data is unchanged.
    SurfaceBuilder builder({42});
    for(size_t i=0;i<original->vertices.size();++i)
        builder.addVertex(state.geometry().position(i),corrupted->constraints[i],state.resolution().target_spacing[i]);
    for(const auto& s:original->surfaces) builder.addInterface(s.key.a,s.key.b,s.key.shift);
    for(const auto& t:original->triangles) builder.addTriangle(t.surface,t.vertices);
    builder.setSkeleton(original->skeleton,original->line_samples);
    auto invalid=builder.finish(state.cell());
    EXPECT_GT(validateInitialMesh(invalid).invalid_constraints,0u);
    EXPECT_TRUE(validateInitialMesh(state).ok());
}


TEST(QtaimInitializationTest, RegularGridUsesSharedPeriodicBoundaryAndDensity) {
    const Cell cell(2,2,2,90,90,90);voronoi::VoronoiPipeline pipeline;pipeline.build({{.5,.5,.5}},cell,3.5,true);
    auto config=sampling(.6);config.method=InitialMeshingMethod::RegularGrid;config.geometric_preparation_iterations=0;
    const auto state=initializeSurface(pipeline.context,cell,{42},config);const auto report=validateInitialMesh(state);EXPECT_TRUE(report.ok());EXPECT_GT(report.minimum_quality,0);
    for(const auto& line:state.topology()->line_samples){ASSERT_GE(line.vertices.size(),2u);for(size_t i=1;i<line.vertices.size();++i)EXPECT_LE((state.position(line.vertices[i])-state.position(line.vertices[i-1])).r(),.6*(1+1e-9));}
    auto finer=config;finer.bulk_spacing=.3;const auto dense=initializeSurface(pipeline.context,cell,{42},finer);EXPECT_TRUE(validateInitialMesh(dense).ok());EXPECT_GT(dense.geometry().size(),state.geometry().size());
    ASSERT_EQ(state.topology()->line_samples.size(),dense.topology()->line_samples.size());for(size_t i=0;i<state.topology()->line_samples.size();++i){const auto& a=state.topology()->line_samples[i].vertices;const auto& b=dense.topology()->line_samples[i].vertices;
        EXPECT_EQ(state.position(a.front()),dense.position(b.front()));EXPECT_EQ(state.position(a.back()),dense.position(b.back()));}
}
TEST(QtaimInitializationTest, RegularGridParallelPreparationIsDeterministicAndBudgeted) {
    const Cell cell(4.1,4.6,4.3,82,91,76);voronoi::VoronoiPipeline pipeline;pipeline.build({{.1,.2,.3},{.6,.65,.7}},cell,7.,true);
    auto config=sampling(.85);config.method=InitialMeshingMethod::RegularGrid;voronoi::WorkerPool pool(4);
    const auto a=initializeSurface(pipeline.context,cell,{90,7},config),b=initializeSurface(pipeline.context,cell,{90,7},config,0,&pool);
    EXPECT_TRUE(validateInitialMesh(a).ok());EXPECT_TRUE(validateInitialMesh(b).ok());ASSERT_EQ(a.geometry().size(),b.geometry().size());
    EXPECT_EQ(a.topology()->constraints,b.topology()->constraints);ASSERT_EQ(a.topology()->triangles.size(),b.topology()->triangles.size());
    for(size_t i=0;i<a.geometry().size();++i)EXPECT_EQ(a.geometry().position(i),b.geometry().position(i));
    for(size_t i=0;i<a.topology()->triangles.size();++i)EXPECT_EQ(a.topology()->triangles[i].vertices,b.topology()->triangles[i].vertices);
    config.max_face_vertices=4;EXPECT_THROW(initializeSurface(pipeline.context,cell,{90,7},config),std::length_error);
}


TEST(QtaimInitializationTest, ShorterDiagonalFlipPreservesBoundaryAndOrientation) {
    mesh_detail::LocalFace face;face.points={{0,0,0},{3,0,0},{3,1,0},{1,1,0}};face.triangles={{{0,1,2}},{{0,2,3}}};
    face.boundary={{0,1},{1,2},{2,3},{0,3}};
    auto protected_face=face;
    face.flipShorterDiagonals({0,0,1},std::pmr::get_default_resource());
    const auto edges=face.adjacency();EXPECT_TRUE(edges.contains({1,3}));EXPECT_FALSE(edges.contains({0,2}));
    for(const auto& t:face.triangles)EXPECT_GT(SurfacePoint::Vector(face.points[t[1]]-face.points[t[0]],face.points[t[2]]-face.points[t[0]])[2],0);
    protected_face.boundary.insert({0,2});
    const auto original=protected_face.triangles;
    protected_face.flipShorterDiagonals({0,0,1},std::pmr::get_default_resource());
    EXPECT_EQ(protected_face.triangles,original);
}

TEST(QtaimInitializationTest, ShorterDiagonalCanWorsenEdgeRatio) {
    mesh_detail::LocalFace face;face.points={{0,0,0},{2,0,0},{.1,.01,0},{.1,-.01,0}};
    face.triangles={{{0,1,2}},{{1,0,3}}};face.boundary={{0,2},{1,2},{1,3},{0,3}};
    auto ratio=[&](){double worst=0;for(const auto& t:face.triangles){const auto a=face.points[t[0]],b=face.points[t[1]],c=face.points[t[2]];
        worst=std::max(worst,std::max({(a-b).r(),(b-c).r(),(c-a).r()})/std::min({(a-b).r(),(b-c).r(),(c-a).r()}));}return worst;};
    const auto before=ratio();face.flipShorterDiagonals({0,0,1},std::pmr::get_default_resource());
    EXPECT_LT(before,20.);EXPECT_GT(ratio(),95.);EXPECT_TRUE(face.adjacency().contains({2,3}));
}
TEST(QtaimInitializationTest, DefaultEdgeDensityIsOneAndHalfAtEndsWithAbsoluteBulkSpacing){
    constexpr double h=.3;EXPECT_DOUBLE_EQ(SamplingConfig{}.endpoint_bias,ResolutionState{}.endpoint_bias);
    size_t previous_segments=0;
    for(double length:{.2,1.2,3.}){
        const Cell cell(length,length,length,90,90,90);voronoi::VoronoiPipeline pipeline;pipeline.build({{.5,.5,.5}},cell,2*length,true);
        SamplingConfig config;config.bulk_spacing=h;config.method=InitialMeshingMethod::RegularGrid;config.geometric_preparation_iterations=0;config.check_preparation_diagonals=false;
        const auto mesh=initializeSurface(pipeline.context,cell,{42},config);EXPECT_TRUE(validateInitialMesh(mesh).ok());ASSERT_FALSE(mesh.topology()->line_samples.empty());
        const auto segments=mesh.topology()->line_samples[0].vertices.size()-1;EXPECT_GT(segments,previous_segments);previous_segments=segments;
        for(const auto& line:mesh.topology()->line_samples){const auto& refs=line.vertices;double shortest=INFINITY,longest=0,largest_target=0;
            for(size_t i=1;i<refs.size();++i){const double gap=(mesh.position(refs[i])-mesh.position(refs[i-1])).r();shortest=std::min(shortest,gap);longest=std::max(longest,gap);}
            for(auto r:refs)largest_target=std::max(largest_target,mesh.resolution().target_spacing[r.vertex]);
            EXPECT_LE(longest,h*(1+1e-12));EXPECT_LE(longest/shortest,1.5*(1+1e-12));
            EXPECT_NEAR(mesh.resolution().target_spacing[refs.front().vertex],h/1.5,1e-13);EXPECT_NEAR(mesh.resolution().target_spacing[refs.back().vertex],h/1.5,1e-13);
            if(length>h)EXPECT_NEAR(largest_target,h,.02*h);
            if(length<h)EXPECT_EQ(refs.size(),2u); // A short edge needs no mandatory interior pair.
        }
    }
}
