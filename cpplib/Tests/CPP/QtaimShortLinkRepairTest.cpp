// SPDX-License-Identifier: Apache-2.0
#include "gtest/gtest.h"
#include "../../src/Classes/QtaimJunctionQem.h"
#include "../../src/Classes/QtaimRepartition.h"
#include "../../src/Classes/QtaimShortLinkRepair.h"
#include "../../src/Classes/QtaimSymmetricJunctionQem.h"
#include "../../src/Classes/QtaimSymmetricSharedMesh.h"
#include "../../src/Classes/QtaimSymmetricSharedMotion.h"

using namespace cpplib;
using namespace cpplib::qtaim;

namespace {
SharedRepairTriangle face(StableAtomId a,StableAtomId b,SurfaceIndex i,SurfaceIndex j,SurfaceIndex k) {
    return {{a,b,{}},{{{i,{}},{j,{}},{k,{}}}}};
}

bool samePoint(const SurfacePoint& a,const SurfacePoint& b) {
    return (a-b).rSq()==0.;
}

void addBipyramid(SharedRepairMesh& mesh,double x) {
    const auto first=static_cast<SurfaceIndex>(mesh.positions.size());
    const std::array<SurfacePoint,7> points{{{x-.001,2,3},{x,1.999,3},{x+.001,2,3},
                                            {x+1,4,3},{x-1,4,3},{x,3,4},{x,3,2}}};
    mesh.positions.insert(mesh.positions.end(),points.begin(),points.end());
    for(SurfaceIndex i=0;i<5;++i) {
        const auto next=(i+1)%5;
        mesh.triangles.push_back(face(1,2,first+i,first+next,first+5));
        mesh.triangles.push_back(face(1,2,first+next,first+i,first+6));
    }
}

void addSplitJunction(SharedRepairMesh& mesh,double x) {
    const auto first=static_cast<SurfaceIndex>(mesh.positions.size());
    const std::array<SurfacePoint,6> points{{{x,2,3},{x+1,2,3},{x,3,3},
                                            {x,2,4},{x,2,2},{x+.1,2,3}}};
    mesh.positions.insert(mesh.positions.end(),points.begin(),points.end());
    const std::array triangles{face(1,2,0,2,5),face(1,2,5,2,1),
        face(1,3,0,5,3),face(1,3,5,1,3),face(1,3,1,2,3),face(1,3,2,0,3),
        face(2,3,0,4,5),face(2,3,5,4,1),face(2,3,1,4,2),face(2,3,2,4,0)};
    for(auto triangle:triangles) {
        for(auto& ref:triangle.vertices)ref.vertex+=first;
        mesh.triangles.push_back(triangle);
    }
}
}

TEST(QtaimShortLinkRepairTest, PeriodicCollapseKeepsTheLowerIdAndTransfersGraphAndMembership) {
    SharedRepairMesh mesh{geometry::Cell<double>(4,4,4,90,90,90)};
    mesh.positions={{3.999,0,0},{.001,0,0},{3.9,.4,0},{3.9,0,.4},{3.4,.7,.5}};
    mesh.memberships={{{1,{}},{2,{}}},
                      {{1,{-1,0,0}},{2,{-1,0,0}},{3,{-1,0,0}}},
                      {{1,{}},{2,{}}},{{1,{}},{2,{}}},{{4,{}},{5,{}}}};
    auto first=face(1,2,0,1,2);
    auto second=face(1,2,1,2,3);
    first.vertices[1].shift=second.vertices[0].shift={1,0,0};
    mesh.triangles={first,second};
    mesh.contacts={{1,4,{-1,0,0}}};
    ShortLinkRepairOptions options{.015};
    options.flip_diagonals=false;
    options.remove_rank_zero=false;
    const auto result=repairShortMeshLinks(mesh,options);
    ASSERT_EQ(result.mesh.positions.size(),4u);
    EXPECT_TRUE(samePoint(result.mesh.positions[0],mesh.positions[0]));
    EXPECT_EQ(result.old_to_new[1],(PeriodicVertexRef{0,{1,0,0}}));
    EXPECT_EQ(result.report.collapsed_triangles,1u);
    EXPECT_EQ(result.report.removed_memberships,1u);
    EXPECT_EQ(result.mesh.memberships[0],mesh.memberships[0]);
    EXPECT_TRUE(std::binary_search(result.mesh.contacts.begin(),result.mesh.contacts.end(),EdgeKey{0,3,{}}));
    ASSERT_EQ(result.report.cleanup_issues.size(),1u);
    EXPECT_EQ(result.report.cleanup_issues[0].rank_with_surface,0u);
}

TEST(QtaimShortLinkRepairTest, RemovesRankZeroVerticesAndTheirUnsupportedTriangle) {
    SharedRepairMesh mesh{geometry::Cell<double>(6,6,6,90,90,90)};
    mesh.positions={{1,1,2},{2,1,2},{1,2,2},{1,1,3},{1,1,1},
                    {3,3,2},{3.5,3,2},{3,3.5,2},{1.001,1,2}};
    // Two tetrahedra meet at their 1–2 face. The isolated 1–2 triangle is
    // outside both nucleus-containing components but linked to the edited patch.
    mesh.triangles={face(1,2,0,2,1),face(1,3,0,1,3),face(1,3,1,2,3),face(1,3,2,0,3),
                    face(2,3,0,4,1),face(2,3,1,4,2),face(2,3,2,4,0),face(1,2,5,6,7)};
    mesh.memberships={{{1,{}},{2,{}},{3,{}}},{{1,{}},{2,{}},{3,{}}},{{1,{}},{2,{}},{3,{}}},
                      {{1,{}},{3,{}}},{{2,{}},{3,{}}},{{1,{}},{2,{}}},{{1,{}},{2,{}}},
                      {{1,{}},{2,{}}},{{1,{}},{2,{}}}};
    mesh.contacts={{0,8,{}},{0,5,{}},{0,6,{}},{0,7,{}}};
    const std::array centers{BasinCenter{1,{1.15,1.15,2.2}},BasinCenter{2,{1.15,1.15,1.8}},
                             BasinCenter{3,{4,4,4}}};
    ShortLinkRepairOptions options{.015};
    options.flip_diagonals=false;
    const auto result=repairShortMeshLinks(mesh,options,centers);
    EXPECT_EQ(result.report.removed_rank_zero_vertices,3u);
    EXPECT_EQ(result.report.removed_rank_zero_triangles,1u);
    ASSERT_EQ(result.mesh.positions.size(),5u);
    ASSERT_EQ(result.mesh.triangles.size(),7u);
    for(size_t i=5;i<8;++i)EXPECT_EQ(result.old_to_new[i].vertex,invalid_surface_index);
    for(size_t i=0;i<result.mesh.triangles.size();++i)
        EXPECT_EQ(result.mesh.triangles[i].vertices,mesh.triangles[i].vertices);
}

TEST(QtaimShortLinkRepairTest, FlipsAThinPairWithoutMovingVertices) {
    SharedRepairMesh mesh{geometry::Cell<double>(6,6,6,90,90,90)};
    mesh.positions={{1,2,1},{3,2,1},{2,2.001,1},{2,1,1}};
    mesh.memberships.assign(4,{{1,{}},{2,{}}});
    mesh.triangles={face(1,2,0,1,2),face(1,2,1,0,3)};
    const auto result=repairShortMeshLinks(mesh,{.015});
    EXPECT_EQ(result.report.before_flips.below_quality,1u);
    EXPECT_EQ(result.report.before_flips.excessive_ratio,0u);
    EXPECT_EQ(result.report.flips,1u);
    EXPECT_EQ(result.report.after_flips.bad,0u);
    ASSERT_EQ(result.mesh.positions.size(),mesh.positions.size());
    for(size_t i=0;i<mesh.positions.size();++i)EXPECT_TRUE(samePoint(mesh.positions[i],result.mesh.positions[i]));
}

TEST(QtaimJunctionQemTest, ShortPrepassKeepsEndpointAcrossPeriodicBoundary) {
    SharedRepairMesh mesh{geometry::Cell<double>(4,4,4,90,90,90)};
    mesh.positions={{3.999,1,1},{.001,1,1},{.5,1,1},{3.999,2,1},{3.999,1,2}};
    mesh.triangles={face(1,2,0,3,1),face(1,2,1,3,2),face(1,2,0,1,4),
                    face(1,2,1,2,4),face(1,2,0,4,3),face(1,2,2,3,4)};
    for(auto& triangle:mesh.triangles)for(auto& r:triangle.vertices)
        if(r.vertex==1||r.vertex==2)r.shift={1,0,0};
    const auto fixed=mesh.positions[0];
    ASSERT_TRUE(auditShortLinkMesh(mesh).edges.empty());
    JunctionQemOptions options{.3};
    options.short_only=true;
    std::vector<PeriodicVertexRef> mapping;
    const auto report=simplifySharedJunctions(mesh,options,nullptr,&mapping);
    EXPECT_EQ(report.short_collapses,1u);
    EXPECT_EQ(report.collapses,0u);
    EXPECT_EQ(mapping[1],(PeriodicVertexRef{0,{1,0,0}}));
    EXPECT_TRUE(samePoint(fixed,mesh.positions[0]));
    EXPECT_EQ(mesh.triangles.size(),4u);
    const auto audit=auditShortLinkMesh(mesh);
    EXPECT_TRUE(audit.edges.empty());
    EXPECT_TRUE(audit.fans.empty());
}

TEST(QtaimJunctionQemTest, SymmetricPrepassSkipsAnOrbitWithOverlappingNeighborhoods) {
    SharedRepairMesh mesh{geometry::Cell<double>(12,6,6,90,90,90)};
    addBipyramid(mesh,3.);
    auto ordinary=mesh;
    JunctionQemOptions options{.3};
    options.short_only=true;
    EXPECT_GT(simplifySharedJunctions(ordinary,options).short_collapses,0u);
    const std::array<PeriodicVertexRef,7> mirror{{{2,{}},{1,{}},{0,{}},{4,{}},{3,{}},{5,{}},{6,{}}}};
    const std::array operations{JunctionQemSymmetryOperation{geometry::Symm<double>("-x+1/2,y,z").mat,mirror}};
    EXPECT_EQ(simplifySymmetricSharedJunctions(mesh,options,operations).short_collapses,0u);
    EXPECT_EQ(mesh.positions.size(),7u);
    EXPECT_EQ(mesh.triangles.size(),10u);
}

TEST(QtaimJunctionQemTest, SymmetricQemPublishesDisjointPeriodicImagesTogether) {
    SharedRepairMesh mesh{geometry::Cell<double>(12,6,6,90,90,90)};
    addSplitJunction(mesh,3.);
    addSplitJunction(mesh,9.);
    std::array<PeriodicVertexRef,12> images;
    for(SurfaceIndex i=0;i<6;++i) {
        images[i]={i+6,{}};
        images[i+6]={i,{1,0,0}};
    }
    const std::array operations{JunctionQemSymmetryOperation{geometry::Symm<double>("x+1/2,y,z").mat,images}};
    JunctionQemOptions options{.3};
    std::vector<PeriodicVertexRef> mapping;
    const auto result=simplifySymmetricSharedJunctions(mesh,options,operations,nullptr,&mapping);
    EXPECT_EQ(result.collapses,2u);
    ASSERT_EQ(mesh.positions.size(),10u);
    EXPECT_EQ(mapping[0],mapping[5]);
    EXPECT_EQ(mapping[6],mapping[11]);
    EXPECT_NEAR((mesh.positions[mapping[6].vertex]-mesh.positions[mapping[0].vertex]-SurfacePoint{6,0,0}).r(),0.,1e-12);
    const auto audit=auditShortLinkMesh(mesh);
    EXPECT_TRUE(audit.edges.empty());
    EXPECT_TRUE(audit.fans.empty());
}

TEST(QtaimSharedStageTest, FaceQemAndDensitySplitsPreservePeriodicOrbits) {
    SharedRepairMesh mesh{geometry::Cell<double>(12,6,6,90,90,90)};
    addBipyramid(mesh,3.);
    addBipyramid(mesh,9.);
    for(size_t i=10;i<mesh.triangles.size();++i)mesh.triangles[i].interface={3,4,{}};
    mesh.memberships.assign(7,{{1,{}},{2,{}}});
    mesh.memberships.resize(14,{{3,{}},{4,{}}});
    const std::array centers{BasinCenter{1,{3,3,3.2}},BasinCenter{2,{3,3,2.8}},
                             BasinCenter{3,{9,3,3.2}},BasinCenter{4,{9,3,2.8}}};
    const std::array operations{geometry::Symm<double>("x,y,z"),geometry::Symm<double>("x+1/2,y,z")};
    symmetric_shared_detail::SharedMeshSymmetry symmetry(mesh.cell,centers,operations);
    auto images=symmetry.describe(mesh);
    ASSERT_NO_THROW(symmetry.validateTriangles(mesh,images));
    const auto face_report=simplifySymmetricSharedFaces(mesh,.01,.01,images);
    EXPECT_GT(face_report.collapses,0u);
    EXPECT_EQ(face_report.collapses%2,0u);
    struct UnitDensity {double density(const SurfacePoint&)const{return 1.;}};
    const auto report=symmetric_shared_detail::refineDensity(mesh,UnitDensity{},2.,symmetry,nullptr);
    EXPECT_GT(report.splits,0u);
    EXPECT_EQ(report.splits%2,0u);
    EXPECT_LT(report.samples,mesh.positions.size());
    images=symmetry.describe(mesh);
    EXPECT_NO_THROW(symmetry.validateTriangles(mesh,images));
}

TEST(QtaimSharedStageTest, SymmetricMotionMatchesFullPublicationsAndWeightsJunctionRms) {
    SharedRepairMesh mesh{geometry::Cell<double>(12,6,6,90,90,90)};
    addSplitJunction(mesh,3.);
    addSplitJunction(mesh,9.);
    for(size_t i=10;i<mesh.triangles.size();++i) {
        mesh.triangles[i].interface.a+=3;
        mesh.triangles[i].interface.b+=3;
    }
    mesh.memberships=junction_qem_detail::describe(mesh,false).owners;
    auto full_mesh=mesh;
    const std::array centers{BasinCenter{1,{3.2,2.2,3.2}},BasinCenter{2,{3.2,2.2,2.8}},BasinCenter{3,{3.,4.,3.}},
                             BasinCenter{4,{9.2,2.2,3.2}},BasinCenter{5,{9.2,2.2,2.8}},BasinCenter{6,{9.,4.,3.}}};
    const std::array operations{geometry::Symm<double>("x,y,z"),geometry::Symm<double>("x+1/2,y,z")};
    const auto field=[](const SurfacePoint& point) {
        const auto z=point[2]-3.1;
        TripleDouble sample(1.+z*z);
        sample.grad[2]=2.*z;
        sample.hess.El(2,2)=2.;
        return sample;
    };
    std::array<std::vector<SurfacePoint>,4> positions;
    const SharedStageSubstepObserver capture=[&](size_t,SharedStageSubstep stage,const VertexGeometry& geometry) {
        for(size_t i=0;i<geometry.size();++i)positions[static_cast<size_t>(stage)].push_back(geometry.position(i));
    };
    const auto full=shared_stage_detail::advanceSharedBasins(full_mesh,centers,field,{.3,1},nullptr,
        static_cast<const decltype(field)*>(nullptr),{},{},nullptr,capture).steps.front();
    size_t publications=0;
    const SharedStageSubstepObserver compare=[&](size_t,SharedStageSubstep stage,const VertexGeometry& geometry) {
        ++publications;
        const auto& expected=positions[static_cast<size_t>(stage)];
        ASSERT_EQ(geometry.size(),expected.size());
        for(size_t i=0;i<geometry.size();++i)EXPECT_LT((geometry.position(i)-expected[i]).r(),1e-10);
    };
    const auto symmetric=advanceSymmetricSharedBasinsOneStep(mesh,centers,operations,field,.3,nullptr,compare);
    EXPECT_EQ(publications,4u);
    EXPECT_GT(symmetric.field_evaluations,0u);
    EXPECT_EQ(2*symmetric.field_evaluations,full.field_evaluations);
    EXPECT_GT(full.junction_rms,0.);
    EXPECT_NEAR(symmetric.junction_rms,full.junction_rms,1e-12);
}

TEST(QtaimSharedStageTest, SymmetricMotionProjectsDisplacementOnSpecialPosition) {
    SharedRepairMesh mesh{geometry::Cell<double>(6,6,6,90,90,90)};
    mesh.positions={{0.,1.,1.}};
    const std::array operations{geometry::Symm<double>("x,y,z"),geometry::Symm<double>("-x,y,z")};
    const std::array<PeriodicVertexRef,1> refs{{{0,{}}}};
    const std::array images{JunctionQemSymmetryOperation{operations[0].mat,refs},
                            JunctionQemSymmetryOperation{operations[1].mat,refs}};
    const symmetric_shared_detail::SharedMotionOrbits orbits(mesh,images,operations);
    VertexGeometry geometry(1);
    geometry.set(0,mesh.positions.front());
    std::array<SurfacePoint,1> next{{{.3,1.2,1.1}}};
    orbits.place(0,geometry,next);
    EXPECT_LT((next.front()-SurfacePoint{0.,1.2,1.1}).r(),1e-12);
}

TEST(QtaimRepartitionTest, CompletesOnlyPairedVoronoiBoundaryCyclesAcrossPbc) {
    SharedRepairMesh mesh{geometry::Cell<double>(4,4,4,90,90,90)};
    mesh.positions={{3.8,1,1},{.2,1,1},{3.8,2,1},{3.8,1,2}};
    mesh.triangles={face(1,2,0,1,3),face(1,2,0,3,2),face(1,2,1,2,3)};
    for(auto& t:mesh.triangles) {
        t.interface.shift={1,0,0};
        for(auto& r:t.vertices)if(r.vertex==1)r.shift={1,0,0};
    }
    ASSERT_FALSE(auditShortLinkMesh(mesh,false).edges.empty());
    repartition_detail::completeOpenInterfaces(mesh);
    EXPECT_EQ(mesh.triangles.size(),4u);
    const auto audit=auditShortLinkMesh(mesh);
    EXPECT_TRUE(audit.edges.empty());
    EXPECT_TRUE(audit.fans.empty());
    EXPECT_EQ(mesh.triangles.back().interface,(InterfaceKey{1,2,{1,0,0}}));
}

TEST(QtaimSharedStageTest, DensityRefinementSplitsEveryArmOfAPeriodicJunction) {
    SharedRepairMesh mesh{geometry::Cell<double>(4,4,4,90,90,90)};
    mesh.positions={{3.8,1,1},{.2,1,1},{0,1.15,1},{0,1,1.15},{0,1,.85}};
    mesh.memberships={{{1,{}},{2,{}},{3,{}}},{{1,{-1,0,0}},{2,{-1,0,0}},{3,{-1,0,0}}},
                      {{1,{-1,0,0}},{2,{-1,0,0}},{3,{-1,0,0}}},
                      {{1,{-1,0,0}},{3,{-1,0,0}}},{{2,{-1,0,0}},{3,{-1,0,0}}}};
    mesh.triangles={face(1,2,0,2,1),face(1,3,0,1,3),face(1,3,1,2,3),face(1,3,2,0,3),
                    face(2,3,0,4,1),face(2,3,1,4,2),face(2,3,2,4,0)};
    for(auto& t:mesh.triangles)for(auto& r:t.vertices)if(r.vertex!=0)r.shift={1,0,0};
    ASSERT_TRUE(auditShortLinkMesh(mesh).edges.empty());
    struct ConstantField {
        double density(const SurfacePoint& p) const {
            if(p[0]>3.9)EXPECT_NEAR(p[0],4.,1e-14);
            return 1.;
        }
    };
    const auto report=shared_stage_detail::refineDensity(mesh,ConstantField{},.1,nullptr);
    ASSERT_EQ(report.splits,1u);
    EXPECT_EQ(report.samples,6u);
    EXPECT_EQ(mesh.triangles.size(),10u);
    EXPECT_EQ(mesh.memberships.back(),mesh.memberships.front());
    EXPECT_TRUE(samePoint(mesh.positions.back(),{4,1,1}));
    const auto audit=auditShortLinkMesh(mesh);
    EXPECT_TRUE(audit.edges.empty());
    EXPECT_TRUE(audit.fans.empty());
}
TEST(QtaimRepartitionTest, FaceQemMeasuresPlacedCornersAndRetainsContactOnlyVertices) {
    using namespace cpplib::qtaim;
    SharedRepairMesh mesh{cpplib::geometry::Cell<double>(4,4,4,90,90,90)};
    mesh.positions = {{.5, .5, .5}, {.5, 1.5, .5}, {2., 2., 2.}};
    mesh.memberships = {{{0, {}}}, {{0, {}}}, {{1, {}}}};
    mesh.triangles.push_back({{0, 1, {}}, {{{0, {}}, {0, {1, 0, 0}}, {1, {}}}}});
    mesh.contacts.push_back({1, 2, {}});
    const auto reduced = repartition_detail::simplifyFaces(mesh, 0., 2., nullptr);
    ASSERT_EQ(reduced.triangles.size(), 1u);
    ASSERT_EQ(reduced.contacts.size(), 1u);
    const auto placed = short_link_detail::positions(reduced, reduced.triangles.front());
    EXPECT_NEAR((placed[0] - placed[1]).r(), 4., 1e-12);
    const auto unused = reduced.contacts.front().b;
    ASSERT_LT(unused, reduced.positions.size());
    EXPECT_EQ(reduced.positions[unused].a, (SurfacePoint{2., 2., 2.}.a));
    EXPECT_EQ(reduced.memberships[unused], (std::vector<BasinImage>{{1, {}}}));
}


TEST(QtaimJunctionQemTest, ReplacementKeysRejectOppositeOrientationButDistinguishPeriodicImages) {
    using namespace junction_qem_detail;
    const auto replacement=[](size_t index, SharedRepairTriangle triangle) {
        auto ordered=triangle.vertices;
        std::sort(ordered.begin(),ordered.end());
        return Replacement{index,triangle,ordered};
    };
    const auto first=face(1,2,0,1,2);
    auto reversed=face(1,2,0,2,1);
    std::vector<Replacement> replacements{replacement(1,reversed),replacement(0,first)};
    EXPECT_FALSE(sortDistinctReplacements(replacements));
    reversed.vertices[1].shift={1,0,0};
    replacements={replacement(1,reversed),replacement(0,first)};
    EXPECT_TRUE(sortDistinctReplacements(replacements));
}
