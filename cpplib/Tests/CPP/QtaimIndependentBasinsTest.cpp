// SPDX-License-Identifier: Apache-2.0
#include "gtest/gtest.h"
#include "../../src/Classes/QtaimIndependentBasins.h"
#include "../../src/Classes/QtaimAdaptiveFirstStage.h"
#include "../../src/Classes/QtaimIntegrationAdapters.h"
#include "../../src/Classes/QtaimSymmetry.h"
#include "../../src/Classes/QtaimSymmetricProbes.h"
#include "../../src/Classes/QtaimSymmetricVoronoi.h"

namespace {
using namespace cpplib;
using namespace cpplib::qtaim;
using Point=SurfacePoint;
using Cell=geometry::Cell<double>;
const IndependentMeshEditor::MidpointDensity unit_midpoint_density=[](std::span<const Point>,std::span<double> values) {
    std::fill(values.begin(),values.end(),1.);
    return true;
};
IndependentBasins octahedron(Point offset={}) {
    auto top=std::make_shared<IndependentTopology>();
    std::vector<Point> p{{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
    for(auto& x:p)x+=offset;
    top->shells.push_back({42,offset,0,6,0,8});
    const std::array<std::array<SurfaceIndex,3>,8> triangles{{{0,2,4},{2,1,4},{1,3,4},{3,0,4},{2,0,5},{1,2,5},{3,1,5},{0,3,5}}};
    for(auto tri:triangles)top->triangles.push_back({tri,0});
    for(SurfaceIndex i=0;i<6;++i){top->origins.push_back({i,{}});top->owners.push_back(0);top->target_spacing.push_back(1);}
    independent_detail::adjacency(*top);return IndependentBasins(top,std::move(p));
}
struct Radial {
    TripleDouble operator()(const Point& p)const {
        const double a=p.rSq()-1;TripleDouble f(20+.5*a*a);f.grad=p*(2*a);
        for(size_t i=0;i<3;++i)for(size_t j=0;j<3;++j)f.hess.El(i,j)=4*p[i]*p[j]+(i==j?2*a:0);return f;
    }
};
SurfaceState periodic(Cell cell,size_t atoms=1) {
    voronoi::VoronoiPipeline pipeline;std::vector<Point> fractional{{.5,.5,.5}};if(atoms==2)fractional={{.25,.5,.5},{.75,.5,.5}};
    pipeline.build(fractional,cell,7.,true);SamplingConfig c;c.hm=c.he=.5;
    std::vector<size_t> ids{42};if(atoms==2)ids.push_back(43);return initializeSurface(pipeline.context,cell,ids,c,7);
}
}

TEST(QtaimIndependentAlpha, UsesApprovedLevelsAndDefaultThirdEntry) {
    IndependentAlpha alpha;EXPECT_DOUBLE_EQ(alpha.value(),.7);
    IndependentAlphaOptions o;o.initial=.95;IndependentAlpha full(o);
    std::vector<Point> attraction(2,Point{1,0,0}),normal(2,Point{-1,0,0});std::vector<uint8_t> mask(2);
    for(size_t level=0;level+1<independent_alpha_levels.size();++level){
        EXPECT_DOUBLE_EQ(full.value(),independent_alpha_levels[level]);
        const size_t observations=level==0?3:1;
        for(size_t k=0;k<observations;++k){const auto r=full.update(attraction,normal,mask);EXPECT_EQ(r.changed,k+1==observations);EXPECT_DOUBLE_EQ(r.value,1);}
        EXPECT_DOUBLE_EQ(full.value(),independent_alpha_levels[level+1]);
    }
    EXPECT_FALSE(full.update(attraction,normal,mask).changed);EXPECT_DOUBLE_EQ(full.value(),0);
}
TEST(QtaimIndependentAlpha, NoFalseCancellationBetweenDifferentVerticesOrAtRest) {
    IndependentAlpha alpha;std::vector<Point> a{{1,0,0},{-1,0,0}},normal=a;std::vector<uint8_t> mask(2);
    for(size_t k=0;k<5;++k){auto r=alpha.update(a,normal,mask);EXPECT_DOUBLE_EQ(r.value,0);EXPECT_FALSE(r.changed);}
    a.assign(2,{});normal=a;EXPECT_FALSE(alpha.update(a,normal,mask).valid);
    a.assign(2,{1,0,0});normal.assign(2,{-1,0,0});EXPECT_TRUE(alpha.update(a,normal,mask).valid);EXPECT_DOUBLE_EQ(alpha.value(),.7);
}
TEST(QtaimIndependentAlpha, ExcludedPointsAndInterruptedWindowDoNotLowerAlpha) {
    IndependentAlpha alpha;std::vector<Point> a(2,Point{1,0,0}),n(2,Point{-1,0,0});std::vector<uint8_t> mask(2),all(2,1);
    alpha.update(a,n,mask);alpha.update(a,n,mask);
    EXPECT_FALSE(alpha.update(a,n,all).valid);
    EXPECT_FALSE(alpha.update(a,n,mask).changed);EXPECT_FALSE(alpha.update(a,n,mask).changed);
    EXPECT_TRUE(alpha.update(a,n,mask).changed);EXPECT_DOUBLE_EQ(alpha.value(),.5);
}
TEST(QtaimIndependentAlpha, LowCompensationRestartsConfirmationAfterLevelChange) {
    IndependentAlpha alpha;std::vector<Point> a(2,Point{1,0,0}),normal(2,Point{-1,0,0});std::vector<uint8_t> mask(2);
    for(size_t k=0;k<3;++k)alpha.update(a,normal,mask);
    EXPECT_DOUBLE_EQ(alpha.value(),.5);
    EXPECT_FALSE(alpha.update(a,a,mask).changed); // Low compensation breaks the continuous run.
    EXPECT_FALSE(alpha.update(a,normal,mask).changed);
    EXPECT_FALSE(alpha.update(a,normal,mask).changed);
    EXPECT_TRUE(alpha.update(a,normal,mask).changed);EXPECT_DOUBLE_EQ(alpha.value(),.35);
    EXPECT_TRUE(alpha.update(a,normal,mask).changed);EXPECT_DOUBLE_EQ(alpha.value(),.2);
}
TEST(QtaimIndependentAlpha, RejectsUnsupportedStartAndInvalidThresholds) {
    IndependentAlphaOptions o;o.initial=.6;EXPECT_THROW(IndependentAlpha{o},std::invalid_argument);
    o.initial=.7;o.confirmation_iterations=0;EXPECT_THROW(IndependentAlpha{o},std::invalid_argument);
}
TEST(QtaimAdaptiveFirstStage, LimitsRmsAndRestartsConfirmation) {
    const double budget=.05,target=.03;
    EXPECT_EQ(adaptive_first_detail::stepScale(0.,budget),1.);
    EXPECT_EQ(adaptive_first_detail::stepScale(.009,budget),1.);
    const auto scale=adaptive_first_detail::stepScale(.08,budget);
    EXPECT_DOUBLE_EQ(.08*scale,budget);
    EXPECT_DOUBLE_EQ(adaptive_first_detail::stepScale(.04,budget),1.);
    size_t confirmed=0;
    for(double rms:{.02,.03,.04})confirmed=adaptive_first_detail::advanceConfirmation(confirmed,rms,target);
    EXPECT_EQ(confirmed,0u);
    for(size_t i=1;i<=3;++i) {
        confirmed=adaptive_first_detail::advanceConfirmation(confirmed,.03,target);
        EXPECT_EQ(confirmed,i);
    }
}

TEST(QtaimAdaptiveFirstStage, ZeroFieldCompletesOneShellInThreeSteps) {
    auto shell=octahedron();
    const auto before=shell.positions();
    voronoi::WorkerPool pool(4);
    const auto reports=runAdaptiveFirstStage(shell,[](const Point&){return TripleDouble(1.);},
        .5,.5,.1,.1,1.,10,RelaxationOptions{},&pool);
    ASSERT_EQ(reports.size(),1u);
    EXPECT_EQ(reports.front().transition_step,3u);
    EXPECT_EQ(reports.front().field_evaluations,3*before.size());
    for(const auto& step:reports.front().steps) {
        EXPECT_EQ(step.scale,1.);
        EXPECT_EQ(step.applied_rms,0.);
    }
}

TEST(QtaimIndependentBasins, CentroidMovementKeepsHalfTangentWhileAlphaControlsOnlyNormal) {
    using independent_detail::centroidMovement;const Point direction{2,4,6},normal{0,0,1};
    for(double alpha:{.95,.7,.35,0.}){
        const auto m=centroidMovement(direction,normal,alpha);
        EXPECT_EQ(m.tangential,(Point{1,2,0}));EXPECT_EQ(m.normal,(Point{0,0,6*alpha}));
        EXPECT_EQ(centroidMovement(direction,-normal,alpha).total(),m.total());
    }
    const auto pure_tangent=centroidMovement({2,4,0},normal,0);EXPECT_EQ(pure_tangent.total(),(Point{1,2,0}));
    EXPECT_EQ(centroidMovement({0,0,6},normal,0).total(),Point{});
}
TEST(QtaimIndependentBasins, CompensationUsesOnlyCurrentStepNormalAndAlphaComponents) {
    auto state=octahedron();auto initial=state.positions();initial[2]={.1,1.2,.15};initial[4]={-.08,.17,1.1};state.publish(initial);
    IndependentRelaxationOptions o;o.max_iterations=2;o.mesh.enabled=false;
    auto start=initial;std::vector<Point> normal;double numerator=0,denominator=0;relaxation_detail::Scratch scratch;size_t reports=0;
    o.substep_observer=[&](size_t,IndependentStage stage,const IndependentBasins& s){
        if(stage==IndependentStage::Normal){numerator=denominator=0;normal.clear();for(size_t i=0;i<s.positions().size();++i){
            normal.push_back(s.positions()[i]-start[i]);const auto n=independent_detail::plane(s.topology(),s.positions(),i,scratch).normal;
            const auto d=independent_detail::neighborMean(s.topology(),s.positions(),i)-s.positions()[i];const auto controlled=n*(SurfacePoint::Scalar(n,d)*.7);
            numerator+=(controlled+normal.back()).r();denominator+=controlled.r()+normal.back().r();}}
        if(stage==IndependentStage::Attraction)start=s.positions();
    };
    o.iteration_observer=[&](const IndependentIterationReport& r,const IndependentBasins&){++reports;ASSERT_GT(denominator,0);ASSERT_TRUE(r.compensation.valid);
        EXPECT_NEAR(r.compensation.value,1-numerator/denominator,1e-12);EXPECT_EQ(r.compensation.eligible,initial.size());};
    const auto r=relaxSurface(state,Radial{},o);ASSERT_EQ(r.iterations,2u);EXPECT_EQ(reports,2u);
}

TEST(QtaimIndependentBasins, SplitPreservesClosedPlacedShellsAndVolumesIncludingSelfImages) {
    for(const Cell cell:{Cell(2,2,2,90,90,90),Cell(2,2.2,2.4,80,75,70)}){
        auto shared=periodic(cell);std::vector<BasinCenter> centers{{42,cell.fracToCart()*Point{.5,.5,.5}}};
        auto independent=makeIndependentBasins(shared,centers);const auto& top=independent.topology();ASSERT_EQ(top.shells.size(),1u);
        EXPECT_TRUE(independent_detail::closed(top,top.shells[0]));EXPECT_NEAR(independent_detail::volume(top,top.shells[0],independent.positions()),std::abs(cell.fracToCart().Det()),1e-9);
        EXPECT_EQ(top.triangles.size(),2*shared.topology()->triangles.size());
        for(size_t i=0;i<top.origins.size();++i)EXPECT_LT((independent.positions()[i]-shared.position(top.origins[i])).r(),1e-12);
        auto star=checkIndependentStar(independent);EXPECT_FALSE(star.limited);EXPECT_EQ(star.hidden_count,0u);EXPECT_EQ(star.ambiguous_count,0u);EXPECT_TRUE(star.angular_coverage_valid);
    }
}
TEST(QtaimIndependentBasins, DifferentBasinsHaveIndependentCopiesAndNoNeighborLeakage) {
    const Cell cell(3,2,2,90,90,90);auto shared=periodic(cell,2);
    const std::vector<BasinCenter> centers{{42,cell.fracToCart()*Point{.25,.5,.5}},{43,cell.fracToCart()*Point{.75,.5,.5}}};
    auto state=makeIndependentBasins(shared,centers);const auto& top=state.topology();ASSERT_EQ(top.shells.size(),2u);auto p=state.positions();
    for(size_t v=0;v<p.size();++v)for(size_t j=top.neighbor_offsets[v];j<top.neighbor_offsets[v+1];++j)EXPECT_EQ(top.owners[v],top.owners[top.neighbors[j]]);
    const auto shared_saved=shared.geometry().position(0);const auto saved=p[top.shells[1].first_vertex];p[0]+=Point{.1,.2,.3};state.publish(p);EXPECT_EQ(state.positions()[top.shells[1].first_vertex],saved);
    EXPECT_EQ(shared.geometry().position(0),shared_saved);
}
TEST(QtaimIndependentBasins, RejectsMissingOrDuplicateCenters) {
    auto shared=periodic(Cell(2,2,2,90,90,90));std::vector<BasinCenter> centers;
    EXPECT_THROW(makeIndependentBasins(shared,centers),std::invalid_argument);
    centers={{7,{1,1,1}}};EXPECT_THROW(makeIndependentBasins(shared,centers),std::invalid_argument);
    centers={{42,{1,1,1}},{42,{1,1,1}}};EXPECT_THROW(makeIndependentBasins(shared,centers),std::invalid_argument);
}
TEST(QtaimIndependentBasins, StarIgnoresOwnEndpointAndDetectsOccludedVertex) {
    auto state=octahedron();auto report=checkIndependentStar(state);EXPECT_EQ(report.hidden_count,0u);EXPECT_EQ(report.ambiguous_count,0u);EXPECT_TRUE(report.angular_coverage_valid);
    auto p=state.positions();p[0]={-2,0,0};state.publish(p);report=checkIndependentStar(state);
    EXPECT_EQ(report.hidden[0],1u);EXPECT_GE(report.hidden_count,1u);EXPECT_FALSE(report.angular_coverage_valid);
    auto translated=octahedron({10,-7,3});auto q=translated.positions();q[0]={8,-7,3};translated.publish(q);const auto other=checkIndependentStar(translated);
    EXPECT_EQ(report.hidden,other.hidden);EXPECT_EQ(report.ambiguous,other.ambiguous);
}
TEST(QtaimIndependentBasins, RayBudgetCannotCertifyStar) {
    auto state=octahedron();auto p=state.positions();p[0]={-2,0,0};state.publish(p);EXPECT_TRUE(checkIndependentStar(state,1e-9,0).limited);
}
TEST(QtaimIndependentBasins, FrozenAttractionAndPublicationOrderWithFullUncappedStep) {
    auto state=octahedron();IndependentRelaxationOptions o;o.max_iterations=1;
    o.substep_observer=[&](size_t k,IndependentStage stage,const IndependentBasins& s){EXPECT_EQ(k,1u);
        if(stage==IndependentStage::Normal)EXPECT_NEAR(s.positions()[0][0],1,1e-12);
        else EXPECT_NEAR(s.positions()[0][0],.3,1e-12);
    };
    const auto r=relaxSurface(state,Radial{},o);EXPECT_EQ(r.iterations,1u);EXPECT_EQ(r.publications,2u);EXPECT_DOUBLE_EQ(r.last.alpha_used,.7);EXPECT_DOUBLE_EQ(r.last.alpha_next,.7);
    EXPECT_NEAR(r.last.max_attraction,.7,1e-12);
    EXPECT_EQ(r.final_star.hidden_count,0u);EXPECT_FALSE(r.converged());
}
TEST(QtaimIndependentBasins, AttractionIsNotClippedToShortestEdge) {
    auto state=octahedron();auto p=state.positions();p[2]={.99,.02,0};state.publish(p);
    relaxation_detail::Scratch scratch;const auto plane=independent_detail::plane(state.topology(),p,0,scratch);
    const auto toward=independent_detail::neighborMean(state.topology(),p,0)-p[0];const auto perpendicular=plane.normal*SurfacePoint::Scalar(toward,plane.normal);
    const auto expected=p[0]+(toward-perpendicular)*.5+perpendicular*.7;
    IndependentRelaxationOptions o;o.max_iterations=1;o.mesh.enabled=false;
    o.substep_observer=[&](size_t,IndependentStage stage,const IndependentBasins& s){if(stage==IndependentStage::Attraction){
        EXPECT_LT((s.positions()[0]-expected).r(),1e-12);EXPECT_GT((s.positions()[0]-p[0]).r(),10*.5*(p[2]-p[0]).r());}};
    const auto field=[](const Point&){return TripleDouble(1);};relaxSurface(state,field,o);
}
TEST(QtaimIndependentBasins, NormalPublicationFeedsFreshNeighborPlanesAndAttractionSnapshot) {
    auto state=octahedron();auto p=state.positions();for(auto& x:p)x=x*1.1;p[2]={.1,1.2,.15};p[4]={-.08,.17,1.1};state.publish(p);
    relaxation_detail::Scratch scratch;std::vector<SurfacePoint> old_normals;for(size_t i=0;i<p.size();++i)old_normals.push_back(independent_detail::plane(state.topology(),p,i,scratch).normal);
    std::vector<Point> published;double stale_error=0;IndependentRelaxationOptions o;o.max_iterations=1;o.mesh.enabled=false;
    o.substep_observer=[&](size_t,IndependentStage stage,const IndependentBasins& s){
        if(stage==IndependentStage::Normal){published=s.positions();EXPECT_GT((published[0]-p[0]).r(),0);}
        if(stage==IndependentStage::Attraction)for(size_t i=0;i<p.size();++i){
            const auto n=independent_detail::plane(s.topology(),published,i,scratch).normal;
            const auto d=independent_detail::neighborMean(s.topology(),published,i)-published[i];
            const auto dn=n*SurfacePoint::Scalar(n,d),stale=old_normals[i]*SurfacePoint::Scalar(old_normals[i],d);
            const auto expected=published[i]+(d-dn)*.5+dn*.7;
            EXPECT_LT((s.positions()[i]-expected).r(),1e-12);stale_error=std::max(stale_error,((dn-stale)*.2).r());
        }
    };
    const auto r=relaxSurface(state,Radial{},o);EXPECT_GT(stale_error,1e-6);EXPECT_EQ(r.plane_builds,3u);
}
TEST(QtaimIndependentBasins, NormalStageUsesScalarNewtonAndOutgoingEdgeLimit) {
    auto state=octahedron();auto p=state.positions();for(auto& x:p)x=x*1.1;state.publish(p);const auto before=p;
    IndependentRelaxationOptions o;o.alpha.initial=0;o.max_iterations=1;o.normal.maximum_displacement_fraction=.03;
    o.substep_observer=[&](size_t,IndependentStage stage,const IndependentBasins& s){if(stage!=IndependentStage::Normal)return;
        for(size_t i=0;i<p.size();++i){const auto d=s.positions()[i]-before[i];EXPECT_LE(d.r(),.03*std::sqrt(2.)*1.1+1e-12);EXPECT_NEAR(SurfacePoint::Vector(d,before[i]).r(),0,1e-12);EXPECT_GT(d.r(),0);}};
    const auto r=relaxSurface(state,Radial{},o);EXPECT_EQ(r.iterations,1u);EXPECT_EQ(r.last.max_attraction,0);EXPECT_GT(r.evaluations,0u);
}
TEST(QtaimIndependentBasins, StarIsDisabledDuringOptimizationAndOptionalAtTheEnd) {
    auto state=octahedron();auto p=state.positions();p[0]={-2,0,0};state.publish(p);
    IndependentRelaxationOptions o;o.alpha.initial=0;o.max_iterations=1;o.mesh.enabled=false;
    const auto field=[](const Point&){return TripleDouble(1);};std::vector<Point> attracted;
    o.substep_observer=[&](size_t,IndependentStage stage,const IndependentBasins& s){EXPECT_NE(stage,IndependentStage::StarCorrection);if(stage==IndependentStage::Attraction)attracted=s.positions();};
    const auto r=relaxSurface(state,field,o);EXPECT_EQ(r.publications,2u);EXPECT_EQ(r.ray_tests,0u);EXPECT_FALSE(r.star_checked);EXPECT_EQ(state.positions(),attracted);
    EXPECT_GT(r.last.max_tangential,0);EXPECT_DOUBLE_EQ(r.last.max_alpha_movement,0);
    o.check_final_star=true;const auto checked=relaxSurface(state,field,o);EXPECT_TRUE(checked.star_checked);EXPECT_GT(checked.ray_tests,0u);
    EXPECT_GT(checked.final_star.hidden_count,0u);EXPECT_FALSE(checked.converged());EXPECT_EQ(state.positions(),attracted);
}
TEST(QtaimIndependentBasins, PoorTriangleNeverRollsBackAcceptedNormalMovement) {
    auto state=octahedron();auto p=state.positions();for(auto& v:p)v=v*1.1;p[0]={3,0,0};state.publish(p);
    IndependentRelaxationOptions o;o.alpha.initial=0;o.max_iterations=1;o.mesh.enabled=false;o.normal.minimum_quality=.99;
    o.repair_only_at_alpha_changes=false;
    o.substep_observer=[&](size_t,IndependentStage stage,const IndependentBasins& s){if(stage==IndependentStage::Normal)EXPECT_GT((s.positions()[0]-p[0]).r(),0);};
    const auto r=relaxSurface(state,Radial{},o);EXPECT_EQ(r.plane_builds,3u);EXPECT_EQ(r.ray_tests,0u);EXPECT_GT(r.last.remaining_bad_triangles,0u);
}
TEST(QtaimIndependentBasins, ShortEdgeCollapseRepairsCurrentGeometryAndPreservesClosure) {
    auto state=octahedron();auto p=state.positions();p[2]={.99,.02,0};state.publish(p);
    IndependentMeshOptions options;options.rounds=1;options.max_operations=1;
    const auto r=IndependentMeshEditor::repair(state,options);EXPECT_EQ(r.collapses,1u);EXPECT_EQ(r.splits,0u);EXPECT_EQ(state.positions().size(),5u);
    EXPECT_TRUE(independent_detail::closed(state.topology(),state.topology().shells[0]));
    EXPECT_LT((state.positions()[0]-(p[0]+p[2])*.5).r(),1e-12);EXPECT_EQ(r.new_to_old[0],invalid_surface_index);
}
TEST(QtaimIndependentBasins, LongEdgeSplitChangesBothIncidentTrianglesWithoutCracks) {
    auto state=octahedron();auto p=state.positions();p[0]={4,0,0};state.publish(p);
    IndependentMeshOptions options;options.maximum_shape_ratio=2;options.collapse_fraction=.001;options.rounds=1;options.max_operations=1;
    const auto r=IndependentMeshEditor::repair(state,options);EXPECT_EQ(r.splits,1u);EXPECT_EQ(r.collapses,0u);EXPECT_EQ(state.positions().size(),7u);EXPECT_EQ(state.topology().triangles.size(),10u);
    EXPECT_TRUE(independent_detail::closed(state.topology(),state.topology().shells[0]));EXPECT_EQ(state.positions()[0],p[0]);EXPECT_EQ(r.new_to_old.back(),invalid_surface_index);
}
TEST(QtaimIndependentBasins, DensityRefinementCountsUniqueEdgesAndSplitsTheSelectedEdge) {
    auto state=octahedron();
    auto p=state.positions();
    p[0]={1.1,0,0};
    state.publish(p);
    std::vector<relaxation_detail::FieldCache> samples;
    for (auto point : p) samples.push_back({point,TripleDouble(1),true});
    samples[1].value.val=4;
    IndependentMeshOptions options;
    options.rounds=1;
    const auto result=IndependentMeshEditor::repair(state,options,{},samples,4,{},0,false,0,nullptr,&unit_midpoint_density);
    EXPECT_TRUE(result.density.checked);
    EXPECT_EQ(result.density.candidates,4u);
    EXPECT_EQ(result.density.splits,1u);
    EXPECT_EQ(result.density.deferred,3u);
    ASSERT_EQ(state.positions().size(),7u);
    EXPECT_EQ(state.positions().back(),(p[1]+p[2])*.5);
    EXPECT_EQ(state.topology().triangles.size(),10u);
    EXPECT_TRUE(independent_detail::closed(state.topology(),state.topology().shells[0]));
}
TEST(QtaimIndependentBasins, RetargetingSplitsByDensityAndLengthAndPreservesClosure) {
    auto state=octahedron();
    std::vector<relaxation_detail::FieldCache> samples;
    for(const auto& p:state.positions())samples.push_back({p,TripleDouble(p[0]>0?8:1),true});
    constexpr double target=.6, threshold=2*4*target*target;
    IndependentMeshOptions options;
    options.rounds=96;
    const auto result=IndependentMeshEditor::repair(state,options,{},samples,threshold,{},0,false,target,nullptr,&unit_midpoint_density);
    EXPECT_EQ(result.collapses,0u);
    EXPECT_GT(result.density.splits,0u);
    EXPECT_GT(result.length_splits,0u);
    EXPECT_EQ(result.density.deferred,0u);
    EXPECT_EQ(result.remaining_long_edges,0u);
    EXPECT_TRUE(independent_detail::closed(state.topology(),state.topology().shells[0]));
    for(double h:state.topology().target_spacing)EXPECT_DOUBLE_EQ(h,target);
}
TEST(QtaimIndependentBasins, DensityRepairCleansShortEdgesWithLocalIncidence) {
    auto state=octahedron();
    auto positions=state.positions();
    positions[2]=positions[0];
    state.publish(positions);
    constexpr double target=.8;
    std::vector<relaxation_detail::FieldCache> samples;
    for(const auto& p:positions)samples.push_back({p,TripleDouble(1),true});
    IndependentMeshOptions options;
    options.rounds=32;
    const auto result=IndependentMeshEditor::repair(state,options,{},samples,10.,{},0,false,target,nullptr,&unit_midpoint_density);
    EXPECT_GT(result.splits,0u);
    EXPECT_GT(result.short_edge_collapses,0u);
    EXPECT_TRUE(independent_detail::closed(state.topology(),state.topology().shells[0]));
    auto rebuilt=state.topology();
    independent_detail::adjacency(rebuilt);
    EXPECT_EQ(state.topology().neighbors,rebuilt.neighbors);
    EXPECT_EQ(state.topology().neighbor_offsets,rebuilt.neighbor_offsets);
    EXPECT_EQ(state.topology().incident_triangles,rebuilt.incident_triangles);
    EXPECT_EQ(state.topology().triangle_offsets,rebuilt.triangle_offsets);
}
TEST(QtaimIndependentBasins, DensityTargetSpacingIsGeometricAcrossAlphaLevels) {
    const IndependentDensityRefinement refinement{1,.3,.15};
    ASSERT_NO_THROW(refinement.validate());
    const double q=std::pow(.5,1./5);
    const std::array<double,6> alpha{.7,.5,.35,.2,.1,0};
    EXPECT_DOUBLE_EQ(refinement.targetSpacing(alpha.front(),alpha.front()),.3);
    for(size_t i=1;i<alpha.size();++i)
        EXPECT_NEAR(refinement.targetSpacing(alpha.front(),alpha[i]),.3*std::pow(q,double(i)),1e-15);
    EXPECT_DOUBLE_EQ(refinement.targetSpacing(alpha.front(),0),.15);
    EXPECT_NEAR(refinement.targetSpacing(.35,.2),.3*std::pow(.5,1./3),1e-15);
    const IndependentDensityRefinement fixed{1,.3};
    EXPECT_DOUBLE_EQ(fixed.targetSpacing(.7,0),.3);
}
TEST(QtaimIndependentBasins, NeighborPlanePullReducesNegativeGapAcrossPeriodicImages) {
    IndependentTopology top;
    top.shells={{42},{43}};
    top.owners={0,1};
    IndependentNeighborPlaneOptions options{Cell(10,10,10,90,90,90)};
    const std::array<independent_detail::Plane,2> planes{{{{1,0,0},1,true},{{-1,0,0},1,true}}};
    const std::array<Point,2> overlap{{{.1,1,1},{9.9,1,1}}};
    std::array<Point,2> next;
    const auto report=independent_detail::pullTowardNeighborPlanes(top,overlap,planes,options,next);
    EXPECT_EQ(report.pairs,1u);
    EXPECT_EQ(report.moved,2u);
    EXPECT_NEAR(next[0][0],.08,1e-12);
    EXPECT_NEAR(next[1][0],9.92,1e-12);
    const std::array<Point,2> separated{overlap[1],overlap[0]};
    const auto untouched=independent_detail::pullTowardNeighborPlanes(top,separated,planes,options,next);
    EXPECT_EQ(untouched.moved,0u);
    EXPECT_EQ(next,separated);
    options.close_gaps=true;
    const auto pulled=independent_detail::pullTowardNeighborPlanes(top,separated,planes,options,next);
    EXPECT_EQ(pulled.pairs,1u);
    EXPECT_EQ(pulled.gap_pairs,1u);
    EXPECT_NEAR(next[0][0],9.92,1e-12);
    EXPECT_NEAR(next[1][0],.08,1e-12);
    const auto still_recedes=independent_detail::pullTowardNeighborPlanes(top,overlap,planes,options,next);
    EXPECT_EQ(still_recedes.pairs,1u);
    EXPECT_EQ(still_recedes.gap_pairs,0u);
    EXPECT_NEAR(next[0][0],.08,1e-12);
    EXPECT_NEAR(next[1][0],9.92,1e-12);
    const std::array<independent_detail::Plane,2> disagree{{
        {{1,0,0},1,true},{{-.9,-std::sqrt(.19),0},1,true}}};
    const std::array<Point,2> skewed{{{1,1,1},{1.01,.92,1}}};
    const auto rejected=independent_detail::pullTowardNeighborPlanes(top,skewed,disagree,options,next);
    EXPECT_EQ(rejected.pairs,0u);
    EXPECT_EQ(next,skewed);
}
TEST(QtaimIndependentBasins, NeighborPlanePullDoesNotReachPastACloserThirdBasin) {
    IndependentTopology top;
    top.shells={{42},{43},{44}};
    top.owners={0,1,2};
    const IndependentNeighborPlaneOptions options{Cell(10,10,10,90,90,90)};
    const std::array<independent_detail::Plane,3> planes{{
        {{1,0,0},1,true},{{-1,0,0},1,true},{{1,0,0},1,true}}};
    const std::array<Point,3> positions{{{1.2,1,1},{1,1,1},{1.15,1,1}}};
    std::array<Point,3> next;
    const auto report=independent_detail::pullTowardNeighborPlanes(top,positions,planes,options,next);
    EXPECT_EQ(report.pairs,0u);
    EXPECT_EQ(next,positions);
}
TEST(QtaimIndependentBasins, ActiveProbesUseHalfTheMeanOfRawPeriodicDisplacements) {
    const Cell cell(10,10,10,90,90,90);
    const std::array<Point,2> positions{{{.1,1,1},{5,1,1}}};
    const std::array<Point,3> fractional{{{.99,.1,.1},{.013,.1,.1},{.05,.1,.1}}};
    std::array<Point,2> next;
    independent_detail::pullTowardActiveProbes(cell,.3,positions,fractional,next,nullptr);
    EXPECT_NEAR(next[0][0],.0575,1e-12);
    EXPECT_NEAR(next[0][1],1,1e-12);
    EXPECT_EQ(next[1],positions[1]);
}
TEST(QtaimIndependentBasins, ActiveProbePublicationPrecedesFieldAndDoesNotEnterNormalMovement) {
    auto state=octahedron();
    IndependentRelaxationOptions options;
    options.max_iterations=1;
    const Point translation{.02,0,0};
    size_t evaluations=0;
    bool published=false;
    options.active_probe_correction=[&](const IndependentBasins& current,std::span<Point> next,std::span<Point>) {
        EXPECT_EQ(evaluations,0u);
        for(size_t i=0;i<next.size();++i)next[i]=current.positions()[i]+translation;
        return IndependentActiveProbeReport{};
    };
    options.substep_observer=[&](size_t,IndependentStage stage,const IndependentBasins&) {
        if(stage==IndependentStage::ActiveProbes) {
            EXPECT_EQ(evaluations,0u);
            published=true;
        }
    };
    const auto field=[&](const Point&) {
        EXPECT_TRUE(published);
        ++evaluations;
        return TripleDouble(1);
    };
    const auto result=relaxSurface(state,field,options);
    ASSERT_EQ(result.iterations,1u);
    EXPECT_EQ(result.last.active_probes.moved,6u);
    EXPECT_NEAR(result.last.active_probes.max_movement,.02,1e-12);
    EXPECT_DOUBLE_EQ(result.last.max_normal,0);
}
TEST(QtaimIndependentBasins, ActiveProbeRollbackRequiresFourConsecutiveStepsAboveHalf) {
    independent_detail::ActiveProbeRollbackStreak streak;
    const Point normal{2,0,0};
    for(size_t i=0;i<3;++i) {
        streak.observe(normal,{-1.1,.2,0});
        EXPECT_FALSE(streak.persistent());
    }
    streak.observe(normal,{-1.1,0,0});
    EXPECT_TRUE(streak.persistent());
    streak.observe(normal,{-1,0,0});
    EXPECT_EQ(streak.steps,0u);
    EXPECT_FALSE(streak.persistent());
    streak.observe(normal,{-1.1,0,0});
    streak.observe({},{-1.1,0,0});
    EXPECT_EQ(streak.steps,0u);
}
TEST(QtaimIndependentBasins, RollbackRefinementSplitsOnlyLongEdgesIncidentToPersistentVoidRollback) {
    auto state=octahedron();
    const auto original=state.positions();
    std::vector<independent_detail::ActiveProbeRollbackStreak> streaks(original.size());
    for(size_t i=0;i<4;++i)streaks[1].observe({.02,0,0},{-.015,0,0},{-.01,0,0},1e-6);
    for(size_t i=0;i<4;++i)streaks[0].observe({.02,0,0},{-.015,0,0},{-.005,0,0},1e-6);
    EXPECT_EQ(streaks[1].void_steps,4u);
    EXPECT_EQ(streaks[0].void_steps,0u);
    const auto too_short=IndependentMeshEditor::repair(state,{},{},{},0,streaks,1.1);
    EXPECT_EQ(too_short.rollback_splits,0u);
    IndependentMeshOptions options;
    options.rounds=1;
    const auto refined=IndependentMeshEditor::repair(state,options,{},{},0,streaks,.6);
    EXPECT_EQ(refined.rollback_splits,1u);
    EXPECT_EQ(refined.splits,1u);
    EXPECT_EQ(refined.density.splits,0u);
    EXPECT_EQ(state.positions().back(),(original[1]+original[2])*.5);
    EXPECT_DOUBLE_EQ(state.topology().target_spacing.back(),.6);
    EXPECT_TRUE(independent_detail::closed(state.topology(),state.topology().shells[0]));
}
TEST(QtaimIndependentBasins, DeferredActiveProbesStartOnTheFirstIterationThatUsesZeroAlpha) {
    auto state=octahedron();
    IndependentRelaxationOptions options;
    options.alpha.initial=.1;
    options.normal.flux_relative=1e-8;
    options.normal.flux_absolute=1e-10;
    options.active_probes_after_alpha_zero=true;
    options.stop_on_convergence=false;
    options.max_iterations=5;
    size_t completed=0,calls=0;
    options.iteration_observer=[&](const auto& report,const auto&){completed=report.iteration;};
    options.active_probe_correction=[&](const IndependentBasins& current,std::span<Point> next,std::span<Point>) {
        EXPECT_EQ(completed,4u);
        ++calls;
        std::copy(current.positions().begin(),current.positions().end(),next.begin());
        return IndependentActiveProbeReport{};
    };
    const auto result=relaxSurface(state,Radial{},options);
    EXPECT_EQ(result.iterations,5u);
    EXPECT_DOUBLE_EQ(result.alpha,0);
    EXPECT_EQ(calls,1u);
}
TEST(QtaimIndependentBasins, DensityRefinementAtZeroUsesFieldBeforeNormalMovement) {
    auto state=octahedron();
    auto initial=state.positions();
    initial[0]={1,.2,0};
    state.publish(initial);
    IndependentRelaxationOptions options;
    options.alpha.initial=0;
    options.repair_only_at_alpha_changes=false;
    options.density_refinement=IndependentDensityRefinement{10,1};
    options.max_iterations=1;
    options.mesh.rounds=1;
    std::vector<Point> published;
    options.substep_observer=[&](size_t,IndependentStage stage,const IndependentBasins& current) {
        if(stage==IndependentStage::Attraction)published=current.positions();
    };
    std::vector<Point> sampled;
    const auto field=[hot=initial[0],&sampled](const Point& p){
        sampled.push_back(p);
        return TripleDouble((p-hot).rSq()<1e-4?100:1);
    };
    const auto result=relaxSurface(state,field,options);
    ASSERT_FALSE(published.empty());
    EXPECT_GT((published[0]-initial[0]).rSq(),1e-4);
    EXPECT_TRUE(result.last.density_mesh.checked);
    EXPECT_EQ(result.last.density_mesh.candidates,4u);
    EXPECT_GT(result.last.density_mesh.splits,0u);
    EXPECT_EQ(result.last.density_mesh.midpoint_samples,result.last.mesh_splits);
    ASSERT_EQ(result.evaluations,initial.size()+result.last.density_mesh.midpoint_samples);
    ASSERT_EQ(sampled.size(),result.evaluations);
    for(size_t i=initial.size();i<sampled.size();++i)
        EXPECT_NE(std::find(state.positions().begin(),state.positions().end(),sampled[i]),state.positions().end());
}
TEST(QtaimIndependentBasins, ZeroAlphaConvergesOnlyWithFinalFieldAndValidStar) {
    auto state=octahedron();auto p=state.positions();for(auto& x:p)x=x*1.1;state.publish(p);
    IndependentRelaxationOptions o;o.alpha.initial=0;o.check_final_star=true;o.normal.flux_relative=1e-8;o.normal.flux_absolute=1e-10;
    o.normal_step_from_cached_field=false;
    const auto r=relaxSurface(state,Radial{},o);ASSERT_TRUE(r.converged())<<int(r.status)<<" "<<r.last.max_scaled_flux;
    EXPECT_LE(r.last.max_scaled_flux,1);EXPECT_EQ(r.final_star.hidden_count,0u);EXPECT_TRUE(r.final_star.angular_coverage_valid);
    for(auto x:state.positions())EXPECT_NEAR(x.r(),1,1e-8);
}
TEST(QtaimIndependentBasins, StopCallbackCanObserveAdditionalConvergedIterations) {
    auto state=octahedron();
    IndependentRelaxationOptions options;
    options.alpha.initial=0;
    options.stop_on_convergence=false;
    options.stop_after_iteration=[](const auto& report,const auto&){return report.iteration==3;};
    const auto field=[](const Point&){return TripleDouble(1);};
    const auto result=relaxSurface(state,field,options);
    EXPECT_EQ(result.status,RelaxationStatus::Stopped);
    EXPECT_EQ(result.iterations,3u);
    EXPECT_DOUBLE_EQ(result.alpha,0);
    EXPECT_EQ(result.evaluations,3*state.positions().size());
    EXPECT_TRUE(result.last.flux_sampled_before_normal);
}
TEST(QtaimIndependentBasins, ActualReturnCompensationLowersAlphaAfterAttractionPublication) {
    auto state=octahedron();IndependentRelaxationOptions o;o.alpha.initial=.1;o.normal.flux_relative=1e-8;o.normal.flux_absolute=1e-10;
    o.density_refinement=IndependentDensityRefinement{100,1};
    o.repair_only_at_alpha_changes=false;
    size_t last_correction=0,changes=0;
    o.substep_observer=[&](size_t k,IndependentStage stage,const IndependentBasins&){if(stage==IndependentStage::Attraction)last_correction=k;};
    o.iteration_observer=[&](const IndependentIterationReport& r,const IndependentBasins&){EXPECT_EQ(last_correction,r.iteration);
        if(r.iteration<=3)EXPECT_DOUBLE_EQ(r.alpha_next,.1);
        if(r.iteration==1)EXPECT_TRUE(r.compensation.valid); // No previous iteration is needed.
        EXPECT_EQ(r.density_mesh.checked,r.alpha_next==0);
        if(r.compensation.changed){++changes;EXPECT_EQ(r.iteration,4u);EXPECT_DOUBLE_EQ(r.alpha_used,.1);EXPECT_DOUBLE_EQ(r.alpha_next,0);}
    };
    const auto r=relaxSurface(state,Radial{},o);EXPECT_TRUE(r.converged())<<int(r.status);EXPECT_EQ(changes,1u);EXPECT_DOUBLE_EQ(r.alpha,0);
}
TEST(QtaimIndependentBasins, TransitionOnlyRepairSkipsTheInitialAndOrdinarySteps) {
    auto state=octahedron();
    IndependentRelaxationOptions options;
    options.alpha.initial=.1;
    options.measure_iteration_timing=true;
    options.stop_on_convergence=false;
    options.stop_after_iteration=[](const auto& report,const auto&){return report.alpha_next==0;};
    std::vector<size_t> repair_steps;
    options.iteration_observer=[&](const auto& report,const auto&){
        ASSERT_TRUE(report.timing);
        if(report.timing->mesh_repair>0)repair_steps.push_back(report.iteration);
    };
    const auto result=relaxSurface(state,Radial{},options);
    EXPECT_EQ(result.status,RelaxationStatus::Stopped);
    EXPECT_EQ(repair_steps,(std::vector<size_t>{result.iterations}));
}
TEST(QtaimIndependentBasins, ParallelAndSerialStagesAgree) {
    auto shared=periodic(Cell(2,2,2,90,90,90));const std::vector<BasinCenter> centers{{42,{1,1,1}}};auto a=makeIndependentBasins(shared,centers);auto b=a;
    const auto field=[](const Point& p){TripleDouble f(20);for(size_t k=0;k<3;++k){const double x=p[k]-1;f.val+=.5*x*x;f.grad[k]=x;f.hess.El(k,k)=1;}return f;};
    IndependentRelaxationOptions o;o.max_iterations=3;voronoi::WorkerPool pool(4);const auto ra=relaxSurface(a,field,o),rb=relaxSurface(b,field,o,&pool);
    EXPECT_EQ(ra.status,rb.status);EXPECT_EQ(ra.evaluations,rb.evaluations);EXPECT_EQ(ra.ray_tests,rb.ray_tests);EXPECT_EQ(ra.alpha,rb.alpha);
    EXPECT_EQ(a.positions(),b.positions());EXPECT_EQ(ra.final_star.hidden,rb.final_star.hidden);
}
TEST(QtaimIndependentBasins, EvaluationLimitAndThrownFieldDoNotPublishPartialStage) {
    auto state=octahedron();const auto before=state.positions();IndependentRelaxationOptions o;o.max_evaluations=1;
    auto r=relaxSurface(state,Radial{},o);EXPECT_EQ(r.status,RelaxationStatus::EvaluationLimit);EXPECT_EQ(state.positions(),before);EXPECT_EQ(r.publications,0u);
    o.max_evaluations=1000;EXPECT_THROW(relaxSurface(state,[](const Point&)->TripleDouble{throw std::runtime_error("test");},o),std::runtime_error);EXPECT_EQ(state.positions(),before);
    const auto bad=[](const Point&){TripleDouble f;f.grad[0]=NAN;return f;};r=relaxSurface(state,bad,o);EXPECT_EQ(r.status,RelaxationStatus::InvalidField);EXPECT_EQ(state.positions(),before);
}

TEST(QtaimDirectVoronoiStart, PeriodicCellsGiveSeparateShellsAndDeterministicMeshing) {
    const Cell cell(6,4,5,90,90,90);
    const std::vector<Point> sites{{.9,.5,.5},{.4,.5,.5}};
    const std::vector<StableAtomId> atoms{9,3};
    const std::vector<BasinCenter> centers{{3,cell.fracToCart()*sites[1]},
        {9,cell.fracToCart()*(sites[0]+Point{1,0,0})}};
    SamplingConfig sampling;
    IndependentInitializationOptions options;
    options.coverage_samples=512;
    IndependentInitializationDiagnostics diagnostics;
    voronoi::WorkerPool pool(2);
    auto parallel=initializeIndependentBasins(sites,cell,atoms,centers,sampling,11,&pool,options,&diagnostics);
    const auto serial=initializeIndependentBasins(sites,cell,atoms,centers,sampling,11);
    ASSERT_EQ(parallel.topology().shells.size(),2u);
    EXPECT_EQ(parallel.topology().frame,11u);
    EXPECT_EQ(parallel.positions(),serial.positions());
    EXPECT_EQ(diagnostics.samples,512u);
    EXPECT_EQ(diagnostics.ambiguous,0u);
    EXPECT_EQ(diagnostics.uncovered,0u);
    EXPECT_EQ(diagnostics.overlapping,0u);
    EXPECT_NEAR(diagnostics.shell_volume,120.,1e-8);
    EXPECT_EQ(parallel.topology().shells.front().atom,3u);
    const auto& shell=parallel.topology().shells.back();
    EXPECT_EQ(shell.atom,9u);
    auto positions=parallel.positions();
    double maximum_x=-INFINITY;
    for(size_t i=shell.first_vertex;i<shell.end_vertex;++i) {
        maximum_x=std::max(maximum_x,positions[i][0]);
        positions[i]+=Point{.1,0,0};
    }
    EXPECT_NEAR(maximum_x,12.9,1e-8);
    for(size_t j=shell.first_triangle;j<shell.end_triangle;++j) {
        const auto& triangle=parallel.topology().triangles[j];
        EXPECT_EQ(triangle.source_triangle,invalid_surface_index);
        for(auto v:triangle.vertices) {
            EXPECT_GE(v,shell.first_vertex);
            EXPECT_LT(v,shell.end_vertex);
        }
    }
    parallel.publish(positions);
    for(size_t i=0;i<shell.first_vertex;++i) EXPECT_EQ(parallel.positions()[i],serial.positions()[i]);
}

TEST(QtaimCrystalSymmetry, BuildsRepresentativesWithFullNeighborsAndExpandsOutward) {
    const Cell cell(6,5,4,90,90,90);
    const std::vector<Point> sites{{.14,.23,.31},{.86,.77,.69}};
    const std::vector<uint32_t> profiles{0,0};
    const std::vector<StableAtomId> ids{42,43};
    const std::vector<BasinCenter> centers{{42,cell.fracToCart()*sites[0]},{43,cell.fracToCart()*sites[1]}};
    const std::array operations{geometry::Symm<double>("x,y,z"),geometry::Symm<double>("-x,-y,-z")};
    const auto orbits=makeCrystalSymmetryOrbits(cell,sites,profiles,operations);
    ASSERT_EQ(orbits.selected,(std::vector<uint8_t>{1,0}));
    EXPECT_EQ(orbits.multiplicity,2u);
    EXPECT_EQ(orbits.images[1].representative,0u);
    const auto full=initializeIndependentBasins(sites,cell,ids,centers);
    const auto reduced=initializeSymmetricIndependentBasins(sites,cell,ids,centers,orbits);
    ASSERT_EQ(reduced.topology().shells.size(),1u);
    const auto expanded=expandSymmetricIndependentBasins(reduced,centers,orbits);
    ASSERT_EQ(expanded.topology().shells.size(),2u);
    for(size_t i=0;i<ids.size();++i) {
        const auto boundary=makeBasinBoundary(expanded,ids[i]);
        EXPECT_EQ(boundary.locateFromExterior(centers[i].position),BasinPointLocation::Inside);
        EXPECT_NEAR(boundary.signedMeshVolume(),makeBasinBoundary(full,ids[i]).signedMeshVolume(),1e-8);
    }
    auto broken=sites;
    broken[1][0]+=.001;
    EXPECT_THROW(makeCrystalSymmetryOrbits(cell,broken,profiles,operations),std::invalid_argument);
    const auto fixed=makeCrystalSymmetryOrbits(cell,std::vector<Point>{{0,0,0}},std::array<uint32_t,1>{0},operations);
    EXPECT_TRUE(fixed.hasSpecialPositions());
    ASSERT_EQ(fixed.stabilizers.size(),1u);
    EXPECT_EQ(fixed.stabilizers.front().size(),2u);
}

TEST(QtaimCrystalSymmetry, SymmetricSeedCellsPreserveVolumesAndPeriodicFaceOwners) {
    const Cell cell(6,5,4,90,90,90);
    const std::vector<Point> sites{{.1,.23,.31},{.9,.77,.69}};
    const std::vector<BasinCenter> centers{{42,cell.fracToCart()*sites[0]},{43,cell.fracToCart()*sites[1]}};
    const std::array ops{geometry::Symm<double>("-x,-y,-z"),geometry::Symm<double>("x,y,z")};
    const auto orbits=makeCrystalSymmetryOrbits(cell,sites,std::array<uint32_t,2>{0,0},ops);
    const auto seeds=makeSymmetricVoronoiSeeds(octahedron(centers[0].position),cell,centers,orbits);
    ASSERT_EQ(seeds.fractional.size(),14u);
    EXPECT_EQ(seeds.anchors,2u);
    voronoi::VoronoiPipeline full,reduced;
    full.buildPeriodicWithCutCycles(seeds.fractional,cell,9.);
    buildSymmetricVoronoiCells(reduced,cell,seeds,9.);
    for(size_t i=0;i<seeds.fractional.size();++i) {
        EXPECT_EQ(reduced.context.cells[i].active,bool(seeds.selected[i]));
        const auto image=symmetricVoronoiCellImage(reduced.context,cell,seeds,i);
        const auto& reference=full.context.cells[i];
        EXPECT_NEAR(image.meta.volume,reference.meta.volume,1e-8);
        double signed_volume=0.;
        for(size_t j=0;j<image.topo.face.size();++j) {
            const auto& face=image.topo.face.data()[j];
            ASSERT_FALSE(face._pad&1);
            std::vector<Point> cycle;
            auto edge=face.first_edge_id;
            do {
                const auto& half_edge=image.topo.edge.get_by_id(edge);
                cycle.push_back(image.topo.vert.get_by_id(half_edge.origin_vertex_id).pos);
                edge=half_edge.next_edge_id;
            } while(edge!=face.first_edge_id);
            ASSERT_GE(cycle.size(),3u);
            const auto a=cycle.front()-image.meta.center;
            for(size_t k=1;k+1<cycle.size();++k) {
                const auto b=cycle[k]-image.meta.center, c=cycle[k+1]-image.meta.center;
                signed_volume+=Point::Scalar(a,Point::Vector(b,c))/6.;
            }
            const auto begin=reference.topo.face.data();
            EXPECT_TRUE(std::any_of(begin,begin+reference.topo.face.size(),[&](const auto& other){
                return face.other_cell==other.other_cell&&face.other_shift.get_code()==other.other_shift.get_code();
            }));
        }
        EXPECT_NEAR(signed_volume,reference.meta.volume,1e-8);
    }
}

TEST(QtaimCrystalSymmetry, SymmetricActiveProbesMatchExplicitPeriodicOrbits) {
    const Cell cell(2.8,2.8,2.8,90,90,90);
    const std::vector<Point> sites{{.10,.11,.12},{.90,.89,.88}};
    const std::vector<BasinCenter> centers{{42,cell.fracToCart()*sites[0]},{43,cell.fracToCart()*sites[1]}};
    const std::array operations{geometry::Symm<double>("x,y,z"),geometry::Symm<double>("-x,-y,-z")};
    const auto orbits=makeCrystalSymmetryOrbits(cell,sites,std::array<uint32_t,2>{0,0},operations);
    const auto representative=octahedron(centers[0].position);
    const auto full=expandSymmetricIndependentBasins(representative,centers,orbits);
    SymmetricActiveProbes correction(cell,centers,orbits,.65,200);
    std::vector<Point> probes{correction.fold({.007,.009,.011})};
    std::mt19937_64 random(43);
    for(size_t i=0;i<200;++i) {
        Point p;
        for(size_t j=0;j<3;++j)p[j]=double(random()>>11)*0x1p-53;
        probes.push_back(correction.fold(p));
    }
    const std::array boundaries{makeBasinBoundary(full,42),makeBasinBoundary(full,43)};
    const auto explicit_count=[&](const Point& p) {
        size_t count=0;
        for(const auto& boundary:boundaries)
            for(int x=-1;x<=1;++x)for(int y=-1;y<=1;++y)for(int z=-1;z<=1;++z) {
                const auto query=cell.fracToCart()*(p+Point{double(x),double(y),double(z)});
                count+=boundary.locateAlongNucleusSegment(query,true)!=BasinPointLocation::Outside;
            }
        return count;
    };
    const auto count=correction.membership(representative,probes);
    std::vector<Point> active;
    std::vector<uint8_t> void_flags;
    size_t void_count=0,overlap_count=0;
    for(size_t i=0;i<probes.size();++i) {
        std::vector<Point> orbit;
        correction.appendOrbit(probes[i],orbit);
        for(const auto& p:orbit) {
            const auto owners=explicit_count(p);
            EXPECT_EQ(count[i],owners);
            if(owners==1)continue;
            active.push_back(p);
            void_flags.push_back(owners==0);
        }
        void_count+=count[i]==0;
        overlap_count+=count[i]>1;
    }
    ASSERT_GT(void_count,0u);
    ASSERT_GT(overlap_count,0u);
    std::vector<Point> expected(full.positions().size()),expected_void(expected.size()),next(6),next_void(6);
    independent_detail::pullTowardActiveProbes(cell,.65,full.positions(),active,expected,nullptr,void_flags,expected_void);
    const auto report=correction.apply(representative,probes,probes.size(),next,next_void);
    EXPECT_EQ(report.void_probes,void_count);
    EXPECT_EQ(report.overlap_probes,overlap_count);
    EXPECT_EQ(report.retained_probes,void_count+overlap_count);
    EXPECT_EQ(probes.size(),report.retained_probes);
    for(size_t i=0;i<next.size();++i) {
        EXPECT_LT((next[i]-expected[i]).r(),1e-12);
        EXPECT_LT((next_void[i]-expected_void[i]).r(),1e-12);
    }
    std::vector<Point> fixed;
    correction.appendOrbit({0,0,0},fixed);
    EXPECT_EQ(fixed.size(),1u);
}

TEST(QtaimDirectVoronoiStart, ReportsVoidsAndOverlapWithoutRejectingShells) {
    const Cell cell(6,4,5,90,90,90);
    const std::vector<Point> sites{{.9,.5,.5},{.4,.5,.5}};
    const std::vector<StableAtomId> atoms{9,3};
    const Point displacement{.15,0,0};
    const std::vector<BasinCenter> centers{{9,cell.fracToCart()*sites[0]+displacement},{3,cell.fracToCart()*sites[1]}};
    voronoi::VoronoiPipeline pipeline;
    pipeline.build(sites,cell,12.,true);
    auto& shifted=pipeline.context.cells[0];
    shifted.meta.center+=displacement;
    shifted.topo.vert.for_each([&](auto& v){v.pos+=displacement;});
    IndependentInitializationDiagnostics diagnostics;
    const auto state=initializeIndependentBasins(pipeline.context,cell,atoms,centers,{},0,nullptr,{},&diagnostics);
    EXPECT_EQ(state.topology().shells.size(),2u);
    EXPECT_NEAR(diagnostics.uncovered_volume,3.,.6);
    EXPECT_NEAR(diagnostics.overlap_volume,3.,.6);
    EXPECT_EQ(diagnostics.ambiguous,0u);
}

TEST(QtaimDirectVoronoiStart, ReportsTheBasinWithAnOutsideNucleus) {
    const Cell cell(6,4,5,90,90,90);
    const std::vector<Point> sites{{.9,.5,.5},{.4,.5,.5}};
    const std::vector<StableAtomId> atoms{9,3};
    const std::vector<BasinCenter> centers{{9,cell.fracToCart()*sites[0]+Point{1.7,0,0}},
                                           {3,cell.fracToCart()*sites[1]}};
    try {
        auto state=initializeIndependentBasins(sites,cell,atoms,centers);
        (void)state;
        FAIL()<<"Expected the outside nucleus to be rejected";
    } catch(const std::invalid_argument& error) {
        EXPECT_NE(std::string(error.what()).find("basin 9: nucleus is outside"),std::string::npos)<<error.what();
    }
}

TEST(QtaimPairDensityStart, FindsTheShiftedPairMinimumAndZeroDensityGap) {
    const std::vector<RadialSpline> profiles{{1,2,1,{2,0}},{1,2,1,{8,0}}};
    voronoi::PairMinimumScratch scratch;
    const double expected=(7-std::sqrt(13.))/3;
    const auto ab=voronoi::findPairMinimum(profiles[0].spline,profiles[1].spline,3,scratch);
    const auto ba=voronoi::findPairMinimum(profiles[1].spline,profiles[0].spline,3,scratch);
    ASSERT_TRUE(ab.hasInteriorCut(3.));
    ASSERT_TRUE(ba.hasInteriorCut(3.));
    EXPECT_NEAR(ab.distance,expected,1e-12);
    EXPECT_NEAR(ba.distance,3-expected,1e-12);
    const auto zero=voronoi::findPairMinimum(profiles[0].spline,profiles[1].spline,6,scratch);
    ASSERT_TRUE(zero.hasInteriorCut(6.));
    EXPECT_DOUBLE_EQ(zero.distance,3.);
}

TEST(QtaimPairDensityStart, ChangesPeriodicPlaneAndKeepsSeparateShellsWithOrWithoutLookup) {
    const Cell cell(6,4,5,90,90,90);
    const std::vector<Point> sites{{.9,.5,.5},{.4,.5,.5}};
    const std::vector<StableAtomId> atoms{9,3};
    const std::vector<BasinCenter> centers{{3,cell.fracToCart()*sites[1]},
        {9,cell.fracToCart()*(sites[0]+Point{1,0,0})}};
    const std::vector<RadialSpline> profiles{{1,2,1,{2,0}},{1,2,1,{8,0}}};
    const voronoi::PairDensityPlanePolicy policy(profiles,{0,1});
    SamplingConfig sampling;
    IndependentInitializationOptions options;
    options.coverage_samples=512;
    const auto midpoint=initializeIndependentBasins(sites,cell,atoms,centers,sampling);
    options.pair_density=&policy;
    IndependentInitializationDiagnostics diagnostics;
    voronoi::WorkerPool pool(2);
    const auto paired=initializeIndependentBasins(sites,cell,atoms,centers,sampling,11,&pool,options,&diagnostics);
    auto without_lookup=policy;
    without_lookup.lookup_config.enabled=false;
    options.pair_density=&without_lookup;
    const auto serial=initializeIndependentBasins(sites,cell,atoms,centers,sampling,11,nullptr,options);
    ASSERT_EQ(paired.topology().shells.size(),2u);
    EXPECT_EQ(paired.topology().frame,11u);
    EXPECT_EQ(diagnostics.samples,512u);
    EXPECT_EQ(diagnostics.ambiguous,0u);
    EXPECT_EQ(diagnostics.missing_pair_cuts,0u);
    auto maximum_x=[](const IndependentBasins& mesh) {
        const auto& shell=mesh.topology().shells.back();
        double x=-INFINITY;
        for(size_t i=shell.first_vertex;i<shell.end_vertex;++i) x=std::max(x,mesh.positions()[i][0]);
        return x;
    };
    EXPECT_NEAR(maximum_x(midpoint),12.9,1e-8);
    EXPECT_NEAR(maximum_x(paired),11.4+(7-std::sqrt(13.))/3,1e-8);
    EXPECT_NEAR(maximum_x(paired),maximum_x(serial),1e-10);
    for(const auto& shell:paired.topology().shells) {
        EXPECT_TRUE(independent_detail::closed(paired.topology(),shell));
        EXPECT_GT(independent_detail::volume(paired.topology(),shell,paired.positions()),0.);
        for(size_t j=shell.first_triangle;j<shell.end_triangle;++j) {
            const auto& triangle=paired.topology().triangles[j];
            EXPECT_EQ(triangle.source_triangle,invalid_surface_index);
            for(auto v:triangle.vertices) {
                EXPECT_GE(v,shell.first_vertex);
                EXPECT_LT(v,shell.end_vertex);
            }
        }
    }
}

TEST(QtaimIndependentBasins, ZeroAlphaReportsOnlyThePublishedNormalMovement) {
    auto state=octahedron();
    auto points=state.positions();
    points[0]*=1.12;
    points[2]*=.93;
    state.publish(points);
    IndependentRelaxationOptions options;
    options.max_iterations=1;
    options.alpha.initial=0;
    options.mesh.enabled=false;
    options.measure_zero_alpha_normal_distribution=true;
    options.track_active_probe_rollback=false;
    options.active_probe_correction=[](const IndependentBasins& current,std::span<Point> next,std::span<Point> void_moves) {
        EXPECT_TRUE(void_moves.empty());
        std::copy(current.positions().begin(),current.positions().end(),next.begin());
        next[1]+=Point{.02,.01,0};
        return IndependentActiveProbeReport{};
    };
    std::vector<Point> before;
    std::vector<double> measured;
    options.substep_observer=[&](size_t,IndependentStage stage,const IndependentBasins& current) {
        if(stage==IndependentStage::ActiveProbes) before=current.positions();
        if(stage==IndependentStage::Normal) {
            ASSERT_EQ(before.size(),current.positions().size());
            for(size_t i=0;i<before.size();++i) measured.push_back((current.positions()[i]-before[i]).r());
        }
    };
    const auto result=relaxSurface(state,Radial{},options);
    ASSERT_EQ(result.iterations,1u);
    ASSERT_EQ(measured.size(),6u);
    std::sort(measured.begin(),measured.end());
    ASSERT_TRUE(result.last.median_normal);
    ASSERT_TRUE(result.last.rms_normal);
    double squared=0;
    for(const auto movement:measured) squared+=movement*movement;
    EXPECT_NEAR(*result.last.rms_normal,std::sqrt(squared/6),1e-14);
    EXPECT_NEAR(*result.last.median_normal,(measured[2]+measured[3])*.5,1e-14);
    EXPECT_NEAR(result.last.max_normal,measured.back(),1e-14);
    EXPECT_EQ(result.last.active_probes.rollback_vertices,0u);
    EXPECT_EQ(result.last.active_probes.rollback_splits,0u);
}
