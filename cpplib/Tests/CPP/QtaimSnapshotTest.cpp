// SPDX-License-Identifier: Apache-2.0
#include "gtest/gtest.h"
#include "../../src/Classes/QtaimSurfaceSnapshot.h"

namespace {
using namespace cpplib;using namespace cpplib::qtaim;
SurfaceSnapshot toy() {
    auto top=std::make_shared<IndependentTopology>();top->shells.push_back({42,{},0,6,0,8});
    std::vector<SurfacePoint> p{{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
    for(auto tri:std::array<std::array<SurfaceIndex,3>,8>{{{0,2,4},{2,1,4},{1,3,4},{3,0,4},{2,0,5},{1,2,5},{3,1,5},{0,3,5}}})top->triangles.push_back({tri,123});
    for(SurfaceIndex i=0;i<6;++i){top->origins.push_back({i,{int32_t(i%2),-1,0}});top->owners.push_back(0);top->target_spacing.push_back(.5);}
    independent_detail::adjacency(*top);
    return {IndependentBasins(top,p),geometry::Cell<double>(4,4.5,5,80,90,75),{{42,6,{}}},{0,.5,.5,2,7,100,"toy snapshot"}};
}
std::string encode(const SurfaceSnapshot& s){std::ostringstream out(std::ios::binary);writeSurfaceSnapshot(out,s);return out.str();}
SurfaceSnapshot decode(const std::string& s,const SnapshotReadLimits& limits={}){std::istringstream in(s,std::ios::binary);return readSurfaceSnapshot(in,limits);}
}
TEST(QtaimSnapshotTest, BinaryRoundTripPreservesCoordinatesPbcAndRebuildsAdjacency) {
    const auto original=toy();const auto bytes=encode(original);const auto loaded=decode(bytes);
    EXPECT_EQ(loaded.surface.positions(),original.surface.positions());EXPECT_EQ(loaded.surface.topology().origins,original.surface.topology().origins);
    EXPECT_EQ(loaded.surface.topology().neighbors,original.surface.topology().neighbors);EXPECT_EQ(loaded.surface.topology().triangle_offsets,original.surface.topology().triangle_offsets);
    EXPECT_EQ(loaded.metadata.provenance,original.metadata.provenance);EXPECT_EQ(loaded.metadata.iteration,7u);
    for(size_t k=0;k<9;++k)EXPECT_DOUBLE_EQ(loaded.cell.fracToCart()[k],original.cell.fracToCart()[k]);
    EXPECT_EQ(encode(loaded),bytes);
}
TEST(QtaimSnapshotTest, RejectsCorruptionVersionsTruncationAndOversizedPayload) {
    const auto bytes=encode(toy());auto corrupt=bytes;corrupt.back()^=1;EXPECT_THROW(decode(corrupt),std::runtime_error);
    auto version=bytes;version[8]=2;EXPECT_THROW(decode(version),std::runtime_error);
    EXPECT_THROW(decode(bytes.substr(0,11)),std::runtime_error);
    EXPECT_THROW(decode(bytes.substr(0,bytes.size()-1)),std::runtime_error);
    EXPECT_THROW(decode(bytes+"x"),std::runtime_error);
    SnapshotReadLimits limits;limits.max_bytes=8;EXPECT_THROW(decode(bytes,limits),std::runtime_error);
}
TEST(QtaimSnapshotTest, RejectsInvalidConnectivityEvenWithMatchingChecksum) {
    auto bytes=encode(toy());const size_t triangle=bytes.size()-8*16;
    for(size_t k=0;k<4;++k)bytes[triangle+k]=char(uint32_t(9999)>>(8*k));
    const auto hash=snapshot_detail::checksum(std::span<const uint8_t>(reinterpret_cast<const uint8_t*>(bytes.data()+28),bytes.size()-28));
    for(size_t k=0;k<8;++k)bytes[20+k]=char(hash>>(8*k));
    EXPECT_THROW(decode(bytes),std::runtime_error);
}
TEST(QtaimSnapshotTest, RequestedStopOccursAfterCompleteIterationAndFinalMetrics) {
    auto input=toy();IndependentRelaxationOptions options;options.alpha.initial=0;options.max_iterations=10;
    options.stop_after_iteration=[](const IndependentIterationReport& r,const IndependentBasins&){return r.alpha_next==0;};
    const auto result=relaxSurface(input.surface,[](const SurfacePoint&){return TripleDouble(1);},options);
    EXPECT_EQ(result.status,RelaxationStatus::Stopped);EXPECT_FALSE(result.converged());EXPECT_EQ(result.iterations,1u);EXPECT_EQ(result.publications,2u);
    EXPECT_EQ(result.last.iteration,1u);EXPECT_EQ(result.last.max_scaled_flux,0);EXPECT_EQ(result.plane_builds,3u);
}
