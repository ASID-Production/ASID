// SPDX-License-Identifier: Apache-2.0
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <compare>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <numbers>
#include <stdexcept>
#include <utility>
#include <vector>

#include "Geometry.h"

namespace cpplib::qtaim {

using StableAtomId = uint64_t;
using SurfaceIndex = uint32_t; // Local to one immutable topology generation.
using LatticeShift = std::array<int32_t, 3>;
using SurfacePoint = geometry::Point<double>;
struct BasinCenter {StableAtomId atom;SurfacePoint position;};
inline constexpr SurfaceIndex invalid_surface_index = std::numeric_limits<SurfaceIndex>::max();
enum class Orientation : int8_t { Forward = 1, Reverse = -1 };

inline LatticeShift subtractShift(const LatticeShift& a, const LatticeShift& b) {
    LatticeShift result;
    for (size_t i=0; i<3; ++i) {
        const int64_t value=int64_t(a[i])-b[i];
        if (value<std::numeric_limits<int32_t>::min() || value>std::numeric_limits<int32_t>::max())
            throw std::overflow_error("QTAIM: lattice shift overflow");
        result[i]=static_cast<int32_t>(value);
    }
    return result;
}

struct InterfaceKey {
    StableAtomId a=0, b=0;
    LatticeShift shift{}; // B image relative to A at image zero.
    auto operator<=>(const InterfaceKey&) const = default;
};

struct CanonicalInterface {
    InterfaceKey key;
    Orientation orientation=Orientation::Forward;
    // Translate supplied geometry by L*rebase to express it in key's frame.
    LatticeShift rebase{};
};

inline CanonicalInterface canonicalInterface(StableAtomId a, StableAtomId b, LatticeShift shift) {
    if (a==b && shift==LatticeShift{})
        throw std::invalid_argument("QTAIM: interface with the same atom image");
    const auto inverse=subtractShift({},shift);
    const bool reverse=a>b || (a==b && shift<LatticeShift{});
    if (!reverse) return {{a,b,shift},Orientation::Forward,{}};
    return {{b,a,inverse},Orientation::Reverse,inverse};
}

struct PeriodicVertexRef {
    SurfaceIndex vertex=invalid_surface_index;
    LatticeShift shift{};
    auto operator<=>(const PeriodicVertexRef&) const = default;
};

struct EdgeKey {
    SurfaceIndex a=invalid_surface_index, b=invalid_surface_index;
    LatticeShift shift{}; // End image relative to start.
    auto operator<=>(const EdgeKey&) const = default;
};

struct EdgeUse {
    SurfaceIndex edge=invalid_surface_index;
    Orientation orientation=Orientation::Forward;
    LatticeShift shift{}; // Placement of the canonical edge in this triangle.
};

struct SurfaceUse {
    SurfaceIndex surface=invalid_surface_index;
    Orientation orientation=Orientation::Forward;
    LatticeShift shift{}; // Translate the interface to the primary atom's basin.
};

// For t(u)=(1-beta)u+beta*(1-cos(pi*u))/2, the midpoint/end
// spacing ratio is 1+beta*pi/(2*(1-beta)). This beta gives exactly 3/2.
inline constexpr double default_endpoint_bias=1./(1.+std::numbers::pi);
enum class VertexKind { FaceInterior, JunctionCurve, JunctionNode };
struct VertexConstraint {
    VertexKind kind=VertexKind::FaceInterior;
    SurfaceIndex owner=invalid_surface_index;
    auto operator<=>(const VertexConstraint&) const = default;
};
struct BasinImage {
    StableAtomId atom=0;
    LatticeShift shift{};
    auto operator<=>(const BasinImage&) const = default;
};
struct SkeletonNode {
    std::vector<BasinImage> basins; // Images relative to the node's geometry frame.
    std::vector<SurfaceIndex> lines, patches;
};
struct SkeletonLine {
    EdgeKey nodes; // Node IDs and end image, independent of subsequent mesh IDs.
    std::vector<BasinImage> basins;
    std::vector<SurfaceIndex> patches;
};
struct SkeletonLineUse {
    SurfaceIndex line=invalid_surface_index;
    Orientation orientation=Orientation::Forward;
    LatticeShift shift{};
};
struct SkeletonPatch {
    SurfaceIndex surface=invalid_surface_index;
    std::vector<PeriodicVertexRef> boundary; // Original node IDs, canonical interface frame.
    std::vector<SkeletonLineUse> lines;
};
struct SurfaceSkeleton {
    uint64_t version=1;
    std::vector<SkeletonNode> nodes;
    std::vector<SkeletonLine> lines;
    std::vector<SkeletonPatch> patches;
};
struct LineSampling {
    std::vector<PeriodicVertexRef> vertices; // Ordered in the canonical line frame.
};
struct ResolutionState {
    std::vector<double> target_spacing;
    double bulk_spacing=0,edge_spacing=0,endpoint_bias=default_endpoint_bias,min_spacing=1e-5;
};
enum class CorrectionMode { HessianPredictor, MeshNormal, Joint };
enum class SwitchReason { None, SpectralGap, Curvature, LostAccuracy, RejectedStep, InvalidDirection, Disabled };
struct VertexCorrectionState {
    CorrectionMode mode=CorrectionMode::HessianPredictor;
    SwitchReason reason=SwitchReason::None;
    double trust=1, damping=0;
    double longitudinal_trust=.25, longitudinal_damping=0;
    SurfacePoint last_tangential{};
    auto operator<=>(const VertexCorrectionState&) const = default;
};

struct SurfaceVertex {
    std::vector<SurfaceIndex> edges;
    std::vector<SurfaceIndex> surfaces; // Shared junctions are explicit.
};
struct SurfaceEdge {
    EdgeKey key;
    std::vector<SurfaceIndex> triangles; // Junction edges need not have valence 2.
};
struct SurfaceTriangle {
    SurfaceIndex surface=invalid_surface_index;
    std::array<PeriodicVertexRef,3> vertices;
    std::array<EdgeUse,3> edges;
};
struct BasinInterface {
    InterfaceKey key;
    std::vector<SurfaceIndex> triangles;
};
struct SurfaceBasin {
    StableAtomId atom=0;
    std::vector<SurfaceUse> surfaces;
};

// Published only through shared_ptr<const SurfaceTopology>. Coordinates live
// separately; indices remain stable until a new topology is constructed.
struct SurfaceTopology {
    uint64_t generation=1;
    std::shared_ptr<const SurfaceSkeleton> skeleton;
    std::vector<VertexConstraint> constraints;
    // Optional authoritative memberships after cleanup. Empty means inferred from interfaces.
    std::vector<std::vector<BasinImage>> point_basins;
    std::vector<LineSampling> line_samples;
    std::vector<SurfaceVertex> vertices;
    std::vector<SurfaceEdge> edges;
    std::vector<SurfaceTriangle> triangles;
    std::vector<BasinInterface> surfaces;
    std::vector<SurfaceBasin> basins;
};

class VertexGeometry {
public:
    explicit VertexGeometry(size_t count=0)
        : x_(count),y_(count),z_(count),nx_(count),ny_(count),nz_(count) {}
    size_t size() const noexcept { return x_.size(); }
    SurfacePoint position(size_t i) const { return {x_.at(i),y_.at(i),z_.at(i)}; }
    SurfacePoint normal(size_t i) const { return {nx_.at(i),ny_.at(i),nz_.at(i)}; }
    void set(size_t i, const SurfacePoint& p, const SurfacePoint& n={}) {
        x_.at(i)=p[0]; y_.at(i)=p[1]; z_.at(i)=p[2];
        nx_.at(i)=n[0]; ny_.at(i)=n[1]; nz_.at(i)=n[2];
    }
    void swap(VertexGeometry& other) noexcept {
        x_.swap(other.x_); y_.swap(other.y_); z_.swap(other.z_);
        nx_.swap(other.nx_); ny_.swap(other.ny_); nz_.swap(other.nz_);
    }
private:
    std::vector<double> x_,y_,z_,nx_,ny_,nz_;
};

// Coordinates in Angstrom. Normals are zero until constructed by later stages.
// A junction has no unique surface normal: zero is also allowed there; its
// per-interface normals will be derived from adjacent triangles.
class SurfaceState {
    friend class SurfaceBuilder;
    friend class SurfaceMeshEditor;
    friend class SurfaceMembershipEditor;
    SurfaceState(std::shared_ptr<const SurfaceTopology> topology,
                 const geometry::Cell<double>& cell, VertexGeometry geometry, uint64_t frame=0,
                 ResolutionState resolution={}, std::vector<VertexCorrectionState> correction={})
        : topology_(std::move(topology)),cell_(cell),accepted_(std::move(geometry)),
          trial_(accepted_.size()),written_(accepted_.size()),frame_(frame),resolution_(std::move(resolution)),correction_(std::move(correction)) {
        if (resolution_.target_spacing.empty()) resolution_.target_spacing.assign(accepted_.size(),1.);
        if (resolution_.target_spacing.size()!=accepted_.size())
            throw std::invalid_argument("QTAIM: resolution size mismatch");
        for (double h:resolution_.target_spacing)
            if (!std::isfinite(h) || h<=0) throw std::invalid_argument("QTAIM: invalid target spacing");
        if (!topology_ || topology_->vertices.size()!=accepted_.size())
            throw std::invalid_argument("QTAIM: geometry/topology size mismatch");
        if(!topology_->point_basins.empty()&&topology_->point_basins.size()!=accepted_.size())throw std::invalid_argument("QTAIM: membership/topology size mismatch");
        const auto to_cart=cell_.fracToCart(), to_frac=cell_.cartToFrac();
        for (size_t i=0;i<9;++i)
            if (!std::isfinite(to_cart[i]) || !std::isfinite(to_frac[i]))
                throw std::invalid_argument("QTAIM: nonfinite cell");
        if (!std::isfinite(to_cart.Det()) || to_cart.Det()==0)
            throw std::invalid_argument("QTAIM: singular cell");
        checkFinite(accepted_);
        if(correction_.empty()) {
            correction_.resize(accepted_.size());
            for(size_t i=0;i<correction_.size();++i)
                if(topology_->constraints[i].kind!=VertexKind::FaceInterior) {
                    correction_[i].mode=CorrectionMode::Joint;
                    if(topology_->constraints[i].kind==VertexKind::JunctionCurve)correction_[i].trust=.25;
                }
        }
        if(correction_.size()!=accepted_.size()) throw std::invalid_argument("QTAIM: correction state size mismatch");
    }
public:
    SurfaceState(const SurfaceState&)=delete;
    SurfaceState& operator=(const SurfaceState&)=delete;
    SurfaceState(SurfaceState&&)=default;
    SurfaceState& operator=(SurfaceState&&)=default;
    const std::shared_ptr<const SurfaceTopology>& topology() const noexcept { return topology_; }
    const VertexGeometry& geometry() const noexcept { return accepted_; }
    const geometry::Cell<double>& cell() const noexcept { return cell_; }
    uint64_t frame() const noexcept { return frame_; }
    bool iterationOpen() const noexcept { return iteration_open_; }
    const ResolutionState& resolution() const noexcept { return resolution_; }
    const std::vector<VertexCorrectionState>& correction() const noexcept {return correction_;}
    // Distinct indices may be latched by separate workers. Coordinate rollback
    // deliberately does not restore the predictor during the same MD frame.
    bool useMeshNormal(SurfaceIndex vertex,SwitchReason reason) {
        auto& c=correction_.at(vertex);
        if(c.mode!=CorrectionMode::HessianPredictor) return false;
        if(reason==SwitchReason::None) throw std::invalid_argument("QTAIM: missing switch reason");
        c.mode=CorrectionMode::MeshNormal;c.reason=reason;return true;
    }
    void updateDamping(SurfaceIndex vertex,double trust,double damping) {
        if(!std::isfinite(trust) || trust<=0 || trust>1 || !std::isfinite(damping) || damping<0)
            throw std::invalid_argument("QTAIM: invalid point damping");
        auto& c=correction_.at(vertex);c.trust=trust;c.damping=damping;
    }
    void updateLongitudinalDamping(SurfaceIndex vertex,double trust,double damping) {
        if(!std::isfinite(trust) || trust<=0 || trust>1 || !std::isfinite(damping) || damping<0)
            throw std::invalid_argument("QTAIM: invalid longitudinal damping");
        auto& c=correction_.at(vertex);c.longitudinal_trust=trust;c.longitudinal_damping=damping;
    }
    void setLastTangential(SurfaceIndex vertex,const SurfacePoint& displacement) {
        for(size_t k=0;k<3;++k)if(!std::isfinite(displacement[k]))
            throw std::invalid_argument("QTAIM: invalid tangential displacement");
        correction_.at(vertex).last_tangential=displacement;
    }
    const VertexGeometry& trialGeometry() const {
        if(!iteration_open_) throw std::logic_error("QTAIM: no open iteration");
        return trial_;
    }
    void setGeometryNormal(SurfaceIndex vertex,const SurfacePoint& normal,bool trial=false) {
        if(trial!=iteration_open_) throw std::logic_error("QTAIM: invalid normal update phase");
        for(size_t i=0;i<3;++i)if(!std::isfinite(normal[i]))throw std::invalid_argument("QTAIM: nonfinite normal");
        if(trial && !written_.at(vertex))throw std::logic_error("QTAIM: normal without trial coordinate");
        auto& geometry=trial?trial_:accepted_;geometry.set(vertex,geometry.position(vertex),normal);
    }
    void updateResolution(std::vector<double> spacing) {
        if(iteration_open_ || spacing.size()!=accepted_.size()) throw std::logic_error("QTAIM: invalid resolution update phase");
        for(double h:spacing) if(!std::isfinite(h) || h<=0) throw std::invalid_argument("QTAIM: invalid target spacing");
        resolution_.target_spacing=std::move(spacing);
    }

    SurfacePoint position(const PeriodicVertexRef& ref) const {
        return accepted_.position(ref.vertex)+cell_.fracToCart()*SurfacePoint{
            double(ref.shift[0]),double(ref.shift[1]),double(ref.shift[2])};
    }

    // Call between worker phases. Workers may write disjoint vertex indices.
    void beginIteration() {
        if (iteration_open_) throw std::logic_error("QTAIM: iteration already open");
        std::fill(written_.begin(),written_.end(),uint8_t{0});
        iteration_open_=true;
    }
    void writeTrial(SurfaceIndex vertex, const SurfacePoint& p, const SurfacePoint& n={}) {
        if (!iteration_open_) throw std::logic_error("QTAIM: no open iteration");
        if (written_.at(vertex)) throw std::logic_error("QTAIM: vertex written twice");
        trial_.set(vertex,p,n);
        written_[vertex]=1;
    }
    // Structural checks only. Caller must check geometry/flux before accepting.
    void acceptIteration() {
        if (!iteration_open_) throw std::logic_error("QTAIM: no open iteration");
        if (std::find(written_.begin(),written_.end(),uint8_t{0})!=written_.end())
            throw std::logic_error("QTAIM: incomplete trial geometry");
        checkFinite(trial_);
        accepted_.swap(trial_); // O(1); no coordinate copies between iterations.
        iteration_open_=false;
    }
    void rejectIteration() {
        if (!iteration_open_) throw std::logic_error("QTAIM: no open iteration");
        iteration_open_=false;
    }
    SurfaceState copyForFrame(const geometry::Cell<double>& cell, uint64_t frame) const {
        if (iteration_open_) throw std::logic_error("QTAIM: cannot copy an unfinished iteration");
        // Previous state remains unchanged. This is storage reuse, not an MD predictor.
        return SurfaceState(topology_,cell,accepted_,frame,resolution_,frame==frame_?correction_:std::vector<VertexCorrectionState>{});
    }
private:
    static void checkFinite(const VertexGeometry& geometry) {
        for (size_t i=0; i<geometry.size(); ++i)
            for (int j=0; j<3; ++j)
                if (!std::isfinite(geometry.position(i)[j]) || !std::isfinite(geometry.normal(i)[j]))
                    throw std::invalid_argument("QTAIM: nonfinite vertex geometry");
    }
    std::shared_ptr<const SurfaceTopology> topology_;
    geometry::Cell<double> cell_;
    VertexGeometry accepted_,trial_;
    std::vector<uint8_t> written_; // Not vector<bool>: disjoint writes are independent.
    uint64_t frame_=0;
    bool iteration_open_=false;
    ResolutionState resolution_;
    std::vector<VertexCorrectionState> correction_;
};

// Single-threaded assembly. Deduplication of geometric vertices belongs to the
// Voronoi importer (stage 4); this builder never merges points by a tolerance.
class SurfaceBuilder {
public:
    explicit SurfaceBuilder(const std::vector<StableAtomId>& atoms)
        : topology_(std::make_shared<SurfaceTopology>()) {
        if (atoms.empty()) throw std::invalid_argument("QTAIM: no basins");
        for (auto atom : atoms) {
            if (basins_.contains(atom)) throw std::invalid_argument("QTAIM: duplicate atom ID");
            basins_.emplace(atom,index(topology_->basins.size()));
            topology_->basins.push_back({atom,{}});
        }
    }
    SurfaceBuilder(const SurfaceBuilder&)=delete;
    SurfaceBuilder& operator=(const SurfaceBuilder&)=delete;

    SurfaceIndex addVertex(const SurfacePoint& point, VertexConstraint constraint={}, double target_spacing=1., const SurfacePoint& normal={}) {
        ensureOpen();
        for (int i=0;i<3;++i)
            if (!std::isfinite(point[i])) throw std::invalid_argument("QTAIM: nonfinite vertex");
        if (!std::isfinite(target_spacing) || target_spacing<=0)
            throw std::invalid_argument("QTAIM: invalid target spacing");
        const auto id=index(positions_.size());
        positions_.push_back(point);
        normals_.push_back(normal);
        topology_->vertices.push_back({});
        topology_->constraints.push_back(constraint);
        resolution_.target_spacing.push_back(target_spacing);
        return id;
    }
    SurfaceIndex addInterface(StableAtomId a, StableAtomId b, const LatticeShift& shift) {
        ensureOpen();
        if (!basins_.contains(a) || !basins_.contains(b))
            throw std::invalid_argument("QTAIM: unknown atom ID");
        const auto key=canonicalInterface(a,b,shift).key;
        // Both basin placements must be representable even for a canonical key.
        const auto inverse=subtractShift({},key.shift);
        if (const auto found=surfaces_.find(key);found!=surfaces_.end()) return found->second;
        const auto id=index(topology_->surfaces.size());
        topology_->surfaces.push_back({key,{}});
        surfaces_.emplace(key,id);
        topology_->basins[basins_.at(key.a)].surfaces.push_back({id,Orientation::Forward,{}});
        topology_->basins[basins_.at(key.b)].surfaces.push_back({id,Orientation::Reverse,inverse});
        return id;
    }
    // Vertices must already use the canonical interface's frame/winding.
    SurfaceIndex addTriangle(SurfaceIndex surface, const std::array<PeriodicVertexRef,3>& vertices) {
        ensureOpen();
        if (surface>=topology_->surfaces.size()) throw std::out_of_range("QTAIM: unknown interface");
        for (const auto& ref:vertices)
            if (ref.vertex>=positions_.size()) throw std::out_of_range("QTAIM: unknown vertex");
        std::array<EdgeKey,3> keys;
        std::array<Orientation,3> directions;
        std::array<LatticeShift,3> origins;
        // Validate all shift arithmetic before mutating incidence lists.
        for (size_t i=0;i<3;++i) {
            const auto& a=vertices[i]; const auto& b=vertices[(i+1)%3];
            if (a==b) throw std::invalid_argument("QTAIM: repeated triangle corner");
            const auto delta=subtractShift(b.shift,a.shift);
            const bool reverse=a.vertex>b.vertex || (a.vertex==b.vertex && delta<LatticeShift{});
            keys[i]=reverse ? EdgeKey{b.vertex,a.vertex,subtractShift({},delta)}
                            : EdgeKey{a.vertex,b.vertex,delta};
            directions[i]=reverse ? Orientation::Reverse : Orientation::Forward;
            origins[i]=reverse ? b.shift : a.shift;
        }
        const auto id=index(topology_->triangles.size());
        SurfaceTriangle triangle{surface,vertices,{}};
        for (size_t i=0;i<3;++i) {
            auto found=edges_.find(keys[i]);
            SurfaceIndex edge;
            if (found==edges_.end()) {
                edge=index(topology_->edges.size());
                topology_->edges.push_back({keys[i],{}});
                edges_.emplace(keys[i],edge);
                insertUnique(topology_->vertices[keys[i].a].edges,edge);
                insertUnique(topology_->vertices[keys[i].b].edges,edge);
            } else edge=found->second;
            topology_->edges[edge].triangles.push_back(id);
            triangle.edges[i]={edge,directions[i],origins[i]};
            insertUnique(topology_->vertices[vertices[i].vertex].surfaces,surface);
        }
        topology_->triangles.push_back(triangle);
        topology_->surfaces[surface].triangles.push_back(id);
        return id;
    }
    void setPointBasins(std::vector<std::vector<BasinImage>> basins) {
        ensureOpen();
        if(!basins.empty()&&basins.size()!=positions_.size())throw std::invalid_argument("QTAIM: membership size mismatch");
        for (auto& images : basins) {
            std::sort(images.begin(), images.end());
            images.erase(std::unique(images.begin(), images.end()), images.end());
        }
        topology_->point_basins=std::move(basins);
    }
    void setSkeleton(std::shared_ptr<const SurfaceSkeleton> skeleton,
                     std::vector<LineSampling> samples, uint64_t generation=1) {
        ensureOpen();
        topology_->skeleton=skeleton ? std::make_shared<const SurfaceSkeleton>(*skeleton) : nullptr;
        topology_->line_samples=std::move(samples);
        topology_->generation=generation;
    }
    void reuseSkeleton(const SurfaceState& state, std::vector<LineSampling> samples, uint64_t generation) {
        ensureOpen();
        topology_->skeleton=state.topology()->skeleton;
        topology_->line_samples=std::move(samples);
        topology_->generation=generation;
    }
    void setResolutionProfile(double bulk,double bias,double minimum,double edge_spacing=0) {
        ensureOpen();
        if(edge_spacing==0)edge_spacing=bulk;
        if(!std::isfinite(edge_spacing)||edge_spacing<=0||minimum>edge_spacing)throw std::invalid_argument("QTAIM: invalid edge resolution profile");
        if(!std::isfinite(bulk) || bulk<=0 || !std::isfinite(bias) || bias<0 || bias>=1 ||
            !std::isfinite(minimum) || minimum<=0 || minimum>bulk)
            throw std::invalid_argument("QTAIM: invalid resolution profile");
        resolution_.bulk_spacing=bulk;resolution_.edge_spacing=edge_spacing;resolution_.endpoint_bias=bias;resolution_.min_spacing=minimum;
    }
    void setCorrectionState(std::vector<VertexCorrectionState> correction) {
        ensureOpen();correction_=std::move(correction);
    }
    SurfaceState finish(const geometry::Cell<double>& cell, uint64_t frame=0) {
        ensureOpen();
        VertexGeometry geometry(positions_.size());
        for (size_t i=0;i<positions_.size();++i) geometry.set(i,positions_[i],normals_[i]);
        std::shared_ptr<const SurfaceTopology> published=topology_;
        SurfaceState state(std::move(published),cell,std::move(geometry),frame,std::move(resolution_),std::move(correction_));
        topology_.reset(); // No mutable alias remains in the builder.
        return state;
    }
private:
    void ensureOpen() const {
        if (!topology_) throw std::logic_error("QTAIM: builder already finished");
    }
    static SurfaceIndex index(size_t value) {
        if (value>=invalid_surface_index) throw std::length_error("QTAIM: topology index overflow");
        return static_cast<SurfaceIndex>(value);
    }
    static void insertUnique(std::vector<SurfaceIndex>& values, SurfaceIndex value) {
        if (std::find(values.begin(),values.end(),value)==values.end()) values.push_back(value);
    }
    std::shared_ptr<SurfaceTopology> topology_;
    std::vector<SurfacePoint> positions_,normals_;
    ResolutionState resolution_;
    std::vector<VertexCorrectionState> correction_;
    std::map<StableAtomId,SurfaceIndex> basins_;
    std::map<InterfaceKey,SurfaceIndex> surfaces_;
    std::map<EdgeKey,SurfaceIndex> edges_;
};

} // namespace cpplib::qtaim
