// Copyright 2023 Alexander A. Korlyukov, Alexander D. Volodin, Petr A. Buikin, Alexander R. Romanenko
// This file is part of ASID - Atomistic Simulation Instruments and Database
// For more information see <https://github.com/ASID-Production/ASID>
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
//
//     http://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.
//
// ******************************************************************************************
//  Author:      Alexander A. Korlyukov (head)
//  ORCID:       0000-0002-5600-9886
//  Author:      Alexander D. Volodin (author of cpplib)
//  ORCID:       0000-0002-3522-9193
//  Author:      Petr A. Buikin (author of api_database)
//  ORCID:       0000-0001-9243-9915
//  Author:      Alexander R. Romanenko (author of VnE)
//  ORCID:       0009-0003-5298-6836
//
// ******************************************************************************************

#pragma once

#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <numeric>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include "../BaseHeaders/BaseTypes.h"
#include "../Classes/Geometry.h"
#include "WorkerPool.h"

// ============================================================================
//  LEVEL 0: Pure Data (POD Structures)
// ============================================================================
namespace cpplib::voronoi {

    using LocalId = uint16_t;
    using LocalIdx = uint16_t;
    using AtomId = uint32_t;

    using ExternalFloatType = basic_types::FloatingPointType;
    using ExternalPointType = geometry::Point<ExternalFloatType>;
    using ExternalUnitCell = geometry::Cell<ExternalFloatType>;

    using InternalFloatType = double;

    using PointType = geometry::Point<InternalFloatType>;
    using MatrixType = geometry::Matrix<InternalFloatType>;
    using ShiftCode = geometry::ShiftCode;
    using UnitCell = geometry::Cell<InternalFloatType>;

    constexpr LocalId INVALID_LOCAL_ID = std::numeric_limits<LocalId>::max();
    constexpr AtomId  INVALID_ATOM_ID = std::numeric_limits<AtomId>::max();

    struct alignas(32) Vertex {
        PointType pos;
        float     dist_sq = 0.0f;
        LocalId   edge_hint = INVALID_LOCAL_ID;
        uint16_t  _flags = 0;
    };
    static_assert(sizeof(Vertex) == 32, "Vertex must stay 32 bytes");

    struct alignas(8) HalfEdge {
        LocalId origin_vertex_id;
        LocalId polygon_id;
        LocalId next_edge_id;
        LocalId twin_edge_id;
    };
    static_assert(sizeof(HalfEdge) == 8, "HalfEdge must fit in 8 bytes");

    struct alignas(8) Polygon {
        AtomId    other_cell;
        LocalId   first_edge_id;
        ShiftCode other_shift;
        uint8_t   _pad = 0;
    };
    static_assert(sizeof(Polygon) == 8, "Polygon must fit in 8 bytes");

    struct alignas(32) Polyhedron {
        PointType         center;
        InternalFloatType volume;
    };
    static_assert(sizeof(Polyhedron) <= 64, "Polyhedron should fit in one cache-line");

} // namespace cpplib::voronoi

// ============================================================================
//  LEVEL 1: Technical Storage (SoA Container)
// ============================================================================
namespace cpplib::voronoi {

    template <typename T, size_t MAX_POOL = 256>
    class Storage {
    public:
        explicit Storage(LocalId max_id = MAX_POOL - 1,
                         std::pmr::memory_resource* memory=std::pmr::get_default_resource())
            : data_(memory),ids_(memory),mask_(static_cast<size_t>(max_id), INVALID_LOCAL_ID,memory) {
        }

        LocalIdx add(const T& obj) {
            if (next_ >= mask_.size())
                throw std::length_error("Voronoi: local topology capacity exceeded");
            assert(mask_[next_] == INVALID_LOCAL_ID);
            LocalIdx idx = static_cast<LocalIdx>(data_.size());
            data_.push_back(obj);
            try {
                ids_.push_back(next_);
            } catch (...) {
                data_.pop_back();
                throw;
            }
            mask_[next_] = idx;
            ++next_;
            return idx;
        }

        void remove_by_id(LocalId global_id) noexcept {
            if (global_id >= mask_.size()) return;
            LocalIdx idx = mask_[global_id];
            if (idx == INVALID_LOCAL_ID) return;
            LocalIdx last = static_cast<LocalIdx>(data_.size() - 1);
            if (idx != last) {
                data_[idx] = std::move(data_[last]);
                ids_[idx] = ids_[last];
                mask_[ids_[idx]] = idx;
            }
            data_.pop_back();
            ids_.pop_back();
            mask_[global_id] = INVALID_LOCAL_ID;
        }

        const T& get_by_id(LocalId g) const noexcept {
            assert(g < mask_.size() && mask_[g] != INVALID_LOCAL_ID);
            return data_[mask_[g]];
        }
        T& get_by_id(LocalId g) noexcept {
            assert(g < mask_.size() && mask_[g] != INVALID_LOCAL_ID);
            return data_[mask_[g]];
        }
        LocalIdx index_of(LocalId g) const noexcept {
            assert(g < mask_.size() && mask_[g] != INVALID_LOCAL_ID);
            return mask_[g];
        }

        const T* data() const noexcept {
            return data_.data();
        }
        T* data()       noexcept {
            return data_.data();
        }
        std::pmr::memory_resource* resource() const noexcept {return data_.get_allocator().resource();}
        size_t   size() const noexcept {
            return data_.size();
        }
        bool     empty() const noexcept {
            return data_.empty();
        }

        template <typename Fn>
        void for_each(Fn&& fn) {
            for (size_t i = 0; i < data_.size(); ++i) fn(data_[i]);
        }

        LocalId get_id(LocalIdx index) const noexcept {
            return ids_[index];
        }

        void clear() noexcept {
            data_.clear(); ids_.clear();
            std::fill(mask_.begin(), mask_.end(), INVALID_LOCAL_ID);
            next_ = 0;
        }
        void reserve(size_t n) {
            data_.reserve(n); ids_.reserve(n);
        }

    private:
        std::pmr::vector<T>        data_;
        std::pmr::vector<LocalId>  ids_;
        std::pmr::vector<LocalIdx> mask_;
        LocalId               next_ = 0;
    };

    struct PolyhedronData {
        Storage<Vertex, 1024>   vert;
        Storage<HalfEdge, 2048> edge;
        Storage<Polygon, 1024>  face;
        explicit PolyhedronData(std::pmr::memory_resource* memory=std::pmr::get_default_resource())
            :vert(1023,memory),edge(2047,memory),face(1023,memory) {}

        void clear() noexcept {
            vert.clear(); edge.clear(); face.clear();
        }
        void reserve(size_t nv, size_t ne, size_t nf) {
            vert.reserve(nv); edge.reserve(ne); face.reserve(nf);
        }

        LocalId add_vertex(const PointType& p, const PointType& center) {
            Vertex v{};
            v.pos = p;
            v.dist_sq = static_cast<float>((p - center).rSq());
            v.edge_hint = INVALID_LOCAL_ID;
            v._flags = 0;
            const LocalIdx idx = vert.add(v);
            return static_cast<LocalId>(idx);
        }
        LocalId copy_vertex(const Vertex& src) {
            const LocalIdx idx = vert.add(src);
            return static_cast<LocalId>(idx);
        }
        LocalId add_halfedge(LocalId origin, LocalId poly, LocalId next, LocalId twin) {
            HalfEdge h{};
            h.origin_vertex_id = origin;
            h.polygon_id = poly;
            h.next_edge_id = next;
            h.twin_edge_id = twin;
            const LocalIdx idx = edge.add(h);
            return static_cast<LocalId>(idx);
        }
        LocalId add_face(LocalId first_he, AtomId other_cell, ShiftCode shift) {
            Polygon p{};
            p.first_edge_id = first_he;
            p.other_cell = other_cell;
            p.other_shift = shift;
            const LocalIdx idx = face.add(p);
            return static_cast<LocalId>(idx);
        }
    };

} // namespace cpplib::voronoi

// ============================================================================
//  LEVEL 2: Math Engine
// ============================================================================
namespace cpplib::voronoi {

    struct MathEngine {
        using PlaneType = geometry::Plane<InternalFloatType>;
        static constexpr InternalFloatType EPS = static_cast<InternalFloatType>(1.0e-10);

        static inline InternalFloatType triangle_area(const PointType& v1, const PointType& v2) noexcept {
            return PointType::Vector(v1, v2).r() * InternalFloatType(0.5);
        }

        static inline PointType polygon_normal(const PolyhedronData& d, LocalId first_he) noexcept {
            const HalfEdge& e0 = d.edge.get_by_id(first_he);
            PointType v0 = d.vert.get_by_id(e0.origin_vertex_id).pos;
            LocalId next_he = e0.next_edge_id;
            PointType v1 = d.vert.get_by_id(d.edge.get_by_id(next_he).origin_vertex_id).pos;
            InternalFloatType nx = 0, ny = 0, nz = 0;
            while (true) {
                nx += (v0[1] - v1[1]) * (v0[2] + v1[2]);
                ny += (v0[2] - v1[2]) * (v0[0] + v1[0]);
                nz += (v0[0] - v1[0]) * (v0[1] + v1[1]);
                if (next_he == first_he) break;
                v0 = v1;
                const HalfEdge& e = d.edge.get_by_id(next_he);
                next_he = e.next_edge_id;
                v1 = d.vert.get_by_id(d.edge.get_by_id(next_he).origin_vertex_id).pos;
            }
            const InternalFloatType len = std::sqrt(nx * nx + ny * ny + nz * nz);
            if (len > EPS) {
                nx /= len; ny /= len; nz /= len;
            }
            return PointType(nx, ny, nz);
        }

        static inline InternalFloatType polygon_area(const PolyhedronData& d, LocalId first_he) noexcept {
            const HalfEdge& e0 = d.edge.get_by_id(first_he);
            const PointType p0 = d.vert.get_by_id(e0.origin_vertex_id).pos;
            const HalfEdge& e1 = d.edge.get_by_id(e0.next_edge_id);
            PointType v1 = d.vert.get_by_id(e1.origin_vertex_id).pos - p0;
            LocalId e2 = e1.next_edge_id;
            InternalFloatType area = InternalFloatType(0);
            while (e2 != first_he) {
                const HalfEdge& e2_he = d.edge.get_by_id(e2);
                const PointType p2 = d.vert.get_by_id(e2_he.origin_vertex_id).pos;
                PointType v2 = p2 - p0;
                area += triangle_area(v1, v2);
                v1 = v2;
                e2 = e2_he.next_edge_id;
            }
            return area;
        }

        static inline PlaneType polygon_plane(const PolyhedronData& d, LocalId first_he) noexcept {
            const HalfEdge& e0 = d.edge.get_by_id(first_he);
            const auto p=d.vert.get_by_id(e0.origin_vertex_id).pos;
            const auto& e1=d.edge.get_by_id(e0.next_edge_id);
            const auto& e2=d.edge.get_by_id(e1.next_edge_id);
            auto n=PointType::Vector(d.vert.get_by_id(e1.origin_vertex_id).pos-p,
                                     d.vert.get_by_id(e2.origin_vertex_id).pos-p);
            if (n.rSq()<=EPS*EPS) n=polygon_normal(d,first_he);
            PlaneType plane;
            plane.a={n[0],n[1],n[2],-PointType::Scalar(n,p)};
            return plane;
        }

        static inline InternalFloatType polygon_solid_angle(const PolyhedronData& d, LocalId first_he,
                                                            const PointType& origin) noexcept {
            const HalfEdge& e0 = d.edge.get_by_id(first_he);
            const PointType v0 = d.vert.get_by_id(e0.origin_vertex_id).pos - origin;
            const InternalFloatType r0 = v0.r();
            LocalId next_he = e0.next_edge_id;
            const PointType v1 = d.vert.get_by_id(d.edge.get_by_id(next_he).origin_vertex_id).pos - origin;
            PointType         v_prev = v1;
            InternalFloatType r_prev = v1.r();
            InternalFloatType dot0_prev = PointType::Scalar(v0, v1);
            next_he = d.edge.get_by_id(next_he).next_edge_id;
            InternalFloatType angle = InternalFloatType(0);
            while (next_he != first_he) {
                const HalfEdge& he = d.edge.get_by_id(next_he);
                const PointType v_curr = d.vert.get_by_id(he.origin_vertex_id).pos - origin;
                const InternalFloatType r_curr = v_curr.r();
                const InternalFloatType dot0_curr = PointType::Scalar(v0, v_curr);
                const InternalFloatType cross = std::abs(PointType::Scalar(v0, PointType::Vector(v_prev, v_curr)));
                const InternalFloatType denom =
                    r0 * r_prev * r_curr + dot0_prev * r_curr + dot0_curr * r_prev +
                    PointType::Scalar(v_prev, v_curr) * r0;
                if (cross > EPS) angle += std::atan2(cross, denom);
                v_prev = v_curr; r_prev = r_curr; dot0_prev = dot0_curr;
                next_he = he.next_edge_id;
            }
            return angle * InternalFloatType(2);
        }

        static inline InternalFloatType cell_volume(const PolyhedronData& d, const PointType& center) noexcept {
            const Polygon* polys = d.face.data();
            const size_t   nf = d.face.size();
            InternalFloatType volume = InternalFloatType(0);
            for (size_t i = 0; i < nf; ++i) {
                const LocalId fh = polys[i].first_edge_id;
                const InternalFloatType area = polygon_area(d, fh);
                if (area<=EPS) continue;
                const auto              pl = polygon_plane(d, fh);
                volume += area * std::abs(pl.distance(center));
            }
            return volume * InternalFloatType(1.0 / 3.0);
        }
    };

} // namespace cpplib::voronoi

// ============================================================================
//  LEVEL 3: Topological Context
// ============================================================================
namespace cpplib::voronoi {

    struct VoronoiCell {
        Polyhedron     meta;
        PolyhedronData topo;
        bool           active = false;
        explicit VoronoiCell(std::pmr::memory_resource* memory=std::pmr::get_default_resource()) :topo(memory) {}

        void clear() noexcept {
            meta = Polyhedron{}; topo.clear(); active = false;
        }
        void reserve(size_t nv, size_t ne, size_t nf) {
            topo.reserve(nv, ne, nf);
        }
    };

    struct VoronoiContext {
        using GridType = geometry::SG<InternalFloatType>;

        std::vector<VoronoiCell> cells;
        GridType                 grid;

        uint32_t max_neighbors = 12;
        bool     use_pbc = true;
        int      sup_x = 1, sup_y = 1, sup_z = 1;

        void clear() noexcept {
            cells.clear(); grid = GridType{};
        }

        VoronoiCell& cell(size_t i)       noexcept {
            return cells[i];
        }
        const VoronoiCell& cell(size_t i) const noexcept {
            return cells[i];
        }
        size_t             n_cells()      const noexcept {
            return cells.size();
        }

        const GridType& spatial_grid() const noexcept {
            return grid;
        }

        void rebuildGrid(const std::vector<PointType>& points_frac,
                         const UnitCell& cell_def,
                         InternalFloatType cutoff,
                         bool use_pbc_flag)
        {
            grid = GridType(cell_def, use_pbc_flag);
            grid.updateCellAndPoints(points_frac, cutoff, cell_def);
            use_pbc = use_pbc_flag;
        }

        static void recompute_cell_metrics(VoronoiCell& c) noexcept {
            c.meta.volume = MathEngine::cell_volume(c.topo, c.meta.center);
        }

        struct Stats {
            size_t n_cells = 0;
            size_t n_active_cells = 0;
            size_t n_vertices = 0;
            size_t n_edges = 0;
            size_t n_faces = 0;
            InternalFloatType total_volume = InternalFloatType(0);
        };

        Stats get_stats() const noexcept {
            Stats s;
            s.n_cells = cells.size();
            for (const auto& c : cells) {
                if (!c.active) continue;
                ++s.n_active_cells;
                s.n_vertices += c.topo.vert.size();
                s.n_edges += c.topo.edge.size();
                s.n_faces += c.topo.face.size();
                s.total_volume += c.meta.volume;
            }
            return s;
        }
    };

} // namespace cpplib::voronoi

// ============================================================================
//  LEVEL 4: Orchestrator
// ============================================================================
namespace cpplib::voronoi {

    class VoronoiFused;

    // ============================================================================
    //  VoronoiPipeline
    // ============================================================================
    struct VoronoiBuildDiagnostics {
        uint64_t candidates=0,clipped=0,partition_failures=0,missing_pair_cuts=0;
        VoronoiBuildDiagnostics& operator+=(const VoronoiBuildDiagnostics& r) {
            candidates+=r.candidates;clipped+=r.clipped;partition_failures+=r.partition_failures;
            missing_pair_cuts+=r.missing_pair_cuts;
            return *this;
        }
    };

    struct PartitionValidation {
        uint64_t seed_faces=0, mismatched_faces=0, empty_cells=0;
        double volume=0, expected_volume=0;
        bool full_periodic=false, volume_matches=true;
        bool ok() const noexcept {
            return seed_faces==0 && mismatched_faces==0 && empty_cells==0 && volume_matches;
        }
    };

    struct VoronoiPipeline {
    private:
        struct MidpointCuts { struct Scratch {}; };
    public:

        struct Config {
            bool early_stopping=true;
            bool collect_diagnostics=false;
            bool validate_partition=false;
        };


        Config         config;
        VoronoiContext context;
        WorkerPool* pool = nullptr;

        const VoronoiBuildDiagnostics& diagnostics() const noexcept { return diagnostics_; }

        // ------------------------------------------------------------------
        //  Public entry: full build.
        // ------------------------------------------------------------------
        template <typename ExtT = ExternalFloatType>
        void build(const std::vector<geometry::Point<ExtT>>& points_frac,
                   const geometry::Cell<ExtT>& cell_def,
                   ExtT cutoff,
                   bool use_pbc_flag = true,
                   const std::vector<uint8_t>* selected = nullptr)
        {
            if constexpr (std::is_same_v<ExtT, InternalFloatType>) {
                build_internal(points_frac, cell_def, cutoff, use_pbc_flag, selected);
            } else {
                std::vector<PointType> internal_pts(points_frac.size());
                for (size_t i = 0; i < points_frac.size(); ++i)
                    internal_pts[i] = PointType(points_frac[i]);
                UnitCell internal_cell = to_internal_cell(cell_def);
                build_internal(internal_pts, internal_cell, cutoff, use_pbc_flag, selected);
            }
        }

        template <typename ExtT>
        static UnitCell to_internal_cell(const geometry::Cell<ExtT>& ext) {
            return UnitCell(
                static_cast<InternalFloatType>(ext.lat_dir(0)),
                static_cast<InternalFloatType>(ext.lat_dir(1)),
                static_cast<InternalFloatType>(ext.lat_dir(2)),
                static_cast<InternalFloatType>(ext.getAngleGrad(0)),
                static_cast<InternalFloatType>(ext.getAngleGrad(1)),
                static_cast<InternalFloatType>(ext.getAngleGrad(2)),
                /*is_grad=*/true);
        }

        template<class PlanePolicy>
        void buildWithPlanePolicy(const std::vector<PointType>& points_frac,const UnitCell& cell_def,
                                  InternalFloatType cutoff,PlanePolicy& policy,
                                  const std::vector<uint8_t>* selected=nullptr) {
            build_internal(points_frac,cell_def,cutoff,true,selected,&policy);
        }

        void buildPeriodicWithCutCycles(const std::vector<PointType>& points_frac,const UnitCell& cell_def,
                                       InternalFloatType cutoff,const std::vector<uint8_t>* selected=nullptr) {
            build_internal<MidpointCuts,true>(points_frac,cell_def,cutoff,true,selected);
        }

        template<class PlanePolicy=MidpointCuts,bool link_cut_cycle=false>
        void build_internal(const std::vector<PointType>& points_frac,
                            const UnitCell& cell_def,
                            InternalFloatType cutoff,
                            bool use_pbc_flag = true,
                            const std::vector<uint8_t>* selected = nullptr,
                            PlanePolicy* policy = nullptr)
        {
            if (selected && selected->size() != points_frac.size())
                throw std::invalid_argument("Voronoi: selection must match the site count");

            build_failed_=true; // Includes allocation/worker failures before publication.
            periodic_=use_pbc_flag;
            diagnostics_={};
            cell_diagnostics_.clear();
            if (config.collect_diagnostics) cell_diagnostics_.resize(points_frac.size());

            context.clear();
            const size_t n = points_frac.size();
            context.cells.resize(n);

            context.rebuildGrid(points_frac, cell_def, cutoff, use_pbc_flag);

            auto construct = [&](size_t i, WorkerScratch& scratch,typename PlanePolicy::Scratch& cuts) {
                if (selected && !(*selected)[i]) return;
                build_single_cell<PlanePolicy,link_cut_cycle>(
                    scratch.temporary_cell,static_cast<AtomId>(i),points_frac,cutoff,scratch,policy,cuts);
                // Copy to the output's allocator; no arena allocation escapes.
                context.cells[i]=scratch.temporary_cell;
                if (!cell_diagnostics_.empty()) cell_diagnostics_[i]=scratch.diagnostics;
                context.cells[i].active = true;
            };
            if constexpr (std::is_same_v<PlanePolicy,MidpointCuts>) {
                for_each_cell(n,[&](size_t i,WorkerScratch& scratch) {
                    MidpointCuts::Scratch cuts;
                    construct(i,scratch,cuts);
                });
            } else {
                policy->validate(n);
                policy->prepareLookup(context.spatial_grid(),pool,selected);
                struct Scratch {
                    WorkerScratch mesh;
                    typename PlanePolicy::Scratch cuts;
                    explicit Scratch(std::pmr::memory_resource* memory):mesh(memory),cuts(memory) {}
                };
                if (pool) {
                    pool->parallel_for<Scratch>(n,[](WorkerContext& worker){return Scratch(worker.memory);},
                        [&](size_t i,Scratch& scratch){construct(i,scratch.mesh,scratch.cuts);},"voronoi.cells");
                } else {
                    Scratch scratch(std::pmr::get_default_resource());
                    for(size_t i=0;i<n;++i) construct(i,scratch.mesh,scratch.cuts);
                }
            }

            for (const auto& d:cell_diagnostics_) diagnostics_+=d;
            auto do_metrics = [&](size_t i, EmptyScratch&) {
                if (context.cells[i].active)
                    VoronoiContext::recompute_cell_metrics(context.cells[i]);
                };
            if (pool) {
                pool->parallel_for<EmptyScratch>(n, [] { return EmptyScratch{}; }, do_metrics,"voronoi.metrics");
            } else {
                EmptyScratch s;
                for (size_t i = 0; i < n; ++i) do_metrics(i, s);
            }
            if (config.validate_partition) {
                const auto validation=validatePartition();
                if (validation.full_periodic && !validation.ok()) {
                    ++diagnostics_.partition_failures;
                    build_failed_=true;
                    throw std::runtime_error("Voronoi: cells do not form a consistent periodic partition");
                }
            }
            build_failed_=false;
        }

        template <typename ExtT = ExternalFloatType>
        void update(const std::vector<geometry::Point<ExtT>>& points_frac) {
            if constexpr (std::is_same_v<ExtT, InternalFloatType>) {
                update_internal(points_frac);
            } else {
                std::vector<PointType> internal_pts(points_frac.size());
                for (size_t i = 0; i < points_frac.size(); ++i)
                    internal_pts[i] = PointType(points_frac[i]);
                update_internal(internal_pts);
            }
        }

        void update_internal(const std::vector<PointType>& points_frac) {
            const size_t n = points_frac.size();
            if (n > context.cells.size())
                throw std::invalid_argument("Voronoi: more update coordinates than cells");
            const MatrixType& FtoC = context.spatial_grid().frac_to_cart();

            auto do_update = [&](size_t i, EmptyScratch&) {
                if (!context.cells[i].active) return;
                context.cells[i].meta.center = FtoC * points_frac[i];
                VoronoiContext::recompute_cell_metrics(context.cells[i]);
                };
            if (pool) {
                pool->parallel_for<EmptyScratch>(n, [] { return EmptyScratch{}; }, do_update,"voronoi.update");
            } else {
                EmptyScratch s;
                for (size_t i = 0; i < n; ++i) do_update(i, s);
            }
        }

        size_t                n_cells() const noexcept {
            return context.n_cells();
        }
        VoronoiContext::Stats stats()   const noexcept {
            return context.get_stats();
        }
        const VoronoiCell& cell(size_t i) const noexcept {
            return context.cell(i);
        }
        const VoronoiContext& ctx()     const noexcept {
            return context;
        }

        VoronoiFused fuse() const;

        // Validate raw polyhedra before fusion can merge mismatching faces.
        // Range checks can use the inexpensive cell and seed-face counts alone.
        // With check_twins disabled, mismatched_faces has not been measured.
        PartitionValidation validatePartition(bool check_twins=true) const {
            PartitionValidation report;
            const auto& grid=context.spatial_grid();
            const auto& shifts=grid.geometry().shift_cart;
            size_t active=0;
            auto vertices=[](const PolyhedronData& topology,const Polygon& polygon) {
                std::vector<PointType> result;
                auto h=polygon.first_edge_id;
                do {
                    const auto& edge=topology.edge.get_by_id(h);
                    result.push_back(topology.vert.get_by_id(edge.origin_vertex_id).pos);
                    h=edge.next_edge_id;
                } while(h!=polygon.first_edge_id);
                return result;
            };
            for (AtomId i=0;i<context.cells.size();++i) {
                const auto& c=context.cells[i];
                if (!c.active) continue;
                ++active; report.volume+=c.meta.volume;
                if (c.topo.vert.size()<4 || !(c.meta.volume>0)) ++report.empty_cells;
                for (size_t f=0;f<c.topo.face.size();++f) {
                    const auto& face=c.topo.face.data()[f];
                    if (face._pad&1) {if (periodic_) ++report.seed_faces; continue;}
                    if (!check_twins) continue;
                    if (face.other_cell>=context.cells.size() || !context.cells[face.other_cell].active) continue;
                    const auto& other=context.cells[face.other_cell];
                    const auto code=face.other_shift.get_code();
                    const Polygon* twin=nullptr;
                    for (size_t j=0;j<other.topo.face.size();++j) {
                        const auto& candidate=other.topo.face.data()[j];
                        if (!(candidate._pad&1) && candidate.other_cell==i &&
                            candidate.other_shift.get_code()==ShiftCode::inverse(code)) {twin=&candidate;break;}
                    }
                    if (!twin) {++report.mismatched_faces;continue;}
                    const auto a=vertices(c.topo,face), b=vertices(other.topo,*twin);
                    bool same=a.size()==b.size();
                    for (const auto& p:a) {
                        bool found=false;
                        for (const auto& q:b)
                            if ((p-q-shifts[code]).rSq()<1e-14) {found=true;break;}
                        same=same && found;
                    }
                    if (!same) ++report.mismatched_faces;
                }
            }
            report.full_periodic=periodic_ && active==context.cells.size() && active>0;
            report.expected_volume=std::abs(grid.frac_to_cart().Det());
            if (report.full_periodic)
                report.volume_matches=std::isfinite(report.volume) &&
                    std::abs(report.volume-report.expected_volume)<=1e-7*std::max(1.,report.expected_volume);
            return report;
        }

    private:
        VoronoiBuildDiagnostics diagnostics_;
        std::vector<VoronoiBuildDiagnostics> cell_diagnostics_;
        bool build_failed_=false;
        bool periodic_=false;
        struct WorkerScratch {
            VoronoiCell temporary_cell;
            VoronoiBuildDiagnostics diagnostics;
            std::pmr::vector<geometry::SG<InternalFloatType>::Neighbor> cand;
            std::pmr::vector<uint8_t> state;
            std::pmr::vector<LocalId> vmap;
            std::pmr::vector<LocalId> cross_vert;
            std::pmr::vector<LocalId> plane_verts;
            std::pmr::vector<size_t>  he_li;
            std::pmr::vector<size_t>  v_li;
            std::pmr::vector<LocalId> new_cycle;
            std::pmr::vector<LocalId> he_ids;
            std::pmr::vector<LocalId> twin_a;
            std::pmr::vector<LocalId> twin_b;
            explicit WorkerScratch(std::pmr::memory_resource* memory=std::pmr::get_default_resource())
                :temporary_cell(memory),cand(memory),state(memory),
                 vmap(memory),cross_vert(memory),plane_verts(memory),he_li(memory),v_li(memory),
                 new_cycle(memory),he_ids(memory),twin_a(memory),twin_b(memory) {}
        };
        struct EmptyScratch {
        };

        template <typename Fn>
        void for_each_cell(size_t n, const Fn& fn) const {
            if (pool) {
                pool->parallel_for<WorkerScratch>(
                    n, [](WorkerContext& worker) { return WorkerScratch{worker.memory}; }, fn,"voronoi.cells");
            } else {
                WorkerScratch scratch;
                for (size_t i = 0; i < n; ++i) fn(i, scratch);
            }
        }

        enum class VertexSide : uint8_t {
            Delete = 0,
            Keep = 1,
            OnPlane = 2,
        };


        struct CanonicalPlane {
            PointType         normal;
            InternalFloatType d;     
        };

        static inline CanonicalPlane make_canonical_bisector(
            const PointType& c_min, const PointType& c_max_shifted) noexcept
        {
            const PointType mid = (c_min + c_max_shifted) * InternalFloatType(0.5);
            const auto displacement = c_max_shifted - c_min;
            const auto n = displacement / std::hypot(displacement[0], displacement[1], displacement[2]);
            CanonicalPlane  p;
            p.normal = n;
            p.d = -PointType::Scalar(n, mid);
            return p;
        }

        static inline InternalFloatType canonical_side(
            const CanonicalPlane& p, const PointType& v) noexcept
        {
            InternalFloatType s = std::fma(p.normal[0], v[0], p.d);
            s = std::fma(p.normal[1], v[1], s);
            s = std::fma(p.normal[2], v[2], s);
            return s;
        }

        // ==================================================================
        //  Per-cell construction
        // ==================================================================
        template<class PlanePolicy,bool link_cut_cycle>
        void build_single_cell(VoronoiCell& cell, AtomId atom_id,
                               const std::vector<PointType>& points_frac,
                               InternalFloatType cutoff,
                               WorkerScratch& scratch,const PlanePolicy* policy,
                               typename PlanePolicy::Scratch& cuts) const
        {
            cell.clear();
            scratch.diagnostics={};
            cell.reserve(64, 192, 64);

            const auto& grid = context.spatial_grid();
            const MatrixType& FtoC = grid.frac_to_cart();
            cell.meta.center = FtoC * points_frac[atom_id];

            auto& cand = scratch.cand;
            cand.clear();
            grid.for_each_neighbor(static_cast<uint32_t>(atom_id),
                                   [&](const geometry::SG<InternalFloatType>::Neighbor& nb) {
                                       cand.push_back(nb);
                                   });
            std::sort(cand.begin(),cand.end(),[](const auto& a,const auto& b) {
                return a.dist_sq<b.dist_sq;
            });

            seed_box(cell, cutoff, scratch);
            InternalFloatType max_vd_sq = max_vertex_dist_sq(cell);

            const auto& geom = grid.geometry();

            for (const auto& nb : cand) {
                if constexpr (std::is_same_v<PlanePolicy,MidpointCuts>) {
                    if (config.early_stopping && nb.dist_sq>4*max_vd_sq) break;
                }
                if (config.collect_diagnostics) ++scratch.diagnostics.candidates;

                const AtomId a_cur = atom_id;
                const AtomId a_nb = static_cast<AtomId>(nb.idx);
                const bool   current_is_min = (a_cur < a_nb) ||
                    (a_cur==a_nb && nb.shiftcode.get_code()<ShiftCode::inverse(nb.shiftcode.get_code()));

                const AtomId a_min = current_is_min?a_cur:a_nb;
                const AtomId a_max = current_is_min?a_nb:a_cur;

                const uint8_t s_cur_to_nb = nb.shiftcode.get_code();
                const uint8_t s_min_to_max = current_is_min
                    ?s_cur_to_nb
                    :ShiftCode::inverse(s_cur_to_nb);

                const PointType c_min = FtoC * points_frac[a_min];
                const PointType c_max_shifted = FtoC * points_frac[a_max]
                    + geom.shift_cart[s_min_to_max];

                CanonicalPlane bisector;
                if constexpr (std::is_same_v<PlanePolicy,MidpointCuts>) {
                    if (c_min.a == c_max_shifted.a) continue;
                    bisector=make_canonical_bisector(c_min,c_max_shifted);
                } else {
                    const auto normal=c_max_shifted-c_min;
                    const double distance=normal.r();
                    if (!(distance>0) || !std::isfinite(distance))
                        throw std::invalid_argument("Voronoi: coincident or invalid sites in pair plane construction");
                    // Shifted planes are not ordered by interatomic distance.
                    const auto minimum=policy->locate(a_min,a_max,distance,cuts);
                    if (!minimum.hasInteriorCut(distance)) {
                        ++scratch.diagnostics.missing_pair_cuts;
                        continue;
                    }
                    const auto unit=normal/distance;
                    bisector={unit,-PointType::Scalar(unit,c_min+unit*minimum.distance)};
                }
                if (!current_is_min)
                    bisector.d += PointType::Scalar(bisector.normal,geom.shift_cart[s_min_to_max]);

                const InternalFloatType plane_sign = current_is_min
                    ?InternalFloatType(-1)
                    :InternalFloatType(+1);

                if (clip_by_plane<link_cut_cycle>(cell, bisector, plane_sign,
                                  a_nb, nb.shiftcode, scratch))
                {
                    if (config.collect_diagnostics) ++scratch.diagnostics.clipped;
                    max_vd_sq = max_vertex_dist_sq(cell);
                }
            }
        }

        // ==================================================================
        //  clip_by_plane
        // ==================================================================
        template<bool link_cut_cycle>
        bool clip_by_plane(VoronoiCell& cell,
                           const CanonicalPlane& plane,
                           InternalFloatType plane_sign,
                           AtomId other_cell,
                           ShiftCode other_shift,
                           WorkerScratch& scratch) const
        {
            const PolyhedronData& old = cell.topo;

            if (!classify_vertices(old, plane, plane_sign, scratch.state))
                return false;

            PolyhedronData fresh(cell.topo.vert.resource());
            fresh.reserve(old.vert.size() + 16,
                          old.edge.size() + 32,
                          old.face.size() + 4);

            copy_surviving_vertices(old, scratch.state, fresh, scratch.vmap);

            find_plane_crossings<link_cut_cycle>(old, scratch.state, plane, plane_sign,
                                 cell.meta.center, fresh,
                                 scratch.cross_vert, scratch.plane_verts, scratch.vmap);

            rebuild_surviving_faces(old, scratch.state, scratch.vmap,
                                    scratch.cross_vert, fresh, scratch);

            if constexpr(link_cut_cycle) {
                rebuild_twins(fresh,scratch);
                add_cut_face_from_open_edges(fresh,other_cell,other_shift,scratch);
            } else {
                add_cutting_face(fresh, plane, plane_sign, cell.meta.center,
                                 scratch.plane_verts, other_cell, other_shift, scratch);
            }

            rebuild_twins(fresh, scratch);

            cell.topo = std::move(fresh);
            return true;
        }

        static bool classify_vertices(const PolyhedronData& old,
                                      const CanonicalPlane& plane,
                                      InternalFloatType plane_sign,
                                      std::pmr::vector<uint8_t>& state)
        {
            constexpr InternalFloatType ON_PLANE_EPS = InternalFloatType(1e-8);

            const size_t nv = old.vert.size();
            state.resize(nv);

            bool any_deleted = false;
            for (size_t i = 0; i < nv; ++i) {
                const InternalFloatType s =
                    plane_sign * canonical_side(plane, old.vert.data()[i].pos);
                if (s < -ON_PLANE_EPS) {
                    state[i] = static_cast<uint8_t>(VertexSide::Delete);
                    any_deleted = true;
                } else if (s < ON_PLANE_EPS) {
                    state[i] = static_cast<uint8_t>(VertexSide::OnPlane);
                } else {
                    state[i] = static_cast<uint8_t>(VertexSide::Keep);
                }
            }
            return any_deleted;
        }

        static void copy_surviving_vertices(const PolyhedronData& old,
                                            const std::pmr::vector<uint8_t>& state,
                                            PolyhedronData& fresh,
                                            std::pmr::vector<LocalId>& vmap)
        {
            const size_t nv = old.vert.size();
            vmap.assign(nv, INVALID_LOCAL_ID);

            const auto del = static_cast<uint8_t>(VertexSide::Delete);
            for (size_t i = 0; i < nv; ++i) {
                if (state[i] != del)
                    vmap[i] = fresh.copy_vertex(old.vert.data()[i]);
            }
        }

        template<bool link_cut_cycle>
        static void find_plane_crossings(const PolyhedronData& old,
                                         const std::pmr::vector<uint8_t>& state,
                                         const CanonicalPlane& plane,
                                         InternalFloatType plane_sign,
                                         const PointType& cell_center,
                                         PolyhedronData& fresh,
                                         std::pmr::vector<LocalId>& cross_vert,
                                         std::pmr::vector<LocalId>& plane_verts,
                                         const std::pmr::vector<LocalId>& vmap)
        {
            const size_t ne = old.edge.size();
            cross_vert.assign(ne, INVALID_LOCAL_ID);
            plane_verts.clear();
            plane_verts.reserve(16);

            const auto del = static_cast<uint8_t>(VertexSide::Delete);
            const auto on_plane = static_cast<uint8_t>(VertexSide::OnPlane);
            if constexpr (!link_cut_cycle)
                for (size_t i = 0; i < state.size(); ++i)
                    if (state[i] == on_plane) plane_verts.push_back(vmap[i]);

            for (size_t hi = 0; hi < ne; ++hi) {
                if (cross_vert[hi] != INVALID_LOCAL_ID) continue;

                const HalfEdge& h = old.edge.data()[hi];
                const size_t o_li = old.vert.index_of(h.origin_vertex_id);
                const size_t n_li = old.vert.index_of(
                    old.edge.get_by_id(h.next_edge_id).origin_vertex_id);

                if (state[o_li] == del) continue;
                if (state[n_li] != del) continue;
                if (state[o_li] == on_plane) continue;

                const PointType& pa = old.vert.data()[o_li].pos;
                const PointType& pb = old.vert.data()[n_li].pos;

                const InternalFloatType sa =
                    plane_sign * canonical_side(plane, pa);
                const InternalFloatType sb =
                    plane_sign * canonical_side(plane, pb);

                const InternalFloatType t = std::clamp(sa / (sa - sb), InternalFloatType(0), InternalFloatType(1));
                const PointType P = pa + (pb - pa) * t;

                const LocalId vid = fresh.add_vertex(P, cell_center);
                cross_vert[hi] = vid;
                plane_verts.push_back(vid);

                const LocalId twin = h.twin_edge_id;
                if (twin != INVALID_LOCAL_ID) {
                    const size_t twin_li = old.edge.index_of(twin);
                    cross_vert[twin_li] = vid;
                }
            }
        }

        static void rebuild_surviving_faces(const PolyhedronData& old,
                                            const std::pmr::vector<uint8_t>& state,
                                            const std::pmr::vector<LocalId>& vmap,
                                            const std::pmr::vector<LocalId>& cross_vert,
                                            PolyhedronData& fresh,
                                            WorkerScratch& scratch)
        {
            auto& he_li = scratch.he_li;
            auto& v_li = scratch.v_li;
            auto& new_cycle = scratch.new_cycle;

            const auto del = static_cast<uint8_t>(VertexSide::Delete);

            for (size_t fi = 0; fi < old.face.size(); ++fi) {
                const Polygon& old_f = old.face.data()[fi];

                he_li.clear();
                {
                    LocalId cur = old_f.first_edge_id;
                    do {
                        he_li.push_back(old.edge.index_of(cur));
                        cur = old.edge.data()[he_li.back()].next_edge_id;
                    } while (cur != old_f.first_edge_id);
                }

                v_li.resize(he_li.size());
                for (size_t k = 0; k < he_li.size(); ++k)
                    v_li[k] = old.vert.index_of(
                        old.edge.data()[he_li[k]].origin_vertex_id);

                bool any_survivor = false;
                for (size_t v:v_li)
                    if (state[v] != del) {
                        any_survivor = true; break;
                    }
                if (!any_survivor) continue;

                const size_t n = v_li.size();
                new_cycle.clear();
                new_cycle.reserve(n + 2);

                for (size_t k = 0; k < n; ++k) {
                    const size_t v_here = v_li[k];
                    const size_t v_prev = v_li[(k + n - 1) % n];
                    const size_t v_next = v_li[(k + 1) % n];

                    if (state[v_here] == del) continue;

                    if (state[v_prev] == del) {
                        const size_t he_prev = he_li[(k + n - 1) % n];
                        const LocalId cv = cross_vert[he_prev];
                        if (cv != INVALID_LOCAL_ID) new_cycle.push_back(cv);
                    }
                    new_cycle.push_back(vmap[v_here]);
                    if (state[v_next] == del) {
                        const LocalId cv = cross_vert[he_li[k]];
                        if (cv != INVALID_LOCAL_ID) new_cycle.push_back(cv);
                    }
                }
                if (new_cycle.size() < 3) continue;
                const auto face=add_face_cycle(fresh, old_f.other_cell, old_f.other_shift,
                               new_cycle, scratch.he_ids);
                fresh.face.get_by_id(face)._pad=old_f._pad;
            }
        }

        static void add_cutting_face(PolyhedronData& fresh,
                                     const CanonicalPlane& plane,
                                     InternalFloatType plane_sign,
                                     const PointType& cell_center,
                                     std::pmr::vector<LocalId>& plane_verts,
                                     AtomId other_cell,
                                     ShiftCode other_shift,
                                     WorkerScratch& scratch)
        {
            (void)cell_center;
            if (plane_verts.size() < 3) return;

            PointType centroid(0, 0, 0);
            for (LocalId v:plane_verts)
                centroid = centroid + fresh.vert.get_by_id(v).pos;
            centroid = centroid / static_cast<InternalFloatType>(plane_verts.size());

            PointType nrm = plane.normal * (-plane_sign);
            const InternalFloatType nl = nrm.r();
            if (nl > 1e-12) nrm = nrm / nl;

            PointType up(0, 0, 1);
            if (std::abs(nrm[2]) > InternalFloatType(0.9)) up = PointType(1, 0, 0);
            PointType ex = PointType::Vector(up, nrm);
            const InternalFloatType exl = ex.r();
            if (exl > 1e-12) ex = ex / exl;
            const PointType ey = PointType::Vector(nrm, ex);

            std::sort(plane_verts.begin(), plane_verts.end(),
                      [&](LocalId a, LocalId b) {
                          const PointType da = fresh.vert.get_by_id(a).pos - centroid;
                          const PointType db = fresh.vert.get_by_id(b).pos - centroid;
                          const InternalFloatType aa = std::atan2(
                              PointType::Scalar(da, ey), PointType::Scalar(da, ex));
                          const InternalFloatType ab = std::atan2(
                              PointType::Scalar(db, ey), PointType::Scalar(db, ex));
                          return aa < ab;
                      });

            add_face_cycle(fresh, other_cell, other_shift,
                           plane_verts, scratch.he_ids);
        }

        static void add_cut_face_from_open_edges(PolyhedronData& topo,AtomId neighbor,ShiftCode shift,
                                                 WorkerScratch& scratch) {
            auto& outgoing=scratch.vmap;
            outgoing.assign(topo.vert.size(),INVALID_LOCAL_ID);
            LocalId first=INVALID_LOCAL_ID;
            size_t count=0;
            for(size_t i=0;i<topo.edge.size();++i) {
                const auto& edge=topo.edge.data()[i];
                if(edge.twin_edge_id!=INVALID_LOCAL_ID)continue;
                const auto end=topo.edge.get_by_id(edge.next_edge_id).origin_vertex_id;
                auto& slot=outgoing[topo.vert.index_of(end)];
                if(slot!=INVALID_LOCAL_ID)throw std::runtime_error("Voronoi: nonmanifold cutting contour");
                slot=edge.origin_vertex_id;
                first=end;
                ++count;
            }
            if(!count)return;
            auto& cycle=scratch.new_cycle;
            cycle.clear();
            auto current=first;
            do {
                if(current==INVALID_LOCAL_ID||cycle.size()>=count)
                    throw std::runtime_error("Voronoi: open cutting contour");
                cycle.push_back(current);
                current=outgoing[topo.vert.index_of(current)];
            }while(current!=first);
            if(cycle.size()!=count||count<3)
                throw std::runtime_error("Voronoi: invalid cutting contour cycle");
            add_face_cycle(topo,neighbor,shift,cycle,scratch.he_ids);
        }

        void seed_box(VoronoiCell& cell, InternalFloatType half_size,
                      WorkerScratch& scratch) const
        {
            const PointType c = cell.meta.center;
            const InternalFloatType h = half_size;

            const PointType pts[8] = {
                c + PointType(-h, -h, -h),
                c + PointType(+h, -h, -h),
                c + PointType(+h, +h, -h),
                c + PointType(-h, +h, -h),
                c + PointType(-h, -h, +h),
                c + PointType(+h, -h, +h),
                c + PointType(+h, +h, +h),
                c + PointType(-h, +h, +h)
            };
            LocalId vids[8];
            for (int i = 0; i < 8; ++i)
                vids[i] = cell.topo.add_vertex(pts[i], c);

            static constexpr int face_verts[6][4] = {
                {1, 5, 6, 2}, {0, 3, 7, 4}, {2, 6, 7, 3},
                {0, 4, 5, 1}, {4, 7, 6, 5}, {0, 1, 2, 3}
            };
            static constexpr uint8_t face_shifts[6] = {14, 12, 16, 10, 22, 4};

            std::pmr::vector<LocalId> cycle(4,cell.topo.vert.resource());
            for (int f = 0; f < 6; ++f) {
                cycle[0] = vids[face_verts[f][0]];
                // Seed faces and newly cut faces must share outward winding;
                // otherwise opposite half-edges cannot be paired.
                cycle[1] = vids[face_verts[f][3]];
                cycle[2] = vids[face_verts[f][2]];
                cycle[3] = vids[face_verts[f][1]];
                const auto face=add_face_cycle(cell.topo, /*other_cell*/ 0,
                               ShiftCode(face_shifts[f]), cycle, scratch.he_ids);
                cell.topo.face.get_by_id(face)._pad=1; // Unclipped seed boundary.
            }
            rebuild_twins(cell.topo, scratch);
        }

        InternalFloatType max_vertex_dist_sq(const VoronoiCell& cell) const {
            const Vertex* vd = cell.topo.vert.data();
            const size_t  nv = cell.topo.vert.size();
            float best = 0;
            for (size_t i = 0; i < nv; ++i) best=std::max(best,vd[i].dist_sq);
            // One upward float ULP bounds the double value before its float
            // conversion, preserving the cheap cached-radius scan.
            const auto upper=std::nextafter(best,std::numeric_limits<float>::infinity());
            const auto radius=std::sqrt(static_cast<InternalFloatType>(upper));
            const auto safe=radius+InternalFloatType(1e-8)*std::max(InternalFloatType(1),radius);
            return safe*safe;
        }

        static LocalId add_face_cycle(PolyhedronData& topo,
                                      AtomId other_cell,
                                      ShiftCode shift,
                                      const std::pmr::vector<LocalId>& verts,
                                      std::pmr::vector<LocalId>& he_ids_scratch)
        {
            const size_t n = verts.size();
            assert(n >= 3);

            he_ids_scratch.resize(n);
            for (size_t i = 0; i < n; ++i)
                he_ids_scratch[i] = topo.add_halfedge(verts[i], 0, 0, INVALID_LOCAL_ID);

            for (size_t i = 0; i < n; ++i)
                topo.edge.get_by_id(he_ids_scratch[i]).next_edge_id =
                he_ids_scratch[(i + 1) % n];

            const LocalId face_id = topo.add_face(he_ids_scratch[0], other_cell, shift);
            for (LocalId h:he_ids_scratch)
                topo.edge.get_by_id(h).polygon_id = face_id;

            return face_id;
        }

        static void rebuild_twins(PolyhedronData& topo, WorkerScratch& scratch) {
            const size_t ne = topo.edge.size();
            if (ne == 0) return;

            auto& ep_a = scratch.twin_a;
            auto& ep_b = scratch.twin_b;
            ep_a.resize(ne);
            ep_b.resize(ne);

            for (size_t i = 0; i < ne; ++i) {
                const HalfEdge& h = topo.edge.data()[i];
                ep_a[i] = h.origin_vertex_id;
                ep_b[i] = topo.edge.get_by_id(h.next_edge_id).origin_vertex_id;
            }
            for (size_t i = 0; i < ne; ++i)
                topo.edge.data()[i].twin_edge_id = INVALID_LOCAL_ID;

            for (size_t i = 0; i < ne; ++i) {
                HalfEdge& hi = topo.edge.data()[i];
                if (hi.twin_edge_id != INVALID_LOCAL_ID) continue;

                const LocalId a = ep_a[i];
                const LocalId b = ep_b[i];

                for (size_t j = i + 1; j < ne; ++j) {
                    if (ep_a[j] != b || ep_b[j] != a) continue;
                    HalfEdge& hj = topo.edge.data()[j];
                    if (hj.twin_edge_id != INVALID_LOCAL_ID) continue;

                    hi.twin_edge_id = topo.edge.get_id(static_cast<LocalIdx>(j));
                    hj.twin_edge_id = topo.edge.get_id(static_cast<LocalIdx>(i));
                    break;
                }
            }
        }
    };

    // ============================================================================
    //  VoronoiFused
    // ============================================================================
    class VoronoiFused {
    public:
        struct EdgeFused {
            uint32_t v0 = 0;
            uint32_t v1 = 0;
        };
        struct PolygonFused {
            uint32_t          vert_offset;
            uint16_t          vert_count;
            uint32_t          edge_offset;
            uint16_t          edge_count;
            AtomId            owner_atom = INVALID_ATOM_ID;
            AtomId            other_atom = INVALID_ATOM_ID;
            ShiftCode         other_shift;
            InternalFloatType area = 0;
            InternalFloatType solid_angle = 0;
            bool              external_boundary = false;
        };
        struct PolyhedronFused {
            PointType         center;
            InternalFloatType volume = 0;
            uint32_t vert_offset; uint16_t vert_count;
            uint32_t edge_offset; uint16_t edge_count;
            uint32_t poly_offset; uint16_t poly_count;
        };

        std::vector<PointType>       vertices;
        std::vector<EdgeFused>       edges;
        std::vector<PolygonFused>    polygons;
        std::vector<PolyhedronFused> polyhedra;

        std::vector<uint32_t> poly_verts;
        std::vector<uint32_t> poly_edges;
        std::vector<uint32_t> ph_verts;
        std::vector<uint32_t> ph_edges;
        std::vector<uint32_t> ph_polys;

        struct ValidationReport {
            size_t cells = 0;
            size_t active_cells = 0;
            size_t face_records = 0;
            size_t physical_faces = 0;
            size_t twin_pairs = 0;
            size_t self_faces = 0;
            size_t vertex_count_bad = 0;
            size_t vertex_set_bad = 0;
            size_t atom_pair_bad = 0;
            size_t shift_bad = 0;
            size_t twin_missing = 0;
            std::vector<std::string> messages;

            bool ok() const noexcept {
                return vertex_count_bad == 0 && vertex_set_bad == 0 &&
                    atom_pair_bad == 0 && shift_bad == 0 && twin_missing == 0;
            }
        };
        ValidationReport report;

        static VoronoiFused build(const VoronoiContext& ctx);

    private:
        struct FaceRec {
            AtomId   a, b;
            uint8_t  s;
            AtomId   src_cell;
            LocalIdx src_local;
            uint8_t placement=0; // Distinct Cartesian image for a periodic face.
        };
        struct MergedVert {
            PointType pos_cart;
            PointType pos_frac;
            uint32_t  gid;
        };

        static void merge_vertices(
            const VoronoiContext& ctx, const MatrixType& CtoF,
            std::vector<PointType>& out_vertices,
            std::vector<std::vector<uint32_t>>& cell_vert_gid);

        static void merge_edges(
            const VoronoiContext& ctx,
            const std::vector<std::vector<uint32_t>>& cell_vert_gid,
            std::vector<EdgeFused>& out_edges,
            std::vector<std::vector<uint32_t>>& cell_edge_gid);

        static void merge_faces(
            const VoronoiContext& ctx, const MatrixType& CtoF,
            const std::vector<std::vector<uint32_t>>& cell_vert_gid,
            const std::vector<std::vector<uint32_t>>& cell_edge_gid,
            VoronoiFused& out,
            std::vector<std::vector<uint32_t>>& cell_face_gid);

        static std::vector<FaceRec> collect_face_records(
            const VoronoiContext& ctx,
            std::vector<std::vector<uint32_t>>& cell_face_gid);

        static size_t find_group_end(const std::vector<FaceRec>& recs, size_t i);

        static void emit_face_group(
            const VoronoiContext& ctx, const MatrixType& CtoF,
            const std::vector<std::vector<uint32_t>>& cell_vert_gid,
            const std::vector<std::vector<uint32_t>>& cell_edge_gid,
            VoronoiFused& out,
            std::vector<std::vector<uint32_t>>& cell_face_gid,
            const std::vector<FaceRec>& recs,
            size_t i, size_t j);

        static void merge_group_vertices(
            const VoronoiContext& ctx, const MatrixType& CtoF,
            const std::vector<std::vector<uint32_t>>& cell_vert_gid,
            const std::vector<PointType>& global_vertices,
            const std::vector<FaceRec>& recs, size_t i, size_t j,
            std::vector<MergedVert>& merged,
            size_t& min_single_count, size_t& max_single_count);

        static void order_by_polar_angle(std::vector<MergedVert>& merged);

        static void emit_polygon_edges(
            const VoronoiContext& ctx,
            const std::vector<std::vector<uint32_t>>& cell_edge_gid,
            const std::vector<FaceRec>& recs, size_t i, size_t j,
            PolygonFused& pg, std::vector<uint32_t>& poly_edges);

        static void emit_polygon_metadata(
            const VoronoiContext& ctx, const std::vector<FaceRec>& recs,
            size_t i, PolygonFused& pg);

        static InternalFloatType compute_face_area(const std::vector<MergedVert>& merged);
        static InternalFloatType compute_face_solid_angle(
            const std::vector<MergedVert>& merged, const PointType& origin);

        static void validate_face_group(
            const VoronoiContext& ctx,
            const std::vector<FaceRec>& recs, size_t i, size_t j,
            const std::vector<MergedVert>& merged,
            size_t min_single_count, size_t max_single_count,
            uint32_t gp, VoronoiFused& out);

        static void assemble_polyhedra(
            const VoronoiContext& ctx,
            const std::vector<std::vector<uint32_t>>& cell_vert_gid,
            const std::vector<std::vector<uint32_t>>& cell_edge_gid,
            const std::vector<std::vector<uint32_t>>& cell_face_gid,
            VoronoiFused& out);

        static void compute_volumes(VoronoiFused& out);

        static inline bool same_frac_pbc(const PointType& a, const PointType& b,
                                         InternalFloatType eps) noexcept {
            for (int k = 0; k < 3; ++k) {
                InternalFloatType d = std::abs(a[k] - b[k]);
                d -= std::floor(d);
                d = std::min(d, InternalFloatType(1) - d);
                if (d > eps) return false;
            }
            return true;
        }
    };

    // ===========================================================================
    //  VoronoiFused — implementation
    // ===========================================================================

    inline VoronoiFused VoronoiFused::build(const VoronoiContext& ctx) {
        VoronoiFused out;
        const size_t n_cells = ctx.n_cells();
        out.report.cells = n_cells;
        for (const auto& c : ctx.cells) if (c.active) ++out.report.active_cells;

        const MatrixType& CtoF = ctx.grid.cart_to_frac();

        std::vector<std::vector<uint32_t>> cell_vert_gid;
        std::vector<std::vector<uint32_t>> cell_edge_gid;
        std::vector<std::vector<uint32_t>> cell_face_gid;

        merge_vertices(ctx, CtoF, out.vertices, cell_vert_gid);
        merge_edges(ctx, cell_vert_gid, out.edges, cell_edge_gid);
        merge_faces(ctx, CtoF, cell_vert_gid, cell_edge_gid, out, cell_face_gid);
        assemble_polyhedra(ctx, cell_vert_gid, cell_edge_gid, cell_face_gid, out);
        compute_volumes(out);

        return out;
    }

    inline void VoronoiFused::merge_vertices(
        const VoronoiContext& ctx, const MatrixType& CtoF,
        std::vector<PointType>& out_vertices,
        std::vector<std::vector<uint32_t>>& cell_vert_gid)
    {
        (void)CtoF;
        // Fused stores Cartesian points without image shifts. Distinct images
        // must remain distinct, or a one-atom cell collapses to a single point.
        constexpr double eps=1e-8;
        struct Entry {AtomId cell; LocalIdx local; PointType point; double key;};
        std::vector<Entry> entries;
        cell_vert_gid.assign(ctx.n_cells(),{});
        for (AtomId i=0;i<ctx.n_cells();++i) {
            const auto& c=ctx.cells[i];
            if (!c.active) continue;
            cell_vert_gid[i].resize(c.topo.vert.size());
            for (size_t j=0;j<c.topo.vert.size();++j) {
                const auto point=c.topo.vert.data()[j].pos;
                entries.push_back({i,static_cast<LocalIdx>(j),point,point[0]+point[1]+point[2]});
            }
        }
        std::sort(entries.begin(),entries.end(),[](const Entry& a,const Entry& b){return a.key<b.key;});
        constexpr auto invalid=std::numeric_limits<uint32_t>::max();
        std::vector<uint32_t> assigned(entries.size(),invalid);
        for (size_t i=0;i<entries.size();++i) {
            if (assigned[i]!=invalid) continue;
            const auto id=static_cast<uint32_t>(out_vertices.size());
            out_vertices.push_back(entries[i].point); assigned[i]=id;
            for (size_t j=i+1;j<entries.size() && entries[j].key-entries[i].key<=3*eps;++j) {
                if (assigned[j]!=invalid) continue;
                const auto delta=entries[j].point-entries[i].point;
                if (std::abs(delta[0])<eps && std::abs(delta[1])<eps && std::abs(delta[2])<eps)
                    assigned[j]=id;
            }
        }
        for (size_t i=0;i<entries.size();++i)
            cell_vert_gid[entries[i].cell][entries[i].local]=assigned[i];
    }

    inline void VoronoiFused::merge_edges(
        const VoronoiContext& ctx,
        const std::vector<std::vector<uint32_t>>& cell_vert_gid,
        std::vector<EdgeFused>& out_edges,
        std::vector<std::vector<uint32_t>>& cell_edge_gid)
    {
        struct EEntry {
            uint32_t v0, v1; AtomId cell; LocalIdx local;
        };

        const size_t n_cells = ctx.n_cells();
        size_t total_e = 0;
        for (const auto& c : ctx.cells) if (c.active) total_e += c.topo.edge.size();

        std::vector<EEntry> e;
        e.reserve(total_e);
        cell_edge_gid.assign(n_cells, {});

        for (AtomId ci = 0; ci < n_cells; ++ci) {
            if (!ctx.cells[ci].active) continue;
            const auto& topo = ctx.cells[ci].topo;
            const HalfEdge* ed = topo.edge.data();
            const size_t    ne = topo.edge.size();
            cell_edge_gid[ci].assign(ne, std::numeric_limits<uint32_t>::max());

            for (size_t li = 0; li < ne; ++li) {
                const HalfEdge& he = ed[li];
                const HalfEdge& nxt = topo.edge.get_by_id(he.next_edge_id);
                const LocalIdx lv0 = topo.vert.index_of(he.origin_vertex_id);
                const LocalIdx lv1 = topo.vert.index_of(nxt.origin_vertex_id);
                const uint32_t gv0 = cell_vert_gid[ci][lv0];
                const uint32_t gv1 = cell_vert_gid[ci][lv1];
                e.push_back({std::min(gv0, gv1), std::max(gv0, gv1),
                             ci, static_cast<LocalIdx>(li)});
            }
        }

        std::sort(e.begin(), e.end(), [](const EEntry& a, const EEntry& b) {
            if (a.v0 != b.v0) return a.v0 < b.v0;
            return a.v1 < b.v1;
                  });

        for (size_t i = 0; i < e.size(); ) {
            const uint32_t gid = static_cast<uint32_t>(out_edges.size());
            out_edges.push_back(EdgeFused{e[i].v0, e[i].v1});
            size_t j = i;
            while (j < e.size() && e[j].v0 == e[i].v0 && e[j].v1 == e[i].v1) {
                cell_edge_gid[e[j].cell][e[j].local] = gid;
                ++j;
            }
            i = j;
        }
    }

    inline void VoronoiFused::merge_faces(
        const VoronoiContext& ctx, const MatrixType& CtoF,
        const std::vector<std::vector<uint32_t>>& cell_vert_gid,
        const std::vector<std::vector<uint32_t>>& cell_edge_gid,
        VoronoiFused& out,
        std::vector<std::vector<uint32_t>>& cell_face_gid)
    {
        std::vector<FaceRec> recs = collect_face_records(ctx, cell_face_gid);

        std::sort(recs.begin(), recs.end(),
                  [](const FaceRec& x, const FaceRec& y) {
                      if (x.a != y.a) return x.a < y.a;
                      if (x.b != y.b) return x.b < y.b;
                      if (x.s!=y.s) return x.s<y.s;
                      if (x.b==INVALID_ATOM_ID) return x.src_local<y.src_local;
                      return x.placement<y.placement;
                  });
        out.report.face_records = recs.size();

        size_t i = 0;
        while (i < recs.size()) {
            const size_t j = find_group_end(recs, i);
            emit_face_group(ctx, CtoF, cell_vert_gid, cell_edge_gid,
                            out, cell_face_gid, recs, i, j);
            i = j;
        }
    }

    inline std::vector<VoronoiFused::FaceRec> VoronoiFused::collect_face_records(
        const VoronoiContext& ctx,
        std::vector<std::vector<uint32_t>>& cell_face_gid)
    {
        const size_t n_cells = ctx.n_cells();
        size_t total_f = 0;
        for (const auto& c : ctx.cells) if (c.active) total_f += c.topo.face.size();

        std::vector<FaceRec> recs;
        recs.reserve(total_f);
        cell_face_gid.assign(n_cells, {});

        for (AtomId ci = 0; ci < n_cells; ++ci) {
            if (!ctx.cells[ci].active) continue;
            const auto& topo = ctx.cells[ci].topo;
            const Polygon* fd = topo.face.data();
            const size_t   nf = topo.face.size();
            cell_face_gid[ci].assign(nf, std::numeric_limits<uint32_t>::max());

            for (size_t li = 0; li < nf; ++li) {
                if (fd[li]._pad & 1) {
                    recs.push_back({ci, INVALID_ATOM_ID, 13, ci, static_cast<LocalIdx>(li), 0});
                    continue;
                }
                const AtomId  oa = fd[li].other_cell;
                const AtomId  ow = ci;
                const uint8_t sc = fd[li].other_shift.get_code();

                AtomId  ca, cb;
                uint8_t cs;
                if (ow <= oa) {
                    ca = ow; cb = oa; cs = sc;
                } else {
                    ca = oa; cb = ow;
                    cs = ShiftCode::inverse(static_cast<uint8_t>(sc));
                }
                recs.push_back({ca, cb, cs, ci, static_cast<LocalIdx>(li),
                    static_cast<uint8_t>(sc!=13 && ow>oa)});
            }
        }
        return recs;
    }

    inline size_t VoronoiFused::find_group_end(const std::vector<FaceRec>& recs, size_t i) {
        size_t j = i + 1;
        if (recs[i].b == INVALID_ATOM_ID) return j;
        while (j < recs.size() &&
               recs[j].a == recs[i].a &&
               recs[j].b == recs[i].b &&
               recs[j].s == recs[i].s && recs[j].placement == recs[i].placement) ++j;
        return j;
    }

    inline void VoronoiFused::emit_face_group(
        const VoronoiContext& ctx, const MatrixType& CtoF,
        const std::vector<std::vector<uint32_t>>& cell_vert_gid,
        const std::vector<std::vector<uint32_t>>& cell_edge_gid,
        VoronoiFused& out,
        std::vector<std::vector<uint32_t>>& cell_face_gid,
        const std::vector<FaceRec>& recs,
        size_t i, size_t j)
    {
        const size_t group_size = j - i;

        std::vector<MergedVert> merged;
        size_t min_single_count = 0, max_single_count = 0;

        merge_group_vertices(ctx, CtoF, cell_vert_gid, out.vertices,
                             recs, i, j, merged,
                             min_single_count, max_single_count);

        if (group_size > 2) {
            out.report.vertex_set_bad += group_size - 2;
            out.report.messages.emplace_back(
                "duplicate records for face (" +
                std::to_string(recs[i].a) + "," +
                std::to_string(recs[i].b) + ",s=" +
                std::to_string(recs[i].s) + ")");
        }

        if (merged.size() < 3) {
            ++out.report.vertex_set_bad; return;
        }

        order_by_polar_angle(merged);

        const uint32_t gp = static_cast<uint32_t>(out.polygons.size());
        out.polygons.push_back(PolygonFused{});
        PolygonFused& pg = out.polygons.back();

        pg.vert_offset = static_cast<uint32_t>(out.poly_verts.size());
        pg.vert_count = static_cast<uint16_t>(merged.size());
        for (const auto& m : merged) out.poly_verts.push_back(m.gid);

        emit_polygon_edges(ctx, cell_edge_gid, recs, i, j, pg, out.poly_edges);

        emit_polygon_metadata(ctx, recs, i, pg);

        pg.area = compute_face_area(merged);

        pg.solid_angle = compute_face_solid_angle(
            merged, ctx.cells[pg.owner_atom].meta.center);

        for (size_t k = i; k < j; ++k)
            cell_face_gid[recs[k].src_cell][recs[k].src_local] = gp;

        if (pg.external_boundary) return;
        validate_face_group(ctx, recs, i, j, merged,
                            min_single_count, max_single_count, gp, out);

        ++out.report.physical_faces;
    }

    inline void VoronoiFused::merge_group_vertices(
        const VoronoiContext& ctx, const MatrixType& CtoF,
        const std::vector<std::vector<uint32_t>>& cell_vert_gid,
        const std::vector<PointType>& global_vertices,
        const std::vector<FaceRec>& recs, size_t i, size_t j,
        std::vector<MergedVert>& merged,
        size_t& min_single_count, size_t& max_single_count)
    {
        const InternalFloatType merge_eps = InternalFloatType(1e-8);

        merged.clear();
        max_single_count = 0;
        min_single_count = std::numeric_limits<size_t>::max();

        for (size_t k = i; k < j; ++k) {
            const auto& topo = ctx.cells[recs[k].src_cell].topo;
            const Polygon& poly = topo.face.data()[recs[k].src_local];

            size_t cnt = 0;
            LocalId cur = poly.first_edge_id;
            do {
                const HalfEdge& he = topo.edge.get_by_id(cur);
                const LocalIdx  lv = topo.vert.index_of(he.origin_vertex_id);
                const uint32_t  gid = cell_vert_gid[recs[k].src_cell][lv];

                const PointType& pc = global_vertices[gid];
                PointType pf = CtoF * pc;

                bool dup = false;
                for (const auto& m : merged) {
                    if ((m.pos_cart-pc).rSq()<merge_eps*merge_eps) {
                        dup = true; break;
                    }
                }
                if (!dup) merged.push_back({pc, pf, gid});
                ++cnt;
                cur = he.next_edge_id;
            } while (cur != poly.first_edge_id);

            max_single_count = std::max(max_single_count, cnt);
            min_single_count = std::min(min_single_count, cnt);
        }
    }

    inline void VoronoiFused::order_by_polar_angle(std::vector<MergedVert>& merged) {
        PointType centroid(0, 0, 0);
        for (const auto& m : merged) centroid = centroid + m.pos_cart;
        centroid = centroid / static_cast<InternalFloatType>(merged.size());

        InternalFloatType nx = 0, ny = 0, nz = 0;
        for (size_t k = 0; k < merged.size(); ++k) {
            const PointType& a = merged[k].pos_cart;
            const PointType& b = merged[(k + 1) % merged.size()].pos_cart;
            nx += (a[1] - b[1]) * (a[2] + b[2]);
            ny += (a[2] - b[2]) * (a[0] + b[0]);
            nz += (a[0] - b[0]) * (a[1] + b[1]);
        }
        PointType nrm(nx, ny, nz);
        const InternalFloatType nlen = nrm.r();
        if (nlen > 1e-12) nrm = nrm / nlen;

        PointType up(0, 0, 1);
        if (std::abs(nrm[2]) > InternalFloatType(0.9)) up = PointType(1, 0, 0);
        PointType ex = PointType::Vector(up, nrm);
        const InternalFloatType exlen = ex.r();
        if (exlen > 1e-12) ex = ex / exlen;
        const PointType ey = PointType::Vector(nrm, ex);

        std::sort(merged.begin(), merged.end(),
                  [&](const MergedVert& A, const MergedVert& B) {
                      const PointType da = A.pos_cart - centroid;
                      const PointType db = B.pos_cart - centroid;
                      const InternalFloatType aa = std::atan2(
                          PointType::Scalar(da, ey), PointType::Scalar(da, ex));
                      const InternalFloatType ab = std::atan2(
                          PointType::Scalar(db, ey), PointType::Scalar(db, ex));
                      return aa < ab;
                  });
    }

    inline void VoronoiFused::emit_polygon_edges(
        const VoronoiContext& ctx,
        const std::vector<std::vector<uint32_t>>& cell_edge_gid,
        const std::vector<FaceRec>& recs, size_t i, size_t j,
        PolygonFused& pg, std::vector<uint32_t>& poly_edges)
    {
        size_t best_k = i, best_cnt = 0;
        for (size_t k = i; k < j; ++k) {
            const auto& topo = ctx.cells[recs[k].src_cell].topo;
            const Polygon& poly = topo.face.data()[recs[k].src_local];
            size_t cnt = 0;
            LocalId cur = poly.first_edge_id;
            do {
                ++cnt; cur = topo.edge.get_by_id(cur).next_edge_id;
            } while (cur != poly.first_edge_id);
            if (cnt > best_cnt) {
                best_cnt = cnt; best_k = k;
            }
        }

        const auto& src_topo = ctx.cells[recs[best_k].src_cell].topo;
        const Polygon& src_poly = src_topo.face.data()[recs[best_k].src_local];

        pg.edge_offset = static_cast<uint32_t>(poly_edges.size());
        pg.edge_count = 0;

        LocalId cur = src_poly.first_edge_id;
        do {
            const HalfEdge& he = src_topo.edge.get_by_id(cur);
            const LocalIdx  le = src_topo.edge.index_of(cur);
            poly_edges.push_back(cell_edge_gid[recs[best_k].src_cell][le]);
            ++pg.edge_count;
            cur = he.next_edge_id;
        } while (cur != src_poly.first_edge_id);
    }

    inline void VoronoiFused::emit_polygon_metadata(
        const VoronoiContext& ctx, const std::vector<FaceRec>& recs,
        size_t i, PolygonFused& pg)
    {
        const auto& src_topo = ctx.cells[recs[i].src_cell].topo;
        const Polygon& src_poly = src_topo.face.data()[recs[i].src_local];

        AtomId    owner = recs[i].src_cell;
        if (recs[i].b == INVALID_ATOM_ID) {
            pg.owner_atom = owner;
            pg.other_shift = ShiftCode(13);
            pg.external_boundary = true;
            return;
        }
        AtomId    other = src_poly.other_cell;
        ShiftCode shift = src_poly.other_shift;

        if (owner > other && shift.get_code()==13) {
            std::swap(owner, other);
            shift = ShiftCode::inverse(shift.get_code());
        }
        pg.owner_atom = owner;
        pg.other_atom = other;
        pg.other_shift = shift;
    }

    inline InternalFloatType VoronoiFused::compute_face_area(
        const std::vector<MergedVert>& merged)
    {
        if (merged.size() < 3) return InternalFloatType(0);
        InternalFloatType area = 0;
        const PointType p0 = merged[0].pos_cart;
        PointType v1 = merged[1].pos_cart - p0;
        for (size_t k = 2; k < merged.size(); ++k) {
            const PointType v2 = merged[k].pos_cart - p0;
            area += MathEngine::triangle_area(v1, v2);
            v1 = v2;
        }
        return area;
    }

    inline InternalFloatType VoronoiFused::compute_face_solid_angle(
        const std::vector<MergedVert>& merged, const PointType& origin)
    {
        if (merged.size() < 3) return InternalFloatType(0);
        const PointType v0 = merged[0].pos_cart - origin;
        const InternalFloatType r0 = v0.r();
        PointType         v_prev = merged[1].pos_cart - origin;
        InternalFloatType r_prev = v_prev.r();
        InternalFloatType dot0_prev = PointType::Scalar(v0, v_prev);

        InternalFloatType solid = 0;
        for (size_t k = 2; k < merged.size(); ++k) {
            const PointType v_curr = merged[k].pos_cart - origin;
            const InternalFloatType r_curr = v_curr.r();
            const InternalFloatType dot0_curr = PointType::Scalar(v0, v_curr);
            const InternalFloatType cross = std::abs(
                PointType::Scalar(v0, PointType::Vector(v_prev, v_curr)));
            const InternalFloatType denom =
                r0 * r_prev * r_curr +
                dot0_prev * r_curr +
                dot0_curr * r_prev +
                PointType::Scalar(v_prev, v_curr) * r0;
            if (cross > MathEngine::EPS) solid += std::atan2(cross, denom);
            v_prev = v_curr; r_prev = r_curr; dot0_prev = dot0_curr;
        }
        return solid * InternalFloatType(2);
    }

    inline void VoronoiFused::validate_face_group(
        const VoronoiContext& ctx,
        const std::vector<FaceRec>& recs, size_t i, size_t j,
        const std::vector<MergedVert>& merged,
        size_t min_single_count, size_t max_single_count,
        uint32_t gp, VoronoiFused& out)
    {
        const size_t group_size = j - i;

        if (group_size > 1 && max_single_count != min_single_count) {
            ++out.report.vertex_count_bad;
            out.report.messages.emplace_back(
                "vertex count drift on face (" +
                std::to_string(recs[i].a) + "," +
                std::to_string(recs[i].b) + ",s=" +
                std::to_string(recs[i].s) + "): records [" +
                std::to_string(min_single_count) + ".." +
                std::to_string(max_single_count) + "], merged " +
                std::to_string(merged.size()));
        }

        if (group_size == 1) {
            const auto& src_topo = ctx.cells[recs[i].src_cell].topo;
            const Polygon& src_poly = src_topo.face.data()[recs[i].src_local];
            const AtomId   other = src_poly.other_cell;

            if (other == recs[i].src_cell && src_poly.other_shift.get_code() != 13) {
                ++out.report.self_faces;
            } else if (other < ctx.n_cells() && ctx.cells[other].active) {
                bool periodic_twin=false;
                if (src_poly.other_shift.get_code()!=13) {
                    const auto& other_topo=ctx.cells[other].topo;
                    for (size_t f=0;f<other_topo.face.size();++f) {
                        const auto& candidate=other_topo.face.data()[f];
                        if (candidate.other_cell==recs[i].src_cell && candidate.other_shift.get_code()==
                            ShiftCode::inverse(src_poly.other_shift.get_code())) {periodic_twin=true;break;}
                    }
                }
                if (!periodic_twin) ++out.report.twin_missing;
            }
            return;
        }

        if (group_size == 2) {
            ++out.report.twin_pairs;

            const auto& A = recs[i];
            const auto& B = recs[i + 1];

            const bool atom_ok =
                A.src_cell != B.src_cell &&
                ctx.cells[A.src_cell].topo.face.data()[A.src_local].other_cell == B.src_cell &&
                ctx.cells[B.src_cell].topo.face.data()[B.src_local].other_cell == A.src_cell;
            if (!atom_ok) {
                ++out.report.atom_pair_bad;
                out.report.messages.emplace_back(
                    "atom pair mismatch on face " + std::to_string(gp));
            }

            const uint8_t inv_a = geometry::ShiftCode::inverse(
                ctx.cells[A.src_cell].topo.face.data()[A.src_local]
                .other_shift.get_code());
            const uint8_t sb = ctx.cells[B.src_cell].topo.face.data()[B.src_local]
                .other_shift.get_code();
            if (sb != inv_a) {
                ++out.report.shift_bad;
                out.report.messages.emplace_back(
                    "shift mismatch on face " + std::to_string(gp));
            }
        }
    }

    inline void VoronoiFused::assemble_polyhedra(
        const VoronoiContext& ctx,
        const std::vector<std::vector<uint32_t>>& cell_vert_gid,
        const std::vector<std::vector<uint32_t>>& cell_edge_gid,
        const std::vector<std::vector<uint32_t>>& cell_face_gid,
        VoronoiFused& out)
    {
        const size_t n_cells = ctx.n_cells();
        out.polyhedra.resize(n_cells);

        size_t tot_v = 0, tot_e = 0, tot_p = 0;
        for (AtomId ci = 0; ci < n_cells; ++ci) {
            if (!ctx.cells[ci].active) continue;
            tot_v += ctx.cells[ci].topo.vert.size();
            tot_e += ctx.cells[ci].topo.edge.size();
            tot_p += ctx.cells[ci].topo.face.size();
        }
        out.ph_verts.reserve(tot_v);
        out.ph_edges.reserve(tot_e);
        out.ph_polys.reserve(tot_p);

        for (AtomId ci = 0; ci < n_cells; ++ci) {
            const auto& src = ctx.cells[ci];
            auto& dst = out.polyhedra[ci];
            dst.center = src.meta.center;

            dst.vert_offset = static_cast<uint32_t>(out.ph_verts.size());
            dst.vert_count = static_cast<uint16_t>(src.topo.vert.size());
            if (src.active)
                for (size_t li = 0; li < src.topo.vert.size(); ++li)
                    out.ph_verts.push_back(cell_vert_gid[ci][li]);

            dst.edge_offset = static_cast<uint32_t>(out.ph_edges.size());
            dst.edge_count = static_cast<uint16_t>(src.topo.edge.size());
            if (src.active)
                for (size_t li = 0; li < src.topo.edge.size(); ++li)
                    out.ph_edges.push_back(cell_edge_gid[ci][li]);

            dst.poly_offset = static_cast<uint32_t>(out.ph_polys.size());
            dst.poly_count = 0;
            if (src.active)
                for (size_t li = 0; li < src.topo.face.size(); ++li) {
                    const auto polygon=cell_face_gid[ci][li];
                    if (polygon==std::numeric_limits<uint32_t>::max()) continue;
                    out.ph_polys.push_back(polygon);
                    ++dst.poly_count;
                }
        }
    }

    inline void VoronoiFused::compute_volumes(VoronoiFused& out) {
        for (auto& ph : out.polyhedra) {
            InternalFloatType vol = 0;
            for (uint16_t k = 0; k < ph.poly_count; ++k) {
                const uint32_t pid = out.ph_polys[ph.poly_offset + k];
                const PolygonFused& poly = out.polygons[pid];
                if (poly.vert_count < 3 || poly.area<=MathEngine::EPS) continue;
                const PointType& p0 = out.vertices[out.poly_verts[poly.vert_offset + 0]];
                PointType normal{};
                for (size_t j=1;j+1<poly.vert_count;++j) {
                    const auto p1=out.vertices[out.poly_verts[poly.vert_offset+j]];
                    const auto p2=out.vertices[out.poly_verts[poly.vert_offset+j+1]];
                    normal=PointType::Vector(p1-p0,p2-p0);
                    if (normal.rSq()>MathEngine::EPS*MathEngine::EPS) break;
                }
                if (normal.rSq()<=MathEngine::EPS*MathEngine::EPS) continue;
                const InternalFloatType h = std::abs(PointType::Scalar(normal,ph.center-p0))/normal.r();
                vol += poly.area * h;
            }
            ph.volume = vol / InternalFloatType(3);
        }
    }

    inline VoronoiFused VoronoiPipeline::fuse() const {
        if (build_failed_) throw std::logic_error("Voronoi: cannot fuse failed build");
        return VoronoiFused::build(context);
    }


} // namespace cpplib::voronoi
