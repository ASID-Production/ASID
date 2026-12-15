// Copyright 2026 Alexander A. Korlyukov, Alexander D. Volodin, Petr A. Buikin, Alexander R. Romanenko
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
#include <cassert>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <iterator>
#include <utility>
#include <vector>

#include <string>
#include <string_view>
#include <format>
#include <iostream>


#include "../Classes/Distances.h"   // get_module_file()/get_module_directory() - module-relative data paths
#include "../Classes/Reader.h"
#include "../Classes/Splines.h"
#include "../Classes/Voronoi.h"
#include "../Classes/WorkerPool.h"

namespace cpplib {
	class ElectronDensity;
	template <> inline constexpr std::string_view default_relpath<ElectronDensity> = "module/ED.txt";

	/// <summary>
	/// Static singleton holder for the Electron Density (ED) radial splines loaded from ED.txt.
	/// Implements the standardized cpplib singleton interface (SingletonBase): the single
	/// instance is created lazily on the first ElectronDensity::instance/try_call(relpath)
	/// call and is never constructed eagerly at program startup (the former inline global
	/// object was removed for this reason). The RELATIVE path is resolved against the
	/// loaded module directory, exactly the way Distances does; later calls must
	/// resolve to the same data file. Loading failures are
	/// reported through STATE by try_call(), or as exceptions by instance().
	/// After a successful load the object is immutable — all accessors are const-only.
	/// </summary>
	class ElectronDensity : public SingletonBase<ElectronDensity> {
	public:
		using SplineContainerType = ::std::vector<RadialSpline>;

		ElectronDensity(const ElectronDensity&) = delete;
		ElectronDensity(ElectronDensity&&) = delete;
		ElectronDensity& operator=(const ElectronDensity&) = delete;
		ElectronDensity& operator=(ElectronDensity&&) = delete;

		const SplineContainerType& splines() const noexcept {
			return splines_;
		}

		size_t size() const noexcept {
			return splines_.size();
		}

		const RadialSpline& operator[](size_t i) const noexcept {
			return splines_[i];
		}

		auto begin() const noexcept {
			return splines_.begin();
		}
		auto end() const noexcept {
			return splines_.end();
		}

	private:
		SplineContainerType splines_;
		bool isReady_ = false;

        explicit ElectronDensity(const std::filesystem::path& filename)
            : SingletonBase(filename), splines_(DensityParser::parse_file(filename)), isReady_(true) {}

		friend class SingletonBase<ElectronDensity>;
		ElectronDensity() : SingletonBase(std::filesystem::path{}), splines_{}, isReady_(false) {}

	public:
		inline bool isReady() const {
			return isReady_;
		}
	};

	template <typename T, size_t N = 2>
	struct PointsSoA {

		// Format: [min_x, min_y, min_z, max_x, max_y, max_z]
		template <typename T2>
		using BoundsArray = std::array<T2, 6>;

		std::vector<T> x;
		std::vector<T> y;
		std::vector<T> z;
		std::vector<uint32_t> voron_ids;
		std::vector<uint32_t> spline_ids;

		std::vector<uint32_t> ix;
		std::vector<uint32_t> iy;
		std::vector<uint32_t> iz;
		std::vector<uint32_t> ids_sh;
		std::vector<uint32_t> offset_sh;

		BoundsArray<T> cartesians;
		std::array<uint32_t, 3> grid_dim{};
		std::array<double, 3> grid_origin{};
		T one_over_period = T(1);


		using PointType = geometry::Point<T>;

		static constexpr size_t NEIGHBORHOOD_RADIUS = N;
		static constexpr size_t DIM = NEIGHBORHOOD_RADIUS * 2 + 1;
		static constexpr size_t TOTAL_SHIFTS = DIM * DIM * DIM;

		template<typename I>
		static consteval auto unrollPositions() {
			using LocalPointType = typename geometry::Point<I>;
			std::array<LocalPointType, TOTAL_SHIFTS> result;
			constexpr size_t DIM2 = DIM * DIM;
			for (int i = 0; i < DIM; i++) {
				const size_t idim2 = i * DIM2;
				for (int j = 0; j < DIM; j++) {
					const size_t jdim = j * DIM;
					for (int k = 0; k < DIM; k++) {
						result[idim2 + jdim + k] =
							LocalPointType(i - static_cast<int>(NEIGHBORHOOD_RADIUS),
											   j - static_cast<int>(NEIGHBORHOOD_RADIUS),
											   k - static_cast<int>(NEIGHBORHOOD_RADIUS));
					}
				}
			}
			return result;
		}


		static constexpr auto p_near = unrollPositions<int32_t>();

		PointsSoA() = default;
		void reserve(size_t capacity) {
			x.reserve(capacity);
			y.reserve(capacity);
			z.reserve(capacity);
			voron_ids.reserve(capacity);
			spline_ids.reserve(capacity);

			ix.reserve(capacity);
			iy.reserve(capacity);
			iz.reserve(capacity);
			ids_sh.reserve(capacity);
		}
		void addPoint(PointType point, uint32_t voron_id, uint32_t spine_id) {
			x.push_back(point[0]);
			y.push_back(point[1]);
			z.push_back(point[2]);

			voron_ids.push_back(voron_id);
			spline_ids.push_back(spine_id);
		}
		void calculateSpatialIndexes(T inverse_period) {
			if (!std::isfinite(inverse_period) || inverse_period <= 0)
				throw std::invalid_argument("Density grid: invalid bucket size");
			constexpr auto limit = std::numeric_limits<uint32_t>::max() - 1;
			if (x.size() > limit)
				throw std::length_error("Density grid: too many images");

			uint32_t total_cells = 1;
			for (size_t k = 0; k < 3; ++k) {
				const double first = std::floor(double(cartesians[k]) * inverse_period);
				const double last = std::ceil(double(cartesians[k + 3]) * inverse_period);
				const double count = last - first + 1.;
				if (!std::isfinite(count) || count < 1. || count > limit / total_cells)
					throw std::length_error("Density grid: too many buckets");
				grid_origin[k] = first;
				grid_dim[k] = static_cast<uint32_t>(count);
				total_cells *= grid_dim[k];
			}
			one_over_period = inverse_period;

			const auto size = x.size();
			ix.resize(size);
			iy.resize(size);
			iz.resize(size);
			offset_sh.assign(static_cast<size_t>(total_cells) + 1, 0);
			std::vector<uint32_t> particle_cell_ids;
			particle_cell_ids.reserve(size);
			for (size_t i = 0; i < size; ++i) {
				const auto cell = cellCoordinates({x[i], y[i], z[i]});
				ix[i] = cell[0];
				iy[i] = cell[1];
				iz[i] = cell[2];
				const auto id = flatten(cell[0], cell[1], cell[2]);
				particle_cell_ids.push_back(id);
				++offset_sh[id + 1];
			}
			for (uint32_t i = 1; i <= total_cells; ++i)
				offset_sh[i] += offset_sh[i - 1];

			auto current_offsets = offset_sh;
			ids_sh.resize(size);
			for (size_t i = 0; i < size; ++i)
				ids_sh[current_offsets[particle_cell_ids[i]]++] = static_cast<uint32_t>(i);
		}

		template<typename AtomType>
		void initializeWithPeriodicImages(const std::vector<geometry::Point<T>>& base_fractional_points,
										  const std::vector<AtomType>& base_spline_ids,
										  const geometry::Matrix<T>& mat_FracToCart,
										  const geometry::Matrix<T>& mat_CartToFrac,
										  T cutoff) {
			if (base_fractional_points.size() != base_spline_ids.size() || !std::isfinite(cutoff) || cutoff <= 0)
				throw std::invalid_argument("Density images: invalid site counts or cutoff");
			BoundsArray<int32_t> frac_bounds = getBoundsFrac(mat_CartToFrac, cutoff);
			getBoundsCart(mat_FracToCart, frac_bounds);

			int32_t min_i = frac_bounds[0];
			int32_t min_j = frac_bounds[1];
			int32_t min_k = frac_bounds[2];
			int32_t max_i = frac_bounds[3];
			int32_t max_j = frac_bounds[4];
			int32_t max_k = frac_bounds[5];

			const size_t base_points_count = base_fractional_points.size();
			constexpr auto limit = std::numeric_limits<uint32_t>::max() - 1;
			size_t total_estimated_points = base_points_count;
			for (size_t k = 0; k < 3; ++k) {
				const auto images = static_cast<uint64_t>(int64_t(frac_bounds[k + 3]) - frac_bounds[k]);
				if (total_estimated_points > limit / images)
					throw std::length_error("Density images: too many periodic sites");
				total_estimated_points *= static_cast<size_t>(images);
			}

			this->reserve(total_estimated_points);
			x.clear(); y.clear(); z.clear();
			voron_ids.clear(); spline_ids.clear();

			for (int32_t i = min_i; i < max_i; ++i) {
				for (int32_t j = min_j; j < max_j; ++j) {
					for (int32_t k = min_k; k < max_k; ++k) {

						T shift_cart_x = mat_FracToCart.El(0, 0) * i + mat_FracToCart.El(0, 1) * j + mat_FracToCart.El(0, 2) * k;
						T shift_cart_y = mat_FracToCart.El(1, 0) * i + mat_FracToCart.El(1, 1) * j + mat_FracToCart.El(1, 2) * k;
						T shift_cart_z = mat_FracToCart.El(2, 0) * i + mat_FracToCart.El(2, 1) * j + mat_FracToCart.El(2, 2) * k;

						for (size_t pt_idx = 0; pt_idx < base_points_count; ++pt_idx) {
							const auto& f_point = base_fractional_points[pt_idx];

							T base_cart_x = mat_FracToCart.El(0, 0) * f_point[0] + mat_FracToCart.El(0, 1) * f_point[1] + mat_FracToCart.El(0, 2) * f_point[2];
							T base_cart_y = mat_FracToCart.El(1, 0) * f_point[0] + mat_FracToCart.El(1, 1) * f_point[1] + mat_FracToCart.El(1, 2) * f_point[2];
							T base_cart_z = mat_FracToCart.El(2, 0) * f_point[0] + mat_FracToCart.El(2, 1) * f_point[1] + mat_FracToCart.El(2, 2) * f_point[2];

							x.push_back(base_cart_x + shift_cart_x);
							y.push_back(base_cart_y + shift_cart_y);
							z.push_back(base_cart_z + shift_cart_z);

							spline_ids.push_back(static_cast<uint32_t>(base_spline_ids[pt_idx]));
							voron_ids.push_back(pt_idx);
						}
					}
				}
			}

			calculateSpatialIndexes(NEIGHBORHOOD_RADIUS / cutoff);
		}


		constexpr static BoundsArray<int32_t> getBoundsFrac(const geometry::Matrix<T> mat_CartToFrac, T cutoff) {
			BoundsArray<int32_t> indexes;
			for (int i = 0; i < 3; ++i) {
				auto comp_x = mat_CartToFrac.El(i, 0);
				auto comp_y = mat_CartToFrac.El(i, 1);
				auto comp_z = mat_CartToFrac.El(i, 2);

				const double delta = cutoff * std::hypot(comp_x, comp_y, comp_z);
				const double extent = std::ceil(1. + delta);
				if (!std::isfinite(extent) || extent > std::numeric_limits<int32_t>::max())
					throw std::length_error("Density images: periodic bounds exceed the index range");

				indexes[i] = static_cast<int32_t>(std::floor(-delta));
				indexes[i + 3] = static_cast<int32_t>(extent);
			}
			return indexes;
		}

		constexpr void getBoundsCart(const geometry::Matrix<T> mat_FracToCart, const BoundsArray<int32_t> indexes) {
			for (int i = 0; i < 3; ++i) {
				T cart_min = 0;
				T cart_max = 0;

				for (int j = 0; j < 3; ++j) {
					T elem = mat_FracToCart.El(i, j);

					T v1 = elem * indexes[j];
					T v2 = elem * indexes[j + 3];

					cart_min += std::min(v1, v2);
					cart_max += std::max(v1, v2);
				}

				cartesians[i] = cart_min;
				cartesians[i + 3] = cart_max;
			}
		}

		std::array<uint32_t, 3> cellCoordinates(const PointType& point) const {
			std::array<uint32_t, 3> coordinates{};
			for (size_t k = 0; k < 3; ++k) {
				if (!std::isfinite(point[k]))
					throw std::invalid_argument("Density grid: nonfinite point");
				const double index = std::floor(double(point[k]) * one_over_period) - grid_origin[k];
				coordinates[k] = static_cast<uint32_t>(std::clamp(index, 0., double(grid_dim[k] - 1)));
			}
			return coordinates;
		}

		uint32_t flatten(uint32_t x, uint32_t y, uint32_t z) const noexcept {
			return (z * grid_dim[1] + y) * grid_dim[0] + x;
		}

		template<class Visitor>
		void forEachNeighborCell(const PointType& point, Visitor&& visit) const {
			if (offset_sh.empty()) return;
			const auto home = cellCoordinates(point);
			for (const auto& shift : p_near) {
				const int64_t x = int64_t(home[0]) + shift[0];
				const int64_t y = int64_t(home[1]) + shift[1];
				const int64_t z = int64_t(home[2]) + shift[2];
				if (x < 0 || y < 0 || z < 0 || x >= grid_dim[0] || y >= grid_dim[1] || z >= grid_dim[2])
					continue;
				visit(flatten(static_cast<uint32_t>(x), static_cast<uint32_t>(y), static_cast<uint32_t>(z)));
			}
		}


	};

	class CriticalPoint {
	public:
		using PointType = typename RadialSpline::PointType;
		using value_type = typename PointType::value_type;
		static constexpr value_type MAX_STEP = 0.1;
		static constexpr value_type MAX_STEP_SQ = MAX_STEP * MAX_STEP;
		static constexpr value_type EPS = 1e-12;

		enum class TYPE {
			N = 0,
			B = 1,
			R = 2,
			C = 3
		};
		CriticalPoint() = default;
		CriticalPoint(TYPE type, const PointType& pos) : type_(type), pos_(pos) {
		}
		inline PointType FindNextPosition() const {
			switch (type_) {
				using enum TYPE;
			case N:
				return pos_;
			case B:
				return PartitionedRFO<1>();
			case R:
				return PartitionedRFO<2>();
			case C:
				return PartitionedRFO<3>();
			}
			return pos_;
		}
        // Read-only sum over a prepared spatial neighborhood, in native units.
        // The caller must supply complete image/support coverage. This function
        // neither wraps the query by PBC nor creates missing periodic images.
        // QTAIM diagnostics keep the robust reference radius. FindCP also
        // has a fast path for ordinary Cartesian displacements.
        template<bool fast_radius = false>
		static TripleDouble CalculateEDinPoint(PointType point, const PointsSoA<value_type>& psoa,
											   const std::vector<RadialSpline>& splines) {
			TripleDouble result;

            forEachDensityProfile(point, psoa, splines, [&](const auto& spline, const PointType& delta) {
                if constexpr (fast_radius)
                    result += spline.template evaluateWithRadius<true>(delta, FindCPRadius(delta, spline));
                else
                    result += spline.evaluate(delta);
            });

			return result;
		}



		constexpr void UpdatePos(const PointType& pos) noexcept {
			pos_ = pos;
		}
		constexpr void UpdateVal(const TripleDouble& value) noexcept {
			value_ = value;
		}
	public:
		PointType GradientPathInitVector(value_type step_length) const {
			auto eigen = value_.hess.EigenvaluesAndVectors();
			return eigen.vectors[0] * step_length;
		}
		template<value_type step_length>
		std::pair<std::vector<PointType>, std::vector<PointType>> CalculatePaths(
			const PointsSoA<value_type>& psoa,
			const std::vector<RadialSpline>& splines) const
		{
			auto shift_pos = GradientPathInitVector(step_length);
            return std::make_pair(SinglePath<step_length>(pos_ + shift_pos, psoa, splines),
                                  SinglePath<step_length>(pos_ - shift_pos, psoa, splines));
        }

    private:
        static value_type FindCPRadius(const PointType& delta, const RadialSpline& radial) {
            const auto squared = delta.rSq();
            // The fast branch keeps squares far from underflow and overflow.
            if (squared >= 1e-280 && squared <= 1e280) {
                const auto r = std::sqrt(squared);
                const auto margin = 8 * std::numeric_limits<value_type>::epsilon() * r;
                if (std::abs(r - radial.spline.r0()) > margin &&
                    std::abs(r - radial.spline.radius()) > margin)
                    return r;
            }
            return std::hypot(delta[0], delta[1], delta[2]);
        }

        template<class Visitor>
        static void forEachDensityProfile(PointType point, const PointsSoA<value_type>& psoa,
                const std::vector<RadialSpline>& splines, Visitor&& visit) {
            psoa.forEachNeighborCell(point, [&](uint32_t cell) {
                for (uint32_t idx = psoa.offset_sh[cell]; idx < psoa.offset_sh[cell + 1]; ++idx) {
                    const uint32_t atom = psoa.ids_sh[idx];
                    const PointType delta(point[0] - psoa.x[atom],
                        point[1] - psoa.y[atom], point[2] - psoa.z[atom]);
                    visit(splines[psoa.spline_ids[atom]], delta);
                }
            });
        }

        static PointType CalculateGradient(PointType point, const PointsSoA<value_type>& psoa,
                const std::vector<RadialSpline>& splines) {
            // Restrict the field used for path tracing to a 4 Å neighborhood.
            constexpr value_type path_cutoff = 4.0;
            PointType result{};
            forEachDensityProfile(point, psoa, splines, [&](const auto& spline, const PointType& delta) {
                const auto r = FindCPRadius(delta, spline);
                if (r <= path_cutoff)
                    result += spline.gradientWithRadius(delta, r);
            });
            return result;
        }

        template<value_type step_length>
        static std::vector<PointType> SinglePath(PointType point, const PointsSoA<value_type>& psoa,
                const std::vector<RadialSpline>& splines) {
            static_assert(step_length <= 5.0);
            constexpr size_t max_step = 5 / step_length - 1;
            std::vector<PointType> path;
            path.reserve(max_step + 1);
            path.push_back(point);

            auto gradient = CalculateGradient(point, psoa, splines);
            for (size_t i = 0; i < max_step; ++i) {
                const auto norm = gradient.r();
                if (norm == 0 || !std::isfinite(norm)) break;
                const auto next_point = point + gradient * (1 / norm) * step_length;
                const auto next_gradient = CalculateGradient(next_point, psoa, splines);
                if (PointType::Scalar(gradient, next_gradient) <= 0) break;
                point = next_point;
                gradient = next_gradient;
                path.push_back(point);
            }
            return path;
        }

    public:
		PointType NewtonRaphsonPredict() const {
			const auto& g = value_.grad;
			const auto& h = value_.hess;

            // Solve in the Hessian eigenbasis, avoiding scale-dependent determinant
            // tests and an explicitly formed inverse. Singular systems do not move.
            const auto eigen = h.EigenvaluesAndVectors();
            const auto scale = std::max({std::abs(eigen.values[0]), std::abs(eigen.values[1]), std::abs(eigen.values[2])});
            if (!std::isfinite(scale) || scale == 0) return pos_;
            PointType delta{};
            for (size_t i = 0; i < 3; ++i) {
                const auto lambda = eigen.values[i];
                if (std::abs(lambda) <= std::numeric_limits<value_type>::epsilon() * scale) return pos_;
                const auto projection = PointType::Scalar(eigen.vectors[i], g);
                delta -= eigen.vectors[i] * (projection / lambda);
            }
            value_type delta_x = delta[0], delta_y = delta[1], delta_z = delta[2];

			const value_type alpha_sq = delta_x * delta_x + delta_y * delta_y + delta_z * delta_z;
			if (alpha_sq > MAX_STEP_SQ) {
				const value_type step_over_alpha = std::sqrt(MAX_STEP_SQ / alpha_sq);
				delta_x *= step_over_alpha;
				delta_y *= step_over_alpha;
				delta_z *= step_over_alpha;
			}

			return pos_ + PointType(delta_x, delta_y, delta_z);
		}
		value_type solve_rfo_shift_trust(
			const std::vector<int>& indices,
			const std::array<value_type, 3>& lam,
			const std::array<value_type, 3>& f,
			bool maximize,
			value_type R) const
		{
			if (indices.empty()) return value_type(0);

			value_type lambda_bound = maximize?lam[indices[0]]:lam[indices[0]];
			for (int idx:indices) {
				if (maximize) lambda_bound = std::max(lambda_bound, lam[idx]);
				else          lambda_bound = std::min(lambda_bound, lam[idx]);
			}
			constexpr value_type tiny = 1e-12;
			value_type lo, hi;
			value_type f_max_abs = 0;
			for (int idx:indices) f_max_abs = std::max(f_max_abs, std::abs(f[idx]));

			if (maximize) {
				lo = lambda_bound + tiny;
				hi = lambda_bound + std::max(f_max_abs / R, value_type(1.0));
			} else {
				hi = lambda_bound - tiny;
				lo = lambda_bound - std::max(f_max_abs / R, value_type(1.0));
			}

			// Лямбда и f теперь правильно соотносятся через оригинальный idx
			auto Phi = [&](value_type eta) {
				value_type sum = -R * R;
				for (int idx:indices) {
					value_type diff = lam[idx] - eta;
					sum += (f[idx] * f[idx]) / (diff * diff);
				}
				return sum;
				};

			const int max_iter = 40;
			for (int iter = 0; iter < max_iter; ++iter) {
				value_type mid = (lo + hi) * 0.5;
				value_type phi_mid = Phi(mid);
				if (std::abs(phi_mid) < 1e-10 * R * R) return mid;
				if (maximize) {
					if (phi_mid > 0) lo = mid; else hi = mid;
				} else {
					if (phi_mid > 0) hi = mid; else lo = mid;
				}
				if (hi - lo < 1e-14) return mid;
			}
			return (lo + hi) * 0.5;
		}

		template<int Target>
		PointType PartitionedRFO() const {
			static_assert(Target >= 0 && Target <= 3,
						  "Target must be 0 (min), 1 (saddle1), 2 (saddle2), or 3 (max)");

			const auto& g = value_.grad;
			auto A = value_.hess;
			auto eig = A.EigenvaluesAndVectors();
			auto& lam = eig.values;
			auto& vecs = eig.vectors;

			// Проекции градиента на моды
			std::array<value_type, 3> f;
			for (int i = 0; i < 3; ++i) {
				f[i] = vecs[i][0] * g[0] + vecs[i][1] * g[1] + vecs[i][2] * g[2];
			}

			// Разделение на подпространства
			// Для седла 1 порядка (Target=1): первые 1 моды (минимальные) максимизируем, остальные минимизируем
			// TYPE counts positive eigenvalues: maximize the remaining modes.
            int max_modes = 3 - Target;
			std::vector<int> max_indices, min_indices;

			// Mode following (ведение моды)
			if (max_modes > 0) {
				if (!mode_following_init_) {
					for (int i = 0; i < max_modes; ++i) {
						max_indices.push_back(Target + i);
						prev_max_vecs_[i] = vecs[Target + i];
					}
					mode_following_init_ = true;
				} else {
					std::vector<bool> used_new(3, false);
					for (int j_old = 0; j_old < max_modes; ++j_old) {
						value_type best_overlap = -1.0;
						int best_i = -1;
						value_type best_sign = 1.0;

						for (int i_new = 0; i_new < 3; ++i_new) {
							if (used_new[i_new]) continue;
							value_type dot = vecs[i_new][0] * prev_max_vecs_[j_old][0]
								+ vecs[i_new][1] * prev_max_vecs_[j_old][1]
								+ vecs[i_new][2] * prev_max_vecs_[j_old][2];
							value_type ov = std::abs(dot);
							if (ov > best_overlap) {
								best_overlap = ov;
								best_i = i_new;
								best_sign = (dot < 0.0)?-1.0:1.0;
							}
						}
						max_indices.push_back(best_i);
						used_new[best_i] = true;

						// Стабилизируем знак вектора в истории, чтобы избежать осцилляций флипа
						prev_max_vecs_[j_old] = PointType(vecs[best_i][0] * best_sign,
														  vecs[best_i][1] * best_sign,
														  vecs[best_i][2] * best_sign);
					}
				}
			}

			for (int i = 0; i < 3; ++i) {
				if (std::find(max_indices.begin(), max_indices.end(), i) == max_indices.end())
					min_indices.push_back(i);
			}

			// Каноническое решение RFO уравнений (вместо QA-сдвига)
			// Функция ищет корень уравнения: Подпространство_RFO(eta) = 0
			auto solve_p_rfo = [&](const std::vector<int>& indices, bool is_max) -> value_type {
				if (indices.empty()) return 0.0;

                value_type low_mode = 0, high_mode = 0, force_norm = 0;
                for (int idx : indices) {
                    low_mode = std::min(low_mode, lam[idx]);
                    high_mode = std::max(high_mode, lam[idx]);
                    force_norm = std::hypot(force_norm, f[idx]);
                }
                // The augmented RFO matrix has diagonal (lambda_i, 0).
                // Its outer roots lie outside that spectrum, within ||f||_2
                // (Weyl's bound). The secular equation is strictly decreasing.
                const auto inf = std::numeric_limits<value_type>::infinity();
                if (force_norm == 0) return is_max ? high_mode : low_mode;
                value_type lo = is_max ? std::nextafter(high_mode, inf) : low_mode - force_norm;
                value_type hi = is_max ? high_mode + force_norm : std::nextafter(low_mode, -inf);
                if (hi < lo) return is_max ? lo : hi;
                for (int iteration = 0; iteration < 128; ++iteration) {
                    const auto mid = lo + (hi-lo)/2;
                    if (mid == lo || mid == hi) return mid;
                    value_type equation = -mid;
                    for (int idx : indices) equation += (f[idx] / (mid-lam[idx])) * f[idx];
                    if (equation > 0) lo = mid; else hi = mid;
                }
                return lo + (hi-lo)/2;
				};

			value_type eta_max = solve_p_rfo(max_indices, true);
			value_type eta_min = solve_p_rfo(min_indices, false);

			PointType dx(0, 0, 0);
			for (int i = 0; i < 3; ++i) {
				bool is_max = (std::find(max_indices.begin(), max_indices.end(), i) != max_indices.end());
				value_type eta = is_max?eta_max:eta_min;

				if (f[i] == 0) continue;
                const value_type denom = eta - lam[i];

				value_type c = f[i] / denom;
				dx[0] += c * vecs[i][0];
				dx[1] += c * vecs[i][1];
				dx[2] += c * vecs[i][2];
			}

			const value_type len_sq = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];
			if (len_sq > MAX_STEP_SQ) {
				const value_type scale = std::sqrt(MAX_STEP_SQ / len_sq);
				dx[0] *= scale; dx[1] *= scale; dx[2] *= scale;
			}

			return pos_ + dx;
		}

	public:
		TYPE type_ = TYPE::N;
		PointType pos_{};
		TripleDouble value_{};
	private:
		mutable std::array<PointType, 3> prev_max_vecs_;
		mutable bool mode_following_init_ = false;
	};

	class BaderOperator {
	public:
		using PointType = typename geometry::Point<TripleDouble::value_type>;
		using value_type = CubicSpline<>::value_type;
		static constexpr value_type EPS = 1E-6;

		static value_type GetOptimalRadius(value_type radius,
										   value_type vertical_eps,
										   const std::vector<RadialSpline>& splines,
										   const std::vector<basic_types::AtomTypeBase>& unfiltered_types) {
			value_type max_x = 0;

			std::vector<bool> visited(splines.size(), false);

			for (const auto& active_index : unfiltered_types) {
				const size_t idx = static_cast<size_t>(active_index);

				if (idx >= splines.size() || splines[idx].spline.radius() == 0)
                    throw std::invalid_argument("No electron density data for atom type");

                if (visited[idx]) {
					continue;
				}
				visited[idx] = true;

				value_type phi, dphi, ddphi;
				auto& active_spline = splines[idx].spline;

				active_spline.eval(radius, phi, dphi, ddphi);
				value_type x = active_spline.find_value(radius, phi * vertical_eps);

				max_x = std::max(x, max_x);
			}

			return max_x;
		}

		static std::vector<CriticalPoint> GenerateInitialCriticalPoints(const voronoi::VoronoiFused& vf, const geometry::Matrix<value_type>& fracToCart) {

			std::vector<CriticalPoint> result;
			result.reserve(vf.vertices.size() + vf.edges.size() + vf.polygons.size());

			const auto cartToFrac = fracToCart.Invert();
			auto add_candidate = [&](const PointType& cartesian, CriticalPoint::TYPE t) {
				const auto fractional = cartToFrac * cartesian;
				value_type x = fractional[0] - std::floor(fractional[0]);
				value_type y = fractional[1] - std::floor(fractional[1]);
				value_type z = fractional[2] - std::floor(fractional[2]);

				if (x >= 1.0 - EPS) x = 0.0;
				if (y >= 1.0 - EPS) y = 0.0;
				if (z >= 1.0 - EPS) z = 0.0;
				result.emplace_back(t, fracToCart * CriticalPoint::PointType(x, y, z));
				};

			// 1. Type B (Bond)
			for (const auto& poly : vf.polygons) {
				if (poly.external_boundary) continue;

				PointType center = (vf.polyhedra[poly.owner_atom].center +
									vf.polyhedra[poly.other_atom].center +
									fracToCart * poly.other_shift.get_shift()) * 0.5;
				add_candidate(center, CriticalPoint::TYPE::B);
			}
			// 2. Type R (Ring)
			for (const auto& edge : vf.edges) {
				const auto& v1 = vf.vertices[edge.v0];
				const auto& v2 = vf.vertices[edge.v1];
				PointType mid((v1[0] + v2[0]) * 0.5,
							  (v1[1] + v2[1]) * 0.5,
							  (v1[2] + v2[2]) * 0.5);
				add_candidate(mid, CriticalPoint::TYPE::R);
			}

			// 3. Type C (Cage)
			for (const PointType& p : vf.vertices) {
				add_candidate(p, CriticalPoint::TYPE::C);
			}
			return result;
		}

		static bool OptimizePoint(CriticalPoint& cp, const PointsSoA<value_type>& psoa,
                                  const std::vector<RadialSpline>& ElectronDensitySplines, value_type end_sq) {

			constexpr value_type SHRINK_FACTOR = 0.7071067811865475;
			constexpr value_type GROW_FACTOR = 1.15;


			value_type current_trust_radius = CriticalPoint::MAX_STEP;
			PointType prev_dx(0, 0, 0);
			bool has_prev = false;

			const int max_iterations = 64;
			int iter = 0;

			while (iter++ < max_iterations) {
				PointType next_point = cp.FindNextPosition();

				auto dx = next_point - cp.pos_;
				value_type drs = dx.rSq();

				if (drs < end_sq) {
					break;
				}
				if (has_prev) {
					value_type dot_dx = dx[0] * prev_dx[0] + dx[1] * prev_dx[1] + dx[2] * prev_dx[2];

					if (dot_dx < 0.0) {
						current_trust_radius = std::max(CriticalPoint::MAX_STEP * value_type(1e-5), current_trust_radius * SHRINK_FACTOR);
						next_point = cp.pos_ + dx * SHRINK_FACTOR;
						dx = next_point - cp.pos_;
					} else {
						current_trust_radius = std::min(CriticalPoint::MAX_STEP, current_trust_radius * GROW_FACTOR);
					}
				}

				prev_dx = dx;
				has_prev = true;

				cp.UpdatePos(next_point);
				cp.UpdateVal(CriticalPoint::CalculateEDinPoint<true>(next_point, psoa, ElectronDensitySplines));
			}
			constexpr int max_newton_iterations = 16;
			constexpr value_type gradient_tolerance_sq = 1e-12;
            for (int n = 0; n < max_newton_iterations && cp.value_.getGradSq() > gradient_tolerance_sq; ++n) {
				PointType next_point = cp.NewtonRaphsonPredict();
				if (next_point.a == cp.pos_.a) break;
				cp.UpdatePos(next_point);
				cp.UpdateVal(CriticalPoint::CalculateEDinPoint<true>(next_point, psoa, ElectronDensitySplines));
			}
			if (!std::isfinite(cp.value_.val) || !(cp.value_.getGradSq() <= gradient_tolerance_sq))
				return false;
			const auto eigen = cp.value_.hess.EigenvaluesAndVectors();
			const auto scale = std::max({std::abs(eigen.values[0]),
				std::abs(eigen.values[1]), std::abs(eigen.values[2])});
			const auto threshold = std::numeric_limits<value_type>::epsilon() * scale;
			int positive = 0;
			for (const auto lambda : eigen.values) {
				if (!std::isfinite(lambda) || std::abs(lambda) <= threshold)
					return false;
				positive += lambda > 0;
			}
			cp.type_ = static_cast<CriticalPoint::TYPE>(positive);
			return true;
		}
        static bool OptimizePoint(CriticalPoint& cp, const PointsSoA<value_type>& psoa, value_type end_sq) {
            return OptimizePoint(cp, psoa, ElectronDensity::instance().splines(), end_sq);
        }

        // Each candidate owns its RFO state; the spatial grid and splines are read-only.
        // Compact only after every task has completed, preserving the original seed order.
        static void OptimizeCriticalPoints(std::vector<CriticalPoint>& points,
                const PointsSoA<value_type>& psoa, const std::vector<RadialSpline>& splines,
                value_type end_sq, voronoi::WorkerPool* pool=nullptr) {
            std::vector<uint8_t> converged(points.size(), 0);
            RunFindCPTasks(pool, points.size(), [&](size_t i) {
                auto& cp = points[i];
                cp.UpdateVal(CriticalPoint::CalculateEDinPoint<true>(cp.pos_, psoa, splines));
                converged[i] = OptimizePoint(cp, psoa, splines, end_sq);
            }, "findcp.optimize");
            size_t write = 0;
            for (size_t i=0; i<points.size(); ++i) {
                if (!converged[i]) continue;
                if (write != i) points[write] = std::move(points[i]);
                ++write;
            }
            points.erase(points.begin()+write, points.end());
        }

        // Distinct BCPs can be traced independently. Fixed slots preserve the
        // legacy BCP order and positive/negative path order, without shared push_back.
        template<value_type step>
        static std::vector<std::vector<PointType>> CalculateBondPaths(
                const std::vector<CriticalPoint>& points, const PointsSoA<value_type>& psoa,
                const std::vector<RadialSpline>& splines, voronoi::WorkerPool* pool=nullptr) {
            std::vector<size_t> indices;
            for (size_t i=0; i<points.size(); ++i)
                if (points[i].type_ == CriticalPoint::TYPE::B) indices.push_back(i);
            std::vector<std::vector<PointType>> paths;
            if (indices.size() > paths.max_size()/2)
                throw std::length_error("FindCP: too many bond paths");
            paths.resize(2*indices.size());
            RunFindCPTasks(pool, indices.size(), [&](size_t i) {
                auto [positive, negative] = points[indices[i]].CalculatePaths<step>(psoa, splines);
                paths[2*i] = std::move(positive);
                paths[2*i+1] = std::move(negative);
            }, "findcp.paths");
            return paths;
        }

		static std::string criticalPointsToPDB_fast(const std::vector<CriticalPoint>& cps) {
			static constexpr std::array<const char*, 4> typeToElem = {
				"C", // N
				"N", // B
				"O", // R
				"F"  // C
			};
			static constexpr size_t LINE_LENGTH = 80;

			static constexpr std::string_view HEADER = "REMARK Generated by critical point converter\n";
			static constexpr std::string_view FOOTER = "END\n";

			std::string result;
			result.reserve(HEADER.size() + cps.size() * LINE_LENGTH + FOOTER.size());

			result += HEADER;

			for (size_t i = 0; i < cps.size(); ++i) {
				const auto& cp = cps[i];
				const int serial = static_cast<int>(i + 1);

				const char* elem = typeToElem[static_cast<int>(cp.type_)];

				const double x = cp.pos_[0];
				const double y = cp.pos_[1];
				const double z = cp.pos_[2];

				std::format_to(
					std::back_inserter(result),
					"ATOM  {:>5}  {:<4} CP  {:>4}    {:>8.3f}{:>8.3f}{:>8.3f}  1.00  0.00{:>12}\n",
					serial, elem, serial,
					x, y, z,
					elem
				);
			}

			result += FOOTER;
			return result;
		}
		static void writeCriticalPointsToFile(const std::vector<CriticalPoint>& cps, const char* filename) {
			const std::string data = criticalPointsToPDB_fast(cps);

			std::ofstream file(filename, std::ios::binary);
			if (!file) throw std::runtime_error(std::string("FindCP: cannot open ") + filename);
			file.write(data.data(), data.size());
			file.close();
			if (!file) throw std::runtime_error(std::string("FindCP: cannot write ") + filename);
		}
		static void deleteAllDublicates(std::vector<CriticalPoint>& cps, value_type eps) {
			value_type eps_sq = eps * eps;
			std::sort(cps.begin(), cps.end(),
					  [](const CriticalPoint& a, const CriticalPoint& b) {
						  return a.pos_[0] < b.pos_[0];
					  });
			size_t cps_s = cps.size();
			std::vector<bool> is_active(cps_s, true);
			size_t j = 0;
			auto Upgrade_j = [&](size_t i) {
				j = std::max(i, j);
				auto x = cps[i].pos_[0];
				for (; j < cps_s - 1; j++)
				{
					if (std::abs(x - cps[j + 1].pos_[0]) > eps) {
						break;
					}
				}
				};
			for (size_t i = 0; i < cps_s; i++)
			{
				if (is_active[i] == false) continue;
				Upgrade_j(i);
				for (size_t k = i + 1; k <= j; k++)
				{
					if (is_active[k] == false) continue;
					if (PointType::distanceSq(cps[i].pos_, cps[k].pos_) < eps_sq)
						is_active[k] = false;
				}
			}
			size_t write_idx = 0;
			for (size_t read_idx = 0; read_idx < cps_s; ++read_idx) {
				if (is_active[read_idx]) {
					if (write_idx != read_idx) {
						cps[write_idx] = std::move(cps[read_idx]);
					}
					write_idx++;
				}
			}
			cps.resize(write_idx);
		}
    private:
        template<class Fn>
        static void RunFindCPTasks(voronoi::WorkerPool* pool, size_t n, const Fn& fn,
                                   std::string_view phase) {
            struct Scratch {};
            if (pool) {
                pool->parallel_for<Scratch>(n, [] { return Scratch{}; },
                    [&](size_t i, Scratch&) { fn(i); }, phase);
            } else {
                for (size_t i=0; i<n; ++i) fn(i);
            }
        }
	};
}
