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
#include <cassert>
#include <cstdlib>
#include <cmath>
#include <concepts>
#include <cstdint>
#include <functional>
#include <limits>
#include <optional>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

namespace cpplib::geometry {
	template <class T> inline T GradtoRad(T a) {
		return a * static_cast<T>(0.0174532925199432957692);
	}
	template <class T> inline T RadtoGrad(T a) {
		return a * static_cast<T>(57.295779513082320877);
	}

	constexpr double crystallography_eq_position_eps_realspace = 0.01; // Angstrom
	constexpr double crystallography_eq_position_eps_fractalspace = crystallography_eq_position_eps_realspace / 100;

	template<class T>
	struct Point {
	public:
		static constexpr T eq_pos = static_cast<T>(crystallography_eq_position_eps_fractalspace);

		using value_type = T;
		using array_type = ::std::array<value_type, 3>;

		struct Hash {
			std::size_t operator()(const Point<T>& point) const {
				if constexpr (std::is_floating_point_v<T>) {
					std::size_t hx = std::hash<T>{}(point[0]);
					std::size_t hy = std::hash<T>{}(point[1]);
					std::size_t hz = std::hash<T>{}(point[2]);

					return hx ^ (hy << 1) ^ (hz << 2) ^ (hx >> 31);
				} else {
					return
						(point[0] * std::size_t(73856093)) ^
						(point[1] * std::size_t(19349663)) ^
						(point[2] * std::size_t(83492791));
				}
			}
		};


	public:
		array_type a = {0,0,0};

	public:
		// Constructors
		constexpr Point() noexcept = default;
		constexpr Point(value_type x, value_type y, value_type z) noexcept : a{x, y, z} {
		};
		explicit constexpr Point(const array_type& other) noexcept : a(other) {
		};
		explicit constexpr Point(array_type&& other) noexcept : a(::std::move(other)) {
		};

		template <typename T2>
			requires ((::std::integral<T2> || ::std::floating_point<T2>) && ::std::is_convertible<T2, T>::value)
		explicit constexpr Point(const Point<T2>& other) noexcept {
			a[0] = static_cast<T>(other[0]);
			a[1] = static_cast<T>(other[1]);
			a[2] = static_cast<T>(other[2]);
		}
		/// @brief Calculate distance to [0,0,0]. Don't use as (point[a]-point[b]).r().
		/// @return Distance
		constexpr value_type r() const noexcept {
			return sqrt(fma(a[0], a[0], fma(a[1], a[1], a[2] * a[2])));
		}
		/// @brief Calculate square of distance to [0,0,0]. Use for comparisons
		/// @return Distance^2
		constexpr value_type rSq() const noexcept {
			return fma(a[0], a[0], fma(a[1], a[1], a[2] * a[2]));
		}

		constexpr Point& MoveToCell() noexcept {
			a[0] -= ::std::floor(a[0]);
			a[1] -= ::std::floor(a[1]);
			a[2] -= ::std::floor(a[2]);
			return *this;
		}

		// Static constexpr functions
		[[nodiscard]] static constexpr value_type Scalar(const Point& left, const Point& right) noexcept {
			return (left.a[0] * right.a[0] + left.a[1] * right.a[1] + left.a[2] * right.a[2]);
		}
		[[nodiscard]] static constexpr Point Vector(const Point& left, const Point& right) noexcept {
			return Point(left.a[1] * right.a[2] - left.a[2] * right.a[1], left.a[2] * right.a[0] - left.a[0] * right.a[2], left.a[0] * right.a[1] - left.a[1] * right.a[0]);
		}
		static constexpr value_type distance(const Point& a, const Point& b) noexcept {
			value_type d0 = a.a[0] - b.a[0];
			value_type d1 = a.a[1] - b.a[1];
			value_type d2 = a.a[2] - b.a[2];
			return sqrt(fma(d0, d0, fma(d1, d1, d2 * d2)));
		}
		static constexpr value_type distanceSq(const Point& a, const Point& b) noexcept {
			value_type d0 = a.a[0] - b.a[0];
			value_type d1 = a.a[1] - b.a[1];
			value_type d2 = a.a[2] - b.a[2];
			return fma(d0, d0, fma(d1, d1, d2 * d2));
		}
		static constexpr value_type distanceInCubicCell(const Point& a, const Point& b) noexcept {
			value_type d0 = fmod(a.a[0] - b.a[0] + T(0.5), T(1.0)) - T(0.5);
			value_type d1 = fmod(a.a[1] - b.a[1] + T(0.5), T(1.0)) - T(0.5);
			value_type d2 = fmod(a.a[2] - b.a[2] + T(0.5), T(1.0)) - T(0.5);
			return sqrt(fma(d0, d0, fma(d1, d1, d2 * d2)));
		}

		static constexpr value_type isSameInCubicCell(const Point& a, const Point& b, T epsilon) noexcept {
			return abs(fmod(a.a[0] - b.a[0] + T(0.5), T(1.0)) - T(0.5)) <= epsilon &&
				abs(fmod(a.a[1] - b.a[1] + T(0.5), T(1.0)) - T(0.5)) <= epsilon &&
				abs(fmod(a.a[2] - b.a[2] + T(0.5), T(1.0)) - T(0.5)) <= epsilon;
		}
		static constexpr bool isSame(const Point& a, const Point& b, T epsilon) noexcept {
			return abs(a.a[0] - b.a[0]) <= epsilon &&
				abs(a.a[1] - b.a[1]) <= epsilon &&
				abs(a.a[2] - b.a[2]) <= epsilon;
		}

		static constexpr value_type angleRad(const Point& a, const Point& b, const Point& c) noexcept {
			auto ab = distance(a, b);
			auto ac = distance(a, c);
			auto bc = distance(b, c);
			return ::std::acos(fma(ab, ab, fma(bc, bc, -ac * ac)) / (ab * bc * 2));
		}
		static constexpr value_type angleGrad(const Point& a, const Point& b, const Point& c) noexcept {
			return RadtoGrad(angleRad(a, b, c));
		}

		static constexpr value_type torsionRad(const Point& a, const Point& b, const Point& c, const Point& d) noexcept {
			auto b1 = c - b;
			auto b0 = a - b;
			b1 = b1 / (b1.r());
			auto b2 = d - c;
			auto v = b0 - b1 * (b0.a[0] * b1.a[0] + b0.a[1] * b1.a[1] + b0.a[2] * b1.a[2]);
			auto w = b2 - b1 * (b2.a[0] * b1.a[0] + b2.a[1] * b1.a[1] + b2.a[2] * b1.a[2]);
			auto x = v.a[0] * w.a[0] + v.a[1] * w.a[1] + v.a[2] * w.a[2];
			auto y = (b1.a[1] * v.a[2] - b1.a[2] * v.a[1]) * w.a[0] +
				(b1.a[2] * v.a[0] - b1.a[0] * v.a[2]) * w.a[1]
				+ (b1.a[0] * v.a[1] - b1.a[1] * v.a[0]) * w.a[2];
			return ::std::atan2(y, x);
		}
		static constexpr value_type torsionGrad(const Point& a, const Point& b, const Point& c, const Point& d) noexcept {
			return RadtoGrad(torsionRad(a, b, c, d));
		}
		constexpr Point round() const {
			return Point(std::round(a[0]), std::round(a[1]), std::round(a[2]));
		}
		constexpr Point floor() const {
			return Point(std::floor(a[0]), std::floor(a[1]), std::floor(a[2]));
		}
		static constexpr Point quantize(const Point& p, T epsilon) noexcept {
			if (epsilon == 0) return {};
			return {
				std::round(p[0] / epsilon) * epsilon,
				std::round(p[1] / epsilon) * epsilon,
				std::round(p[2] / epsilon) * epsilon
			};
		}

		constexpr value_type operator[](const uint8_t i) const noexcept {
			return a[i];
		}
		constexpr value_type& operator[](const uint8_t i) noexcept {
			return a[i];
		}

		// Operators
		constexpr Point operator-() const noexcept {
			return Point(-a[0], -a[1], -a[2]);
		}
		template<class OT> friend constexpr auto operator+(const Point& left, const Point<OT>& right) {
			using RT = typename std::conditional_t<std::is_same_v<T, OT>, T, decltype(left[0] + right[0])>;
			return Point<RT>(left.a[0] + right.a[0],
							 left.a[1] + right.a[1],
							 left.a[2] + right.a[2]);
		}

		template<class OT> friend constexpr auto operator+(const Point<T>& left, const OT b) noexcept {
			using RT = typename std::conditional_t<std::is_same_v<T, OT>, T, decltype(left.a[0] + b)>;
			return Point<RT>(left.a[0] + b, left.a[1] + b, left.a[2] + b);
		}
		template<class OT> friend constexpr auto operator-(const Point<T>& left, const Point<OT>& right) noexcept {
			using RT = typename std::conditional_t<std::is_same_v<T, OT>, T, decltype(left.a[0] - right.a[0])>;
			return Point<RT>(left.a[0] - right.a[0], left.a[1] - right.a[1], left.a[2] - right.a[2]);
		}
		template<class OT> friend constexpr auto operator-(const Point<T>& left, const OT b) noexcept {
			using RT = typename std::conditional_t<std::is_same_v<T, OT>, T, decltype(left.a[0] - b)>;
			return Point<RT>(left.a[0] - b, left.a[1] - b, left.a[2] - b);
		}

		friend constexpr Point operator*(const Point& left, const Point& right) noexcept {
			return Point(left.a[0] * right.a[0], left.a[1] * right.a[1], left.a[2] * right.a[2]);
		}
		friend constexpr Point operator*(const Point& left, const value_type b) noexcept {
			return Point(left.a[0] * b, left.a[1] * b, left.a[2] * b);
		}
		friend constexpr Point operator/(const Point& left, const Point& right) noexcept {
			return Point(left.a[0] / right.a[0],
						 left.a[1] / right.a[1],
						 left.a[2] / right.a[2]);
		}

		friend constexpr Point operator/(const Point& left, const value_type b) noexcept {
			return Point(left.a[0] / b, left.a[1] / b, left.a[2] / b);
		}

		template <class OT> inline Point& operator+=(const Point<OT>& right) noexcept {
			a[0] += static_cast<T>(right.a[0]);
			a[1] += static_cast<T>(right.a[1]);
			a[2] += static_cast<T>(right.a[2]);
			return *this;
		}
		inline Point& operator+=(const value_type right) noexcept {
			a[0] += right;
			a[1] += right;
			a[2] += right;
			return *this;
		}
		template <class OT> inline Point<OT>& operator-=(const Point<OT>& right) noexcept {
			a[0] -= static_cast<T>(right.a[0]);
			a[1] -= static_cast<T>(right.a[1]);
			a[2] -= static_cast<T>(right.a[2]);
			return *this;
		}
		inline Point& operator-=(const value_type right) noexcept {
			a[0] -= right;
			a[1] -= right;
			a[2] -= right;
			return *this;
		}
		inline Point& operator*=(const value_type right) noexcept {
			a[0] *= right;
			a[1] *= right;
			a[2] *= right;
			return *this;
		}
		inline Point& operator/=(const value_type right) noexcept {
			a[0] /= right;
			a[1] /= right;
			a[2] /= right;
			return *this;
		}
		constexpr bool operator==(const Point& other) const noexcept {
			if (std::is_floating_point_v<T>)
				return abs(a[0] - other.a[0]) < T(0.00001) && abs(a[1] - other.a[1]) < T(0.00001) && abs(a[2] - other.a[2]) < T(0.00001);
			else
				return a[0] == other.a[0] && a[1] == other.a[1] && a[2] == other.a[2];
		}

		constexpr auto operator<=>(const Point& other) const noexcept = default;
	};

	template<class T>
	class Matrix {
	public:
		using value_type = T;
		using array_type = ::std::array<value_type, 9>;
		using const_array_type = const array_type;
		struct EigenType {
			using eigenvector = Point<T>;
			using eigenvalue = T;

			std::array<eigenvector, 3> vectors;
			std::array<eigenvalue, 3> values;
		};
	private:
		array_type data{{ 0,0,0,0,0,0,0,0,0 }};
		template<class T2> friend class Matrix; // for constructors
	public:
		constexpr Matrix() noexcept = default;

		template<class T2> explicit constexpr Matrix(const Matrix<T2>& r) noexcept
			: data{
			static_cast<T>(r.data[0]),	static_cast<T>(r.data[1]),	static_cast<T>(r.data[2]),
			static_cast<T>(r.data[3]),	static_cast<T>(r.data[4]),	static_cast<T>(r.data[5]),
			static_cast<T>(r.data[6]),	static_cast<T>(r.data[7]),	static_cast<T>(r.data[8])}
		{
		}
		template<class T2> explicit constexpr Matrix(Matrix<T2>&& r) noexcept
			: data{
			static_cast<T>(std::move(r.data[0])),
			static_cast<T>(std::move(r.data[1])),
			static_cast<T>(std::move(r.data[2])),
			static_cast<T>(std::move(r.data[3])),
			static_cast<T>(std::move(r.data[4])),
			static_cast<T>(std::move(r.data[5])),
			static_cast<T>(std::move(r.data[6])),
			static_cast<T>(std::move(r.data[7])),
			static_cast<T>(std::move(r.data[8]))
			} {
		}
		explicit constexpr Matrix(const T v) noexcept : data{{ v,0,0,0,v,0,0,0,v }} {
		}
		explicit constexpr Matrix(const T** input_massive) noexcept
			: data{
			static_cast<T>(input_massive[0][0]),
			static_cast<T>(input_massive[0][1]),
			static_cast<T>(input_massive[0][2]),
			static_cast<T>(input_massive[1][0]),
			static_cast<T>(input_massive[1][1]),
			static_cast<T>(input_massive[1][2]),
			static_cast<T>(input_massive[2][0]),
			static_cast<T>(input_massive[2][1]),
			static_cast<T>(input_massive[2][2])
			} {
		}
		explicit constexpr Matrix(const T* input_massive) noexcept
			: data{
			static_cast<T>(input_massive[0]),
			static_cast<T>(input_massive[1]),
			static_cast<T>(input_massive[2]),
			static_cast<T>(input_massive[3]),
			static_cast<T>(input_massive[4]),
			static_cast<T>(input_massive[5]),
			static_cast<T>(input_massive[6]),
			static_cast<T>(input_massive[7]),
			static_cast<T>(input_massive[8])
			} {
		}
		explicit constexpr Matrix(const_array_type& in) noexcept : data(in) {
		}
		explicit constexpr Matrix(array_type&& in) noexcept : data(std::move(in)) {
		}
		[[nodiscard]] constexpr T& El(const size_t a, const size_t b) noexcept {
			return data[3 * a + b];
		}
		[[nodiscard]] constexpr T El(const size_t a, const size_t b) const noexcept {
			return data[3 * a + b];
		}
		template<class T2>
		[[nodiscard]] constexpr Matrix<decltype(T()* T2())> operator*(const Matrix<T2>& right) const noexcept {
			using RT = decltype(T()* T2());

			const T& m00 = data[0]; const T& m01 = data[1]; const T& m02 = data[2];
			const T& m10 = data[3]; const T& m11 = data[4]; const T& m12 = data[5];
			const T& m20 = data[6]; const T& m21 = data[7]; const T& m22 = data[8];

			const T2& r00 = right.data[0]; const T2& r01 = right.data[1]; const T2& r02 = right.data[2];
			const T2& r10 = right.data[3]; const T2& r11 = right.data[4]; const T2& r12 = right.data[5];
			const T2& r20 = right.data[6]; const T2& r21 = right.data[7]; const T2& r22 = right.data[8];

			if constexpr (std::is_floating_point_v<RT>) {
				RT c00 = std::fma(m00, r00, std::fma(m01, r10, m02 * r20));
				RT c01 = std::fma(m00, r01, std::fma(m01, r11, m02 * r21));
				RT c02 = std::fma(m00, r02, std::fma(m01, r12, m02 * r22));

				RT c10 = std::fma(m10, r00, std::fma(m11, r10, m12 * r20));
				RT c11 = std::fma(m10, r01, std::fma(m11, r11, m12 * r21));
				RT c12 = std::fma(m10, r02, std::fma(m11, r12, m12 * r22));

				RT c20 = std::fma(m20, r00, std::fma(m21, r10, m22 * r20));
				RT c21 = std::fma(m20, r01, std::fma(m21, r11, m22 * r21));
				RT c22 = std::fma(m20, r02, std::fma(m21, r12, m22 * r22));

				return Matrix<RT>(std::array<RT, 9>{c00, c01, c02, c10, c11, c12, c20, c21, c22});

			} else {
				return Matrix<RT>(std::array<RT, 9>{
					m00* r00 + m01 * r10 + m02 * r20,
						m00* r01 + m01 * r11 + m02 * r21,
						m00* r02 + m01 * r12 + m02 * r22,

						m10* r00 + m11 * r10 + m12 * r20,
						m10* r01 + m11 * r11 + m12 * r21,
						m10* r02 + m11 * r12 + m12 * r22,

						m20* r00 + m21 * r10 + m22 * r20,
						m20* r01 + m21 * r11 + m22 * r21,
						m20* r02 + m21 * r12 + m22 * r22
				});
			}
		}
	private:
		template<class T2>
		static constexpr auto dot3(T a, T b, T c, T2 x, T2 y, T2 z) noexcept {
			using Result = decltype(a * x);
			if constexpr (std::is_floating_point_v<Result>) {
				return std::fma(Result(a), Result(x),
					std::fma(Result(b), Result(y), Result(c) * Result(z)));
			} else {
				return a * x + b * y + c * z;
			}
		}

	public:
		template<class T2>
		[[nodiscard]] constexpr std::array<decltype(T()* T2()), 3> operator*(const std::array<T2, 3>& right) const {
			return {
				dot3(data[0], data[1], data[2], right[0], right[1], right[2]),
				dot3(data[3], data[4], data[5], right[0], right[1], right[2]),
				dot3(data[6], data[7], data[8], right[0], right[1], right[2])
			};
		}
		template<class T2>
		[[nodiscard]] constexpr Matrix<decltype(T() / T2())> operator/(const T2 right) const noexcept {
			using RT = decltype(T() / T2());
			return Matrix<RT>(std::array<RT, 9>{
				data[0] / right,
					data[1] / right,
					data[2] / right,
					data[3] / right,
					data[4] / right,
					data[5] / right,
					data[6] / right,
					data[7] / right,
					data[8] / right
			});
		}
		[[nodiscard]] constexpr Matrix<T> Transponate() const noexcept {
			return Matrix<T>(std::array<T, 9>{
				data[0], data[3], data[6],
					data[1], data[4], data[7],
					data[2], data[5], data[8]
			});
		}
		[[nodiscard]] constexpr Matrix<T> Invert() const {
			T scale = 1;
			auto matrix = data;
			if constexpr (std::is_floating_point_v<T>) {
				scale = 0;
				for (const T value : data) {
					if (!std::isfinite(value))
						throw std::domain_error("Cannot invert a nonfinite matrix");
					scale = std::max(scale, std::abs(value));
				}
				if (scale == 0) throw std::domain_error("Cannot invert a singular matrix");
				for (auto& value : matrix) value /= scale;
			}
			const auto& [a,b,c,d,e,f,g,h,i] = matrix;
			const auto minor = [](T a, T b, T c, T d) {
				if constexpr (std::is_floating_point_v<T>) return std::fma(a,b,-c*d);
				else return a*b-c*d;
			};
			array_type adjugate{
				T(minor(e,i,f,h)), T(minor(c,h,b,i)), T(minor(b,f,c,e)),
				T(minor(f,g,d,i)), T(minor(a,i,c,g)), T(minor(c,d,a,f)),
				T(minor(d,h,e,g)), T(minor(b,g,a,h)), T(minor(a,e,b,d))
			};
			const T det = dot3(a,b,c,adjugate[0],adjugate[3],adjugate[6]);
			if constexpr (std::is_floating_point_v<T>) {
				T cofactor_max = 0;
				for (const T value : adjugate) cofactor_max = std::max(cofactor_max,std::abs(value));
				if (std::abs(det) <= std::numeric_limits<T>::epsilon() * cofactor_max)
					throw std::domain_error("Cannot invert a singular matrix");
				for (auto& value : adjugate) {
					value = (value / det) / scale;
					if (!std::isfinite(value))
						throw std::domain_error("Inverse matrix exceeds the numeric range");
				}
			} else {
				if (det == 0) throw std::domain_error("Cannot invert a singular matrix");
				const T reciprocal = T(1) / det;
				for (auto& value : adjugate) value *= reciprocal;
			}
			return Matrix<T>(adjugate);
		}
		[[nodiscard]] constexpr Matrix<T> Modul() const noexcept {
			if constexpr (std::is_floating_point_v<T>) {
				return Matrix<T>(std::array<T, 9>{
					std::abs(data[0]), std::abs(data[1]), std::abs(data[2]),
						std::abs(data[3]), std::abs(data[4]), std::abs(data[5]),
						std::abs(data[6]), std::abs(data[7]), std::abs(data[8])
				});
			} else {
				return Matrix<T>(std::array<T, 9>{
					data[0] < 0?-data[0]:data[0],
						data[1] < 0?-data[1]:data[1],
						data[2] < 0?-data[2]:data[2],
						data[3] < 0?-data[3]:data[3],
						data[4] < 0?-data[4]:data[4],
						data[5] < 0?-data[5]:data[5],
						data[6] < 0?-data[6]:data[6],
						data[7] < 0?-data[7]:data[7],
						data[8] < 0?-data[8]:data[8]
				});
			}
		}
		constexpr T Trace() const noexcept {
			return data[0] + data[4] + data[8];
		}
		constexpr T Det() const noexcept {
			const T& m00 = data[0]; const T& m01 = data[1]; const T& m02 = data[2];
			const T& m10 = data[3]; const T& m11 = data[4]; const T& m12 = data[5];
			const T& m20 = data[6]; const T& m21 = data[7]; const T& m22 = data[8];

			if constexpr (std::is_floating_point_v<T>) {
				// Используем fma для меньшей ошибки округления
				return std::fma(m00, std::fma(m11, m22, -m12 * m21),
								std::fma(-m01, std::fma(m10, m22, -m12 * m20),
										 m02 * std::fma(m10, m21, -m11 * m20)));
			} else {
				return m00 * (m11 * m22 - m12 * m21)
					- m01 * (m10 * m22 - m12 * m20)
					+ m02 * (m10 * m21 - m11 * m20);
			}
		}
		template<class T2>
		constexpr void MultMatrixByArray(const std::array<T2, 3>& sup) noexcept {
			return MultMatrixByArray(sup[0], sup[1], sup[2]);
		}
		template<class T2>
		constexpr void MultMatrixByArray(const T2 x, const T2 y, const T2 z) noexcept {
			data[0] *= x;
			data[1] *= y;
			data[2] *= z;
			data[3] *= x;
			data[4] *= y;
			data[5] *= z;
			data[6] *= x;
			data[7] *= y;
			data[8] *= z;
		}
		template<class T2>
		friend constexpr auto operator*(const Matrix<T>& left, const Point<T2>& right) noexcept {
			return Point<decltype(T() * T2())>{
				dot3(left.data[0], left.data[1], left.data[2], right[0], right[1], right[2]),
				dot3(left.data[3], left.data[4], left.data[5], right[0], right[1], right[2]),
				dot3(left.data[6], left.data[7], left.data[8], right[0], right[1], right[2])
			};
		}

		template<class T2>
		constexpr auto TransposeMultiply(const Point<T2>& right) const noexcept {
			return Point<decltype(T() * T2())>{
				dot3(data[0], data[3], data[6], right[0], right[1], right[2]),
				dot3(data[1], data[4], data[7], right[0], right[1], right[2]),
				dot3(data[2], data[5], data[8], right[0], right[1], right[2])
			};
		}

        // Scaled symmetric Jacobi diagonalization. Orthogonal rotations preserve
        // eigenspaces even for repeated eigenvalues; no absolute degeneracy cutoff.
        // Finite symmetric input: values[0] >= values[1] >= values[2] algebraically
        // (not by magnitude); vectors[i] belongs to values[i]. Signs are arbitrary,
        // and individual vectors in a repeated eigenspace are not unique.
        [[nodiscard]] constexpr EigenType EigenvaluesAndVectors() const noexcept {
            EigenType result{};
            double scale = 0;
            for (const auto value : data) {
                if (!std::isfinite(value)) {
                    const auto nan = std::numeric_limits<T>::quiet_NaN();
                    result.values.fill(nan);
                    for (auto& vector : result.vectors)
                        for (int i=0;i<3;++i) vector[i]=nan;
                    return result;
                }
                scale=std::max(scale,std::abs(static_cast<double>(value)));
            }
            double a[3][3]{};
            double v[3][3]{{1,0,0},{0,1,0},{0,0,1}};
            if (scale != 0)
                for(int i=0;i<3;++i) for(int j=0;j<3;++j) a[i][j]=El(i,j)/scale;
            // Largest-pivot Jacobi needs only a few sweeps for a 3x3 matrix.
            for(int iteration=0;iteration<64;++iteration) {
                int p=0,q=1;
                double pivot=0.;
                for(int i=0;i<3;++i) for(int j=i+1;j<3;++j) {
                    const double off=std::abs(a[i][j]);
                    const double local_scale=std::min(std::abs(a[i][i]),std::abs(a[j][j]));
                    if(off>pivot && off>std::numeric_limits<double>::epsilon()*local_scale) {
                        p=i;q=j;pivot=off;
                    }
                }
                if(pivot==0.) break;
                const double half_gap=(a[q][q]-a[p][p])/2.;
                const double t=std::copysign(1.,half_gap)*a[p][q]/
                    (std::abs(half_gap)+std::hypot(half_gap,a[p][q]));
                const double c=1/std::hypot(1.0,t), sn=t*c, off=a[p][q];
                a[p][p]-=t*off; a[q][q]+=t*off; a[p][q]=a[q][p]=0;
                for(int k=0;k<3;++k) {
                    if(k!=p && k!=q) {
                        const double kp=a[k][p],kq=a[k][q];
                        a[k][p]=a[p][k]=c*kp-sn*kq;
                        a[k][q]=a[q][k]=sn*kp+c*kq;
                    }
                    const double vp=v[k][p],vq=v[k][q];
                    v[k][p]=c*vp-sn*vq; v[k][q]=sn*vp+c*vq;
                }
            }
            std::array<int,3> order{0,1,2};
            std::sort(order.begin(),order.end(),[&](int i,int j){return a[i][i]>a[j][j];});
            for(int i=0;i<3;++i) {
                result.values[i]=static_cast<T>(a[order[i]][order[i]]*scale);
                for(int j=0;j<3;++j) result.vectors[i][j]=static_cast<T>(v[j][order[i]]);
            }
            return result;
        }

		template<std::integral I>
		constexpr value_type operator[](I i) const noexcept {
			return data[i];
		}
		template<std::integral I>
		constexpr value_type& operator[](I i) noexcept {
			return data[i];
		}
	};


	template<class T>
	constexpr Matrix<T> EqualMatrix(static_cast<T>(1));

	template<class T>
	struct Plane {
		using value_type = T; // the same as T
		std::array<T, 4> a = {T(0), T(0), T(0), T(0)}; // [ A, B, C, D]

		constexpr Plane() noexcept = default;
		constexpr Plane(const Point<T>& a1, const Point<T>& a2, const Point<T>& a3) noexcept {
			a[0] = a1[1] * (a2[2] - a3[2]) + a2[1] * (a3[2] - a1[2]) + a3[1] * (a1[2] - a2[2]);
			a[1] = a1[2] * (a2[0] - a3[0]) + a2[2] * (a3[0] - a1[0]) + a3[2] * (a1[0] - a2[0]);
			a[2] = a1[0] * (a2[1] - a3[1]) + a2[0] * (a3[1] - a1[1]) + a3[0] * (a1[1] - a2[1]);
			a[3] = -(a1[0] * (a2[1] * a3[2] - a3[1] * a2[2]) +
					 a2[0] * (a3[1] * a1[2] - a1[1] * a3[2]) +
					 a3[0] * (a1[1] * a2[2] - a2[1] * a1[2]));
		}

		// Construct a plane from a point and a normal
		constexpr Plane(const Point<T>& point, const Point<T>& normal) noexcept {
			// Set plane
			a[0] = normal[0];
			a[1] = normal[1];
			a[2] = normal[2];
			a[3] = -(normal[0] * point[0] + normal[1] * point[1] + normal[2] * point[2]);
		}

		constexpr Plane(const Plane& p, const Point<T>& a1) noexcept {
			a[0] = p.a[0];
			a[1] = p.a[1];
			a[2] = p.a[2];
			a[3] = -(a[0] * a1[0] + a[1] * a1[1] + a[2] * a1[2]);
		}

		Point<T> make_projection(const Point<T>& p) const {
			auto pcos = (a[0] * p[0] + a[1] * p[1] + a[2] * p[2] + a[3]) / (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
			return Point<T>(p[0] - a[0] * pcos, p[1] - a[1] * pcos, p[2] - a[2] * pcos);
		}
		T distance(const Point<T>& p) const {
			return abs(a[0] * p[0] + a[1] * p[1] + a[2] * p[2] + a[3]) / sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
		}

		constexpr Point<T> normal() const noexcept {
			Point<T> norm(a[0], a[1], a[2]);
			if (T norm_length = norm.r(); norm_length > 1e-10)
				return norm / norm_length;
			else {
				return Point<T>(0, 0, 1);
			}
		}

		T side(const Point<T>& p) const {
			return a[0] * p[0] + a[1] * p[1] + a[2] * p[2] + a[3];
		}
	};

	template<class T>
	struct Cell {
	public:
		using value_type = T;
		using PointType = Point<T>;
		using array_type = ::std::array<T, 3>;
		using matrix_type = geometry::Matrix<T>;
	private:
		array_type lattice_;
		array_type angleRad_;
		array_type angleGrad_;
		matrix_type fracToCart_;
		matrix_type cartToFrac_;
		constexpr void createFromFracToCart(const matrix_type& Mat) {
			fracToCart_ = Mat;
			cartToFrac_ = fracToCart_.Invert();
			takeCellFromFracToCart();
		}
		constexpr void takeCellFromFracToCart() noexcept {
			lattice_[0] = fracToCart_.El(0, 0);
			lattice_[1] = std::sqrt((fracToCart_.El(1, 1) * fracToCart_.El(1, 1)) + (fracToCart_.El(0, 1) * fracToCart_.El(0, 1)));
			value_type CosG = fracToCart_.El(0, 1) / lattice_[1]; //CosG
			value_type SinG = std::sqrt(1 - (CosG * CosG)); //SinG
			angleRad_[2] = std::acos(CosG);
			value_type tem2 = fracToCart_.El(0, 2);
			value_type temp = tem2 * CosG + fracToCart_.El(1, 2) * SinG;
			value_type tem1 = fracToCart_.El(2, 2) * SinG;
			lattice_[2] = std::sqrt((tem1 * tem1) + (temp * temp) - 2 * CosG * temp * tem2 + (tem2 * tem2)) / SinG;
			angleRad_[1] = std::acos(fracToCart_.El(0, 2) / lattice_[2]);
			angleRad_[0] = std::acos(temp / lattice_[2]);
			for (int i = 0; i < 3; i++)
				angleGrad_[i] = RadtoGrad(angleRad_[i]);
		}
		constexpr void createFromCartToFrac(const matrix_type& Mat) {
			cartToFrac_ = Mat;
			fracToCart_ = cartToFrac_.Invert();
			takeCellFromFracToCart();
		}
		constexpr void createMatrix() {
			value_type cos0 = std::cos(angleRad_[0]);
			value_type cos1 = std::cos(angleRad_[1]);
			value_type cos2 = std::cos(angleRad_[2]);
			value_type sin2 = std::sin(angleRad_[2]);
			fracToCart_.El(0, 0) = lattice_[0];
			fracToCart_.El(0, 1) = lattice_[1] * cos2;
			fracToCart_.El(1, 1) = lattice_[1] * sin2;
			fracToCart_.El(0, 2) = lattice_[2] * cos1;
			fracToCart_.El(1, 2) = lattice_[2] * (cos0 - cos1 * cos2) / sin2;
			fracToCart_.El(2, 2) = lattice_[2] * std::sqrt(sin2 * sin2 - cos0 * cos0 - cos1 * cos1 + 2 * cos0 * cos1 * cos2) / sin2;
			cartToFrac_ = fracToCart_.Invert();
		}
	public:
		explicit constexpr Cell(const matrix_type& Mat, const bool is_FracToCart = true) {
			create(Mat, is_FracToCart);
		}
		explicit constexpr Cell(const value_type a = 10, const value_type b = 10, const value_type c = 10, const value_type alpha = 90, const value_type beta = 90, const value_type gamma = 90, const bool is_grad = true) {
			create(a, b, c, alpha, beta, gamma, is_grad);
		}
		explicit constexpr Cell(const std::array<T, 6>& ar, const bool is_grad = true) {
			create(ar[0], ar[1], ar[2], ar[3], ar[4], ar[5], is_grad);
		}
		constexpr Cell(Cell&&) noexcept = default;
		constexpr Cell(const Cell&) noexcept = default;
		constexpr Cell& operator= (const Cell&) noexcept = default;
		constexpr Cell& operator= (Cell&&) noexcept = default;

		[[nodiscard]] constexpr value_type lat_dir(const unsigned char i) const noexcept {
			return lattice_[i];
		}
		[[nodiscard]] constexpr value_type& lat_dir(const unsigned char i) noexcept {
			return lattice_[i];
		}
		constexpr void create(const matrix_type& Mat, const bool is_FracToCart = true) {
			if (is_FracToCart) createFromFracToCart(Mat);
			else createFromCartToFrac(Mat);
			assert(check_corectness());
		}
		constexpr void create(const value_type a = 10, const value_type b = 10, const value_type c = 10, const value_type alpha = 90, const value_type beta = 90, const value_type gamma = 90, const bool is_grad = true) {
			lattice_[0] = a;
			lattice_[1] = b;
			lattice_[2] = c;
			if (is_grad) {
				angleGrad_[0] = alpha;
				angleGrad_[1] = beta;
				angleGrad_[2] = gamma;
				for (int i = 0; i < 3; i++) {
					angleRad_[i] = GradtoRad(angleGrad_[i]);
				}
			} else {
				angleRad_[0] = alpha;
				angleRad_[1] = beta;
				angleRad_[2] = gamma;
				for (int i = 0; i < 3; i++) {
					angleGrad_[i] = RadtoGrad(angleRad_[i]);
				}
			}
			createMatrix();
			assert(check_corectness());
		}

		[[nodiscard]] constexpr const value_type& getAngleRad(const unsigned char i) const noexcept {
			return angleRad_[i];
		}
		[[nodiscard]] constexpr value_type getAngleRad(const unsigned char i) noexcept {
			return angleRad_[i];
		}
		[[nodiscard]] constexpr const value_type& getAngleGrad(const unsigned char i) const noexcept {
			return angleGrad_[i];
		}
		[[nodiscard]] constexpr value_type getAngleGrad(const unsigned char i) noexcept {
			return angleGrad_[i];
		}
		[[nodiscard]] constexpr const matrix_type& fracToCart() const noexcept {
			return fracToCart_;
		}
		[[nodiscard]] constexpr const matrix_type& cartToFrac() const noexcept {
			return cartToFrac_;
		}
		bool check_corectness() const noexcept {
			constexpr std::array<Point<int8_t>, 10> shiftTable = {{
				{-1, -1, -1}, { 0, -1, -1}, { 1, -1, -1},
				{-1,  0, -1}, { 1,  0, -1}, {-1,  1, -1},
				{ 0,  1, -1}, { 1,  1, -1}, {-1, -1,  0},
				{ 1, -1,  0}
			}};

			T minlatSq = std::min(lattice_[0], std::min(lattice_[1], lattice_[2]));
			minlatSq *= minlatSq;

			for (char i = 0; i < 10; i++) {
				auto rsq = (fracToCart_ * shiftTable[i]).rSq();
				if (minlatSq - rsq > 1e-5)
					return false;
			}
			return true;
		}

		value_type distance_in_01(const PointType& a, const PointType& b) const {
			PointType d = (a - b).MoveToCell();
			if (d[0] > 0.5) d[0] = 1 - d[0];
			if (d[1] > 0.5) d[1] = 1 - d[1];
			if (d[2] > 0.5) d[2] = 1 - d[2];
			return (fracToCart_ * d).r();
		}

		template <class I>
		[[nodiscard]] constexpr geometry::Point<I> findOptimalSupercell(const value_type cutoff, I minimum) const noexcept {
			constexpr char shortContactsInTriclinic = 10;

			constexpr std::array<geometry::Point<I>, shortContactsInTriclinic> directions{
				geometry::Point<I>(1, 0, 1),
				geometry::Point<I>(0, 1,-1),
				geometry::Point<I>(1, 0,-1),
				geometry::Point<I>(1, 1, 0),
				geometry::Point<I>(1,-1, 0),
				geometry::Point<I>(0, 1, 1),
				geometry::Point<I>(1, 1, 1),
				geometry::Point<I>(1, 1,-1),
				geometry::Point<I>(1,-1, 1),
				geometry::Point<I>(1,-1,-1)};

			geometry::Point<I> currentSuperCell(
				std::max(static_cast<I>(std::ceil(cutoff / lattice_[0])), minimum),
				std::max(static_cast<I>(std::ceil(cutoff / lattice_[1])), minimum),
				std::max(static_cast<I>(std::ceil(cutoff / lattice_[2])), minimum));

			char i = 0;
			while (i < shortContactsInTriclinic) {
				if ((fracToCart_ * (directions[i] * currentSuperCell)).r() > cutoff) {
					i++;
					continue;
				}

				unsigned char minDimention = 0;
				switch (i) {
				case 0:
				case 1:
					if (lattice_[1] * currentSuperCell[1] > lattice_[2] * currentSuperCell[2]) minDimention = 2;
					else minDimention = 1;
					break;
				case 2:
				case 3:
					if (lattice_[0] * currentSuperCell[0] > lattice_[2] * currentSuperCell[2]) minDimention = 2;
					else minDimention = 0;
					break;
				case 4:
				case 5:
					if (lattice_[0] * currentSuperCell[0] > lattice_[1] * currentSuperCell[1]) minDimention = 1;
					else minDimention = 0;
					break;
				default:
					if (lattice_[minDimention] * currentSuperCell[minDimention] > lattice_[1] * currentSuperCell[1]) minDimention = 1;
					if (lattice_[minDimention] * currentSuperCell[minDimention] > lattice_[2] * currentSuperCell[2]) minDimention = 2;
					break;
				}
				currentSuperCell[minDimention] = currentSuperCell[minDimention] + 1;
			}
			return currentSuperCell;
		}
	};

	template<class T>
	struct Symm {
		using matrix_t = geometry::Matrix<T>;
		using point_t = geometry::Point<T>;
		matrix_t mat;
		point_t point;
		Symm() = default;
		Symm MirrorSymm() const {
			Symm out;
			out.mat = mat.Invert();
			out.point = -point;
			return out;
		}
		explicit Symm(const char* str) noexcept : mat(), point(static_cast<T>(0.0), static_cast<T>(0.0), static_cast<T>(0.0))
		{
			// separate into 3 domains
			std::array<size_t, 3> bracket;
			bracket[0] = findcomma(str);
			bracket[1] = findcomma(str + bracket[0] + 1);
			bracket[2] = findcomma(str + bracket[0] + 1 + bracket[1] + 1);

			for (unsigned char i = 0; i < 3; i++)
			{
				auto ret = parse(str, bracket[i]);
				for (unsigned char j = 0; j < 3; j++)
				{
					mat.El(i, j) = ret.first[j];
				}
				point[i] = ret.second;
				str += (bracket[i] + 1);
			}
		}
		inline point_t GenSymm(const point_t& in) const
		{
			return point + (mat * in);
		}
		inline point_t GenSymmNorm(const point_t& in) const
		{
			point_t res = GenSymm(in);
			res.MoveToCell();
			return res;
		}
		inline bool is_Eq() const noexcept
		{
			return mat.El(0, 0) == 1 && mat.El(1, 0) == 0 && mat.El(2, 0) == 0 &&
				mat.El(0, 1) == 0 && mat.El(1, 1) == 1 && mat.El(2, 1) == 0 &&
				mat.El(0, 2) == 0 && mat.El(1, 2) == 0 && mat.El(2, 2) == 1 &&
				point[0] == 0 && point[1] == 0 && point[2] == 0;
		}
		bool isValid() const noexcept {
			return abs(point[0]) < 1 &&
				abs(point[1]) < 1 &&
				abs(point[2]) < 1 &&
				abs(abs(mat.Det()) - 1.0) < 0.0001;
		}
	private:
		size_t findcomma(const char* str) const {
			size_t n = 0;
			for (; str[n] != ',' && str[n] != '\0'; n++);
			return n;
		}
		std::pair<point_t, T> parse(const char* str, const size_t len) const {
			point_t p{0,0,0};
			T shift = 0;
			bool minus = false;
			for (unsigned int i = 0; i < len; i++) // iterator "i" modifies in parseshift function
			{
				switch (str[i]) {
				case 'x': [[fallthrough]];
				case 'X':
					if (minus == true) p[0] = -1;
					else p[0] = 1;
					minus = false;
					break;
				case 'y': [[fallthrough]];
				case 'Y':
					if (minus == true) p[1] = -1;
					else p[1] = 1;
					minus = false;
					break;
				case 'z': [[fallthrough]];
				case 'Z':
					if (minus == true) p[2] = -1;
					else p[2] = 1;
					minus = false;
					break;
				case ' ': [[fallthrough]];
				case '\'': [[fallthrough]];
				case '\"': [[fallthrough]];
				case '+':
					break;
				case '-':
					minus = !minus;
					break;
				default:

					T partshift = parseshift(str, i, len); // Modifies "i"
					if (minus) shift -= partshift;
					else shift += partshift;
					minus = false;
					break;
				}
			}
			return std::make_pair(p, shift);

		}
		T parseshift(const char* str, unsigned int& iter, const size_t len) const {
			bool dot = false;
			bool slash = false;

			int upper = 0;
			int lower = 1;
			for (; iter < len; iter++)
			{
				if (str[iter] < '0' || str[iter] > '9') {
					switch (str[iter]) {
					case '.':
						dot = true;
						break;
					case '+':
					case '-':
						iter--;
						return upper / static_cast<T>(lower);
					case '/':
						slash = true;
						iter++;
						lower = (str[iter] - '0');
						break;
					default:
						// unexpected symbol
						break;
					}
				} else {
					int num = (str[iter] - '0');
					if (dot) {
						upper = upper * 10 + num;
						lower *= 10;
					} else if (slash) {
						lower = lower * 10 + num;
					} else {
						upper = upper * 10 + num;
					}
				}

			}
			iter--;
			return upper / static_cast<T>(lower);
		}
	};

	struct ShiftCode {
		using ShiftPoint = Point<int8_t>;

		constexpr ShiftCode() noexcept = default;
		constexpr explicit ShiftCode(uint8_t c) noexcept : code(c) {
			assert(c <= 26);
		}
		constexpr explicit ShiftCode(ShiftPoint sp) noexcept {
			assert(sp[0] >= -1 && sp[0] <= 1);
			assert(sp[1] >= -1 && sp[1] <= 1);
			assert(sp[2] >= -1 && sp[2] <= 1);
			code = compress_shift(sp);
		}

		ShiftCode& operator=(uint8_t c) noexcept {
			assert(c <= 26);
			code = c;
			return *this;
		}

		ShiftCode& operator=(ShiftPoint sp) noexcept {
			assert(sp[0] >= -1 && sp[0] <= 1);
			assert(sp[1] >= -1 && sp[1] <= 1);
			assert(sp[2] >= -1 && sp[2] <= 1);
			code = compress_shift(sp);
			return *this;
		}

		constexpr ShiftPoint get_shift() const noexcept {
			return shiftTable[code];
		}
		constexpr uint8_t get_code() const noexcept {
			return code;
		}
		static constexpr ShiftPoint get_shift(uint8_t c) noexcept {
			assert(c <= 26);
			return shiftTable[c];
		}
		constexpr void inverse() noexcept {
			code = 26 - code;
		}
		static constexpr uint8_t inverse(uint8_t c) noexcept {
			assert(c <= 26);
			return 26 - c;
		}
		static constexpr ShiftCode inverse(ShiftCode sc) noexcept {
			assert(sc.code <= 26);
			return ShiftCode(26 - sc.code);
		}

		static constexpr std::array<ShiftPoint, 27> shiftTable = {{
			{-1, -1, -1}, { 0, -1, -1}, { 1, -1, -1}, // code 0, 1, 2
			{-1,  0, -1}, { 0,  0, -1}, { 1,  0, -1}, // code 3, 4, 5
			{-1,  1, -1}, { 0,  1, -1}, { 1,  1, -1}, // code 6, 7, 8

			{-1, -1,  0}, { 0, -1,  0}, { 1, -1,  0}, // code 9, 10, 11
			{-1,  0,  0}, { 0,  0,  0}, { 1,  0,  0}, // code 12, 13 (Center), 14
			{-1,  1,  0}, { 0,  1,  0}, { 1,  1,  0}, // code 15, 16, 17

			{-1, -1,  1}, { 0, -1,  1}, { 1, -1,  1}, // code 18, 19, 20
			{-1,  0,  1}, { 0,  0,  1}, { 1,  0,  1}, // code 21, 22, 23
			{-1,  1,  1}, { 0,  1,  1}, { 1,  1,  1}  // code 24, 25, 26
		}};
	private:
		uint8_t code = 13;

		/// @brief Compress ShiftType[-1,+1] (usually Point<int8_t>) to char
		/// @param s The shift
		/// @return Compressed shift
		static constexpr uint8_t compress_shift(ShiftPoint s) {
			return (s[0] + uint8_t(1)) +
				(s[1] + uint8_t(1)) * uint8_t(3) +
				(s[2] + uint8_t(1)) * uint8_t(9);
		}
	};


	/// @brief Class for using spartial hashing algorithm to find all bonds in 3D periodic space.
	/// @tparam T Floating point type
	template <class T>
	struct [[deprecated("Use SG class instead.")]] SpatialGrid {
		using ShiftType = Point<int8_t>;
		using PointType = Point<T>;
		using CellType = Cell<T>;
		struct BondWithShift {
			int first = 0;
			int second = 0;
			ShiftCode shiftcode = ShiftCode(13);
			BondWithShift() = default;
			BondWithShift(int a, int b)
				: first(a), second(b) {
			}
			BondWithShift(int a, int b, ShiftCode scode)
				: first(a), second(b), shiftcode(scode) {
			}

		};

		struct VirtualNeighbour {
			int realBoxIndex;
			ShiftCode shiftcode;
		};

		std::vector<int> pointIndices;          // [N] All point indices in box order
		std::vector<int> boxOffsets;            // [C+1] Offsets in pointIndices array where each virtual box starts
		std::vector<int> realBoxOffsets;        // [C_real+1] Offsets for real boxes
		std::vector<VirtualNeighbour> virtMap;  // Mapping from virtual box to real box

		std::array<uint8_t, 3> gridDim = {1,1,1};      // Real grid dimensions
		std::array<uint8_t, 3> gridDimVirt = {1,1,1};  // Virtual grid dimensions
		int numBoxes = 1;       // number of real boxes
		int numBoxesVirt = 1;   // number of virtual boxes

		std::array<int, 13> left_boxes_shifts;

		/// @brief Build the spatial grid from a set of points. 
		/// 
		/// @note All points must have coordinates in[0, 1). Unnormalized coordinates
		/// will produce undefined behavior(out - of - bounds access).
		/// 
		/// @param points Vector of points with coordinates normalized to[0, 1) in fractional space
		/// @param cell   The unit cell definition
		/// @param cutoff Distance cutoff for bonding
		void build(const std::vector<Point<T>>& points, const CellType& cell, const T cutoff) {
			// Calculate grid dimensions
			calculateGridDim(cell, cutoff);

			// Prepare vectors
			std::vector<int> realBoxCount(numBoxes, 0);
			std::vector<int> virtBoxCount(numBoxesVirt, 0);
			realBoxOffsets.resize(numBoxes + 1, 0);
			boxOffsets.resize(numBoxesVirt + 1, 0);

			// Initialize virtual box mapping
			virtMap.resize(numBoxesVirt);

			// Build virtual-to-real mapping with periodic boundary conditions
			build_virtual_mapping();

			// Temporary array for storing point-to-virtual-box assignment
			std::vector<int> temp_virt_box_IDx(points.size(), 0);
			pointIndices.resize(points.size(), 0);

			// Count atoms in virtual boxes
			for (size_t i = 0; i < points.size(); i++) {
				auto temp = get_virtual_box_index(points[i]);
				temp_virt_box_IDx[i] = temp;
				virtBoxCount[temp]++;

				// Also count for real boxes (for fast access)
				realBoxCount[get_real_box_index(points[i])]++;
			}

			// Build offsets for virtual boxes
			int currentOffset = 0;
			for (int i = 0; i < numBoxesVirt; i++) {
				boxOffsets[i] = currentOffset;
				currentOffset += virtBoxCount[i];
				virtBoxCount[i] = 0;  // Reset for filling
			}
			boxOffsets[numBoxesVirt] = currentOffset;

			// Build offsets for real boxes
			currentOffset = 0;
			for (int i = 0; i < numBoxes; i++) {
				realBoxOffsets[i] = currentOffset;
				currentOffset += realBoxCount[i];
			}
			realBoxOffsets[numBoxes] = currentOffset;

			// Fill pointIndices in virtual box order
			for (size_t i = 0; i < points.size(); i++) {
				int vIdx = temp_virt_box_IDx[i];
				int destPos = boxOffsets[vIdx] + virtBoxCount[vIdx];
				pointIndices[destPos] = i;
				virtBoxCount[vIdx]++;
			}

			// Calculate shifts for 13 left boxes
			auto baseshift = get_box_by_index(1, 1, 1, gridDimVirt);
			for (int i = 0; i < 13; i++) {
				auto temp = get_box_by_index(ShiftCode::shiftTable[i][0] + 1,
											 ShiftCode::shiftTable[i][1] + 1,
											 ShiftCode::shiftTable[i][2] + 1,
											 gridDimVirt);
				left_boxes_shifts[i] = temp - baseshift;
			}
		}
		/// @brief Create bonds, based on the spatial grid.
		/// @param double_sided Default: false. Boolian, whether to create bonds in both directions.
		/// @return vector of all possible bonds
		std::vector<BondWithShift> get_bonds(bool double_sided = false) {
			std::vector<BondWithShift> bonds;
			// Preliminary memory reservation to reduce reallocations
			bonds.reserve(pointIndices.size() * (double_sided?26:13));

			// Iterate through real grid dimensions
			for (int rz = 0; rz < gridDim[2]; ++rz) {
				for (int ry = 0; ry < gridDim[1]; ++ry) {
					for (int rx = 0; rx < gridDim[0]; ++rx) {
						process_box_bonds(rx, ry, rz, bonds, double_sided);
					}
				}
			}
			return bonds;
		}



	private:
		// Build virtual box mapping
		void build_virtual_mapping() {
			const int virtDimX = gridDimVirt[0];
			const int virtDimY = gridDimVirt[1];
			const int virtDimXY = virtDimX * virtDimY;

			for (int virtIdx = 0; virtIdx < numBoxesVirt; virtIdx++) {
				// Decompose linear index
				std::array<int, 3> v;
				v[2] = virtIdx / virtDimXY;
				v[1] = (virtIdx % virtDimXY) / virtDimX;
				v[0] = virtIdx % virtDimX;

				// Map virtual coordinates to real coordinates
				std::array<int, 3> r;
				ShiftType s(0, 0, 0);

				for (char j = 0; j < 3; j++)
				{
					const int dim = gridDim[j];
					r[j] = v[j] - 1;
					if (r[j] < 0) {
						s[j] = -1;
						r[j] += dim;
					} else if (r[j] >= dim) {
						r[j] -= dim;
						s[j] = 1;
					}

				}

				// Calculate real box index				
				int realIdx = get_box_by_index(r[0], r[1], r[2], gridDim);

				virtMap[virtIdx] = {
					.realBoxIndex = realIdx,
					.shiftcode = geometry::ShiftCode(s)
				};
			}
		}

		void process_box_bonds(int rx, int ry, int rz, std::vector<BondWithShift>& bonds, bool double_sided) {
			// Current box in virtual grid (center of the 3x3x3 neighborhood)
			int vIdx = get_box_by_index(rx + 1, ry + 1, rz + 1, gridDimVirt);
			int rIdx = get_box_by_index(rx, ry, rz, gridDim);

			int start_a = realBoxOffsets[rIdx];
			int end_a = realBoxOffsets[rIdx + 1];

			// 1. Internal bonds: Shift code is always 13 (0,0,0)
			for (int i = start_a; i < end_a; ++i) {
				for (int j = i + 1; j < end_a; ++j) {
					add_bond_pair(pointIndices[i], pointIndices[j], ShiftCode(), bonds, double_sided);
				}
			}

			// 2. External bonds: Get shift code from the neighbor's virtual mapping
			for (int s = 0; s < 13; ++s) {
				int neighborVIdx = vIdx + left_boxes_shifts[s];
				int neighborRIdx = virtMap[neighborVIdx].realBoxIndex;

				// The shiftcode is stored in virtMap for each virtual cell
				ShiftCode sCode = virtMap[neighborVIdx].shiftcode;


				int start_b = realBoxOffsets[neighborRIdx];
				int end_b = realBoxOffsets[neighborRIdx + 1];

				for (int i = start_a; i < end_a; ++i) {
					for (int j = start_b; j < end_b; ++j) {
						add_bond_pair(pointIndices[i], pointIndices[j], sCode, bonds, double_sided);
					}
				}
			}
		}

		inline void add_bond_pair(int idxA, int idxB, ShiftCode shiftCode, std::vector<BondWithShift>& bonds, bool double_sided) const {
			// Basic bond a -> b
			bonds.push_back(BondWithShift{idxA, idxB, shiftCode});

			if (double_sided) {
				// Inverse bond b -> a
				// The shift for the opposite direction must be inverted
				ShiftCode sc = shiftCode;
				sc.inverse();
				bonds.push_back(BondWithShift{idxB, idxA, sc});
			}
		}

		// Assumes p has normalized coordinates [0,1); no validation performed for performance
		inline int get_virtual_box_index(const PointType& p) const {
			auto ix = static_cast<int>(p[0] * gridDim[0]) + 1;
			auto iy = static_cast<int>(p[1] * gridDim[1]) + 1;
			auto iz = static_cast<int>(p[2] * gridDim[2]) + 1;

			return get_box_by_index(ix, iy, iz, gridDimVirt);
		}
		// Assumes p has normalized coordinates [0,1); no validation performed for performance
		inline int get_real_box_index(const PointType& p) const {
			auto ix = static_cast<int>(p[0] * gridDim[0]);
			auto iy = static_cast<int>(p[1] * gridDim[1]);
			auto iz = static_cast<int>(p[2] * gridDim[2]);
			return get_box_by_index(ix, iy, iz, gridDim);
		}

		// Grid dimensions are constrained by physical unit cell sizes (typically < 1000 Å).
		// If larger cells are needed (gridDim > 253), change gridDim/gridDimVirt to uint32_t.
		constexpr void calculateGridDim(const CellType& cell, T cutoff) {
			assert(cutoff > static_cast<T>(0));
			for (uint8_t i = 0; i < 3; i++) {
				gridDim[i] = static_cast<uint8_t>(std::floor(cell.lat_dir(i) / cutoff));
				if (gridDim[i] == 0) gridDim[i] = 1;
				gridDimVirt[i] = gridDim[i] + 2;  // +2 for virtual grid
			}
			numBoxes = gridDim[0] * gridDim[1] * gridDim[2];
			numBoxesVirt = gridDimVirt[0] * gridDimVirt[1] * gridDimVirt[2];
		}

		inline int get_box_by_index(int ix, int iy, int iz,
									const std::array<uint8_t, 3>& grid) const {
			return ix + iy * grid[0] + iz * grid[0] * grid[1];
		}
	};

	// ============================================================================
	//  SG<T> — Uniform-grid spatial index for 3D periodic point sets.
	//  Periodic queries consider shifts in [-1, 1] on each axis, even when
	//  the cutoff includes images farther away.
	// ============================================================================
	template <class T>
	class SG {
	public:
		using FloatingPoint = T;
		using PointType = Point<T>;
		using MatrixType = Matrix<T>;
		using ShiftCode = geometry::ShiftCode;
		using ShiftPoint = ShiftCode::ShiftPoint;
		using LocalIdx = uint32_t;
		using CellType = Cell<T>;

		// ---- Output records ----------------------------------------------------
		struct Neighbor {
			LocalIdx      idx;
			ShiftCode     shiftcode;
			FloatingPoint dist_sq;
		};

		struct BondWithShift {
			LocalIdx      first;
			LocalIdx      second;
			ShiftCode     shiftcode;
			FloatingPoint dist_sq;
		};

		// ========================================================================
		//  Internal data layouts — public so external code can:
		//    • name the type (SG<T>::CSR, SG<T>::GridGeometry, …)
		//    • hold const-refs and run its own SIMD / cache-blocked loops
		//    • declare variables of these types in test code
		//  The *instances* are private — see below.
		// ========================================================================

		struct GridGeometry {
			std::array<int32_t, 3>    dim{1, 1, 1};       // cells per axis
			int32_t                   mesh_size = 1;       // dim[0]*dim[1]*dim[2]
			std::array<T, 3>          lat_len{0, 0, 0};    // |a0|, |a1|, |a2|
			MatrixType                fracToCart;
			MatrixType                cartToFrac;
			std::array<PointType, 27> shift_cart;           // per ShiftCode
		};

		struct CSR {
			std::vector<uint32_t> offsets;    // [mesh_size + 1]
			std::vector<LocalIdx> data;       // [N] in cell order
		};

		struct CellOrderPositions {
			std::vector<T> cx, cy, cz;        // Cartesian, parallel to CSR::data
		};

		struct AtomOrderPositions {
			std::vector<T>        px, py, pz;     // Cartesian
			std::vector<T>        afx, afy, afz;  // fractional
			std::vector<uint32_t> cell_of;        // [N] → linear cell index
		};

		struct Config {
			bool use_pbc = true;
			T    cutoff = T(1);
		};

		// ---- Lifecycle --------------------------------------------------------
		SG() = default;
		explicit SG(const CellType& cell, bool use_pbc_flag = true, FloatingPoint cutoff_ = 6.0) {
			cfg_.use_pbc = use_pbc_flag;
			cfg_.cutoff = cutoff_;
			setCell(cell);
		}

		void setCell(const CellType& cell) {
			auto geometry = make_geometry(cell);
			if (empty()) {
				geom_ = geometry;
				csr_ = {};
				return;
			}
			std::vector<PointType> fractional;
			fractional.reserve(size());
			for (LocalIdx i = 0; i < size(); ++i)
				fractional.push_back(position_frac(i));
			rebuild(fractional, cfg_.cutoff, geometry);
		}

		void updateCellAndPoints(const std::vector<PointType>& data,
								 FloatingPoint cutoff_,
								 const CellType& cell) {
			rebuild(data, cutoff_, make_geometry(cell));
		}

		void updateOnlyPoints(const std::vector<PointType>& data) {
			rebuild(data, cfg_.cutoff, geom_);
		}

		// ---- Introspection ---------------------------------------------------
		size_t size()       const noexcept {
			return atoms_.px.size();
		}
		bool   empty()      const noexcept {
			return atoms_.px.empty();
		}
		T      cutoff()     const noexcept {
			return cfg_.cutoff;
		}
		T      cutoff_sq()  const noexcept {
			return cfg_.cutoff * cfg_.cutoff;
		}
		bool   pbc_enabled() const noexcept {
			return cfg_.use_pbc;
		}

		PointType position_frac(LocalIdx i) const noexcept {
			return PointType(atoms_.afx[i], atoms_.afy[i], atoms_.afz[i]);
		}
		PointType position_cart(LocalIdx i) const noexcept {
			return PointType(atoms_.px[i], atoms_.py[i], atoms_.pz[i]);
		}

		const std::array<int32_t, 3>& grid_dim()     const noexcept {
			return geom_.dim;
		}
		int32_t                       grid_mesh()    const noexcept {
			return geom_.mesh_size;
		}
		const MatrixType& frac_to_cart() const noexcept {
			return geom_.fracToCart;
		}
		const MatrixType& cart_to_frac() const noexcept {
			return geom_.cartToFrac;
		}

// ---- Read-only accessors to internal storage -------------------------
		const GridGeometry& geometry()       const noexcept {
			return geom_;
		}
		const CSR& csr()            const noexcept {
			return csr_;
		}
		const CellOrderPositions& cell_order_pos() const noexcept {
			return cell_pos_;
		}
		const AtomOrderPositions& atoms()          const noexcept {
			return atoms_;
		}
		const Config& config()         const noexcept {
			return cfg_;
		}

// ---- Queries ---------------------------------------------------------
		template <bool FilterDistance = true, typename Fn>
		void for_each_neighbor(LocalIdx self, Fn&& fn) const {
			const auto& dim = geom_.dim;
			const T csq = cfg_.cutoff * cfg_.cutoff;

			const T qx = atoms_.px[self];
			const T qy = atoms_.py[self];
			const T qz = atoms_.pz[self];

			// Decompose the cached linear cell index — avoids recomputing
			// floor(frac * dim) for every query.
			const uint32_t base = atoms_.cell_of[self];
			const int32_t cx0 = static_cast<int32_t>(base % dim[0]);
			const int32_t cy0 = static_cast<int32_t>((base / dim[0]) % dim[1]);
			const int32_t cz0 = static_cast<int32_t>(base / (dim[0] * dim[1]));

			const T* __restrict cxa = cell_pos_.cx.data();
			const T* __restrict cya = cell_pos_.cy.data();
			const T* __restrict cza = cell_pos_.cz.data();
			const LocalIdx* __restrict ida = csr_.data.data();


            // Nonperiodic queries still visit adjacent in-bounds grid buckets.
            const int lo = -1;
            const int hi = +1;

			for (int dz = lo; dz <= hi; ++dz) {
				const int32_t rawz = cz0 + dz;
				if (!cfg_.use_pbc && (rawz < 0 || rawz >= dim[2])) continue;
                    const int32_t wz = cfg_.use_pbc ? wrap_int(rawz, dim[2]) : rawz;
				const int     sz = cfg_.use_pbc ? shift_dir(rawz, dim[2]) : 0;

				for (int dy = lo; dy <= hi; ++dy) {
					const int32_t rawy = cy0 + dy;
					if (!cfg_.use_pbc && (rawy < 0 || rawy >= dim[1])) continue;
                    const int32_t wy = cfg_.use_pbc ? wrap_int(rawy, dim[1]) : rawy;
					const int     sy = cfg_.use_pbc ? shift_dir(rawy, dim[1]) : 0;

					for (int dx = lo; dx <= hi; ++dx) {
						const int32_t rawx = cx0 + dx;
						if (!cfg_.use_pbc && (rawx < 0 || rawx >= dim[0])) continue;
                    const int32_t wx = cfg_.use_pbc ? wrap_int(rawx, dim[0]) : rawx;
						const int     sx = cfg_.use_pbc ? shift_dir(rawx, dim[0]) : 0;

						const uint32_t ci = static_cast<uint32_t>(
							(wz * dim[1] + wy) * dim[0] + wx);
						const uint32_t beg = csr_.offsets[ci];
						const uint32_t end = csr_.offsets[ci + 1];
						if (beg == end) continue;

						const uint32_t code = shift_code(sx, sy, sz);
						const PointType sc = geom_.shift_cart[code];
						const T qsx = qx - sc[0];
						const T qsy = qy - sc[1];
						const T qsz = qz - sc[2];

						// Scalar inner loop. SIMD hook: cxa/cya/cza are
						// contiguous in [beg, end) — load 8 lanes (AVX2) or
						// 4 lanes (SSE2), FMA into squared distance,
						// compare-mask, movemask+tzcnt to extract matches.
						for (uint32_t k = beg; k < end; ++k) {
							const LocalIdx j = ida[k];
							if (j == self && code == 13) continue;

                            if constexpr (FilterDistance) {
                                const T dx_ = qsx - cxa[k], dy_ = qsy - cya[k], dz_ = qsz - cza[k];
                                const T dsq = dx_ * dx_ + dy_ * dy_ + dz_ * dz_;
                                if (dsq <= csq) fn(Neighbor{j, ShiftCode(static_cast<uint8_t>(code)), dsq});
                            } else {
                                fn(Neighbor{j, ShiftCode(static_cast<uint8_t>(code)), T(0)});
                            }
						}
					}
				}
			}
		}

		template <typename Fn>
		void for_each_pair(Fn&& fn) const {
			const LocalIdx n = static_cast<LocalIdx>(size());
			for (LocalIdx i = 0; i < n; ++i) {
				for_each_neighbor(i, [&](const Neighbor& nb) {
					if (nb.idx >= i)
						fn(BondWithShift{i, nb.idx, nb.shiftcode, nb.dist_sq});
								  });
			}
		}

        // Unfiltered unique candidates; the callback owns metric/classification work.
        // For self images emit only one of s and -s. Existing filtered APIs retain
        // their historical semantics.
        template <typename Fn>
        void for_each_candidate_pair(Fn&& fn) const {
            for (LocalIdx i=0; i<size(); ++i)
                for_each_neighbor<false>(i, [&](const Neighbor& nb) {
                    if (nb.idx>i || (nb.idx==i && nb.shiftcode.get_code()>13))
                        fn(BondWithShift{i,nb.idx,nb.shiftcode,T(0)});
                });
        }

		void build_neighbor_list(std::vector<uint32_t>& offsets,
								 std::vector<Neighbor>& neighbors) const {
			const size_t n = size();
			offsets.assign(n + 1, 0u);

			for (LocalIdx i = 0; i < n; ++i) {
				uint32_t cnt = 0;
				for_each_neighbor(i, [&](const Neighbor&) { ++cnt; });
				offsets[i + 1] = cnt;
			}
			for (size_t i = 0; i < n; ++i) offsets[i + 1] += offsets[i];

			neighbors.resize(offsets[n]);
			std::vector<uint32_t> cur(offsets.begin(), offsets.end() - 1);
			for (LocalIdx i = 0; i < n; ++i)
				for_each_neighbor(i, [&](const Neighbor& nb) { neighbors[cur[i]++] = nb; });
		}

		std::vector<Neighbor> query(LocalIdx i) const {
			std::vector<Neighbor> out;
			for_each_neighbor(i, [&](const Neighbor& nb) { out.push_back(nb); });
			return out;
		}
		std::vector<BondWithShift> pairs() const {
			std::vector<BondWithShift> out;
			for_each_pair([&](const BondWithShift& b) { out.push_back(b); });
			return out;
		}
		std::vector<BondWithShift> findAllContacts() const {
			return pairs();
		}

	private:
		// ========================================================================
		//  State — all private. Direct writes would break invariants
		//  (offsets ↔ data, afx ↔ cell_of, dim ↔ mesh_size).
		//  Read-only views are exposed via geometry()/csr()/… above.
		// ========================================================================
		GridGeometry       geom_;
		CSR                csr_;
		CellOrderPositions cell_pos_;
		AtomOrderPositions atoms_;
		Config             cfg_;

		static GridGeometry make_geometry(const CellType& cell) {
			GridGeometry geometry;
			geometry.fracToCart = cell.fracToCart();
			geometry.cartToFrac = cell.cartToFrac();
			for (int k = 0; k < 3; ++k)
				geometry.lat_len[k] = cell.lat_dir(k);
			for (size_t c = 0; c < geometry.shift_cart.size(); ++c)
				geometry.shift_cart[c] = geometry.fracToCart * ShiftCode::shiftTable[c];
			return geometry;
		}

		void rebuild(const std::vector<PointType>& data, T cutoff, GridGeometry geometry) {
			if (!std::isfinite(cutoff) || cutoff <= 0 || !std::isfinite(cutoff * cutoff))
				throw std::invalid_argument("Spatial grid: invalid cutoff");
			const size_t n = data.size();
			if (n > std::numeric_limits<LocalIdx>::max())
				throw std::length_error("Spatial grid: too many sites");

			// A reciprocal row measures fractional displacement per unit of
			// Cartesian displacement. Its reciprocal is the cell face spacing.
			constexpr auto maximum_cells = std::numeric_limits<int32_t>::max() - 1;
			int32_t cell_count = 1;
			for (int k = 0; k < 3; ++k) {
				const auto& inverse = geometry.cartToFrac;
				const double row_length = std::hypot(double(inverse.El(k, 0)),
					double(inverse.El(k, 1)), double(inverse.El(k, 2)));
				if (!(row_length > 0) || !std::isfinite(row_length))
					throw std::invalid_argument("Spatial grid: invalid cell");
				const double buckets = std::max(1., std::floor(1. / (row_length * cutoff)));
				if (buckets > maximum_cells / cell_count)
					throw std::length_error("Spatial grid: too many buckets");
				geometry.dim[k] = static_cast<int32_t>(buckets);
				cell_count *= geometry.dim[k];
			}
			geometry.mesh_size = cell_count;

			CSR csr;
			AtomOrderPositions atoms;
			CellOrderPositions cell_positions;
			atoms.px.resize(n);  atoms.py.resize(n);  atoms.pz.resize(n);
			atoms.afx.resize(n); atoms.afy.resize(n); atoms.afz.resize(n);
			atoms.cell_of.resize(n);
			csr.offsets.assign(static_cast<size_t>(cell_count) + 1, 0u);
			csr.data.resize(n);

			for (size_t i = 0; i < n; ++i) {
				const PointType& point = data[i];
				const PointType pc = geometry.fracToCart * point;
				std::array<int32_t, 3> bucket{};
				for (int k = 0; k < 3; ++k) {
					if (!std::isfinite(point[k]) || !std::isfinite(pc[k]))
						throw std::invalid_argument("Spatial grid: nonfinite site");
					bucket[k] = static_cast<int32_t>(std::clamp(
						double(point[k]) * geometry.dim[k], 0., double(geometry.dim[k] - 1)));
				}
				atoms.px[i] = pc[0]; atoms.py[i] = pc[1]; atoms.pz[i] = pc[2];
				atoms.afx[i] = point[0]; atoms.afy[i] = point[1]; atoms.afz[i] = point[2];
				const uint32_t ci = static_cast<uint32_t>(
					(bucket[2] * geometry.dim[1] + bucket[1]) * geometry.dim[0] + bucket[0]);
				atoms.cell_of[i] = ci;
				++csr.offsets[ci + 1];
			}
			for (int32_t c = 0; c < cell_count; ++c)
				csr.offsets[c + 1] += csr.offsets[c];

			cell_positions.cx.resize(n);
			cell_positions.cy.resize(n);
			cell_positions.cz.resize(n);
			std::vector<uint32_t> cursor(csr.offsets.begin(), csr.offsets.end() - 1);
			for (size_t i = 0; i < n; ++i) {
				const uint32_t p = cursor[atoms.cell_of[i]]++;
				csr.data[p] = static_cast<LocalIdx>(i);
				cell_positions.cx[p] = atoms.px[i];
				cell_positions.cy[p] = atoms.py[i];
				cell_positions.cz[p] = atoms.pz[i];
			}

			geom_ = geometry;
			csr_ = std::move(csr);
			atoms_ = std::move(atoms);
			cell_pos_ = std::move(cell_positions);
			cfg_.cutoff = cutoff;
		}

		// ---- Integer helpers --------------------------------------------------
		static inline int32_t wrap_int(int32_t v, int32_t m) noexcept {
			if (v < 0)  return v + m;
			if (v >= m) return v - m;
			return v;
		}

		static inline int shift_dir(int32_t raw, int32_t m) noexcept {
			if (raw < 0)  return -1;
			if (raw >= m) return +1;
			return 0;
		}

		static inline int shift_code(int sx, int sy, int sz) noexcept {
			return (sx + 1) + (sy + 1) * 3 + (sz + 1) * 9;
		}
	}; 
} // namespace cpplib::geometry

template<class T>
struct std::hash<cpplib::geometry::Point<T>> {
	std::size_t operator()(const cpplib::geometry::Point<T>& s) const noexcept
	{
		std::size_t h1 = std::hash<T>{}(s[0]);
		std::size_t h2 = std::hash<T>{}(s[1]);
		std::size_t h3 = std::hash<T>{}(s[2]);
		return h1 ^ (h2 << 2) ^ (h3 << 4);
	}
};
