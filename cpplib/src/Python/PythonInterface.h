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

#define Py_LIMITED_API 0x030A0000
// The limited API uses release Python even when C++ assertions/CRT are Debug.
// Python 3.10's Windows header otherwise auto-links python310_d.lib.
#include <cstdlib>
#include <cstdio>
#include <cwchar>
#if defined(_MSC_VER) && defined(_DEBUG)
#  define CPPLIB_RESTORE_DEBUG
#  undef _DEBUG
#endif
#include <Python.h>
#ifdef CPPLIB_RESTORE_DEBUG
#  define _DEBUG 1
#  undef CPPLIB_RESTORE_DEBUG
#endif

#include <array>
#include <concepts>
#include <cstdint>
#include <list>
#include <utility>
#include <vector>

#include "../Classes/Bond.h"
#include "../Classes/Cluster.h"
#include "../Classes/Geometry.h"
#include "../Classes/Voronoi.h"

namespace py_util {

	template<std::integral I> inline PyObject* convert(I v);

	template<std::floating_point F> inline PyObject* convert(F v);
	inline PyObject* convert(const std::string& v);

	template<typename T> PyObject* convert(const std::vector<T>& vec);
	template<typename T, std::size_t N> inline PyObject* convert(const std::array<T, N>& arr);

	template <typename T> inline PyObject* convert(const cpplib::geometry::Point<T>& p);

	inline PyObject* convert(const cpplib::Bond& b);
	inline PyObject* convert(const cpplib::BondEx& b);

	inline PyObject* convert(const cpplib::cluster_detail::ClusterData& cd);

	template <typename Container, typename Fn> PyObject* convert_list(const Container&, Fn&&);

// ============================================================================
//  VoronoiFused converters
// ============================================================================

	inline PyObject* convert(const cpplib::voronoi::VoronoiFused::EdgeFused& e);

	inline PyObject* convert(const cpplib::voronoi::VoronoiFused::PolygonFused& p,
							 const cpplib::voronoi::VoronoiFused& vf);

	inline PyObject* convert(const cpplib::voronoi::VoronoiFused::PolyhedronFused& p,
							 const cpplib::voronoi::VoronoiFused& vf,
							 const cpplib::voronoi::MatrixType& cart_to_frac);

	inline PyObject* convert(const cpplib::voronoi::VoronoiFused& vf,
							 const cpplib::voronoi::MatrixType& cart_to_frac);

	inline bool add_to_dict(const char* key, PyObject* val, PyObject* dict) {
		if (!val) return false;
		if (PyDict_SetItemString(dict, key, val) != 0) [[unlikely]] {
			Py_DECREF(val);
			return false;
		}
		Py_DECREF(val);
		return true;
	}

	template<std::floating_point F> inline PyObject* convert(F v) {
		return PyFloat_FromDouble(static_cast<double>(v));
	}
	inline PyObject* convert(const std::string& v) {
		return PyUnicode_FromString(v.c_str());
	}
	template<std::integral I>
	inline PyObject* convert(I v) {
		if constexpr (std::is_same_v<I, bool>) {
			return PyBool_FromLong(static_cast<long>(v));
		} else if constexpr (std::is_unsigned_v<I>) {
			// (size_t, uint64_t)
			return PyLong_FromUnsignedLongLong(static_cast<unsigned long long>(v));
		} else {
			// (int, int64_t)
			return PyLong_FromLongLong(static_cast<long long>(v));
		}
	}

	template <typename T>
	inline PyObject* convert(const cpplib::geometry::Point<T>& p) {
		PyObject* tuple = PyTuple_New(3);
		if (!tuple) return nullptr;

		for (Py_ssize_t i = 0; i < 3; i++) {
			PyObject* val = convert(p[i]);
			if (!val) [[unlikely]] {
				Py_DECREF(tuple);
				return nullptr;
			}

			if (PyTuple_SetItem(tuple, i, val) != 0) [[unlikely]] {
				Py_DECREF(val);
				Py_DECREF(tuple);
				return nullptr;
			}
		}
		return tuple;
	}

	// (std::vector -> List)
	template<typename T>
	PyObject* convert(const std::vector<T>& vec) {
		Py_ssize_t n = static_cast<Py_ssize_t>(vec.size());
		PyObject* list = PyList_New(n);
		if (!list) return nullptr;
		for (Py_ssize_t i = 0; i < n; ++i) {
			PyObject* item = convert(vec[i]);
			if (!item) [[unlikely]] {
				Py_DECREF(list);
				return nullptr;
			}
			if (PyList_SetItem(list, i, item) != 0) [[unlikely]] {
				Py_DECREF(list);
				return nullptr;
			}
		}
		return list;
	}
	// (std::list -> List)
	template<typename T>
	PyObject* convert(const std::list<T>& l) {
		Py_ssize_t n = static_cast<Py_ssize_t>(l.size());
		PyObject* list = PyList_New(n);
		if (!list) return nullptr;
		int i = 0;
		for (const auto& e : l) {
			PyObject* item = convert(e);
			if (!item) [[unlikely]] {
				Py_DECREF(list);
				return nullptr;
			}
			if (PyList_SetItem(list, i, item) != 0) [[unlikely]] {
				Py_DECREF(list);
				return nullptr;
			}
			i++;
		}
		return list;
	}
	// (std::array -> List)
	template<typename T, std::size_t N>
	inline PyObject* convert(const std::array<T, N>& arr) {
		PyObject* list = PyList_New(static_cast<Py_ssize_t>(N));
		if (!list) return nullptr;

		for (std::size_t i = 0; i < N; ++i) {
			PyObject* item = convert(arr[i]);

			if (!item) [[unlikely]] {
				Py_DECREF(list);
				return nullptr;
			}

			if (PyList_SetItem(list, static_cast<Py_ssize_t>(i), item) != 0) [[unlikely]] {
				Py_DECREF(list);
				return nullptr;
			}
		}
		return list;
	}

	// (Bond -> Tuple(Int,Int))
	inline PyObject* convert(const cpplib::Bond& b) {
		return Py_BuildValue("(NN)", convert(b.first), convert(b.second));
	}
	// (BondEx -> Tuple(Int,Int))
	inline PyObject* convert(const cpplib::BondEx& b) {
		return Py_BuildValue("(NNN)", convert(b.first), convert(b.second), convert(b.length));
	}

	// (cluster_detail::ClusterData -> Dict)
	inline PyObject* convert(const cpplib::cluster_detail::ClusterData& cd) {
		auto N = static_cast<Py_ssize_t>(cd.indexes.size());
		PyObject* list = PyList_New(N);
		if (!list) return nullptr;

		for (Py_ssize_t i = 0; i < N; ++i) {
			PyObject* dict = PyDict_New();
			if (!dict) [[unlikely]] {
				Py_DECREF(list);
				return nullptr;
			}

			if (!add_to_dict("index", convert(cd.indexes[i]), dict) ||
				!add_to_dict("type", convert(cd.types[i]), dict) ||
				!add_to_dict("point_frac", convert(cd.points[i]), dict) ||
				!add_to_dict("symmref", convert(cd.symm_indexes[i]), dict) ||
				!add_to_dict("shift", convert(cd.shifts[i]), dict)) [[unlikely]] {
				Py_DECREF(list);
				Py_DECREF(dict);
				return nullptr;
			}

			if (PyList_SetItem(list, i, dict) != 0) [[unlikely]] {
				Py_DECREF(list);
				return nullptr;
			}
		}
		return list;
	}

	// ---------------------------------------------------------------------------
	//  Internal helpers for VoronoiFused
	// ---------------------------------------------------------------------------

	// Slice of uint32_t IDs -> Python list of ints.
	inline PyObject* convert_u32_slice(const std::vector<uint32_t>& data,
									   uint32_t offset,
									   uint16_t count) {
		if (offset > data.size() || count > data.size() - offset) {
            PyErr_SetString(PyExc_ValueError, "Invalid Voronoi slice");
            return nullptr;
        }
        PyObject* list = PyList_New(static_cast<Py_ssize_t>(count));
		if (!list) return nullptr;

		for (uint16_t i = 0; i < count; ++i) {
			PyObject* item = convert(data[offset + i]);
			if (!item) [[unlikely]] {
				Py_DECREF(list);
				return nullptr;
			}

			if (PyList_SetItem(list, static_cast<Py_ssize_t>(i), item) != 0) [[unlikely]] {
				Py_DECREF(list);
				return nullptr;
			}
		}
		return list;
	}

	// Slice of global vertex IDs into the Python result's vertex list.
	inline PyObject* convert_vertex_slice(
		const cpplib::voronoi::VoronoiFused& vf,
		const std::vector<uint32_t>& ids,
		uint32_t offset,
		uint16_t count)
	{
        if (offset > ids.size() || count > ids.size() - offset) {
            PyErr_SetString(PyExc_ValueError, "Invalid Voronoi vertex slice");
            return nullptr;
        }
        for (size_t i = 0; i < count; ++i) if (ids[offset+i] >= vf.vertices.size()) {
            PyErr_SetString(PyExc_ValueError, "Invalid Voronoi vertex index");
            return nullptr;
        }

		PyObject* list = PyList_New(static_cast<Py_ssize_t>(count));
		if (!list) return nullptr;

		for (uint16_t i = 0; i < count; ++i) {
			const uint32_t gid = ids[offset + i];
			PyObject* item = convert(gid);
			if (!item) [[unlikely]] {
				Py_DECREF(list);
				return nullptr;
			}

			if (PyList_SetItem(list, static_cast<Py_ssize_t>(i), item) != 0) [[unlikely]] {
				Py_DECREF(list);
				return nullptr;
			}
		}
		return list;
	}

	// Functional helper: Container -> List[ Fn(obj[i]) ]
	template <typename Container, typename Fn>
	PyObject* convert_list(const Container& c, Fn&& fn) {
		PyObject* list = PyList_New(static_cast<Py_ssize_t>(c.size()));
		if (!list) return nullptr;

		for (size_t i = 0; i < c.size(); ++i) {
			PyObject* item = fn(c[i]);
			if (!item) [[unlikely]] {
				Py_DECREF(list);
				return nullptr;
			}
			if (PyList_SetItem(list, static_cast<Py_ssize_t>(i), item) != 0) [[unlikely]] {
				Py_DECREF(list);
				return nullptr;
			}
		}
		return list;
	}



	// ---------------------------------------------------------------------------
	//  EdgeFused -> [v0, v1]
	// ---------------------------------------------------------------------------
	inline PyObject* convert(const cpplib::voronoi::VoronoiFused::EdgeFused& e) {
		PyObject* list = PyList_New(2);
		if (!list) return nullptr;

		PyObject* v0 = convert(e.v0);
		if (!v0) [[unlikely]] {
			Py_DECREF(list);
			return nullptr;
		}

		if (PyList_SetItem(list, 0, v0) != 0) [[unlikely]] {
			Py_DECREF(list);
			return nullptr;
		}

		PyObject* v1 = convert(e.v1);
		if (!v1) [[unlikely]] {
			Py_DECREF(list);
			return nullptr;
		}

		if (PyList_SetItem(list, 1, v1) != 0) [[unlikely]] {
			Py_DECREF(list);
			return nullptr;
		}

		return list;
	}

	// ---------------------------------------------------------------------------
	//  PolygonFused (CSR-aware) -> dict
	// ---------------------------------------------------------------------------
	inline PyObject* convert(const cpplib::voronoi::VoronoiFused::PolygonFused& p,
							 const cpplib::voronoi::VoronoiFused& vf)
	{
		PyObject* dict = PyDict_New();
		if (!dict) [[unlikely]] return nullptr;

		PyObject* vertices = convert_vertex_slice(
			vf, vf.poly_verts, p.vert_offset, p.vert_count);

		if (!vertices || !add_to_dict("vertices", vertices, dict)) [[unlikely]] {
			Py_DECREF(dict);
			return nullptr;
		}

		PyObject* edges = convert_u32_slice(
			vf.poly_edges, p.edge_offset, p.edge_count);

		if (!edges || !add_to_dict("edges", edges, dict)) [[unlikely]] {
			Py_DECREF(dict);
			return nullptr;
		}

		PyObject* atoms = PyList_New(2);
		if (!atoms) [[unlikely]] {
			Py_DECREF(dict);
			return nullptr;
		}

		PyObject* owner = convert(p.owner_atom);
		if (!owner) [[unlikely]] {
			Py_DECREF(atoms);
			Py_DECREF(dict);
			return nullptr;
		}

		if (PyList_SetItem(atoms, 0, owner) != 0) [[unlikely]] {
			Py_DECREF(atoms);
			Py_DECREF(dict);
			return nullptr;
		}

		PyObject* other = p.external_boundary ? Py_NewRef(Py_None) : convert(p.other_atom);
		if (!other) [[unlikely]] {
			Py_DECREF(atoms);
			Py_DECREF(dict);
			return nullptr;
		}

		if (PyList_SetItem(atoms, 1, other) != 0) [[unlikely]] {
			Py_DECREF(atoms);
			Py_DECREF(dict);
			return nullptr;
		}

		if (!add_to_dict("atoms", atoms, dict) ||
			!add_to_dict("shift", convert(p.other_shift.get_shift()), dict) ||
			!add_to_dict("area", convert(p.area), dict) ||
			!add_to_dict("solid_angle", convert(p.solid_angle), dict)) [[unlikely]]
		{
			Py_DECREF(dict);
			return nullptr;
		}

		return dict;
	}

	// ---------------------------------------------------------------------------
	//  PolyhedronFused (CSR-aware) -> dict
	// ---------------------------------------------------------------------------
	inline PyObject* convert(const cpplib::voronoi::VoronoiFused::PolyhedronFused& p,
							 const cpplib::voronoi::VoronoiFused& vf,
							 const cpplib::voronoi::MatrixType& cart_to_frac)
	{
		PyObject* dict = PyDict_New();
		if (!dict) [[unlikely]] return nullptr;

		PyObject* vertices = convert_vertex_slice(
			vf, vf.ph_verts, p.vert_offset, p.vert_count);

		if (!vertices || !add_to_dict("vertices", vertices, dict)) [[unlikely]] {
			Py_DECREF(dict);
			return nullptr;
		}

		PyObject* edges = convert_u32_slice(
			vf.ph_edges, p.edge_offset, p.edge_count);

		if (!edges || !add_to_dict("edges", edges, dict)) [[unlikely]] {
			Py_DECREF(dict);
			return nullptr;
		}

		PyObject* polygons = convert_u32_slice(
			vf.ph_polys, p.poly_offset, p.poly_count);

		if (!polygons || !add_to_dict("polygons", polygons, dict)) [[unlikely]] {
			Py_DECREF(dict);
			return nullptr;
		}

		if (!add_to_dict("center", convert(cart_to_frac * p.center), dict) ||
			!add_to_dict("volume", convert(p.volume), dict)) [[unlikely]]
		{
			Py_DECREF(dict);
			return nullptr;
		}

		return dict;
	}

	// ---------------------------------------------------------------------------
	//  VoronoiFused -> dict
	// ---------------------------------------------------------------------------
	inline PyObject* convert(const cpplib::voronoi::VoronoiFused& vf,
							 const cpplib::voronoi::MatrixType& cart_to_frac) {
		PyObject* dict = PyDict_New();
		if (!dict) [[unlikely]] return nullptr;

        // Convert and transfer one owned reference at a time. add_to_dict consumes
        // its argument on both success and failure; short-circuiting cannot leak
        // a list that has not yet been inserted.
        if (!add_to_dict("polygons", convert_list(vf.polygons,
                [&](const auto& p) { return convert(p, vf); }), dict) ||
            !add_to_dict("polyhedra", convert_list(vf.polyhedra,
                [&](const auto& p) { return convert(p, vf, cart_to_frac); }), dict) ||
            !add_to_dict("vertices", convert_list(vf.vertices,
                [&](const auto& p) { return convert(cart_to_frac * p); }), dict) ||
            !add_to_dict("edges", convert(vf.edges), dict)) {
            Py_DECREF(dict);
            return nullptr;
        }

		return dict;
	}

} // namespace py_util
