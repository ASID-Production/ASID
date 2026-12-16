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
#include <array>
#include <cmath>
#include <cstddef>
#include <concepts>
#include <filesystem>
#include <string>
#include <regex>
#include <tuple>
#include <thread>
#include <utility>
#include <vector>

#include "../Functions/Functions.h"
#include "../BaseHeaders/BaseTypes.h"
#include "../BaseHeaders/Currents.h"
#include "../BaseHeaders/DebugMes.h"
#include "../Classes/BaderOperator.h"
#include "../Classes/QtaimPipeline.h"
#include "../Classes/Cluster.h"
#include "../Classes/Distances.h"
#include "../Classes/FindMolecules.h"
#include "../Classes/Geometry.h"
#include "../Classes/MoleculeGraph.h"
#include "../Classes/SearchGraph.h"
#include "../Classes/Voronoi.h"
#include "../Python/PythonInterface.h"


using namespace cpplib;
using namespace cpplib::currents;
using namespace cpplib::basic_types;
using PointType = cpplib::FAM_Cell::PointType;

enum class ErrorState {
	OK = 0,
	UnknownError,
};
[[noreturn]] static void invalid_python_input(PyObject* exception, const char* message) {
    if (!PyErr_Occurred()) PyErr_SetString(exception, message);
    throw std::invalid_argument(message);
}
static double finite_python_number(PyObject* object) {
    const double value = PyFloat_AsDouble(object);
    if (PyErr_Occurred()) invalid_python_input(PyExc_TypeError, "Expected a number");
    if (!std::isfinite(value)) invalid_python_input(PyExc_ValueError, "Numbers must be finite");
    return value;
}
struct Prepare_WC {
    std::vector<cpplib::basic_types::AtomTypeBase> types;
    std::vector<cpplib::geometry::Point<FloatingPointType>> points;
    explicit Prepare_WC(PyObject* tuples) { parse<false>(tuples); }
    Prepare_WC(PyObject* tuples, std::true_type) { parse<true>(tuples); }
private:
    template <bool Validate>
    void parse(PyObject* tuples) {
        // Stable ABI accessors perform their own type/index checks. The fast path
        // assumes the documented shape and checks only the final conversion error.
        if constexpr (Validate) {
            if (!PyList_Check(tuples)) invalid_python_input(PyExc_TypeError, "atoms must be a list");
        }
        const auto count = PyList_Size(tuples);
        if (count < 0) invalid_python_input(PyExc_TypeError, "atoms must be a list");
        types.reserve(static_cast<size_t>(count)); points.reserve(static_cast<size_t>(count));
        for (Py_ssize_t i = 0; i < count; ++i) {
            PyObject* atom = PyList_GetItem(tuples,i);
            if (!atom) invalid_python_input(PyExc_TypeError, "Atom list changed during conversion");
            if constexpr (Validate) {
                if (!PyTuple_Check(atom) || PyTuple_Size(atom) != 4)
                    invalid_python_input(PyExc_TypeError, "Each atom must be a (type, x, y, z) tuple");
            }
            // Numeric conversion can execute Python and remove this tuple from the list.
            Py_INCREF(atom);
            const std::unique_ptr<PyObject, decltype(&Py_DecRef)> owned_atom(atom, Py_DecRef);
            const long type = PyLong_AsLong(PyTuple_GetItem(atom,0));
            if constexpr (Validate) {
                if (PyErr_Occurred()) invalid_python_input(PyExc_TypeError, "Atom type must be an integer");
                if (type <= 0 || type > static_cast<long>(Distances::MAX_TYPE))
                    invalid_python_input(PyExc_ValueError, "Atom type is outside the supported range");
            }
            types.push_back(static_cast<AtomTypeBase>(type));
            if constexpr (Validate) {
                const auto x=finite_python_number(PyTuple_GetItem(atom,1));
                const auto y=finite_python_number(PyTuple_GetItem(atom,2));
                const auto z=finite_python_number(PyTuple_GetItem(atom,3));
                points.emplace_back(x,y,z);
            } else {
                const auto x=PyFloat_AsDouble(PyTuple_GetItem(atom,1));
                const auto y=PyFloat_AsDouble(PyTuple_GetItem(atom,2));
                const auto z=PyFloat_AsDouble(PyTuple_GetItem(atom,3));
                points.emplace_back(x,y,z);
            }
        }
        if (PyErr_Occurred()) invalid_python_input(PyExc_TypeError, "Invalid atom values");
    }
};
struct Prepare_IC : public Prepare_WC {
    std::array<cpplib::basic_types::FloatingPointType,6> cell;
    std::vector<const char*> symm;
    std::vector<std::string> symm_storage;
    Prepare_IC(PyObject* ocell, PyObject* osymm, PyObject* tuples) : Prepare_WC(tuples, std::true_type{}) {
        if (!PyList_Check(ocell) || PyList_Size(ocell) != 6)
            invalid_python_input(PyExc_TypeError, "cell must be a list of six numbers");
        for (Py_ssize_t i=0;i<6;++i) cell[i]=finite_python_number(PyList_GetItem(ocell,i));
        for (int i=0;i<3;++i) if (!(cell[i]>0) || !(cell[i+3]>0 && cell[i+3]<180))
            invalid_python_input(PyExc_ValueError, "Cell lengths and angles are invalid");
        const double ca=std::cos(geometry::GradtoRad(cell[3]));
        const double cb=std::cos(geometry::GradtoRad(cell[4]));
        const double cg=std::cos(geometry::GradtoRad(cell[5]));
        if (!(1+2*ca*cb*cg-ca*ca-cb*cb-cg*cg>0))
            invalid_python_input(PyExc_ValueError, "Cell must have positive volume");
        if (!PyList_Check(osymm)) invalid_python_input(PyExc_TypeError, "symm must be a list of strings");
        const auto count=PyList_Size(osymm);
        if (count<0) invalid_python_input(PyExc_TypeError, "Invalid symmetry list");
        symm.reserve(static_cast<size_t>(count));
        symm_storage.reserve(static_cast<size_t>(count));
        // Match exactly three bounded affine expressions before the legacy parser,
        // which assumes commas and uses signed int arithmetic for numeric terms.
        static const std::string term=R"((?:[xyzXYZ]|[0-9]{1,8}(?:/[1-9][0-9]{0,7})?|[0-9]{0,7}\.[0-9]{1,8}))";
        static const std::string expression="[+-]?"+term+"(?:[+-]"+term+")*";
        static const std::regex pattern("^"+expression+","+expression+","+expression+"$");
        for (Py_ssize_t i=0;i<count;++i) {
            PyObject* item=PyList_GetItem(osymm,i);
            if (!item || !PyUnicode_Check(item)) invalid_python_input(PyExc_TypeError,"Symmetry must be a string");
            Py_ssize_t size=0;
            const char* text=PyUnicode_AsUTF8AndSize(item,&size);
            if (!text) invalid_python_input(PyExc_UnicodeError,"Cannot encode symmetry");
            std::string compact;
            int digits=0;
            for (Py_ssize_t j=0;j<size;++j) {
                const char ch=text[j];
                if (ch==' ' || ch=='\t' || ch=='\'' || ch=='"') continue;
                if (ch>='0' && ch<='9') {
                    if (++digits>8) invalid_python_input(PyExc_ValueError,"Symmetry number is too large");
                } else if (ch!='.') digits=0;
                compact+=ch;
                if (compact.size() > 256)
                    invalid_python_input(PyExc_ValueError, "Symmetry expression is too long");
            }
            if (!std::regex_match(compact,pattern)) invalid_python_input(PyExc_ValueError,"Invalid symmetry expression");
            symm_storage.push_back(std::move(compact));
            symm.push_back(symm_storage.back().c_str());
        }
    }
};

static std::filesystem::path python_module_directory(PyObject* self) {
    std::unique_ptr<PyObject, decltype(&Py_DecRef)> file(PyObject_GetAttrString(self, "__file__"), Py_DecRef);
    if (!file) throw std::runtime_error("Cannot determine cpplib Python module path");
    if (!PyUnicode_Check(file.get())) throw std::runtime_error("cpplib Python module __file__ is not a string");
    Py_ssize_t size = 0;
    const char* filename = PyUnicode_AsUTF8AndSize(file.get(), &size);
    if (!filename) throw std::runtime_error("Cannot read cpplib Python module path");
    const auto module_file = std::filesystem::u8path(filename, filename + size);
    if (module_file.empty()) throw std::runtime_error("cpplib Python module path is empty");
    return std::filesystem::absolute(module_file).parent_path();
}

inline static const Distances& useDistances(PyObject* self) {
    if (Distances::exists()) return Distances::instance();
	const auto module_directory = python_module_directory(self);
	set_module_directory(module_directory);
	return Distances::instance(module_directory / "BondLength.ini");
}

inline static const ElectronDensity& useElectronDensity(PyObject* self) {
    if (ElectronDensity::exists()) return ElectronDensity::instance();
	const auto module_directory = python_module_directory(self);
	set_module_directory(module_directory);
	return ElectronDensity::instance(module_directory / "ED.txt");
}

template <PyObject* (*Entry)(PyObject*, PyObject*)>
static PyObject* python_entry(PyObject* self, PyObject* args) noexcept {
	try {
		return Entry(self, args);
	} catch (const std::exception& e) {
		if (!PyErr_Occurred()) PyErr_SetString(PyExc_RuntimeError, e.what());
	} catch (...) {
		if (!PyErr_Occurred()) PyErr_SetString(PyExc_RuntimeError, "Unknown C++ exception in cpplib");
	}
	return nullptr;
}

template <PyObject* (*Entry)(PyObject*, PyObject*, PyObject*)>
static PyObject* python_keyword_entry(PyObject* self, PyObject* args, PyObject* kwargs) noexcept {
    try {
        return Entry(self, args, kwargs);
    } catch (const std::exception& e) {
        if (!PyErr_Occurred()) PyErr_SetString(PyExc_RuntimeError, e.what());
    } catch (...) {
        if (!PyErr_Occurred()) PyErr_SetString(PyExc_RuntimeError, "Unknown C++ exception in cpplib");
    }
    return nullptr;
}

template <char times>
static std::array<std::pair<cpplib::basic_types::FloatingPointType, cpplib::basic_types::FloatingPointType>, times> FindDParamsParse(PyObject* self, PyObject* oparams, const std::array<int, times + 1> type, char& d) {
	std::array<std::pair<cpplib::basic_types::FloatingPointType, cpplib::basic_types::FloatingPointType>, times> value;
	for (char i = 0; i < times; i++, d += 2) {
		value[i].first = static_cast<cpplib::basic_types::FloatingPointType>(PyFloat_AsDouble(PyList_GetItem(oparams, d)));
		value[i].second = static_cast<cpplib::basic_types::FloatingPointType>(PyFloat_AsDouble(PyList_GetItem(oparams, d + 1)));

		if (value[i].first == 0 || value[i].second == 0) {
			const auto& distances = useDistances(self);
			if (value[i].first == 0) {
				value[i].first = distances.minDistance(static_cast<cpplib::basic_types::AtomTypeBase>(type[i]), static_cast<cpplib::basic_types::AtomTypeBase>(type[i + 1]));
			}

			if (value[i].second == 0) {
				value[i].second = distances.maxDistance(static_cast<cpplib::basic_types::AtomTypeBase>(type[i]), static_cast<cpplib::basic_types::AtomTypeBase>(type[i + 1]));
			}
		}
	}
	return value;
}
template <char times>
static std::array<std::pair<cpplib::basic_types::FloatingPointType, cpplib::basic_types::FloatingPointType>, times> FindATParamsParse(PyObject* oparams, char& d) {
	std::array<std::pair<cpplib::basic_types::FloatingPointType, cpplib::basic_types::FloatingPointType>, times> value;
	for (char i = 0; i < times; i++, d += 2)
	{
		value[i].first = static_cast<cpplib::basic_types::FloatingPointType>(PyFloat_AsDouble(PyList_GetItem(oparams, d)));
		value[i].second = static_cast<cpplib::basic_types::FloatingPointType>(PyFloat_AsDouble(PyList_GetItem(oparams, d + 1)));
	}
	return value;
}
// Internal handlers retain C++ linkage so /EHsc catches their exceptions.
namespace {

	inline static ErrorState pyListToVectorFloat(PyObject* plist, std::vector<cpplib::basic_types::FloatingPointType>* pret) {
		const Py_ssize_t s = PyList_Size(plist);
		std::vector<cpplib::basic_types::FloatingPointType>& ret = *pret;
		ret.resize(s);
		for (Py_ssize_t i = 0; i < s; i++) {
			ret[i] = static_cast<cpplib::basic_types::FloatingPointType>(PyFloat_AsDouble(PyList_GetItem(plist, i)));
		}
		return ErrorState::OK;
	}
	inline static ErrorState pyListToVectorCurPoint(PyObject* plist, std::vector<PointType>* retp) {
		std::vector<PointType>& ret = *retp;
		const Py_ssize_t s = PyList_Size(plist);
		ret.reserve(s);
		for (Py_ssize_t i = 0; i < s; i += 3) {
			ret.emplace_back(static_cast<FloatingPointType>(PyFloat_AsDouble(PyList_GetItem(plist, i))),
							 static_cast<FloatingPointType>(PyFloat_AsDouble(PyList_GetItem(plist, i + 1))),
							 static_cast<FloatingPointType>(PyFloat_AsDouble(PyList_GetItem(plist, i + 2))));
		}
		return ErrorState::OK;
	}

	inline static ErrorState pyListToVectorCharP(PyObject* plist, std::vector<const char*>* pret) {

		std::vector<const char*>& ret = *pret;
		const Py_ssize_t s = PyList_Size(plist);
		ret.resize(s);
		for (Py_ssize_t i = 0; i < s; i++) {
			Py_ssize_t us;
			ret[i] = PyUnicode_AsUTF8AndSize(PyList_GetItem(plist, i), &us);
		}
		return ErrorState::OK;
	}
	inline static ErrorState pyTXYZparse(PyObject* o_list, std::vector<AtomTypeBase>* types, std::vector<PointType>* points) {
		Py_ssize_t s = PyList_Size(o_list);
		types->clear();
		types->reserve(static_cast<int>(s));
		points->clear();
		points->reserve(static_cast<int>(s));

		for (Py_ssize_t i = 0; i < s; i++) {
			PyObject* o_tuple = PyList_GetItem(o_list, i);
			types->push_back(static_cast<AtomTypeBase>(PyLong_AsLong(PyTuple_GetItem(o_tuple, 0))));
			points->emplace_back(static_cast<cpplib::basic_types::FloatingPointType>(PyFloat_AsDouble(PyTuple_GetItem(o_tuple, 1))),
								 static_cast<cpplib::basic_types::FloatingPointType>(PyFloat_AsDouble(PyTuple_GetItem(o_tuple, 2))),
								 static_cast<cpplib::basic_types::FloatingPointType>(PyFloat_AsDouble(PyTuple_GetItem(o_tuple, 3))));
		}
		return ErrorState::OK;
	}
	// Python section
	static PyObject* cpplib_GenBonds(PyObject* self, PyObject* arg) {
		const auto& distances = useDistances(self);
		Prepare_WC all(arg);

		FAM_Struct famstr(std::move(all.types), std::move(all.points));
		std::string errM;
		auto&& bonds = famstr.findBonds(distances, errM, [](const PointType& p1, const PointType& p2) {return (p1 - p2).r(); }).first;

		PyObject* lst = py_util::convert(bonds);
		return Py_BuildValue("{s:N}",
							 "bonds", lst);
	}
	static PyObject* cpplib_GenBondsEx(PyObject* self, PyObject* arg) {
		const auto& distances = useDistances(self);
		Prepare_WC all(arg);
		FAM_Struct famstr(std::move(all.types), std::move(all.points));
		std::string errM;
		// TODO: Don't use famstr anymore
		auto&& bonds = famstr.findBondsEx(distances, errM, [](const PointType& p1, const PointType& p2) {return (p1 - p2).r(); }).first;

		PyObject* lst = py_util::convert(bonds);
		return Py_BuildValue("{s:N}",
							 "bonds", lst);
	}

	static PyObject* cpplib_SearchMain(PyObject* self, PyObject* args) {
		const char* search = NULL;
		PyObject* o = NULL;
		int np = 0;
		int exact = 0;
		if (!PyArg_ParseTuple(args, "sOip", &search, &o, &np, &exact)) {
			return nullptr;
		}
		std::vector< const char*> data; pyListToVectorCharP(o, &data);
		const auto ret = SearchMain(search, std::move(data), np, (exact != 0));
		return py_util::convert(ret);
	}
	static PyObject* cpplib_CompareGraph(PyObject* self, PyObject* args) {
		const char* s1 = NULL;
		const char* s2 = NULL;
		int b = 0;
		if (!PyArg_ParseTuple(args, "ssp", &s1, &s2, &b)) {
			return nullptr;
		}
		if (CompareGraph(s1, s2, (b != 0))) {
			Py_RETURN_TRUE;
		} else {
			Py_RETURN_FALSE;
		}
	}

	static PyObject* cpplib_FindMoleculesInCell(PyObject* self, PyObject* args) {
		// TODO: Repair memory leaks!
		useDistances(self);
		PyObject* ocell = NULL;
		PyObject* osymm = NULL;
		PyObject* otuple = NULL;
		if (!PyArg_ParseTuple(args, "OOO", &ocell, &osymm, &otuple)) {
			return nullptr;
		}

		Prepare_IC all(ocell, osymm, otuple);

		auto [graph, error, ret] = FindMoleculesInCell(all.cell, all.symm, all.types, all.points);
		PyObject* o_xyz_block = PyList_New(0);

		for (const auto& [atoms, id, bonds] : ret) {
			PyObject* o_molecule = PyList_New(0);
			for (auto& [point, type] : atoms) {
				PyObject* o_atom = Py_BuildValue("{s:f,s:f,s:f,s:l}",
												 "x", float(point[0]),
												 "y", float(point[1]),
												 "z", float(point[2]),
												 "init_idx", long(id));
				PyList_Append(o_molecule, o_atom);
			}
			PyObject* o_bonds = PyList_New(0);
			for (const auto& bond : bonds) {
				PyObject* o_bond1 = Py_BuildValue("(ii)", int(bond.first), int(bond.second));
				PyList_Append(o_bonds, o_bond1);
			}

			PyList_Append(o_xyz_block, Py_BuildValue("{s:l,s:O,s:O}",
													 "count", long(id),
													 "atoms", o_molecule,
													 "bonds", o_bonds));
		}
		return Py_BuildValue("{s:s,s:s,s:O}",
							 "graph_str", graph.c_str(),
							 "error_str", error.c_str(),
							 "xyz_block", o_xyz_block);
	}
	static PyObject* cpplib_FindMoleculesWithoutCell(PyObject* self, PyObject* otuple) {
		// TODO: Repair memory leaks!
		useDistances(self);

		Prepare_WC all(otuple);

		auto ret = FindMoleculesWithoutCell(all.types, all.points);
		PyObject* o_xyz_block = PyList_New(0);

		for (auto& mol : std::get<2>(ret)) {
			PyObject* o_molecule = PyList_New(0);
			for (auto& atom : std::get<0>(mol)) {
				PyObject* o_atom = Py_BuildValue("{s:f,s:f,s:f,s:l}",
												 "x", cpplib::basic_types::FloatingPointType(std::get<0>(atom)[0]),
												 "y", cpplib::basic_types::FloatingPointType(std::get<0>(atom)[1]),
												 "z", cpplib::basic_types::FloatingPointType(std::get<0>(atom)[2]),
												 "init_idx", long(std::get<1>(atom)));
				PyList_Append(o_molecule, o_atom);
			}
			PyObject* o_bonds = PyList_New(0);
			for (auto& bond : std::get<2>(mol)) {
				PyObject* o_bond1 = Py_BuildValue("(ii)", int(bond.first), int(bond.second));
				PyList_Append(o_bonds, o_bond1);
			}

			PyList_Append(o_xyz_block, Py_BuildValue("{s:l,s:O,s:O}",
													 "count", long(std::get<1>(mol)),
													 "atoms", o_molecule,
													 "bonds", o_bonds));
		}
		return Py_BuildValue("{s:s,s:s,s:O}",
							 "graph_str", std::get<0>(ret).c_str(),
							 "error_str", std::get<1>(ret).c_str(),
							 "xyz_block", o_xyz_block);
	}

	static PyObject* cpplib_GenSymm(PyObject* self, PyObject* args) {
		// TODO: Repair memory leaks!
		PyObject* osymm = NULL;
		PyObject* otuples = NULL;
		std::byte flags;

		if (!PyArg_ParseTuple(args, "OBO", &otuples, &flags, &osymm)) {
			return nullptr;
		}
		bool movetocell = (flags & std::byte(1)) != std::byte(0);
		bool movemasstocell = (flags & std::byte(2)) != std::byte(0);

		Prepare_WC all(otuples);
		std::vector<const char*> nsymm; pyListToVectorCharP(osymm, &nsymm);
		std::vector<geometry::Symm<FloatingPointType>> symm;
		const size_t ss = nsymm.size();
		for (size_t i = 0; i < ss; i++) {
			symm.emplace_back(nsymm[i]);
		}

		// Move center of mass to cell
		const auto s_points = all.points.size();
		const auto sf_points = static_cast<FloatingPointType>(s_points);
		if (movemasstocell) {
			PointType centerofmass(0, 0, 0);
			for (size_t i = 0; i < s_points; i++) {
				centerofmass += all.points[i];
			}
			centerofmass /= sf_points;
			PointType ceilmass(std::ceil(centerofmass[0]),
							   std::ceil(centerofmass[1]),
							   std::ceil(centerofmass[2]));

			for (size_t i = 0; i < ss; i++) {
				PointType movedcenter = symm[i].GenSymm(centerofmass);
				PointType ceilmoved(std::ceil(movedcenter[0]),
									std::ceil(movedcenter[1]),
									std::ceil(movedcenter[2]));
				symm[i].point += ceilmass - ceilmoved;
			}
		}

		FAM_Struct famstr(std::move(all.types), std::move(all.points));
		FAM_Cell fcell(FAM_Cell::base(32, 32, 32, 90, 90, 90, true));
		WITH_LOG_M(fcell, GenerateSymm, famstr, symm, movetocell, true);

		for (Py_ssize_t i = s_points; i < famstr.sizePoints; i++) {
			PyList_Append(otuples, Py_BuildValue("(Ifff)",
												 static_cast<unsigned int>(famstr.types[std::get<0>(famstr.parseIndex[i])]),
												 static_cast<cpplib::basic_types::FloatingPointType>(famstr.points[i][0]),
												 static_cast<cpplib::basic_types::FloatingPointType>(famstr.points[i][1]),
												 static_cast<cpplib::basic_types::FloatingPointType>(famstr.points[i][2])));
		}
		Py_INCREF(otuples);
		return otuples;
	}

	static PyObject* cpplib_FindDistanceIC(PyObject* self, PyObject* args) {

		PyObject* ocell = NULL;
		PyObject* osymm = NULL;
		PyObject* otuples = NULL;
		PyObject* oparams = NULL;

		if (!PyArg_ParseTuple(args, "OOOO", &ocell, &osymm, &otuples, &oparams)) {
			return nullptr;
		}
		Prepare_IC all(ocell, osymm, otuples);

		const std::array<int, 2> type{static_cast<int>(PyLong_AsLong(PyList_GetItem(oparams, 0))),
										static_cast<int>(PyLong_AsLong(PyList_GetItem(oparams, 1)))};
		char d = 2;
		auto value = FindDParamsParse<1>(self, oparams, type, d);

		auto res = WITH_LOG(FindDistanceIC, all.cell, all.symm, all.types, all.points, type, value[0]);

		auto res_s = res.size();
		PyObject* lst = PyList_New(0);
		for (size_t i = 0; i < res_s; i++) {
			PyList_Append(lst, Py_BuildValue("(IIf)",
											 static_cast<unsigned int>(std::get<0>(res[i])),
											 static_cast<unsigned int>(std::get<1>(res[i])),
											 static_cast<float>(std::get<2>(res[i]))));
		}
		return Py_BuildValue("{s:O}", "distances", lst);
	}
	static PyObject* cpplib_FindDistanceWC(PyObject* self, PyObject* args) {
		PyObject* otuples = NULL;
		PyObject* oparams = NULL;
		if (!PyArg_ParseTuple(args, "OO", &otuples, &oparams)) {
			return nullptr;
		}
		Prepare_WC all(otuples);

		const std::array<int, 2> type{static_cast<int>(PyLong_AsLong(PyList_GetItem(oparams, 0))),
										static_cast<int>(PyLong_AsLong(PyList_GetItem(oparams, 1)))};
		char d = 2;
		auto value = FindDParamsParse<1>(self, oparams, type, d);


		auto res = FindDistanceWC(all.types, all.points, type, value[0]);

		auto res_s = res.size();
		PyObject* lst = PyList_New(0);
		for (size_t i = 0; i < res_s; i++) {
			PyList_Append(lst, Py_BuildValue("(IIf)",
											 static_cast<unsigned int>(std::get<0>(res[i])),
											 static_cast<unsigned int>(std::get<1>(res[i])),
											 static_cast<float>(std::get<2>(res[i]))));
		}
		return Py_BuildValue("{s:O}", "distances", lst);
	}

	static PyObject* cpplib_FindAngleIC(PyObject* self, PyObject* args) {
		PyObject* ocell = NULL;
		PyObject* osymm = NULL;
		PyObject* otuples = NULL;
		PyObject* oparams = NULL;
		if (!PyArg_ParseTuple(args, "OOOO", &ocell, &osymm, &otuples, &oparams)) {
			return nullptr;
		}
		Prepare_IC all(ocell, osymm, otuples);

		const std::array<int, 3> type{static_cast<int>(PyLong_AsLong(PyList_GetItem(oparams, 0))),
										static_cast<int>(PyLong_AsLong(PyList_GetItem(oparams, 1))),
										static_cast<int>(PyLong_AsLong(PyList_GetItem(oparams, 2)))};
		char d = type.size();
		auto value_d = FindDParamsParse<2>(self, oparams, type, d);
		auto value_a = FindATParamsParse<1>(oparams, d);


		auto res = FindAngleIC(all.cell, all.symm, all.types, all.points, type, value_d, value_a[0]);

		auto res_s = res.size();
		PyObject* lst = PyList_New(0);
		for (size_t i = 0; i < res_s; i++) {
			PyList_Append(lst, Py_BuildValue("(IIIf)",
											 static_cast<unsigned int>(std::get<0>(res[i])),
											 static_cast<unsigned int>(std::get<1>(res[i])),
											 static_cast<unsigned int>(std::get<2>(res[i])),
											 static_cast<float>(cpplib::geometry::RadtoGrad(std::get<3>(res[i])))));
		}
		return Py_BuildValue("{s:O}", "angles", lst);
	}
	static PyObject* cpplib_FindAngleWC(PyObject* self, PyObject* args) {
		PyObject* otuples = NULL;
		PyObject* oparams = NULL;
		if (!PyArg_ParseTuple(args, "OO", &otuples, &oparams)) {
			return nullptr;
		}

		Prepare_WC all(otuples);

		const std::array<int, 3> type{static_cast<int>(PyLong_AsLong(PyList_GetItem(oparams, 0))),
									   static_cast<int>(PyLong_AsLong(PyList_GetItem(oparams, 1))),
									   static_cast<int>(PyLong_AsLong(PyList_GetItem(oparams, 2)))};
		char d = type.size();
		auto value_d = FindDParamsParse<2>(self, oparams, type, d);
		auto value_a = FindATParamsParse<1>(oparams, d);


		auto res = FindAngleWC(all.types, all.points, type, value_d, value_a[0]);

		auto res_s = res.size();
		PyObject* lst = PyList_New(0);
		for (size_t i = 0; i < res_s; i++) {
			PyList_Append(lst, Py_BuildValue("(IIIf)",
											 static_cast<unsigned int>(std::get<0>(res[i])),
											 static_cast<unsigned int>(std::get<1>(res[i])),
											 static_cast<unsigned int>(std::get<2>(res[i])),
											 static_cast<float>(cpplib::geometry::RadtoGrad(std::get<3>(res[i])))));
		}
		return Py_BuildValue("{s:O}", "angles", lst);
	}
	static PyObject* cpplib_FindTorsionIC(PyObject* self, PyObject* args) {

		PyObject* ocell = NULL;
		PyObject* osymm = NULL;
		PyObject* otuples = NULL;
		PyObject* oparams = NULL;
		if (!PyArg_ParseTuple(args, "OOOO", &ocell, &osymm, &otuples, &oparams)) {
			return nullptr;
		}

		Prepare_IC all(ocell, osymm, otuples);

		const std::array<int, 4> type{static_cast<int>(PyLong_AsLong(PyList_GetItem(oparams, 0))),
										static_cast<int>(PyLong_AsLong(PyList_GetItem(oparams, 1))),
										static_cast<int>(PyLong_AsLong(PyList_GetItem(oparams, 2))),
										static_cast<int>(PyLong_AsLong(PyList_GetItem(oparams, 3)))};

		char d = type.size();
		auto value_d = FindDParamsParse<3>(self, oparams, type, d);
		auto value_a = FindATParamsParse<2>(oparams, d);
		auto value_t = FindATParamsParse<2>(oparams, d);

		auto res = WITH_LOG(FindTorsionIC, all.cell, all.symm, all.types, all.points, type, value_d, value_a, value_t[0]);

		auto res_s = res.size();
		PyObject* lst = PyList_New(0);
		for (size_t i = 0; i < res_s; i++) {
			PyList_Append(lst, Py_BuildValue("(IIIIf)",
											 static_cast<unsigned int>(std::get<0>(res[i])),
											 static_cast<unsigned int>(std::get<1>(res[i])),
											 static_cast<unsigned int>(std::get<2>(res[i])),
											 static_cast<unsigned int>(std::get<3>(res[i])),
											 static_cast<cpplib::basic_types::FloatingPointType>(cpplib::geometry::RadtoGrad(std::get<4>(res[i])))));
		}
		return Py_BuildValue("{s:O}", "tors", lst);
	}
	static PyObject* cpplib_FindTorsionWC(PyObject* self, PyObject* args) {

		PyObject* otuples = NULL;
		PyObject* oparams = NULL;
		if (!PyArg_ParseTuple(args, "OO", &otuples, &oparams)) {
			return nullptr;
		}

		Prepare_WC all(otuples);

		const std::array<int, 4> type{static_cast<int>(PyLong_AsLong(PyList_GetItem(oparams, 0))),
										static_cast<int>(PyLong_AsLong(PyList_GetItem(oparams, 1))),
										static_cast<int>(PyLong_AsLong(PyList_GetItem(oparams, 2))),
										static_cast<int>(PyLong_AsLong(PyList_GetItem(oparams, 3)))};

		char d = type.size();
		auto value_d = FindDParamsParse<3>(self, oparams, type, d);
		auto value_a = FindATParamsParse<2>(oparams, d);
		auto value_t = FindATParamsParse<2>(oparams, d);

		auto res = FindTorsionWC(all.types, all.points, type, value_d, value_a, value_t[0]);

		auto res_s = res.size();
		PyObject* lst = PyList_New(0);
		for (size_t i = 0; i < res_s; i++) {
			PyList_Append(lst, Py_BuildValue("(IIIIf)",
											 static_cast<unsigned int>(std::get<0>(res[i])),
											 static_cast<unsigned int>(std::get<1>(res[i])),
											 static_cast<unsigned int>(std::get<2>(res[i])),
											 static_cast<unsigned int>(std::get<3>(res[i])),
											 static_cast<float>(cpplib::geometry::RadtoGrad(std::get<4>(res[i])))));
		}
		return Py_BuildValue("{s:O}", "tors", lst);
	}
	static PyObject* cpplib_FindDAT_IC(PyObject* self, PyObject* args) {

		PyObject* ocell = NULL;
		PyObject* osymm = NULL;
		PyObject* otuples = NULL;
		if (!PyArg_ParseTuple(args, "OOO", &ocell, &osymm, &otuples)) {
			return nullptr;
		}
		useDistances(self);
		Prepare_IC all(ocell, osymm, otuples);

		auto dat = FindDAT_IC(all.cell, all.symm, all.types, all.points);
		auto& datdist = std::get<0>(dat);
		auto& datang = std::get<1>(dat);
		auto& dattor = std::get<2>(dat);
		PyObject* ret = PyDict_New();

		PyObject* list_d = PyList_New(0);
		for (size_t i = 0; i < datdist.size(); i++) {
			PyList_Append(list_d, Py_BuildValue("(IIf)",
												static_cast<unsigned int>(std::get<0>(datdist[i])),
												static_cast<unsigned int>(std::get<1>(datdist[i])),
												static_cast<float>(std::get<2>(datdist[i]))));
		}
		PyDict_SetItemString(ret, "bonds", list_d);

		PyObject* list_a = PyList_New(0);
		for (size_t i = 0; i < datang.size(); i++) {
			PyList_Append(list_a, Py_BuildValue("(IIIf)",
												static_cast<unsigned int>(std::get<0>(datang[i])),
												static_cast<unsigned int>(std::get<1>(datang[i])),
												static_cast<unsigned int>(std::get<2>(datang[i])),
												static_cast<float>(cpplib::geometry::RadtoGrad(std::get<3>(datang[i])))));
		}
		PyDict_SetItemString(ret, "angles", list_a);

		PyObject* list_t = PyList_New(0);
		for (size_t i = 0; i < dattor.size(); i++) {
			PyList_Append(list_t, Py_BuildValue("(IIIIf)",
												static_cast<unsigned int>(std::get<0>(dattor[i])),
												static_cast<unsigned int>(std::get<1>(dattor[i])),
												static_cast<unsigned int>(std::get<2>(dattor[i])),
												static_cast<unsigned int>(std::get<3>(dattor[i])),
												static_cast<float>(cpplib::geometry::RadtoGrad(std::get<4>(dattor[i])))));
		}
		PyDict_SetItemString(ret, "tors", list_t);

		return ret;
	}
	static PyObject* cpplib_FindDAT_WC(PyObject* self, PyObject* otuples) {
		useDistances(self);

		Prepare_WC all(otuples);

		auto dat = FindDAT_WC(all.types, all.points);
		auto& datdist = std::get<0>(dat);
		auto& datang = std::get<1>(dat);
		auto& dattor = std::get<2>(dat);
		PyObject* ret = PyDict_New();

		PyObject* list_d = PyList_New(0);
		for (size_t i = 0; i < datdist.size(); i++) {
			PyList_Append(list_d, Py_BuildValue("(IIf)",
												static_cast<unsigned int>(std::get<0>(datdist[i])),
												static_cast<unsigned int>(std::get<1>(datdist[i])),
												static_cast<float>(std::get<2>(datdist[i]))));
		}
		PyDict_SetItemString(ret, "bonds", list_d);

		PyObject* list_a = PyList_New(0);
		for (size_t i = 0; i < datang.size(); i++) {
			PyList_Append(list_a, Py_BuildValue("(IIIf)",
												static_cast<unsigned int>(std::get<0>(datang[i])),
												static_cast<unsigned int>(std::get<1>(datang[i])),
												static_cast<unsigned int>(std::get<2>(datang[i])),
												static_cast<float>(cpplib::geometry::RadtoGrad(std::get<3>(datang[i])))));
		}
		PyDict_SetItemString(ret, "angles", list_a);

		PyObject* list_t = PyList_New(0);
		for (size_t i = 0; i < dattor.size(); i++) {
			PyList_Append(list_t, Py_BuildValue("(IIIIf)",
												static_cast<unsigned int>(std::get<0>(dattor[i])),
												static_cast<unsigned int>(std::get<1>(dattor[i])),
												static_cast<unsigned int>(std::get<2>(dattor[i])),
												static_cast<unsigned int>(std::get<3>(dattor[i])),
												static_cast<float>(cpplib::geometry::RadtoGrad(std::get<4>(dattor[i])))));
		}
		PyDict_SetItemString(ret, "tors", list_t);

		return ret;
	}

	static PyObject* cpplib_himp(PyObject* self, PyObject* args) {
		// args [2] = [(type,x,y,z), ... ], 
		//            length : cpplib::basic_types::FloatingPointType or [cpplib::basic_types::FloatingPointType, ...]

		PyObject* o_tuple = NULL;
		PyObject* o_himp = NULL;
		std::vector<FloatingPointType> himp;

		if (!PyArg_ParseTuple(args, "OO", &o_tuple, &o_himp)) {
			return nullptr;
		}
		Prepare_WC all(o_tuple);

		bool simplehimp = PyFloat_CheckExact(o_himp);
		if (simplehimp) {
			himp.resize(cpplib::constants::mend_size, static_cast<FloatingPointType>(PyFloat_AsDouble(o_himp)));
		} else {
			pyListToVectorFloat(o_himp, &himp);
		}
		const auto himp_s = himp.size();
		// Code section
		const auto s = all.types.size();
		for (int i = 0; i < s; i++) {
			if (all.types[i] != 1) continue;
			auto dist = static_cast<FloatingPointType>(INFINITY);
			int best = i;
			for (int j = 0; j < s; j++) {
				if (j == i) continue;
				auto temp = PointType::distance(all.points[i], all.points[j]);
				if (temp < dist) {
					dist = temp;
					best = j;
				}
			}
			if (himp_s <= all.types[best]) {
				std::string err = std::string("Too short himp list: type ") + std::to_string(all.types[best]) + " is not exist.";
				return Py_BuildValue("{s:s}", "error_str", err.c_str());
			}
			all.points[i] = (all.points[best] + ((all.points[i] - all.points[best]) * (himp[all.types[best]] / dist)));
		}

		// returns List[Tuple(atom1, atom2), ...] 
		return Py_BuildValue("{s:N}",
							 "atoms", py_util::convert(all.points));
	}

	static PyObject* cpplib_SubSearch(PyObject* self, PyObject* args) {

		const char* s1 = NULL;
		const char* s2 = NULL;
		if (!PyArg_ParseTuple(args, "ss", &s1, &s2)) {
			return nullptr;
		}
		bool res = false;

		cpplib::SearchGraph graph;
		auto&& inputpair = cpplib::MoleculeParser<AtomTypeRequest>::Read(s1);
		graph.setupInput(std::move(inputpair.first));
		auto datg = cpplib::MoleculeParser<AtomTypeRequest>::Read(s2).first.makeCopyEx<AtomTypeData>();
		graph.setupData(std::move(datg));
		graph.prepareToSearch();
		if (graph.startFullSearch(false)) {
			Py_RETURN_TRUE;
		} else {
			Py_RETURN_FALSE;
		}
	}

	static PyObject* cpplib_compaq(PyObject* self, PyObject* args) {
		PyObject* ocell = NULL;
		PyObject* osymm = NULL;
		PyObject* otuple = NULL;

		if (!PyArg_ParseTuple(args, "OOO", &ocell, &osymm, &otuple)) {
			return nullptr;
		}
		useDistances(self);

		Prepare_IC all(ocell, osymm, otuple);

		auto [ret_v, ret_l] = WITH_LOG(Compaq, all.cell, all.symm, all.types, all.points);


		return Py_BuildValue("{s:N,s:N}",
							 "errors", py_util::convert(ret_l),
							 "xyz_block", py_util::convert(ret_v));
	}
	static PyObject* cpplib_SortDatabase(PyObject* self, PyObject* arg) {
		Py_ssize_t us;
		const auto ret = cpplib::MoleculeParser<cpplib::currents::AtomTypeData>::ResortString(PyUnicode_AsUTF8AndSize(arg, &us));
		return PyUnicode_FromString(ret.c_str());
	}

	// Args: [cell,symm,tuples,anchors,radius]
	static PyObject* cpplib_Cluster(PyObject* self, PyObject* args) {
		PyObject* ocell = NULL;
		PyObject* osymm = NULL;
		PyObject* otuples = NULL;
		PyObject* ocoords = NULL;
		double over_radius = 0;
		if (!PyArg_ParseTuple(args, "OOOOd", &ocell, &osymm, &otuples, &ocoords, &over_radius)) {
			return nullptr;
		}
		useDistances(self);

		LOG_INTERFACE_GUARD("cpplib_Cluster");
		Prepare_IC all(ocell, osymm, otuples);

		Py_ssize_t s = PyList_Size(ocoords);
		std::vector<Cluster::AnchorType> anchors;
		anchors.reserve(static_cast<size_t>(s));

		for (Py_ssize_t i = 0; i < s; i++) {
			PyObject* o_tuple = PyList_GetItem(ocoords, i);
			anchors.emplace_back(cpplib::geometry::Point<FloatingPointType>(
				static_cast<cpplib::basic_types::FloatingPointType>(PyFloat_AsDouble(PyTuple_GetItem(o_tuple, 0))),
				static_cast<cpplib::basic_types::FloatingPointType>(PyFloat_AsDouble(PyTuple_GetItem(o_tuple, 1))),
				static_cast<cpplib::basic_types::FloatingPointType>(PyFloat_AsDouble(PyTuple_GetItem(o_tuple, 2)))),
				static_cast<cpplib::basic_types::FloatingPointType>(PyFloat_AsDouble(PyTuple_GetItem(o_tuple, 3))));
		}
		bool hasPolymer = false;
		auto poly_rad = static_cast<cpplib::basic_types::FloatingPointType>(over_radius);
		auto ret = WITH_LOG(ClusterCreate, all.cell, all.symm, all.types, all.points, anchors, poly_rad, hasPolymer);

		return Py_BuildValue("{s:N,s:N}",
							 "points", py_util::convert(ret),
							 "hasPolymer", PyBool_FromLong(hasPolymer?1:0));
	}

	/// Args: [cell, symm, tuples, bools<int>, cutoff]
	static PyObject* cpplib_Voronoi(PyObject* self, PyObject* args) {

		PyObject* ocell = NULL;
		PyObject* osymm = NULL;
		PyObject* otuples = NULL;
		PyObject* obools = NULL;
		float cutoff_temp = 6.0;
		if (!PyArg_ParseTuple(args, "OOOOf", &ocell, &osymm, &otuples, &obools, &cutoff_temp)) {
			return nullptr;
		}

		LOG_INTERFACE_GUARD("cpplib_Voronoi");

		FloatingPointType cutoff = static_cast<FloatingPointType>(cutoff_temp);
		if (!std::isfinite(cutoff) || cutoff <= 0)
			invalid_python_input(PyExc_ValueError, "cutoff must be finite and positive");

		Prepare_IC all(ocell, osymm, otuples);
		const Py_ssize_t flag_count = PyList_Size(obools);
		if (flag_count < 0)
			invalid_python_input(PyExc_TypeError, "Voronoi selection must be a list");
		std::vector<uint8_t> asymmetric_selection(all.points.size(), 0);
		const auto supplied = std::min(asymmetric_selection.size(), static_cast<size_t>(flag_count));
		for (size_t i = 0; i < supplied; ++i) {
			PyObject* flag = PyList_GetItem(obools, static_cast<Py_ssize_t>(i));
			if (!flag) return nullptr;
			const long value = PyLong_AsLong(flag);
			if (PyErr_Occurred()) return nullptr;
			asymmetric_selection[i] = value != 0;
		}

		geometry::Cell cell(all.cell);

		std::vector<geometry::Symm<FloatingPointType>> symmvec;
		symmvec.reserve(all.symm.size());
		for (int i = 0; i < all.symm.size(); i++)
		{
			symmvec.emplace_back(all.symm[i]);
		}

		cluster_detail::UnitCellBuilder ucb(symmvec);
		auto buildresult = ucb.build(all.points, all.types);
		const auto& atoms = buildresult.atoms;
		// The first operation places the asymmetric unit. Other images clip
		// those cells but do not get cells of their own.
		std::vector<uint8_t> selected(atoms.size(), 0);
		for (size_t i = 0; i < atoms.size(); ++i)
			if (atoms.symm_indexes[i] == 0)
				selected[i] = asymmetric_selection[atoms.indexes[i]];

		voronoi::VoronoiPipeline pipe;
		pipe.build(atoms.points, cell, cutoff, true, &selected);

		auto vf = pipe.fuse();

		// Build return value
		return Py_BuildValue("{s:N,s:N}",
							 "voronoi_cells", py_util::convert(vf, cell.cartToFrac()),
							 "unit_cell", py_util::convert(atoms));
	}

	static PyObject* cpplib_FindCP(PyObject* self, PyObject* args, PyObject* kwargs) {
		using BaderOperator = cpplib::BaderOperator;

		PyObject* ocell = NULL;
		PyObject* osymm = NULL;
		PyObject* otuples = NULL;
		double cutoff_tmp = 6.0;
        Py_ssize_t threads = 1;
        static const char* names[] = {"cell", "symm", "atoms", "cutoff", "threads", nullptr};
        if (!PyArg_ParseTupleAndKeywords(args, kwargs, "OOOd|$n:FindCP",
                const_cast<char**>(names), &ocell, &osymm, &otuples, &cutoff_tmp, &threads))
            return nullptr;
        if (threads < 1)
            invalid_python_input(PyExc_ValueError, "Expected threads >= 1");

		if (!std::isfinite(cutoff_tmp) || cutoff_tmp <= 0)
            invalid_python_input(PyExc_ValueError, "cutoff must be finite and positive");
        FloatingPointType cutoff = static_cast<FloatingPointType>(cutoff_tmp);

		LOG_INTERFACE_GUARD("cpplib_FindCP");

		Prepare_IC all(ocell, osymm, otuples);
        if (all.points.empty()) invalid_python_input(PyExc_ValueError, "FindCP requires atoms");
        const auto& ed = useElectronDensity(self);
        for (const auto type : all.types)
            if (static_cast<size_t>(type) >= ed.splines().size() || ed.splines()[type].spline.radius() == 0)
                invalid_python_input(PyExc_ValueError, "No electron density data for atom type");

		geometry::Cell cell(all.cell);
		std::vector<bool> bools(all.points.size(), true);

		std::vector<geometry::Symm<FloatingPointType>> symmvec;
		symmvec.reserve(all.symm.size());
		for (const auto& s : all.symm) {
			symmvec.emplace_back(s);
		}

		cluster_detail::UnitCellBuilder ucb(symmvec);
		auto buildresult = ucb.build(all.points, all.types);

		voronoi::VoronoiPipeline pipe;
		pipe.build(buildresult.atoms.points, cell, cutoff, true);

		auto vf = pipe.fuse();

		auto critical_points = cpplib::BaderOperator::GenerateInitialCriticalPoints(vf, cell.fracToCart());

		// Expand Point Net
		// 1. Calculate theoretical radius.

		const auto ED_cutoff = cpplib::BaderOperator::GetOptimalRadius(3.0, 1.0E-6, ed.splines(), buildresult.atoms.types);

		// 2. Use cutoff for prepare PointsSoA
		cpplib::PointsSoA<double> psoa;
		psoa.initializeWithPeriodicImages(buildresult.atoms.points, buildresult.atoms.types, cell.fracToCart(), cell.cartToFrac(), ED_cutoff);

        // Native workers never call the Python C API. Keep the GIL while
        // FindCP still uses fixed filenames in the process working directory.
        size_t effective_threads = std::min(static_cast<size_t>(threads), critical_points.size());
        const auto hardware_threads = std::thread::hardware_concurrency();
        effective_threads = std::min(effective_threads, static_cast<size_t>(std::max(1u, hardware_threads)));
        std::unique_ptr<voronoi::WorkerPool> pool;
        if (effective_threads > 1)
            pool = std::make_unique<voronoi::WorkerPool>(effective_threads);

        BaderOperator::OptimizeCriticalPoints(critical_points, psoa, ed.splines(), 1.e-12, pool.get());
        BaderOperator::deleteAllDublicates(critical_points, 0.05);

        constexpr CriticalPoint::value_type step = 0.02;
        auto paths = BaderOperator::CalculateBondPaths<step>(critical_points, psoa, ed.splines(), pool.get());

		// Write points
		BaderOperator::writeCriticalPointsToFile(critical_points, "CPs.pdb");

		// Write Paths
		{
			std::ofstream file_paths("paths.pdb", std::ios::binary);
			if (!file_paths) throw std::runtime_error("FindCP: cannot open paths.pdb");
			size_t total_i = 1;
			size_t path_i = 1;
			for (auto& path : paths) {
				const auto path_s = path.size();
				std::string result;
				result.reserve(10 + path_s * 80);

				for (size_t i = 0; i < path_s; i++)
				{
					auto& p = path[i];
					std::format_to(
						std::back_inserter(result),
						"HETATM{:>5}  C  PTH A {:>4}    {:>8.3f}{:>8.3f}{:>8.3f}  1.00  0.00           C\n",
						total_i, path_i,
						p[0], p[1], p[2]
					);
					total_i++;
				}
				std::format_to(std::back_inserter(result), "TER\n");
				file_paths.write(result.data(), result.size());

				path_i++;
			}
			file_paths.close();
			if (!file_paths) throw std::runtime_error("FindCP: cannot write paths.pdb");
		}
		Py_RETURN_NONE;
	}

    using OwnedPy=std::unique_ptr<PyObject,decltype(&Py_DecRef)>;
    static OwnedPy own(PyObject* value) {
        if(!value)throw std::runtime_error("Cannot build QTAIM Python result");
        return {value,Py_DecRef};
    }

    template<class Range,class Convert>
    static OwnedPy qtaim_list(const Range& range,const Convert& convert) {
        auto list=own(PyList_New(0));
        for(const auto& item:range) {
            auto value=convert(item);
            if(PyList_Append(list.get(),value.get())<0)throw std::runtime_error("Cannot append QTAIM Python result");
        }
        return list;
    }

    static PyObject* calculate_bader_basins(PyObject* self,PyObject* args,PyObject* kwargs) noexcept {
        using namespace qtaim;
        try {
            PyObject *cell_arg,*symm_arg,*atoms_arg,*final_arg=Py_None;
            CrystalBasinOptions options;
            Py_ssize_t threads=1,zero=static_cast<Py_ssize_t>(options.zero_steps),
                shared=static_cast<Py_ssize_t>(options.shared_steps);
            int mesh_requested=0,face_qem=0,junction_qem=0;
            static const char* names[]={"cell","symm","atoms","h0","h1","threads","first_stage_beta",
                "first_stage_target_beta","zero_steps","shared_steps","field_tolerance","final_field_tolerance","return_mesh","face_qem","junction_qem",nullptr};
            if(!PyArg_ParseTupleAndKeywords(args,kwargs,"OOO|$ddnddnndOppp:CalculateBaderBasins",
                const_cast<char**>(names),&cell_arg,&symm_arg,&atoms_arg,&options.h0,&options.h1,&threads,
                &options.first_stage_beta,&options.first_stage_target_beta,&zero,&shared,&options.field.working,
                &final_arg,&mesh_requested,&face_qem,&junction_qem))return nullptr;
            options.face_qem=face_qem!=0;
            options.junction_qem=junction_qem!=0;
            const auto positive=[](double x){return std::isfinite(x)&&x>0.;};
            if(!positive(options.h0)||!positive(options.h1)||options.h1>options.h0)
                invalid_python_input(PyExc_ValueError,"Expected 0 < h1 <= h0");
            if(!positive(options.first_stage_beta)||!positive(options.first_stage_target_beta))
                invalid_python_input(PyExc_ValueError,"first_stage_beta and first_stage_target_beta must be finite and positive");
            if(threads<1||zero<1||zero>200||shared<2)
                invalid_python_input(PyExc_ValueError,"Expected threads >= 1, 1 <= zero_steps <= 200 and shared_steps >= 2");
            options.zero_steps=static_cast<size_t>(zero);
            options.shared_steps=static_cast<size_t>(shared);
            options.field.final=final_arg==Py_None?options.field.working:finite_python_number(final_arg);
            if(!positive(options.field.working)||options.field.working>=1.||
               !positive(options.field.final)||options.field.final>options.field.working)
                invalid_python_input(PyExc_ValueError,"Expected 0 < final_field_tolerance <= field_tolerance < 1");
            options.field.specified=true;
            Prepare_IC input(cell_arg,symm_arg,atoms_arg);
            if(input.points.empty()||input.symm.empty())invalid_python_input(PyExc_ValueError,"atoms and symm must be nonempty");
            std::vector<geometry::Symm<double>> operations;
            bool symmetric=false;
            for(const auto* expression:input.symm) {
                const auto& op=operations.emplace_back(expression);
                for(size_t r=0;r<3;++r)for(size_t c=0;c<3;++c)
                    symmetric|=op.mat.El(r,c)!=double(r==c);
            }
            const auto expanded=cluster_detail::UnitCellBuilder(operations).build(input.points,input.types);
            const auto& atoms=expanded.atoms;
            const auto& profiles=useElectronDensity(self).splines();
            std::vector<CrystalBasinSite> sites;
            for(size_t i=0;i<atoms.size();++i) {
                const auto z=static_cast<uint32_t>(atoms.types[i]);
                if(z>=profiles.size()||profiles[z].spline.radius()==0)
                    invalid_python_input(PyExc_ValueError,"No electron density data for atom type");
                sites.push_back({i,z,atoms.points[i]});
            }
            const geometry::Cell<double> cell(input.cell);
            const auto result=[&] {
                struct ReleaseGil {
                    PyThreadState* state=PyEval_SaveThread();
                    ~ReleaseGil(){PyEval_RestoreThread(state);}
                } release;
                voronoi::WorkerPool pool(static_cast<size_t>(threads));
                return symmetric?calculateSymmetricCrystalBasins(cell,sites,profiles,operations,options,&pool):
                    calculateCrystalBasins(cell,sites,profiles,options,&pool);
            }();
            const auto number=[](double x){return own(std::isfinite(x)?PyFloat_FromDouble(x):Py_BuildValue("O",Py_None));};
            static const char* statuses[]={"Success","MissingBoundary","RayBudgetExceeded","EvaluationLimit","InvalidField","RadialNotConverged","NucleusOutside"};
            const auto basins=qtaim_list(result.integrals,[&](const auto& row) {
                const auto i=row.atom;
                const auto f=repartition_detail::wrap(sites[i].fractional).first;
                return own(Py_BuildValue("{s:K,s:K,s:K,s:I,s:(ddd),s:O,s:O,s:O,s:s}",
                    "atom_id",static_cast<unsigned long long>(i),
                    "source_index",static_cast<unsigned long long>(atoms.indexes[i]),
                    "symmetry_index",static_cast<unsigned long long>(atoms.symm_indexes[i]),
                    "atomic_number",sites[i].element,"fractional",f[0],f[1],f[2],
                    "mesh_volume",number(row.mesh_volume).get(),"quadrature_volume",number(row.integral.volume).get(),
                    "electron_population",number(row.integral.population).get(),
                    "integration_status",statuses[static_cast<size_t>(row.integral.status)]));
            });
            auto mesh=own(Py_BuildValue("O",Py_None));
            if(mesh_requested) {
                const auto& surface=result.shared.repaired.mesh;
                auto positions=qtaim_list(surface.positions,[](auto p){return own(Py_BuildValue("(ddd)",p[0],p[1],p[2]));});
                auto memberships=qtaim_list(surface.memberships,[](const auto& owners){
                    return qtaim_list(owners,[](const auto& owner){
                        const auto s=owner.shift;
                        return own(Py_BuildValue("(K(iii))",static_cast<unsigned long long>(owner.atom),s[0],s[1],s[2]));
                    });
                });
                auto triangles=qtaim_list(surface.triangles,[](const auto& t){
                    const auto ref=[](auto v){return own(Py_BuildValue("(I(iii))",v.vertex,v.shift[0],v.shift[1],v.shift[2]));};
                    const auto s=t.interface.shift;
                    return own(Py_BuildValue("((KK(iii))(OOO))",static_cast<unsigned long long>(t.interface.a),
                        static_cast<unsigned long long>(t.interface.b),s[0],s[1],s[2],
                        ref(t.vertices[0]).get(),ref(t.vertices[1]).get(),ref(t.vertices[2]).get()));
                });
                mesh=own(Py_BuildValue("{s:O,s:O,s:O}","positions",positions.get(),"memberships",memberships.get(),"triangles",triangles.get()));
            }
            const auto& rejection=result.repartition.symmetry_rejection;
            auto run=own(Py_BuildValue("{s:O,s:O,s:z,s:K,s:K,s:O,s:d}",
                "independent_representatives",result.independent_representatives?Py_True:Py_False,
                "shared_representatives",result.shared_representatives?Py_True:Py_False,
                "symmetry_rejection",rejection.empty()?nullptr:rejection.c_str(),
                "independent_steps",static_cast<unsigned long long>(result.independent_steps),
                "shared_steps",static_cast<unsigned long long>(result.shared.steps.size()),
                "converged",result.shared.converged?Py_True:Py_False,"seed_inset",result.seed_inset));
            return Py_BuildValue("{s:O,s:O,s:O}","basins",basins.get(),"mesh",mesh.get(),"run",run.get());
        } catch(const std::bad_alloc&) {
            if(!PyErr_Occurred())PyErr_NoMemory();
        } catch(const std::invalid_argument& error) {
            if(!PyErr_Occurred())PyErr_SetString(PyExc_ValueError,error.what());
        } catch(const std::exception& error) {
            if(!PyErr_Occurred())PyErr_SetString(PyExc_RuntimeError,error.what());
        } catch(...) {
            if(!PyErr_Occurred())PyErr_SetString(PyExc_RuntimeError,"Unknown C++ exception in CalculateBaderBasins");
        }
        return nullptr;
    }

	static struct PyMethodDef methods[] = {
        {"CalculateBaderBasins",reinterpret_cast<PyCFunction>(reinterpret_cast<void(*)(void)>(calculate_bader_basins)),
          METH_VARARGS|METH_KEYWORDS,"Calculate Bader basin integrals and optionally the periodic mesh.\n"
          "Set face_qem=True or junction_qem=True to use QEM for faces or junctions, respectively, in the symmetric shared mesh."},
		{ "GenBonds", python_entry<cpplib_GenBonds>, METH_O, "Generate bond list"},
		{ "GenBondsEx", python_entry<cpplib_GenBondsEx>, METH_O, "Generate bond list with length"},
		{ "SearchMain", python_entry<cpplib_SearchMain>, METH_VARARGS, "Compare graph with data"},
		{ "CompareGraph", python_entry<cpplib_CompareGraph>, METH_VARARGS, "Compare two graphs"},
		{ "FindMoleculesInCell", python_entry<cpplib_FindMoleculesInCell>, METH_VARARGS, "Create graph from cell"},
		{ "FindMoleculesWithoutCell", python_entry<cpplib_FindMoleculesWithoutCell>, METH_O, "Create graph from xyz"},
		{ "GenSymm", python_entry<cpplib_GenSymm>, METH_VARARGS, "Generates symmetry by symm code"},
		{ "FindDistanceIC", python_entry<cpplib_FindDistanceIC>, METH_VARARGS, "Find distances with current parameters in cell"},
		{ "FindDistanceWC", python_entry<cpplib_FindDistanceWC>, METH_VARARGS, "Find distances with current parameters in xyz"},
		{ "FindAngleIC", python_entry<cpplib_FindAngleIC>, METH_VARARGS, "Find angles with current parameters in cell"},
		{ "FindAngleWC", python_entry<cpplib_FindAngleWC>, METH_VARARGS, "Find angles with current parameters in xyz"},
		{ "FindTorsionIC", python_entry<cpplib_FindTorsionIC>, METH_VARARGS, "Find torsions with current parameters in cell"},
		{ "FindTorsionWC", python_entry<cpplib_FindTorsionWC>, METH_VARARGS, "Find torsions with current parameters in xyz"},
		{ "FindDAT_IC", python_entry<cpplib_FindDAT_IC>, METH_VARARGS, "Create dictionary with distances, angles and torsions in cell"},
		{ "FindDAT_WC", python_entry<cpplib_FindDAT_WC>, METH_O, "Create dictionary with distances, angles and torsions in xyz"},
		{ "himp", python_entry<cpplib_himp>, METH_VARARGS, "Moves hydrogens to the nearest atom"},
		{ "SubSearch", python_entry<cpplib_SubSearch>, METH_VARARGS, "Compare two graphs"},
		{ "compaq", python_entry<cpplib_compaq>, METH_VARARGS, "Do the same as Olex2 'compaq' function"},
		{ "SortDatabase", python_entry<cpplib_SortDatabase>, METH_O, "Sort graph"},
		{ "Cluster", python_entry<cpplib_Cluster>, METH_VARARGS, "Create cluster"},
		{ "VoronoiCalculation", python_entry<cpplib_Voronoi>, METH_VARARGS, "Calculate Voronoi cells"},
		{"FindCP", reinterpret_cast<PyCFunction>(reinterpret_cast<void(*)(void)>(python_keyword_entry<cpplib_FindCP>)),
          METH_VARARGS | METH_KEYWORDS, "FindCP(cell, symm, atoms, cutoff, *, threads=1) -> None. "
          "Find critical points and bond paths in a crystal; write CPs.pdb and paths.pdb. "
          "threads is a positive requested worker count, bounded by available hardware and tasks."},


		{ NULL, NULL, 0, NULL }
	};

	static PyModuleDef cpplib_module = {
		PyModuleDef_HEAD_INIT, "cpplib", NULL, -1, methods,
		NULL, NULL, NULL, NULL
	};

} // namespace

PyMODINIT_FUNC PyInit_cpplib(void) {
		return PyModule_Create(&cpplib_module);
	}
