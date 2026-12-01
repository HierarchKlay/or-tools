// Copyright 2010-2025 Google LLC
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

#include "ortools/util/sorted_interval_list.h"

#include <cmath>
#include <cstdint>
#include <vector>

#include "absl/strings/str_cat.h"
#include "ortools/util/python/sorted_interval_list_doc.h"
#include "pybind11/cast.h"
#include "pybind11/pybind11.h"
#include "pybind11/stl.h"

using ::operations_research::Domain;
using ::pybind11::arg;

namespace {
using operations_research::ClosedRealInterval;
namespace py = pybind11;
Domain RealIntervals(const py::iterable& pieces) {
  std::vector<ClosedRealInterval> result;
  for (auto item : pieces) {
    auto endpoints = py::cast<py::sequence>(item);
    if (endpoints.size() != 2)
      throw py::value_error("Expected a pair of real bounds");
    double values[2];
    for (int i = 0; i < 2; ++i) {
      py::object bound = endpoints[i];
      values[i] = py::cast<double>(bound);
      if (PyIndex_Check(bound.ptr()) &&
          !py::float_(values[i]).equal(
              py::reinterpret_steal<py::object>(PyNumber_Index(bound.ptr())))) {
        throw py::value_error(
            "Integer endpoint is not exactly representable as binary64");
      }
    }
    ClosedRealInterval interval{values[0], values[1]};
    if (!interval.IsValid())
      throw py::value_error("Invalid real interval endpoints");
    result.push_back(interval);
  }
  return Domain::FromRealIntervals(result);
}

py::list FlatBounds(const Domain& domain) {
  py::list bounds;
  if (domain.IsReal()) {
    for (auto [lower, upper] : domain.RealIntervals()) {
      bounds.append(lower);
      bounds.append(upper);
    }
  } else {
    for (auto bound : domain.FlattenedIntervals()) bounds.append(bound);
  }
  return bounds;
}

}  // namespace

PYBIND11_MODULE(sorted_interval_list, m) {
  pybind11::class_<Domain>(m, "Domain", DOC(operations_research, Domain))
      .def_static("from_real_intervals", &RealIntervals, arg("intervals"),
                  "Creates a union of closed real intervals.")
      .def_static("all_reals", &Domain::AllReals)
      .def("is_real", &Domain::IsReal)
      .def("real_relaxation", &Domain::RealRelaxation,
           "Encloses each interval in the continuous domain.")
      .def_static("all_values", &Domain::AllValues,
                  DOC(operations_research, Domain, AllValues))
      .def_static(
          "empty", []() { return Domain(); }, "Returns an empty domain.")
      .def_static("greater_or_equal", &Domain::GreaterOrEqual, arg("value"),
                  DOC(operations_research, Domain, GreaterOrEqual))
      .def_static("from_values", &Domain::FromValues,
                  DOC(operations_research, Domain, FromValues), arg("values"))
      .def_static("from_intervals", &Domain::FromVectorIntervals,
                  DOC(operations_research, Domain, FromVectorIntervals),
                  arg("intervals"))
      .def_static("from_flat_intervals", &Domain::FromFlatIntervals,
                  DOC(operations_research, Domain, FromFlatIntervals),
                  arg("flat_intervals"))
      .def_static("lower_or_equal", &Domain::LowerOrEqual, arg("value"),
                  DOC(operations_research, Domain, LowerOrEqual))
      .def(pybind11::init<int64_t, int64_t>(),
           DOC(operations_research, Domain, Domain))
      .def("addition_with", &Domain::AdditionWith,
           DOC(operations_research, Domain, AdditionWith), arg("domain"))
      .def(
          "complement",
          [](const Domain& d) {
            auto complement = d.TryComplement();
            if (!complement)
              throw py::value_error("Real complement has open endpoints");
            return *complement;
          },
          DOC(operations_research, Domain, Complement))
      .def(
          "contains",
          [](const Domain& d, int64_t value) { return d.Contains(value); },
          DOC(operations_research, Domain, Contains), arg("value"))
      .def("contains", &Domain::ContainsReal, arg("value").noconvert())
      .def(
          "continuous_multiplication_by",
          [](const Domain& d1, const Domain& d2) {
            return d1.ContinuousMultiplicationBy(d2);
          },
          DOC(operations_research, Domain, ContinuousMultiplicationBy),
          arg("domain"))
      .def(
          "continuous_multiplication_by",
          [](const Domain& d1, int64_t coeff) {
            return d1.ContinuousMultiplicationBy(coeff);
          },
          DOC(operations_research, Domain, ContinuousMultiplicationBy),
          arg("coeff"))
      .def("division_by", &Domain::DivisionBy,
           DOC(operations_research, Domain, DivisionBy), arg("coeff"))
      .def("division_by_superset", &Domain::DivisionBySuperset,
           DOC(operations_research, Domain, DivisionBySuperset), arg("divisor"))
      .def("flattened_intervals", &FlatBounds,
           DOC(operations_research, Domain, FlattenedIntervals))
      .def("intersection_with", &Domain::IntersectionWith,
           DOC(operations_research, Domain, IntersectionWith), arg("domain"))
      .def("is_empty", &Domain::IsEmpty,
           DOC(operations_research, Domain, IsEmpty))
      .def("is_included_in", &Domain::IsIncludedIn,
           DOC(operations_research, Domain, IsIncludedIn), arg("domain"))
      .def("size", &Domain::Size, DOC(operations_research, Domain, Size))
      .def(
          "max",
          [](const Domain& d) -> py::object {
            if (d.IsEmpty()) throw py::value_error("Empty domain");
            return d.IsReal() ? py::cast(d.RealMax()) : py::cast(d.Max());
          },
          DOC(operations_research, Domain, Max))
      .def(
          "min",
          [](const Domain& d) -> py::object {
            if (d.IsEmpty()) throw py::value_error("Empty domain");
            return d.IsReal() ? py::cast(d.RealMin()) : py::cast(d.Min());
          },
          DOC(operations_research, Domain, Min))
      .def("negation", &Domain::Negation,
           DOC(operations_research, Domain, Negation))
      .def("overlaps_with", &Domain::OverlapsWith,
           DOC(operations_research, Domain, OverlapsWith), arg("domain"))
      .def(
          "positive_modulo_by_superset",
          [](const Domain& a, const Domain& b) {
            if (a.IsReal() || b.IsReal())
              throw py::type_error("Integer domain required for modulo");
            if (b.IsEmpty() || b.Min() <= 0)
              throw py::value_error("Modulo must be positive");
            return a.PositiveModuloBySuperset(b);
          },
          DOC(operations_research, Domain, PositiveModuloBySuperset),
          arg("modulo"))
      .def(
          "union_with",
          [](const Domain& a, const Domain& b) {
            auto exact = a.TryUnionWith(b);
            if (!exact)
              throw py::value_error(
                  "Exact mixed union exceeds the representable intervals or "
                  "interval budget. Use real_relaxation() for a superset.");
            return *exact;
          },
          DOC(operations_research, Domain, UnionWith), arg("domain"))
      .def(
          "value_at_or_before",
          [](const Domain& d, int64_t v) {
            if (d.IsReal()) throw py::type_error("Integer domain required");
            return d.ValueAtOrBefore(v);
          },
          DOC(operations_research, Domain, ValueAtOrBefore), arg("value"))
      .def(
          "value_at_or_after",
          [](const Domain& d, int64_t v) {
            if (d.IsReal()) throw py::type_error("Integer domain required");
            return d.ValueAtOrAfter(v);
          },
          DOC(operations_research, Domain, ValueAtOrAfter), arg("value"))
      .def(
          "values",
          [](const Domain& domain) {
            if (domain.IsReal())
              throw py::type_error("Integer domain required for enumeration");
            std::vector<int64_t> values;
            for (int64_t value : domain.Values()) {
              values.push_back(value);
            }
            return values;
          },
          DOC(operations_research, Domain, Values))
      .def("__eq__", &Domain::operator==)
      .def("__str__", &Domain::ToString)
      .def("__repr__",
           [](const Domain& domain) {
             return absl::StrCat("Domain(", domain.ToString(), ")");
           })
      .def("__copy__", [](const Domain& self) { return Domain(self); })
      .def("__deepcopy__",
           [](const Domain& self, pybind11::dict) { return Domain(self); })
      // Compatibility with pre PEP8 APIs.
      .def_static("AllValues", &Domain::AllValues,
                  DOC(operations_research, Domain, AllValues))
      .def_static("FromValues", &Domain::FromValues,
                  DOC(operations_research, Domain, FromValues), arg("values"))
      .def_static("FromIntervals", &Domain::FromVectorIntervals,
                  DOC(operations_research, Domain, FromVectorIntervals),
                  arg("intervals"))
      .def_static("FromFlatIntervals", &Domain::FromFlatIntervals,
                  DOC(operations_research, Domain, FromFlatIntervals),
                  arg("flat_intervals"))
      .def("FlattenedIntervals", &FlatBounds,
           DOC(operations_research, Domain, FlattenedIntervals));
}
