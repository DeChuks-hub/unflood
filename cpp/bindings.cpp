// Python bindings for the C++ core (module ambaliya._core). The friendly Python-side wrapper,
// with the same interface as the reference solver, is src/ambaliya/core.py.

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <cstdint>
#include <limits>
#include <vector>

#include "swe2d.hpp"

namespace py = pybind11;
using ambaliya::Segment;
using ambaliya::SegmentKind;
using ambaliya::Side;
using ambaliya::SideKind;
using ambaliya::Solver2D;

namespace {

using Array = py::array_t<double, py::array::c_style | py::array::forcecast>;

std::vector<double> to_vector(const Array& a) {
  return std::vector<double>(a.data(), a.data() + a.size());
}

py::array_t<double> to_array(const std::vector<double>& v, int ny, int nx) {
  py::array_t<double> out({ny, nx});
  std::copy(v.begin(), v.end(), out.mutable_data());
  return out;
}

Segment make_segment(int side, int start, int stop, SegmentKind kind, const Array& times,
                     const Array& values, double slope) {
  Segment s;
  s.side = static_cast<Side>(side);
  s.start = start;
  s.stop = stop;
  s.kind = kind;
  if (kind != SegmentKind::NormalDepth)
    s.series = ambaliya::TimeSeries(to_vector(times), to_vector(values));
  s.slope = slope;
  return s;
}

}  // namespace

PYBIND11_MODULE(_core, m) {
  m.doc() = "C++17/OpenMP core of the Ambaliya shallow-water solver";

  py::class_<Solver2D>(m, "Solver2D")
      .def(py::init([](const Array& z, const Array& h, const Array& hu, const Array& hv,
                       const Array& n, double dx, double dy, double cfl, double g, double h_dry) {
             if (z.ndim() != 2) throw py::value_error("z must be a 2D array");
             const int ny = static_cast<int>(z.shape(0));
             const int nx = static_cast<int>(z.shape(1));
             return new Solver2D(ny, nx, dx, dy, to_vector(z), to_vector(h), to_vector(hu),
                                 to_vector(hv), to_vector(n), cfl, g, h_dry);
           }),
           py::arg("z"), py::arg("h"), py::arg("hu"), py::arg("hv"), py::arg("n"), py::arg("dx"),
           py::arg("dy"), py::arg("cfl"), py::arg("g"), py::arg("h_dry"))
      .def("set_side",
           [](Solver2D& s, int side, int kind) {
             s.set_side(static_cast<Side>(side), static_cast<SideKind>(kind));
           })
      .def("add_discharge",
           [](Solver2D& s, int side, int start, int stop, const Array& times, const Array& q) {
             s.add_segment(make_segment(side, start, stop, SegmentKind::Discharge, times, q, 0.0));
           })
      .def("add_stage",
           [](Solver2D& s, int side, int start, int stop, const Array& times, const Array& level) {
             s.add_segment(make_segment(side, start, stop, SegmentKind::Stage, times, level, 0.0));
           })
      .def("add_normal_depth",
           [](Solver2D& s, int side, int start, int stop, double slope) {
             s.add_segment(
                 make_segment(side, start, stop, SegmentKind::NormalDepth, Array(), Array(), slope));
           })
      .def("set_dynamic_schedule", &Solver2D::set_dynamic_schedule)
      .def("set_skip_dry", &Solver2D::set_skip_dry)
      .def("step", &Solver2D::step, py::arg("dt_max") = std::numeric_limits<double>::infinity(),
           py::arg("dt_fixed") = 0.0, py::call_guard<py::gil_scoped_release>())
      .def("run", &Solver2D::run, py::arg("t_end"), py::arg("max_steps") = 0,
           py::call_guard<py::gil_scoped_release>())
      .def_property_readonly("t", &Solver2D::t)
      .def_property_readonly("steps", &Solver2D::steps)
      .def_property_readonly("boundary_volume", &Solver2D::boundary_volume)
      .def_property_readonly("clipped_volume", &Solver2D::clipped_volume)
      .def_property_readonly("h", [](const Solver2D& s) { return to_array(s.h(), s.ny(), s.nx()); })
      .def_property_readonly("hu",
                             [](const Solver2D& s) { return to_array(s.hu(), s.ny(), s.nx()); })
      .def_property_readonly("hv",
                             [](const Solver2D& s) { return to_array(s.hv(), s.ny(), s.nx()); })
      .def_property_readonly(
          "h_max", [](const Solver2D& s) { return to_array(s.h_max(), s.ny(), s.nx()); })
      .def("set_state",
           [](Solver2D& s, double t, std::int64_t steps, const Array& h, const Array& hu,
              const Array& hv, const Array& h_max, double boundary_volume, double clipped_volume) {
             s.set_state(t, steps, to_vector(h), to_vector(hu), to_vector(hv), to_vector(h_max),
                         boundary_volume, clipped_volume);
           });

  m.def("set_num_threads", &ambaliya::set_num_threads, "Set the number of OpenMP threads.");
  m.def("max_threads", &ambaliya::max_threads, "Number of OpenMP threads a parallel loop uses.");
  m.def("openmp_version", &ambaliya::openmp_version, "The _OPENMP date (0 without OpenMP).");
}
