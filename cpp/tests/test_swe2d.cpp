// Unit tests for the C++ core, runnable without Python:
//   cmake -S . -B build/cpp-tests -DAMBALIYA_BUILD_TESTS=ON
//   cmake --build build/cpp-tests --config Release
//   ctest --test-dir build/cpp-tests -C Release --output-on-failure
// A deliberately tiny harness (no test framework to download).

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <stdexcept>
#include <string>
#include <vector>

#include "swe2d.hpp"

namespace {

int g_failures = 0;

#define CHECK(cond)                                                       \
  do {                                                                    \
    if (!(cond)) {                                                        \
      std::printf("  FAILED %s:%d: %s\n", __FILE__, __LINE__, #cond);     \
      ++g_failures;                                                       \
    }                                                                     \
  } while (0)

using ambaliya::Segment;
using ambaliya::SegmentKind;
using ambaliya::Side;
using ambaliya::SideKind;
using ambaliya::Solver2D;
using ambaliya::TimeSeries;

double sum(const std::vector<double>& v) {
  double s = 0.0;
  for (double x : v) s += x;
  return s;
}

double max_abs(const std::vector<double>& v) {
  double m = 0.0;
  for (double x : v) m = std::max(m, std::abs(x));
  return m;
}

// A bumpy bed with islands and a lake at level 0.5 m.
Solver2D lake(int ny, int nx, double dx, double n) {
  std::vector<double> z(ny * nx), h(ny * nx), zero(ny * nx, 0.0), nn(ny * nx, n);
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i) {
      const double x = (i + 0.5) * dx, y = (j + 0.5) * dx;
      const double zz = 0.6 * std::exp(-((x - 3) * (x - 3) + (y - 3) * (y - 3)) / 0.5) +
                        0.3 * std::sin(x) * std::cos(y) + 0.2;
      z[j * nx + i] = zz;
      h[j * nx + i] = std::max(0.0, 0.5 - zz);
    }
  return Solver2D(ny, nx, dx, dx, z, h, zero, zero, nn, 0.45, 9.81, 1e-6);
}

// A dam break on the same bed: water on the left third only.
Solver2D dam_break(int threads) {
  ambaliya::set_num_threads(threads);
  const int ny = 40, nx = 50;
  const double dx = 0.1;
  std::vector<double> z(ny * nx), h(ny * nx), zero(ny * nx, 0.0), nn(ny * nx, 0.02);
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i) {
      const double x = (i + 0.5) * dx, y = (j + 0.5) * dx;
      const double zz = 0.3 * std::sin(x) * std::cos(y) + 0.2;
      z[j * nx + i] = zz;
      h[j * nx + i] = x < 2.0 ? std::max(0.0, 1.0 - zz) : 0.0;
    }
  return Solver2D(ny, nx, dx, dx, z, h, zero, zero, nn, 0.45, 9.81, 1e-6);
}

void test_lake_at_rest() {
  Solver2D s = lake(60, 80, 0.1, 0.0);
  for (int k = 0; k < 300; ++k) s.step(0.01, 0.0);
  CHECK(max_abs(s.hu()) < 1e-12);
  CHECK(max_abs(s.hv()) < 1e-12);
}

void test_mass_conservation_and_positivity() {
  Solver2D s = dam_break(1);
  const double v0 = sum(s.h());
  s.run(3.0, 0);
  CHECK(s.steps() > 250);
  CHECK(std::abs(sum(s.h()) - v0) / v0 < 1e-13);
  CHECK(*std::min_element(s.h().begin(), s.h().end()) >= 0.0);
  CHECK(s.clipped_volume() == 0.0);
}

void test_thread_count_does_not_change_the_answer() {
  Solver2D one = dam_break(1);
  one.run(2.0, 0);
  for (int threads : {2, 4, 8}) {
    Solver2D many = dam_break(threads);
    many.run(2.0, 0);
    CHECK(many.steps() == one.steps());
    CHECK(many.h() == one.h());  // bitwise
    CHECK(many.hu() == one.hu());
    CHECK(many.hv() == one.hv());
  }
  ambaliya::set_num_threads(ambaliya::max_threads());
}

void test_skipping_dry_cells_is_exact() {
  Solver2D with_skip = dam_break(4);
  Solver2D without = dam_break(4);
  without.set_skip_dry(false);
  with_skip.run(2.0, 0);
  without.run(2.0, 0);
  CHECK(with_skip.steps() == without.steps());
  CHECK(with_skip.h() == without.h());  // bitwise
  CHECK(with_skip.hu() == without.hu());
  CHECK(with_skip.h_max() == without.h_max());
  ambaliya::set_num_threads(ambaliya::max_threads());
}

void test_time_series_interpolates_like_numpy() {
  TimeSeries ts({0.0, 10.0, 20.0}, {1.0, 3.0, 2.0});
  CHECK(ts(-5.0) == 1.0);
  CHECK(ts(0.0) == 1.0);
  CHECK(std::abs(ts(5.0) - 2.0) < 1e-15);
  CHECK(ts(10.0) == 3.0);
  CHECK(std::abs(ts(15.0) - 2.5) < 1e-15);
  CHECK(ts(99.0) == 2.0);
}

void test_inflow_volume_is_exact() {
  const int ny = 20, nx = 40;
  const double dx = 5.0;
  std::vector<double> z(ny * nx), zero(ny * nx, 0.0), nn(ny * nx, 0.03);
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i) z[j * nx + i] = 1.0 - (i + 0.5) * dx / 200.0;
  Solver2D s(ny, nx, dx, dx, z, zero, zero, zero, nn, 0.45, 9.81, 1e-6);
  Segment in;
  in.side = Side::West;
  in.start = 5;
  in.stop = 15;
  in.kind = SegmentKind::Discharge;
  in.series = TimeSeries({0.0}, {20.0});
  s.add_segment(in);
  s.set_side(Side::East, SideKind::Open);
  s.run(600.0, 0);
  const double volume = sum(s.h()) * dx * dx;
  CHECK(volume > 1000.0);
  CHECK(std::abs(volume - s.boundary_volume()) < 1e-10 * volume);
}

void test_invalid_input_is_rejected() {
  bool threw = false;
  try {
    Solver2D bad(2, 2, 1.0, 1.0, {0, 0, 0}, {1, 1, 1, 1}, {0, 0, 0, 0}, {0, 0, 0, 0},
                 {0, 0, 0, 0}, 0.45, 9.81, 1e-6);
  } catch (const std::invalid_argument&) {
    threw = true;
  }
  CHECK(threw);
}

}  // namespace

int main() {
  const std::vector<std::pair<const char*, std::function<void()>>> tests = {
      {"lake at rest", test_lake_at_rest},
      {"mass conservation and positivity", test_mass_conservation_and_positivity},
      {"thread count does not change the answer", test_thread_count_does_not_change_the_answer},
      {"skipping dry cells is exact", test_skipping_dry_cells_is_exact},
      {"time series interpolates like numpy", test_time_series_interpolates_like_numpy},
      {"inflow volume is exact", test_inflow_volume_is_exact},
      {"invalid input is rejected", test_invalid_input_is_rejected},
  };
  std::printf("OpenMP %d, %d threads\n", ambaliya::openmp_version(), ambaliya::max_threads());
  for (const auto& [name, fn] : tests) {
    const int before = g_failures;
    fn();
    std::printf("%s %s\n", g_failures == before ? "ok  " : "FAIL", name);
  }
  std::printf("%d failure(s)\n", g_failures);
  return g_failures == 0 ? 0 : 1;
}
