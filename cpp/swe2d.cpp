// 2D shallow-water solver: implementation. See swe2d.hpp and src/ambaliya/solver2d.py.
//
// Each step has two parallel passes with no shared writes:
//   1. every face computes its flux from the two cells beside it;
//   2. every cell updates itself from its four faces.
// The time step needs the fastest wave over all faces: a max-reduction done by hand (one slot
// per row, combined serially), so it works with MSVC's OpenMP 2.0, which has no
// reduction(max:). Because max is exact and every cell's update is independent of the thread
// count, results are bitwise identical for any number of threads. Cells that are dry and stay
// dry this step are skipped, which is exact too (see set_skip_dry in swe2d.hpp).

#include "swe2d.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace ambaliya {
namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();

// ---------------------------------------------------------------- the three key kernels
inline double velocity(double h, double q, double h_dry) { return h > h_dry ? q / h : 0.0; }

struct Reconstruction {
  double hl, hr, dpl, dpr;
};

// Audusse et al. (2004); see kernels.hydrostatic_reconstruction.
inline Reconstruction hydrostatic_reconstruction(double hl, double zl, double hr, double zr,
                                                 double g) {
  const double z_face = std::max(zl, zr);
  const double hls = std::max(0.0, hl + zl - z_face);
  const double hrs = std::max(0.0, hr + zr - z_face);
  return {hls, hrs, 0.5 * g * (hl * hl - hls * hls), 0.5 * g * (hr * hr - hrs * hrs)};
}

struct Flux {
  double h, n, t, sl, sr;  // mass, normal momentum, tangential momentum, wave speeds
};

// HLL with the wave-speed estimates of Toro (2001); see kernels.hll_flux.
inline Flux hll_flux(double hl, double ul, double vl, double hr, double ur, double vr, double g,
                     double h_dry) {
  const bool wet_l = hl > h_dry;
  const bool wet_r = hr > h_dry;
  if (!wet_l && !wet_r) return {0.0, 0.0, 0.0, 0.0, 0.0};
  const double cl = std::sqrt(g * hl);
  const double cr = std::sqrt(g * hr);
  double sl, sr;
  if (wet_l && wet_r) {
    const double u_star = 0.5 * (ul + ur) + cl - cr;
    const double c_star = 0.5 * (cl + cr) + 0.25 * (ul - ur);
    sl = std::min(ul - cl, u_star - c_star);
    sr = std::max(ur + cr, u_star + c_star);
  } else if (wet_l) {  // front running right onto a dry bed
    sl = ul - cl;
    sr = ul + 2.0 * cl;
  } else {  // front running left onto a dry bed
    sl = ur - 2.0 * cr;
    sr = ur + cr;
  }
  const double ql = hl * ul;
  const double qr = hr * ur;
  const double fl_h = ql, fl_n = ql * ul + 0.5 * g * hl * hl, fl_t = ql * vl;
  const double fr_h = qr, fr_n = qr * ur + 0.5 * g * hr * hr, fr_t = qr * vr;
  if (sl >= 0.0) return {fl_h, fl_n, fl_t, sl, sr};
  if (sr <= 0.0) return {fr_h, fr_n, fr_t, sl, sr};
  const double span = sr - sl;
  const double inv = span > 0.0 ? 1.0 / span : 0.0;
  const double slsr = sl * sr;
  return {(sr * fl_h - sl * fr_h + slsr * (hr - hl)) * inv,
          (sr * fl_n - sl * fr_n + slsr * (qr - ql)) * inv,
          (sr * fl_t - sl * fr_t + slsr * (hr * vr - hl * vl)) * inv, sl, sr};
}

// ------------------------------------------------------------------------- boundaries
struct FaceFlux {
  double mass, momentum, speed;
};

// boundaries.inflow_face_flux: depth at the face is the inside depth, at least critical.
inline FaceFlux inflow_face_flux(double q, double h_inside, double g) {
  const double h_c = std::cbrt(q * q / g);
  const double h_face = std::max(h_inside, h_c);
  const double adv = h_face > 0.0 ? q * q / h_face : 0.0;
  const double speed = (h_face > 0.0 ? std::abs(q) / h_face : 0.0) + std::sqrt(g * h_face);
  return {q, adv + 0.5 * g * h_face * h_face, speed};
}

// boundaries.normal_depth_face_flux: Manning's uniform-flow outflow.
inline FaceFlux normal_depth_face_flux(double h_inside, double n, double slope, double g) {
  const double h = std::max(h_inside, 0.0);
  const double q_out = std::pow(h, 5.0 / 3.0) * std::sqrt(slope) / n;
  const double adv = h > 0.0 ? q_out * q_out / h : 0.0;
  const double speed = (h > 0.0 ? q_out / h : 0.0) + std::sqrt(g * h);
  return {q_out, adv + 0.5 * g * h * h, speed};
}

// numpy's pairwise summation (numpy/_core/src/umath/loops_utils.h.src), so that the
// conveyance weights of an inflow match the Python reference bit for bit.
double pairwise_sum(const double* a, std::ptrdiff_t n) {
  if (n < 8) {
    double res = 0.0;
    for (std::ptrdiff_t i = 0; i < n; ++i) res += a[i];
    return res;
  }
  if (n <= 128) {
    double r[8];
    for (int k = 0; k < 8; ++k) r[k] = a[k];
    std::ptrdiff_t i = 8;
    for (; i < n - (n % 8); i += 8)
      for (int k = 0; k < 8; ++k) r[k] += a[i + k];
    double res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
    for (; i < n; ++i) res += a[i];
    return res;
  }
  std::ptrdiff_t n2 = n / 2;
  n2 -= n2 % 8;
  return pairwise_sum(a, n2) + pairwise_sum(a + n2, n - n2);
}

// Neumaier's compensated sum, for diagnostics (boundary volumes).
double accurate_sum(const double* a, std::size_t n) {
  double sum = 0.0, comp = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    const double t = sum + a[i];
    comp += std::abs(sum) >= std::abs(a[i]) ? (sum - t) + a[i] : (a[i] - t) + sum;
    sum = t;
  }
  return sum + comp;
}

// Run body(j) for j = 0..n-1 in parallel, with a static or dynamic schedule.
template <class Body>
void for_rows(int n, bool dynamic, Body&& body) {
#ifdef _OPENMP
  if (dynamic) {
#pragma omp parallel for schedule(dynamic, 4)
    for (int j = 0; j < n; ++j) body(j);
  } else {
#pragma omp parallel for schedule(static)
    for (int j = 0; j < n; ++j) body(j);
  }
#else
  (void)dynamic;
  for (int j = 0; j < n; ++j) body(j);
#endif
}

void check(bool ok, const char* message) {
  if (!ok) throw std::invalid_argument(message);
}

}  // namespace

// --------------------------------------------------------------------------- TimeSeries
TimeSeries::TimeSeries(std::vector<double> times, std::vector<double> values)
    : t_(std::move(times)), v_(std::move(values)) {
  check(!t_.empty() && t_.size() == v_.size(), "time series needs matching, non-empty arrays");
  for (std::size_t i = 1; i < t_.size(); ++i) check(t_[i] > t_[i - 1], "times must increase");
}

double TimeSeries::operator()(double t) const {
  const std::size_t n = t_.size();
  if (n == 1 || t < t_[0]) return v_[0];
  if (t >= t_[n - 1]) return v_[n - 1];
  const auto j = static_cast<std::size_t>(std::upper_bound(t_.begin(), t_.end(), t) - t_.begin()) - 1;
  if (t_[j] == t) return v_[j];
  const double slope = (v_[j + 1] - v_[j]) / (t_[j + 1] - t_[j]);
  return slope * (t - t_[j]) + v_[j];
}

// ----------------------------------------------------------------------------- Solver2D
Solver2D::Solver2D(int ny, int nx, double dx, double dy, std::vector<double> z,
                   std::vector<double> h, std::vector<double> hu, std::vector<double> hv,
                   std::vector<double> n, double cfl, double g, double h_dry)
    : ny_(ny), nx_(nx), dx_(dx), dy_(dy), cfl_(cfl), g_(g), h_dry_(h_dry), z_(std::move(z)),
      h_(std::move(h)), hu_(std::move(hu)), hv_(std::move(hv)), n_(std::move(n)) {
  check(ny > 0 && nx > 0, "grid must have at least one cell");
  check(dx > 0 && dy > 0 && cfl > 0 && g > 0 && h_dry >= 0, "invalid numerical parameters");
  const std::size_t cells = static_cast<std::size_t>(ny) * nx;
  check(z_.size() == cells && h_.size() == cells && hu_.size() == cells && hv_.size() == cells &&
            n_.size() == cells,
        "z, h, hu, hv and n must all have ny*nx values");
  for (double v : h_) check(v >= 0.0, "depths must be non-negative");
  for (double v : n_) has_friction_ = has_friction_ || v > 0.0;
  h_max_ = h_;

  const std::size_t padded = static_cast<std::size_t>(ny + 2) * (nx + 2);
  H_.assign(padded, 0.0);
  HU_.assign(padded, 0.0);
  HV_.assign(padded, 0.0);
  U_.assign(padded, 0.0);
  V_.assign(padded, 0.0);
  Z_.assign(padded, 0.0);
  // The padded bed never changes: ghost cells copy their neighbour (as numpy.pad "edge").
  for (int r = 0; r < ny + 2; ++r) {
    const int j = std::clamp(r - 1, 0, ny - 1);
    for (int c = 0; c < nx + 2; ++c) {
      const int i = std::clamp(c - 1, 0, nx - 1);
      Z_[P(r, c)] = z_[static_cast<std::size_t>(j) * nx + i];
    }
  }
  const std::size_t xf = static_cast<std::size_t>(ny) * (nx + 1);
  const std::size_t yf = static_cast<std::size_t>(ny + 1) * nx;
  for (auto* a : {&fxh_, &fxlo_, &fxhi_, &fxt_, &sx_}) a->assign(xf, 0.0);
  for (auto* a : {&fyh_, &fylo_, &fyhi_, &fyt_, &sy_}) a->assign(yf, 0.0);
  row_clipped_.assign(static_cast<std::size_t>(ny), 0.0);
  const auto rows = static_cast<std::size_t>(ny);
  lo_.assign(rows, 0);
  hi_.assign(rows, nx);
  wet_lo_.assign(rows, nx);
  wet_hi_.assign(rows, -1);
  force_lo_.assign(rows, nx);  // nx / -1: no forced cells in that row
  force_hi_.assign(rows, -1);
  row_smax_x_.assign(rows, 0.0);
  row_smax_y_.assign(rows + 1, 0.0);
}

void Solver2D::set_side(Side side, SideKind kind) { sides_[static_cast<int>(side)] = kind; }

void Solver2D::add_segment(const Segment& seg) {
  const int limit = (seg.side == Side::West || seg.side == Side::East) ? ny_ : nx_;
  check(0 <= seg.start && seg.start < seg.stop && seg.stop <= limit, "segment outside the side");
  if (seg.kind == SegmentKind::NormalDepth) check(seg.slope > 0.0, "NormalDepth needs a slope");
  segments_.push_back(seg);
  // The cells along a segment exchange water with the outside even when dry: keep them active.
  auto force = [&](int row, int a, int b) {
    force_lo_[row] = std::min(force_lo_[row], a);
    force_hi_[row] = std::max(force_hi_[row], b);
  };
  for (int k = seg.start; k < seg.stop; ++k) {
    switch (seg.side) {
      case Side::West: force(k, 0, 0); break;
      case Side::East: force(k, nx_ - 1, nx_ - 1); break;
      case Side::North: force(0, k, k); break;
      default: force(ny_ - 1, k, k); break;
    }
  }
}

void Solver2D::set_state(double t, std::int64_t steps, const std::vector<double>& h,
                         const std::vector<double>& hu, const std::vector<double>& hv,
                         const std::vector<double>& h_max, double boundary_volume,
                         double clipped_volume) {
  check(h.size() == h_.size() && hu.size() == h_.size() && hv.size() == h_.size() &&
            h_max.size() == h_.size(),
        "state arrays have the wrong size");
  t_ = t;
  steps_ = steps;
  h_ = h;
  hu_ = hu;
  hv_ = hv;
  h_max_ = h_max;
  boundary_volume_ = boundary_volume;
  clipped_volume_ = clipped_volume;
}

void Solver2D::fill_padded() {
  for_rows(ny_, dynamic_, [&](int j) {
    for (int i = 0; i < nx_; ++i) {
      const std::size_t k = static_cast<std::size_t>(j) * nx_ + i;
      const std::size_t p = P(j + 1, i + 1);
      H_[p] = h_[k];
      HU_[p] = hu_[k];
      HV_[p] = hv_[k];
    }
  });
  // Ghost cells: copy the neighbour; walls mirror the normal momentum.
  const bool wall_w = sides_[0] == SideKind::Wall, wall_e = sides_[1] == SideKind::Wall;
  const bool wall_n = sides_[2] == SideKind::Wall, wall_s = sides_[3] == SideKind::Wall;
  for (int r = 1; r <= ny_; ++r) {
    const std::size_t gw = P(r, 0), iw = P(r, 1), ge = P(r, nx_ + 1), ie = P(r, nx_);
    H_[gw] = H_[iw];
    HU_[gw] = wall_w ? -HU_[iw] : HU_[iw];
    HV_[gw] = HV_[iw];
    H_[ge] = H_[ie];
    HU_[ge] = wall_e ? -HU_[ie] : HU_[ie];
    HV_[ge] = HV_[ie];
  }
  for (int c = 1; c <= nx_; ++c) {
    const std::size_t gn = P(0, c), in = P(1, c), gs = P(ny_ + 1, c), is = P(ny_, c);
    H_[gn] = H_[in];
    HU_[gn] = HU_[in];
    HV_[gn] = wall_n ? -HV_[in] : HV_[in];
    H_[gs] = H_[is];
    HU_[gs] = HU_[is];
    HV_[gs] = wall_s ? -HV_[is] : HV_[is];
  }
  // Stage segments: the ghost holds the prescribed level and the inside velocity.
  for (const Segment& seg : segments_) {
    if (seg.kind != SegmentKind::Stage) continue;
    const double level = seg.series(t_);
    for (int k = seg.start; k < seg.stop; ++k) {
      std::size_t ghost, inside;
      switch (seg.side) {
        case Side::West: ghost = P(k + 1, 0); inside = P(k + 1, 1); break;
        case Side::East: ghost = P(k + 1, nx_ + 1); inside = P(k + 1, nx_); break;
        case Side::North: ghost = P(0, k + 1); inside = P(1, k + 1); break;
        default: ghost = P(ny_ + 1, k + 1); inside = P(ny_, k + 1); break;
      }
      const double h_in = H_[inside];
      const double h_g = std::max(0.0, level - Z_[inside]);
      H_[ghost] = h_g;
      HU_[ghost] = h_g * velocity(h_in, HU_[inside], h_dry_);
      HV_[ghost] = h_g * velocity(h_in, HV_[inside], h_dry_);
    }
  }
  // Velocities of every padded cell (corners are never used).
  for_rows(ny_ + 2, dynamic_, [&](int r) {
    for (int c = 0; c < nx_ + 2; ++c) {
      const std::size_t p = P(r, c);
      U_[p] = velocity(H_[p], HU_[p], h_dry_);
      V_[p] = velocity(H_[p], HV_[p], h_dry_);
    }
  });
}

void Solver2D::update_active_ranges() {
  constexpr int kMargin = 2;  // one cell suffices (water moves one cell per step); two is safe
  for_rows(ny_, dynamic_, [&](int j) {
    const double* row = &h_[static_cast<std::size_t>(j) * nx_];
    int a = nx_, b = -1;
    for (int i = 0; i < nx_; ++i)
      if (row[i] > h_dry_) {
        a = i;
        break;
      }
    for (int i = nx_ - 1; i >= a; --i)
      if (row[i] > h_dry_) {
        b = i;
        break;
      }
    wet_lo_[j] = a;
    wet_hi_[j] = b;
  });
  for (int j = 0; j < ny_; ++j) {
    int a = force_lo_[j], b = force_hi_[j];
    for (int k = std::max(j - 1, 0); k <= std::min(j + 1, ny_ - 1); ++k) {
      if (wet_hi_[k] >= 0) {
        a = std::min(a, wet_lo_[k]);
        b = std::max(b, wet_hi_[k]);
      }
    }
    if (b < 0) {  // nothing wet nearby: an empty range
      lo_[j] = 0;
      hi_[j] = 0;
    } else {
      lo_[j] = std::max(a - kMargin, 0);
      hi_[j] = std::min(b + kMargin + 1, nx_);
    }
  }
}

// Every face's flux depends only on the two cells beside it; the fastest wave over the row's
// interior faces is kept per row (boundary faces are added after their overrides, in step()).
void Solver2D::compute_x_fluxes() {
  for_rows(ny_, dynamic_, [&](int j) {
    auto face = [&](int c) {
      const std::size_t L = P(j + 1, c), R = P(j + 1, c + 1), f = X(j, c);
      const Reconstruction rec = hydrostatic_reconstruction(H_[L], Z_[L], H_[R], Z_[R], g_);
      const Flux fl = hll_flux(rec.hl, U_[L], V_[L], rec.hr, U_[R], V_[R], g_, h_dry_);
      fxh_[f] = fl.h;
      fxlo_[f] = fl.n + rec.dpl;
      fxhi_[f] = fl.n + rec.dpr;
      fxt_[f] = fl.t;
      sx_[f] = std::max(std::abs(fl.sl), std::abs(fl.sr));
      return sx_[f];
    };
    // Faces c0..c1 bound the active cells c0..c1-1; outside them both cells are dry.
    const int c0 = skip_dry_ ? lo_[j] : 0;
    const int c1 = skip_dry_ ? hi_[j] : nx_;
    double smax = 0.0;
    for (int c = c0; c <= c1; ++c) {
      const double s = face(c);
      if (c > 0 && c < nx_) smax = std::max(smax, s);
    }
    if (c0 > 0) face(0);  // boundary faces are always computed (boundary volume, overrides)
    if (c1 < nx_) face(nx_);
    row_smax_x_[j] = smax;
  });
}

void Solver2D::compute_y_fluxes() {
  for_rows(ny_ + 1, dynamic_, [&](int r) {
    int i0 = 0, i1 = nx_;  // columns [i0, i1): all of them on the two boundary rows
    if (skip_dry_ && r > 0 && r < ny_) {
      const bool above = hi_[r - 1] > lo_[r - 1], below = hi_[r] > lo_[r];
      if (above && below) {
        i0 = std::min(lo_[r - 1], lo_[r]);
        i1 = std::max(hi_[r - 1], hi_[r]);
      } else if (above) {
        i0 = lo_[r - 1];
        i1 = hi_[r - 1];
      } else if (below) {
        i0 = lo_[r];
        i1 = hi_[r];
      } else {
        i1 = 0;
      }
    }
    double smax = 0.0;
    for (int i = i0; i < i1; ++i) {
      const std::size_t T = P(r, i + 1), B = P(r + 1, i + 1), f = Y(r, i);
      const Reconstruction rec = hydrostatic_reconstruction(H_[T], Z_[T], H_[B], Z_[B], g_);
      const Flux fl = hll_flux(rec.hl, V_[T], U_[T], rec.hr, V_[B], U_[B], g_, h_dry_);
      fyh_[f] = fl.h;
      fylo_[f] = fl.n + rec.dpl;
      fyhi_[f] = fl.n + rec.dpr;
      fyt_[f] = fl.t;
      sy_[f] = std::max(std::abs(fl.sl), std::abs(fl.sr));
      if (r > 0 && r < ny_) smax = std::max(smax, sy_[f]);
    }
    row_smax_y_[r] = smax;
  });
}

void Solver2D::apply_flux_bcs() {
  std::vector<double> h_in, w;
  for (const Segment& seg : segments_) {
    if (seg.kind == SegmentKind::Stage) continue;
    const int len = seg.stop - seg.start;
    const bool vertical = seg.side == Side::West || seg.side == Side::East;
    auto cell = [&](int k) -> std::size_t {  // index of the inside cell in h_
      const int a = seg.start + k;
      switch (seg.side) {
        case Side::West: return static_cast<std::size_t>(a) * nx_;
        case Side::East: return static_cast<std::size_t>(a) * nx_ + (nx_ - 1);
        case Side::North: return static_cast<std::size_t>(a);
        default: return static_cast<std::size_t>(ny_ - 1) * nx_ + a;
      }
    };
    h_in.resize(static_cast<std::size_t>(len));
    for (int k = 0; k < len; ++k) h_in[k] = h_[cell(k)];
    const double width = vertical ? dy_ : dx_;
    const double sign = (seg.side == Side::West || seg.side == Side::North) ? 1.0 : -1.0;

    double total = 0.0, q_total = 0.0;
    if (seg.kind == SegmentKind::Discharge) {
      q_total = seg.series(t_);
      w.resize(static_cast<std::size_t>(len));
      for (int k = 0; k < len; ++k) w[k] = std::pow(std::max(h_in[k], 0.0), 5.0 / 3.0);
      total = pairwise_sum(w.data(), len);
    }
    for (int k = 0; k < len; ++k) {
      FaceFlux ff;
      double inward;
      if (seg.kind == SegmentKind::Discharge) {
        const double weight = total > 0.0 ? w[k] / total : 1.0 / len;
        ff = inflow_face_flux(q_total * weight / width, h_in[k], g_);
        inward = ff.mass;
      } else {
        ff = normal_depth_face_flux(h_in[k], n_[cell(k)], seg.slope, g_);
        inward = -ff.mass;
      }
      const int a = seg.start + k;
      if (vertical) {
        const std::size_t f = X(a, seg.side == Side::West ? 0 : nx_);
        fxh_[f] = sign * inward;
        fxlo_[f] = ff.momentum;
        fxhi_[f] = ff.momentum;
        fxt_[f] = 0.0;
        sx_[f] = ff.speed;
      } else {
        const std::size_t f = Y(seg.side == Side::North ? 0 : ny_, a);
        fyh_[f] = sign * inward;
        fylo_[f] = ff.momentum;
        fyhi_[f] = ff.momentum;
        fyt_[f] = 0.0;
        sy_[f] = ff.speed;
      }
    }
  }
}

void Solver2D::update(double dt) {
  const double rx = dt / dx_;
  const double ry = dt / dy_;
  for_rows(ny_, dynamic_, [&](int j) {
    double clipped = 0.0;
    const int i0 = skip_dry_ ? lo_[j] : 0;
    const int i1 = skip_dry_ ? hi_[j] : nx_;
    for (int i = i0; i < i1; ++i) {
      const std::size_t k = static_cast<std::size_t>(j) * nx_ + i;
      const std::size_t xl = X(j, i), xr = X(j, i + 1), yt = Y(j, i), yb = Y(j + 1, i);
      // Sum the x and y parts before subtracting, exactly as the Python reference does.
      double hn = h_[k] - (rx * (fxh_[xr] - fxh_[xl]) + ry * (fyh_[yb] - fyh_[yt]));
      double hun = hu_[k] - (rx * (fxlo_[xr] - fxhi_[xl]) + ry * (fyt_[yb] - fyt_[yt]));
      double hvn = hv_[k] - (rx * (fxt_[xr] - fxt_[xl]) + ry * (fylo_[yb] - fyhi_[yt]));
      if (hn < 0.0) {  // round-off only; a correct time step keeps h >= 0
        clipped += hn;
        hn = 0.0;
      }
      if (has_friction_) {  // friction.manning_friction (semi-implicit)
        const bool wet = hn > h_dry_;
        const double safe_h = wet ? hn : 1.0;
        const double speed = std::sqrt(hun * hun + hvn * hvn) / safe_h;
        const double h43 = safe_h * std::cbrt(safe_h);
        const double nk = n_[k];
        const double factor = 1.0 + dt * g_ * (nk * nk) * speed / h43;
        hun = wet ? hun / factor : 0.0;
        hvn = wet ? hvn / factor : 0.0;
      } else if (!(hn > h_dry_)) {
        hun = 0.0;
        hvn = 0.0;
      }
      h_[k] = hn;
      hu_[k] = hun;
      hv_[k] = hvn;
      if (hn > h_max_[k]) h_max_[k] = hn;
    }
    row_clipped_[j] = clipped;
  });
  double clipped = 0.0;
  for (double c : row_clipped_) clipped += c;
  clipped_volume_ -= clipped * dx_ * dy_;
}

double Solver2D::step(double dt_max, double dt_fixed) {
  fill_padded();
  if (skip_dry_) update_active_ranges();
  compute_x_fluxes();
  compute_y_fluxes();
  apply_flux_bcs();

  double dt = dt_fixed;
  if (!(dt_fixed > 0.0)) {
    // The time-step reduction: each row's maximum was written by the one thread that computed
    // the row; combine them here, then add the boundary faces (after their overrides).
    // max is exact, so the result does not depend on the thread count.
    double sx = 0.0, sy = 0.0;
    for (double v : row_smax_x_) sx = std::max(sx, v);
    for (double v : row_smax_y_) sy = std::max(sy, v);
    for (int j = 0; j < ny_; ++j) sx = std::max({sx, sx_[X(j, 0)], sx_[X(j, nx_)]});
    for (int i = 0; i < nx_; ++i) sy = std::max({sy, sy_[Y(0, i)], sy_[Y(ny_, i)]});
    const double dt_x = sx > 0.0 ? cfl_ * dx_ / sx : kInf;
    const double dt_y = sy > 0.0 ? cfl_ * dy_ / sy : kInf;
    dt = std::min(dt_x, dt_y);
  }
  dt = std::min(dt, dt_max);
  if (!std::isfinite(dt) || dt <= 0.0)
    throw std::runtime_error("no finite time step: the domain is still and no dt_max was given");

  // Net volume entering through the four sides during this step.
  std::vector<double> col(static_cast<std::size_t>(ny_));
  for (int j = 0; j < ny_; ++j) col[j] = fxh_[X(j, 0)];
  const double west = accurate_sum(col.data(), col.size());
  for (int j = 0; j < ny_; ++j) col[j] = fxh_[X(j, nx_)];
  const double east = accurate_sum(col.data(), col.size());
  const double north = accurate_sum(&fyh_[Y(0, 0)], static_cast<std::size_t>(nx_));
  const double south = accurate_sum(&fyh_[Y(ny_, 0)], static_cast<std::size_t>(nx_));
  boundary_volume_ += dt * (dy_ * (west - east) + dx_ * (north - south));

  update(dt);
  t_ += dt;
  ++steps_;
  return dt;
}

void Solver2D::run(double t_end, std::int64_t max_steps) {
  while (t_ < t_end) {
    const double remaining = t_end - t_;
    const double dt = step(remaining, 0.0);
    if (dt >= remaining) t_ = t_end;
    if (max_steps > 0 && steps_ >= max_steps) break;
  }
  for (double v : h_)
    if (!std::isfinite(v)) throw std::runtime_error("non-finite depth: the run went unstable");
}

// ------------------------------------------------------------------------------ threads
void set_num_threads(int n) {
#ifdef _OPENMP
  if (n > 0) omp_set_num_threads(n);
#else
  (void)n;
#endif
}

int max_threads() {
#ifdef _OPENMP
  return omp_get_max_threads();
#else
  return 1;
#endif
}

int openmp_version() {
#ifdef _OPENMP
  return _OPENMP;
#else
  return 0;
#endif
}

}  // namespace ambaliya
