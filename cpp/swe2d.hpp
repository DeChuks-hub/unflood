// 2D shallow-water solver: the C++17/OpenMP core of Ambaliya.
//
// It performs exactly the same arithmetic, in the same order, as the Python reference in
// src/ambaliya/solver2d.py, so the two agree bitwise on frictionless verification cases.
// See that file for the layout conventions: arrays are row-major (ny, nx); x runs along
// columns and y along rows; hu is the momentum along +x and hv along +y.
#pragma once

#include <cstdint>
#include <vector>

namespace ambaliya {

enum class Side : int { West = 0, East = 1, North = 2, South = 3 };
enum class SideKind : int { Wall = 0, Open = 1 };
enum class SegmentKind : int { Discharge = 0, Stage = 1, NormalDepth = 2 };

// Piecewise-linear function of time, constant outside its range (same as numpy.interp).
class TimeSeries {
 public:
  TimeSeries() = default;
  TimeSeries(std::vector<double> times, std::vector<double> values);
  double operator()(double t) const;

 private:
  std::vector<double> t_;
  std::vector<double> v_;
};

// A run of boundary cells [start, stop) along one side with a special condition.
struct Segment {
  Side side = Side::West;
  int start = 0;
  int stop = 0;
  SegmentKind kind = SegmentKind::Discharge;
  TimeSeries series;   // Discharge: total inflow (m^3/s); Stage: water level (m)
  double slope = 0.0;  // NormalDepth: slope of the uniform reach downstream
};

class Solver2D {
 public:
  Solver2D(int ny, int nx, double dx, double dy, std::vector<double> z, std::vector<double> h,
           std::vector<double> hu, std::vector<double> hv, std::vector<double> n, double cfl,
           double g, double h_dry);

  void set_side(Side side, SideKind kind);
  void add_segment(const Segment& seg);
  // OpenMP loop schedule: static (equal blocks of rows) or dynamic (rows handed out on demand,
  // which balances work across this laptop's mix of fast and slow cores).
  void set_dynamic_schedule(bool dynamic) { dynamic_ = dynamic; }
  // Skip cells that are dry and will stay dry this step. Exact: a face between two dry cells
  // has zero flux, and water spreads at most one cell per step, so each row only needs its
  // wet span plus a margin (and every boundary-segment cell). On by default.
  void set_skip_dry(bool skip) { skip_dry_ = skip; }

  // One time step; returns its length. dt_fixed > 0 forces the step (used in tests).
  double step(double dt_max, double dt_fixed);
  // Advance to t_end exactly; stops early after max_steps steps if max_steps > 0.
  void run(double t_end, std::int64_t max_steps);

  int ny() const { return ny_; }
  int nx() const { return nx_; }
  double t() const { return t_; }
  std::int64_t steps() const { return steps_; }
  double boundary_volume() const { return boundary_volume_; }
  double clipped_volume() const { return clipped_volume_; }
  const std::vector<double>& h() const { return h_; }
  const std::vector<double>& hu() const { return hu_; }
  const std::vector<double>& hv() const { return hv_; }
  const std::vector<double>& h_max() const { return h_max_; }

  // Restore a checkpoint.
  void set_state(double t, std::int64_t steps, const std::vector<double>& h,
                 const std::vector<double>& hu, const std::vector<double>& hv,
                 const std::vector<double>& h_max, double boundary_volume, double clipped_volume);

 private:
  std::size_t P(int r, int c) const { return static_cast<std::size_t>(r) * (nx_ + 2) + c; }
  std::size_t X(int j, int c) const { return static_cast<std::size_t>(j) * (nx_ + 1) + c; }
  std::size_t Y(int r, int i) const { return static_cast<std::size_t>(r) * nx_ + i; }

  void fill_padded();
  void update_active_ranges();
  void compute_x_fluxes();
  void compute_y_fluxes();
  void apply_flux_bcs();
  void update(double dt);

  int ny_, nx_;
  double dx_, dy_, cfl_, g_, h_dry_;
  bool has_friction_ = false;
  bool dynamic_ = false;
  bool skip_dry_ = true;
  // Active column range [lo, hi) of each row; wet span of each row; cells forced active by
  // boundary segments; fastest wave over each row's interior faces.
  std::vector<int> lo_, hi_, wet_lo_, wet_hi_, force_lo_, force_hi_;
  std::vector<double> row_smax_x_, row_smax_y_;
  SideKind sides_[4] = {SideKind::Wall, SideKind::Wall, SideKind::Wall, SideKind::Wall};
  std::vector<Segment> segments_;

  std::vector<double> z_, h_, hu_, hv_, n_, h_max_;
  // Padded working copies (one ghost cell all round) and cell velocities.
  std::vector<double> H_, HU_, HV_, Z_, U_, V_;
  // Face fluxes. x-faces: (ny, nx+1); y-faces: (ny+1, nx). "lo"/"hi": normal momentum flux
  // seen by the cell on the low-/high-index side of the face. s: fastest wave speed.
  std::vector<double> fxh_, fxlo_, fxhi_, fxt_, sx_;
  std::vector<double> fyh_, fylo_, fyhi_, fyt_, sy_;
  std::vector<double> row_clipped_;

  double t_ = 0.0;
  std::int64_t steps_ = 0;
  double boundary_volume_ = 0.0;
  double clipped_volume_ = 0.0;
};

void set_num_threads(int n);
int max_threads();
int openmp_version();  // value of the _OPENMP macro (e.g. 200203), or 0 without OpenMP

}  // namespace ambaliya
