# Learning the model, piece by piece

This guide is for you, the author, so you can explain and defend every part. Each part goes:
**plain English → the equations → where it lives in the code → check yourself** (numbers refer to
docs/questions.md). Three parts end with an exercise where you write the code yourself.

Suggested order (about 8-10 hours in total, in short sittings):

| Sitting | Read | Do |
|---|---|---|
| 1 | Parts 1-3 | Run `pytest`; open `src/ambaliya/solver1d.py` and follow one step |
| 2 | Part 4 | **Exercise 1**: the hydrostatic reconstruction |
| 3 | Part 5 | **Exercise 2**: the HLL flux |
| 4 | Parts 6-7 | **Exercise 3**: the CFL time step; then `pytest --kernels=mine` |
| 5 | Parts 8-10 | Answer questions 1-16 in your own words |
| 6 | Parts 11-12 | Answer 17-22; run `scripts/benchmark.py` |
| 7 | Parts 13-16 | Answer 23-36 |

Rules for the exercises: don't open `src/ambaliya/kernels.py` until your tests pass. The equations you need are here
and in the docstrings of `exercises/my_kernels.py`.

---

## Part 1. What the model does

**Plain English.** A river flood is a thin layer of water spreading over land: kilometres wide, metres deep. We cut
the land into square cells (90 m, say) and keep, for each cell, how deep the water is and how fast it moves. Every
time step, water and momentum pass between neighbouring cells through their shared edges ("faces"). Gravity pushes
water downhill and outwards; friction with the ground slows it. Repeat that update hundreds of thousands of times
and you have a flood simulation.

The project is four layers:

1. **Numerics** (Parts 2-10): the solver, first in Python (clear, slow), then C++ (fast, parallel).
2. **Verification** (Part 11): does the code solve the equations correctly? We test against exact solutions.
3. **Validation** (Parts 13-16): does it describe the real 2022 flood? We compare with satellite radar.
4. **Inversion** (Part 16): we use the satellite data to estimate what we could not measure (the river bed).

Verification asks "are we solving the equations right?"; validation asks "are we solving the right equations, with
the right inputs?". It's a distinction worth making explicitly.

## Part 2. The shallow-water equations

**Plain English.** When water is much wider than it is deep, the velocity barely changes from bottom to top and
the pressure is just the weight of the water above (hydrostatic). Averaging over the depth turns 3D fluid
mechanics into 2D equations for depth `h` and depth-averaged velocity `(u, v)`.

Two laws:
- **Mass:** the depth in a region changes only by what flows in or out.
- **Momentum:** the flow speeds up or slows down because of pressure differences (deeper water pushes harder),
  the slope of the bed (gravity), and friction.

**The equations** (conservative form, `U = (h, hu, hv)`):

    dU/dt + dF/dx + dG/dy = S

    F = (hu,  hu^2 + g h^2/2,  huv)          flux in x
    G = (hv,  huv,  hv^2 + g h^2/2)          flux in y
    S = (0,  -g h dz/dx - friction_x,  -g h dz/dy - friction_y)

The term `g h^2/2` is the depth-integrated hydrostatic pressure. `z(x, y)` is the bed elevation.

**Assumptions** (question 2 asks when they fail): hydrostatic pressure (fails at steep fronts, waterfalls, dam
collapses near the breach), depth-averaged velocity (fails with strong vertical structure, e.g. bends with secondary
flow), small bed slopes, no rainfall, infiltration or evaporation (true in our model, see Part 16).

**Code:** `src/ambaliya/kernels.py` (the flux) and `friction.py`. **Check:** questions 1-2.

## Part 3. Finite volumes

**Plain English.** Instead of storing values at points (finite differences), each cell stores the **average**
water in it. The only way a cell's water can change is by flux through its faces, and whatever leaves one cell
enters its neighbour. So water is conserved *exactly*, to round-off, by construction. That property is why the
mass-conservation tests can demand a relative error below 1e-13. Finite volumes also handle shocks (bores, dam-break
fronts) naturally, because they never differentiate a discontinuity.

**The equations** (1D, cell `i` between faces `i-1/2` and `i+1/2`):

    U_i(new) = U_i - (dt/dx) * (F_{i+1/2} - F_{i-1/2})

Everything interesting is in how we compute the face flux `F_{i+1/2}` from the two cells beside it.

**Code:** `Solver1D.step` in `src/ambaliya/solver1d.py`. Follow it line by line once: ghost cells → reconstruction
→ flux → time step → update → friction. **Check:** question 5.

## Part 4. Bed slopes, the lake at rest, and the hydrostatic reconstruction (Exercise 1)

**Plain English.** Picture a still lake over a bumpy bed. Nothing should move. But each cell's depth is
different, so the pressure term `g h^2/2` differs between neighbours, and the bed-slope term must cancel it
*exactly*. If the two are approximated differently, their small mismatch drives fake currents: the "lake" starts
sloshing by itself, and on a real floodplain that noise floods the wrong places. A scheme that keeps a lake at rest
exactly is **well-balanced**.

The hydrostatic reconstruction (Audusse et al. 2004) does it with one idea: **look at the face from the water's
point of view**. The face sits at the higher of the two beds. Each side keeps its own water level, so its depth "at
the face" is its water level minus that higher bed (or zero if the water doesn't reach). We compute the flux with
those face depths, then give each side back the pressure difference between its true depth and its face depth.

**The equations** (face between left cell L and right cell R):

    z*    = max(z_L, z_R)
    h_L*  = max(0, h_L + z_L - z*)
    h_R*  = max(0, h_R + z_R - z*)
    F*    = HLL(U_L*, U_R*)                     with U* = (h*, h* u, h* v): velocities unchanged
    flux leaving L  = F* + (0, g/2 (h_L^2 - h_L*^2), 0)
    flux entering R = F* + (0, g/2 (h_R^2 - h_R*^2), 0)

**Why a lake stays at rest** (prove it yourself; it's question 8): if the water level is the same
everywhere, `h_L + z_L = h_R + z_R = H`, so `h_L* = h_R* = H - z*`: the two face states are identical and still, and
HLL of identical states is the physical flux, `(0, g h*^2/2, 0)`. The left cell then sees `g h*^2/2 + g/2 (h_L^2 -
h*^2) = g h_L^2/2` on its right face, and by the same argument `g h_L^2/2` on its left face. They cancel. The momentum
stays zero, exactly. The mass flux is zero, so depths don't change either.

Two more properties you get for free: `h* <= h`, so the face never "sees" more water than the cell has (this helps
keep depths positive), and a pond below its neighbour's bed sees a dry face (no flux).

**Exercise 1.** Write `hydrostatic_reconstruction` in `exercises/my_kernels.py`. Then:

    .venv\Scripts\python -m pytest tests/test_exercises.py -k reconstruction

**Check:** questions 8-9.

## Part 5. The Riemann problem and the HLL flux (Exercise 2)

**Plain English.** At each face, two different water states meet: a little dam break. That is a **Riemann
problem**: two constant states separated by a jump. Its exact solution is a fan of waves: in shallow water, two
waves (each a shock or a rarefaction) travelling at speeds that depend on the depth and velocity. The flux through
the face is whatever that solution gives at the face.

Solving it exactly needs an iteration, at every face, every step. **HLL** (Harten, Lax and van Leer, 1983)
approximates it: keep only the fastest left-going wave `S_L` and the fastest right-going wave `S_R`, and replace
everything between them with a single average state chosen so that mass and momentum are conserved. If both waves
move right (`S_L >= 0`), the face only sees the left state; if both move left (`S_R <= 0`), only the right one.
HLL ignores the middle detail (it smears contact and shear waves); that's why HLLC exists. For a first-order flood
model that's an acceptable trade.

**The equations.** Physical flux across the face (`u` normal, `v` tangential):

    F(U) = (h u,  h u^2 + g h^2/2,  h u v)

HLL flux (from the conservation law integrated over the wave fan):

    F_HLL = (S_R F_L - S_L F_R + S_L S_R (U_R - U_L)) / (S_R - S_L)

Wave speeds (Toro 2001), with `c = sqrt(g h)` (the speed of a small gravity wave):

    both wet:   u* = (u_L + u_R)/2 + c_L - c_R
                c* = (c_L + c_R)/2 + (u_L - u_R)/4
                S_L = min(u_L - c_L, u* - c*)
                S_R = max(u_R + c_R, u* + c*)
    right dry:  S_L = u_L - c_L,   S_R = u_L + 2 c_L
    left dry:   S_L = u_R - 2 c_R, S_R = u_R + c_R
    both dry:   no flux

Why `u + 2c` for a front on a dry bed? Along a rarefaction the Riemann invariant `u + 2c` is constant; at the very
tip of the front the depth is zero, so `c = 0` and the tip moves at `u + 2c` of the water behind it. That's Ritter's
solution: water released from rest runs onto a dry bed at `2 sqrt(g h0)`.

**Exercise 2.** Write `hll_flux`. Use `np.where` to choose cases element-wise, and guard the division where
`S_R - S_L = 0`. Then:

    .venv\Scripts\python -m pytest tests/test_exercises.py -k hll

**Check:** questions 6-7.

## Part 6. The time step and the CFL condition (Exercise 3)

**Plain English.** The update only looks at immediate neighbours. If a wave could cross more than one cell in a
step, information would skip cells and the scheme blows up. The **Courant-Friedrichs-Lewy (CFL) condition** limits
the step so that the fastest wave travels at most a fraction (the Courant number) of a cell:

    dt = CFL * dx / max over all faces of max(|S_L|, |S_R|)

**Why face speeds, not cell speeds** (a decision you made; see docs/decisions.md). The textbook formula uses
`|u| + sqrt(g h)` per cell. But a front on a dry bed moves at `u + 2c`. Take one wet cell with four dry neighbours,
water at rest: HLL sends `(2/3) c h` out through each face per unit time. With the cell-based step at CFL 0.45, the
cell loses `4 x (2/3) x 0.45 = 1.2` times the water it holds in one step: the depth goes negative. With the face-based
step, `|S| = 2c`, so dt halves and the loss is 0.6 of the water. The test `test_a_single_wet_cell...` checks exactly this.

**Why 0.45 in 2D and 0.9 in 1D.** The 2D update can be written as the average of two 1D updates (one in x, one in y),
each taken with twice the time step. Each 1D update is stable for a Courant number up to about 1, so the 2D step must
satisfy `2 x CFL <= ~1`.

**Exercise 3.** Write `cfl_time_step` (handle the all-dry case: return infinity). Then run the whole verification
suite on your three kernels:

    .venv\Scripts\python -m pytest tests/test_exercises.py -k cfl
    .venv\Scripts\python -m pytest --kernels=mine

**Check:** questions 10-11.

## Part 7. Wet and dry cells

**Plain English.** Floods are all about the edge of the water. Three rules keep that edge honest:
1. A cell with depth below `h_dry = 1e-6 m` is dry: its velocity is zero (we never divide by a tiny depth).
2. The hydrostatic reconstruction never lets a face see more water than its cell holds.
3. The face-based time step means a cell can't lose more water than it has.

So depths stay non-negative without any "clipping" that would destroy mass conservation. (The code counts any
clipped volume; in every test it is exactly zero.) **Check:** question 12.

## Part 8. Friction

**Plain English.** Rough ground slows the flow; the slowing is stronger in shallow water, because the same
roughness acts on less water. Manning's formula captures that with one coefficient, `n` (about 0.03 for a sandy
river, 0.1 for woodland).

**The equations.** The friction source in the x-momentum equation:

    d(hu)/dt = -g n^2 u |V| / h^(1/3)        |V| = sqrt(u^2 + v^2)

Explicitly (`new = old + dt * source`), very shallow cells get a huge coefficient and the update overshoots: the
flow reverses and grows. The **semi-implicit** update evaluates the unknown momentum at the new time:

    (hu)_new = (hu)* / (1 + dt g n^2 |V| / h^(4/3))

The divisor is at least 1, so friction can only shrink the momentum, never reverse it, whatever `dt`. At steady
state it gives exactly the explicit balance, so Manning's normal depth comes out right
(`test_uniform_flow_reaches_mannings_normal_depth`). **Check:** questions 3-4.

## Part 9. Boundary conditions

**Plain English.** The model needs to know what happens at its edges. We use **ghost cells**: an extra cell
outside each edge whose state we choose, so the edge faces are computed like any other.

| Kind | Ghost cell / face | Use |
|---|---|---|
| Wall | mirror image: same depth, normal velocity reversed | verification tests; high ground |
| Open | copy of the inside cell (zero gradient) | dry edges where water may leave |
| Discharge | the face flux is set directly: `q` in, momentum `q^2/h + g h^2/2` | river inflows |
| Stage | ghost holds a given water level | tidal or gauged outlets |
| Normal depth | face flux `q = h^(5/3) S^(1/2) / n` out | river outlets |

Two lessons the tests taught us:
- **Zero-gradient outflows don't fix the outlet depth.** In the uniform-flow test, the error spread upstream over a
  **backwater length**, about `h/S` (1.5 km there), giving a 33% depth error. The normal-depth rating fixes the
  outlet at the right depth for whatever flow arrives.
- **Exact inflow volumes.** Setting the face flux directly (instead of a ghost state) makes the inflow volume exact,
  so the mass balance "storage change = in - out" holds to round-off (`test_inflow_volume...`). The critical-depth
  floor `h_face >= (q^2/g)^(1/3)` keeps the momentum flux finite when the river first meets a dry cell.

**Check:** questions 15-16.

## Part 10. Two dimensions

**Plain English.** The 2D update applies the 1D flux across both families of faces at once ("unsplit"). A y-face is
just an x-face rotated: the "normal" velocity is `v` and the "tangential" one is `u`, and the same kernel serves both.
Because the x and y parts use the same arithmetic, a symmetric problem gives a **bitwise** symmetric answer
(`test_radial_dam_break_is_symmetric`). One subtle detail: the code computes `h - (x_part + y_part)`, not
`(h - x_part) - y_part`, because floating-point addition is commutative but not associative.

**Code:** `src/ambaliya/solver2d.py`. Arrays are `[row, column]` like a raster: row 0 is north.

## Part 11. Verification: how we know the solver is right

| Test | What it proves | Result (docs/verification.md) |
|---|---|---|
| Lake at rest with islands (1D, 2D) | well-balanced to round-off | velocities ~1e-15 m/s |
| Closed box | mass conserved | relative change < 1e-13 |
| Stoker / Ritter dam breaks | shocks and dry fronts converge to exact solutions | order ~0.8 (first order, with discontinuities) |
| Steady flow over a bump | smooth solutions converge at first order | order ~1.0 |
| Uniform flow on a slope | friction and the outflow are right | depth within 1% of Manning |
| Thacker's bowl (2D) | moving wet/dry fronts in 2D | order ~0.9; exact mass |
| One 2D row = the 1D solver | 2D code reduces to 1D | bitwise |
| C++ = Python | the port is exact | bitwise (frictionless cases on any platform; all cases on Windows) |
| 1, 2, 4, 8 threads | parallel code is deterministic | bitwise |

**Why order < 1 with discontinuities** (question 13): a first-order scheme smears a jump over a few cells; the L1
error of a smeared jump is (jump height x smear width), and the smear width scales like dx at best, worse at a
dry front whose tip vanishes quadratically. On smooth solutions the error is proportional to dx: order 1.

**The Ritter front lag**, honestly: at the 1 cm contour the numerical front trails the exact one by 2.1 m on an
800-cell grid and 1.2 m on 1600 cells. First-order schemes round off the thin tip of a dry front.

## Part 12. The C++ core and OpenMP

**Plain English.** Python is clear but slow (1.5 million cell-updates per second here). The C++ core does the same
arithmetic 10x faster on one thread (15.7 million) and 35x faster on twelve (54 million), measured by
`scripts/benchmark.py` on 15 Nov.

Each step has two **parallel passes**:
1. every face computes its flux from the two cells beside it (each face is written by one thread only);
2. every cell updates itself from its four faces (each cell is written by one thread only).

No two threads ever write the same memory, so there are **no data races** and no locks. The time step needs the
**maximum** wave speed over all faces. While computing a row of faces, a thread keeps that row's maximum and writes it
to the row's own slot; after the pass, one thread takes the maximum of the row maxima (a hand-made reduction: MSVC's
OpenMP 2.0 has no `reduction(max:)`). Boundary faces are added after their inflow/outflow overrides. Because the
maximum is exact and each cell's update doesn't depend on who computes it, the answer is **bitwise identical for any
number of threads**.

**Skipping dry land.** About 70 % of the Lokoja domain is high ground that never floods. A face between two dry cells
has zero flux, and water moves at most one cell per step, so each row only needs its wet span plus a two-cell margin
(and the cells along inflow and outflow boundaries, which can wet a dry cell). Skipping the rest is **exact**: the
tests demand bitwise equality with and without skipping. Rows then have different amounts of work, which is another
reason for dynamic scheduling.

**Why C++ equals Python bitwise.** Both do the same floating-point operations in the same order: the same formula
shapes, MSVC `/fp:precise` and GCC `-ffp-contract=off` (no fused multiply-add), even numpy's pairwise summation
copied into C++ for the inflow weights. Change the order of one addition and the last bits differ. One honest
caveat: `+ - * /` and `sqrt` are rounded exactly by IEEE 754, but cube roots and powers (in friction and the
boundary rules) are not, and numpy may use its own fast versions on some processors. So bitwise equality is
guaranteed only for the frictionless cases; with friction the tests accept 1e-11 (on this laptop it is still bitwise).

**Scaling** (question 20): this laptop has 2 fast and 8 slow cores, and the update is limited by memory bandwidth
(each cell-update reads and writes ~20 numbers). Static scheduling gives every thread the same number of rows, so the
fast cores wait for the slow ones; dynamic scheduling hands out rows on demand. See `figures/scaling.png`.

**Code:** `cpp/swe2d.cpp`, `cpp/bindings.cpp`, `src/ambaliya/core.py`; C++ unit tests in `cpp/tests/`.
**Check:** questions 14, 17-22.

## Part 13. Seeing the flood from space

**Plain English.** Sentinel-1 is a radar satellite: it sends microwave pulses sideways and measures what bounces
back, day or night, through cloud (essential in the rainy season). Calm water is a mirror: the pulse reflects away,
so water looks **dark**. Land scatters some energy back. So: dark = water.

Steps (`src/ambaliya/data/sentinel1.py`, `floodmap.py`):
1. **Calibrate:** turn the raw digital numbers into backscatter `sigma0 = DN^2 / A^2` (ESA's calibration table `A`).
2. **Speckle:** radar images are grainy (interference between scatterers in a pixel). Averaging neighbouring pixels
   (the 2x2 overview, then a 3x3 median) trades resolution for a cleaner signal.
3. **Geocode with terrain correction:** the image is projected onto a reference height. A hill higher than that
   height appears shifted towards the satellite by `(h - h_ref)/tan(theta)`. We correct each cell with the DEM. It
   measurably helped: overlap of dark pixels with the JRC water map rose from 0.871 to 0.910.
4. **Threshold (Otsu):** within the low-lying zone the backscatter histogram has two peaks (water, land); Otsu's
   method picks the value that best separates them (maximises the between-class variance).
5. **Flood = water now minus normal water** (JRC occurrence >= 50% or water in both dry-season images).

Blind spots, stated in the report: flooded trees and buildings can look **bright** (double bounce); wind roughens
water; sand and tarmac can look dark. **Check:** questions 23-27.

## Part 14. The Lokoja case

The domain (56 x 78 km) has each river crossing exactly one edge: the Niger enters from the north, the Benue from the
east, the joined river leaves to the south. Inputs: FABDEM terrain, Manning's n from ESA WorldCover land cover, JRC
water occurrence for the channel, GEOGloWS daily discharge. Two data stories worth telling:

- **The river network had to be found, not looked up:** the GEOGloWS lookup returned side streams of 2 m3/s for
  points on the Niger, so we scanned transects across each valley for the reach with the big flow.
- **The burned channel had to be connected:** the satellite's low-water channel was in 54-105 pieces; each gap acts as
  a weir. We traced the cheapest path along the river with Dijkstra's algorithm (cost low where water is frequent)
  and forced the water surface to fall downstream.

## Part 15. Scoring a flood map

    CSI = hits / (hits + misses + false alarms)

Correct negatives (dry in both) are left out on purpose: most of a domain is dry, so plain accuracy rewards a model
that predicts nothing (99% "accurate" in `test_accuracy_rewards_a_useless_model_but_csi_does_not`). Also report the
hit rate (how much of the observed flood we found), the false-alarm ratio (how much of our flood is wrong) and the
bias (>1 over-predicts). Permanent water is excluded, since predicting the river is not a skill. **Check:** question 33.

## Part 16. The diagnosis and the inverse problem

This is the part to tell as a story: it shows scientific method, not just coding.

1. **Symptom.** The first runs flooded the whole valley floor (CSI 0.47 at the peak, bias 2-15) and barely receded.
2. **Not trapped water:** nearly every wet cell was connected to the river.
3. **The waterline method** gave the observed water level: the model was 5-7 m too high everywhere.
4. **Not the radar or the DEM:** the waterline was the same with FABDEM and GLO-30, and at open and wooded edges.
5. **Not resolution:** 360, 180 and 90 m gave the same levels; a controlled experiment showed channels carry the
   right flow at any orientation once their discretised width is accounted for.
6. **Not roughness or discharge alone:** halving n or cutting the flow by 30% lowered levels by only ~2 m.
7. **Two geometry defects, found and fixed:** the satellite's low-water channel was in 54-105 pieces, each gap a weir
   (Part 14), and where it thinned to one cell a diagonal river became a staircase (a one-cell 45-degree channel
   needed 32 % more depth than an aligned one). The fix is a connected channel at least 1 km wide. With it, the
   model as set up still sits 4.2-4.5 m above the observed levels upstream of the confluence at the peak.
8. **The unknown river bed.** A DEM measures the water surface; the depth below it was a single guess, so the bed
   became the unknown of an inverse problem (below).
9. **An implausible answer is a finding:** the fitted beds lie a median 24 m (up to 31 m) below the low-water
   surface. A deeper channel and less water lower the levels alike, so the converse test: with a plausible channel
   the observed levels need only 45-68 % of the GEOGloWS discharge. The prime suspect is the inflow; GloFAS, an
   independent reanalysis, will test it.

**The inverse problem.** Unknown: the bed elevation of each ~5 km reach. Data: the water level observed on 19 Sep.
Forward model: the solver at constant flow. Update (a fixed-point iteration):

    bed_k <- bed_k - relax * (level_model_k - level_observed_k)

Calibrate on one date, then test on the others: an honest **held-out validation**. Discuss **identifiability and
equifinality**: a deeper channel and a smoother channel both lower the water, so one image cannot separate bed and
roughness; we fix channel n at a literature value and say so.

**Equifinality made visible.** The grid search (15 full seasons: discharge multiplier x floodplain roughness
multiplier) gives almost the same CSI everywhere on the calibration date (see `figures/calibration_grid.png`). Flood
*extent* barely constrains these parameters, because in a wide, flat valley the edge of the water moves little when
the water level changes by a metre. Water *levels* constrain them strongly (Part 16's waterline test). So the better
calibration target is the level, and extent is the better validation.

**Where the model is wrong, honestly.** It floods too much at every setting (bias above 1), and it fails on the
recession: by 6 Nov the satellite shows the floodplains emptying, but the model keeps them wet. Likely causes: no
infiltration or evaporation, drainage creeks too small for the grid, river levels held too high at the contraction
below Lokoja, and water under vegetation that the radar cannot see (which would make some "false alarms" real). The
model is also tested on one flood only. **Check:** questions 30-32, 34-35.

---

## Swapping your kernels in

When `pytest --kernels=mine` passes:

1. Replace the bodies of the three functions in `src/ambaliya/kernels.py` with yours (keep the docstrings).
2. Run `pytest` (the full suite, including the C++ bitwise tests). If a C++ comparison fails by a few last bits,
   your arithmetic order differs from the C++ (e.g. `h**2` vs `h*h`, or a different grouping of additions): make
   your Python follow the same order, or adjust the C++ to match yours, and say which in your notes. It's a good
   story about floating point.
3. The commit records the kernels as your own work.
