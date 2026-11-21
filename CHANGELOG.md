# Changelog

## [Unreleased] - planned as 0.1.0

The first release: a verified first-order 2D flood model and its honest validation on one flood.

### Added

- **Solver.** The 2D shallow-water equations with first-order finite volumes: HLL fluxes with Toro's wave
  speeds and the exact dry-front speed, hydrostatic reconstruction (well-balanced, positivity-preserving),
  semi-implicit Manning friction, wet/dry fronts; wall, open, discharge, stage and normal-depth boundaries.
- **Two implementations.** Python reference solvers (1D, 2D) and a C++17/OpenMP core with the same interface,
  bitwise equal on the frictionless cases on any number of threads; exact dry-cell skipping; runs that
  checkpoint and resume.
- **Verification** against exact solutions (lake at rest, Stoker and Ritter dam breaks, Thacker's bowl, flow over
  a bump, Manning's normal depth) with measured convergence orders.
- **The 2022 Lokoja case.** Public data only (FABDEM, Copernicus GLO-30, ESA WorldCover, JRC Global Surface Water,
  GEOGloWS), Sentinel-1 flood maps processed from the raw scenes with a terrain correction, scores (CSI, hit rate,
  false-alarm ratio, bias), a step-by-step diagnosis, the river bed estimated as an inverse problem, a
  grid-search calibration with held-out dates, a resolution study (360, 180 and 90 m) and a map of parameter
  uncertainty from the equally good calibration settings.
- **People in the flood.** The population living in the observed and the simulated flood (WorldPop 2020,
  area-weighted so nobody is counted twice), which shows what the model's over-prediction would mean for a
  warning.
- **Shareable outputs.** GIS exports (GeoTIFF and GeoJSON) carrying the data credits, licence and disclaimer;
  `ambaliya demo` and `examples/quickstart.py`, which need no data.
- **Trust.** Every number in the README and the report is tested against `figures/results.json`; a clean-clone
  check rebuilds every result from a fresh clone; CI on Linux.

### Changed

- **JRC Global Surface Water v1.5** (1984-2024) replaces v1.4, which JRC has deprecated. Every run, figure and
  number was regenerated. Scores barely moved, but the best calibration setting changed (see docs/decisions.md,
  21 Nov): a direct sign that flood extent cannot pin down discharge and roughness.

### Known limitations

The model floods too much, fails on the recession, cannot tell apart parameters that fit equally well, and is
tested on one flood: see the README's Limitations.
