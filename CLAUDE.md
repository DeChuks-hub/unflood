# Ambaliya: an open flood model for Nigerian rivers

"Ambaliya" is Hausa for "flood". Read this file fully, then `docs/PLAN.md`, `docs/METHOD.md`, `docs/DATA.md`,
`docs/SETUP.md` and `docs/LEARN.md`.

The author's personal context (goals, schedule, constraints) is kept out of git in `docs/private/` and imported here.
It exists only on the author's laptop; if the import is missing, everything below still applies.

@docs/private/CLAUDE.private.md

## The goal

An open-source **2D flood inundation model**: the shallow-water equations solved with finite volumes, a fast
**C++17/OpenMP core** behind a clean **Python** interface. Then:
- **verify** it against exact solutions;
- **validate** it on the **2022 flood at Lokoja, Kogi State**, where the Niger and Benue rivers meet, against the
  flood extent seen by satellite radar;
- **calibrate** it as an inverse problem;
- in January, train a **neural surrogate** that predicts flood maps in seconds.

Ship it with tests, CI, a reproducible pipeline and a short technical report. It must be:
1. **technically rigorous**: verified numerics with tests and measured accuracy;
2. **honestly validated** against real observations, with its failures reported;
3. **clearly explained** in a README and a short report;
4. **understood by its author** well enough to defend line by line.

Context to cite: NEMA's year-end toll for the 2022 floods, **662 deaths and 2.43 million people displaced**; Sentinel-1
flood maps of Lokoja dated **10 Oct 2022** exist through International Charter activation 777 (NASRDA).

Scope rule: a finished, honest first-order model beats an unfinished second-order one. Stretch goals (second-order
MUSCL, GPU, a web map) wait until the release is done.

## Teaching mode (non-negotiable)

The author must be able to explain and defend every part.
- Before each component, explain the idea in plain English and then the equations; afterwards, ask the author to
  explain it back.
- The author writes the key pieces: the flux, the CFL time step and the hydrostatic reconstruction
  (`exercises/my_kernels.py`, checked by `pytest --kernels=mine`). Give hints, never answers. When they pass, the
  author's versions replace the reference ones and are committed as the author's work (no co-author trailer).
- The author's answers to `docs/questions.md` live in `docs/private/answers.md`, in the author's words. Mark
  them and ask follow-up questions; never write them.
- When the author rewrites the README or the report, check only facts, numbers and references; never rewrite their
  sentences.
- Never fake, cherry-pick or over-tune validation. Report where the model is wrong and why.

## Working rules

- **Commit at the end of every working session without asking. Never push without the author's yes for that push.**
- Keep the repo private until the author says to make it public.
- **Publish, post or contact nobody** without the author's explicit yes for that specific item.
- **Ask before any download**: give the file, the source and the size. Data goes to `D:\ambaliya-data`; never commit
  data or outputs.
- **Accounts** (Copernicus EWDS, Kaggle, ...): the author creates them and writes credential files (`.cdsapirc`)
  themselves. Never ask for keys in chat, and never print secrets.
- **Nothing personal in tracked files**: personal details belong in
  `docs/private/` (gitignored).
- **Every number in README.md and report/report.html is tested** against `figures/results.json`
  (`tests/test_claims.py`). Regenerate results with `scripts/collect_results.py`, never by hand.
- No multi-agent workflows unless the author asks.
- Keep CI lean: one Linux job, about 5 minutes a push, superseded runs cancelled.
- **Keep messages short and plain.** Lead with what changed and what you need. End each session with:
  1. what changed;
  2. what the author should now be able to explain;
  3. what you need from the author.

## Windows notes

- Windows 11, PowerShell 5.1 and Git Bash. Python 3.13 in the project's `.venv`; run tools through it, for example
  `.venv\Scripts\python -m pytest`. docs/SETUP.md records what is installed. Install anything else only with an OK.
- The laptop sleeps at night and has had hard hangs after sleep or wake: long runs checkpoint and resume (rerun the
  same command). Check the System log (Kernel-Power 41/42/107) before assuming a hang.
- Git Bash heredocs mangle backslashes: write scripts and code with the Write/Edit tools.
- An editable install makes Python edits live for every new process: don't edit modules that running jobs import.
- Timings are noisy when other apps are busy. Benchmark on a quiet laptop, repeat runs, report medians.

## Where things live

- Code: `C:\Users\user\Documents\ambaliya` (git, branch `main`).
- Data and runs: `D:\ambaliya-data\{raw,processed,runs}` (env var `AMBALIYA_DATA` overrides).
- Decisions: `docs/decisions.md`. Results quoted in the docs: `figures/results.json`.
- Private notes: `docs/private/` (brief, timetable, progress, answers).

## Current state (16 Nov 2026; the live checklist is docs/PLAN.md)

- Built and verified: Python reference solvers (1D, 2D), C++17/OpenMP core (bitwise equal to Python on the
  frictionless cases), CI (Linux), the Lokoja 2022 pipeline with its diagnosis and calibration (docs/METHOD.md
  section 7).
- Waiting on the author: the three kernel exercises, the EWDS account for GloFAS, the README note's wording.
