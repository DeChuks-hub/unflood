# Release checklist (v0.1.0)

Every step that publishes something happens **only on the author's yes for that step**.

## Before: the author's part (stage 3)

- [ ] The author's three kernels pass `pytest --kernels=mine` and are committed as the author's work.
- [ ] The README and the report are rewritten in the author's words; facts, numbers and references checked.
- [ ] The "How this was built" note is approved and in the README.

## Before: checks

- [ ] FABDEM's licence confirmed in a browser (docs/DATA.md, "Required credits": the provider's page could not be
      read automatically on 19 Nov 2026).
- [ ] `CITATION.cff` added, with the author's name as the author wants it cited.
- [ ] `git status` is clean; `pytest`, `ruff check .` and `ruff format --check .` pass (the claims test included).
- [ ] A fresh clean-clone check (docs/PLAN.md, 4.4): clone into a temporary folder, build, run the tests and
      `scripts/make_all.py` with fresh outputs, and compare `figures/*.json` with the repository's (only timings
      may differ).
- [ ] History scan: no secrets, no data, nothing personal.

      git rev-list --objects --all | git cat-file --batch-check="%(objecttype) %(objectsize) %(rest)" | sort -k2 -n -r | head
      git log -p --all | grep -i -E "api[_-]?key|secret|passw|BEGIN [A-Z ]*PRIVATE KEY"
      git log --all --format="%an <%ae>" | sort -u

- [ ] CI is green on GitHub for the commit to be released.

## Release (each step on the author's yes)

1. Set the version to 0.1.0 in `pyproject.toml`, `src/ambaliya/__init__.py` and `CITATION.cff`; date the
   CHANGELOG section; rebuild the report PDF (`scripts/build_report.py`). Commit.
2. Tag `v0.1.0` and push the commit and the tag.
3. Make the repository public: GitHub, Settings, General, Danger Zone, Change visibility.
4. Create the GitHub release from the tag: paste the CHANGELOG section and attach `report/ambaliya_report.pdf`.
5. Optional: archive the release on Zenodo for a DOI (needs the author's Zenodo account).
6. Put the repository link in the report's header (it says "to be added when the repository is public").
