# Contributing

## Workflow

- Work on a branch and open a merge request; `main` must always pass the tests.
- Run the full test suite before you push: `.venv/bin/python -m pytest` (about 8 min). While you work,
  `-m "not slow"` skips the comparisons on raw data (about 20 s). The `legacy` tests compare with the old code and
  are skipped when `legacy_root` in `local.toml` (or `WTRACKER_LEGACY_ROOT`) does not point to it; the `root`
  tests need PyROOT.
- Keep commits small and self-contained, with a message that says *why*.

## Rules for the code

- **No global state and no singletons.** A `Config` is passed explicitly, and so is anything derived from it.
- **One definition per thing.** Geometry transforms, cluster errors, χ² definitions and material models live in the
  library, once. A script that needs one imports it.
- **Every configuration key is in the schema** (`src/wtracker/config/schema.py`) with a type, a layer, a default
  (or required) and a one-sentence description. After adding one, regenerate the reference:
  `wtracker config docs --out docs/configuration.md`.
- **Outputs go below the output root**, never next to the input data.
- **Changing physics behaviour on purpose** (a fit, a cut, a default) needs a note in the merge request and an update
  of the regression references, in the same merge request.
- Docstrings say what a function returns and in which units (mm, rad, MeV). Comments explain *why*.

## Tests

- `tests/unit/`: fast, no external data. Every new module gets unit tests here.
- `tests/legacy/`: compare with the old code (`legacy_root`); skipped where it is not installed. A port is done
  only when its legacy comparison passes.
- `tests/legacy/test_pipeline_vs_old.py` runs the old and the new reconstruction, noise scan, analysis and summary on
  parts of the reference runs (E320 Run943 and Run940, ELI beam run 1270, ELI cosmics Run53, MC) and requires
  identical histograms, events and track records.
- `python -m pyflakes src tests` must be clean (no undefined or unused names).
- Planned: `tests/regression/`, the same comparisons against stored references, for when the old code is retired
  or the physics is changed on purpose.

## Configurations

- Never edit an alignment file that results were produced with: write a new one and point a job at it.
- A variant of a job is a new job file whose `[SECTION]` tables hold the differences, not a copy of the layers.
- New runs go into the campaign's run catalog.

## Data

Data files (`*.root`, pickles) never go into git. Paths in run catalogs are relative to `data_root`, which each
person sets in `local.toml`.
