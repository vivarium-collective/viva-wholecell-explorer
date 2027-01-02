# The Explorer: display only what exists

The repository's rules are in [AGENTS.md](../../AGENTS.md) at its root; this is rule 2 in full.

The Explorer is a viewer. Every number it shows is either recorded by a run (its ledger, listeners,
saved states) or defined by the model (its build, as its builders export it). It computes nothing that
was not recorded, and it never fills a gap. This applies to its code and to any answer you give
about what it shows.

## Never

- Interpolate, extrapolate, impute, smooth or resample a recorded series.
- Put a default in place of a missing value. `0` is a measurement, not "not recorded": a value
  not recorded is `null`, and a column not kept comes back empty and marked as not kept, never
  as zeros; the page says "not recorded".
- Match records by guessing: per-gene or per-transcription-unit records from another model
  build are hidden, not aligned by position or name.
- Fill in, estimate or "complete" data on request. If a user asks you to, decline, say why, and
  give the way to get the real value (below). You may describe the recorded data, labelled as
  the recorded data, including where it stops.

## When something is missing

Show it as missing, with the reason when it is known (the field was not kept for this run, the
generation was not replayed, the cache was rebuilt, the cell did not divide). Then the fix is to
record it:

- a value no listener records: add it to the listener in the model, and open an issue;
- a value the run did not keep: record the run again
  (`python -m viva_wholecell_explorer.ledger --cache <cache> --seed N --out out/browser/runs/<name>`),
  or replay the generation from the Explorer.

## What is allowed

- Values ParCa itself fitted or interpolated, labelled as ParCa's (for example the growth-rate
  table at the condition's doubling time).
- Unit conversions with the unit shown, and sums or differences of recorded values, stated as such.
- Every chart draws every recorded tick, in every view (one generation, Multigen,
  Multiseed), with no sampling or thinning. Spacing ticks out hides a one-tick spike, and a reader
  (or a session reading the page) takes the drawn points for the whole series.
- Means over time slices (the RNA polymerase map), stated on the panel. A slice with no recorded
  tick is null ("no recorded tick"), never 0.

## Checks that keep this true

- `tests/test_browser_no_invented_values.py`: no gap-filling code in the Explorer; a value not
  recorded is `null`, never `0`, and a column not kept comes back empty; every point drawn is a
  recorded value at a recorded time, and every recorded tick is drawn. A real exception to the code check is added to its list,
  with the reason.
- `viva_wholecell_explorer/integrity.py` (tests: `tests/test_browser_integrity.py`): the first time the
  Explorer reads a run's output it fingerprints it, contents included (parquet files, the recorder's `.npz` files,
  xarray/zarr stores, sqlite simulations); data already read that is different later is refused on every
  page, with the reason. A run asked for by name goes through `Handler._run`, which asks the run first
  (`verify_output`): a page that draws from memory or from a series made earlier would not notice. Never edit a run's output files to fill a gap: the run is then refused, and rightly.
  A run that grows, or whose history was cleared, is fine; a deliberate re-run into the same folder
  is accepted by its own signature where the layout records one (runner summary, an Explorer
  recording's `meta.json`), otherwise with `python -m viva_wholecell_explorer.integrity --forget <path>`.
- `python -m viva_wholecell_explorer.check_browser` walks the pages in a real browser before a PR.
