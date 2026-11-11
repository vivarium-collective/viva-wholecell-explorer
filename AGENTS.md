# The v2ecoli Explorer: display only what exists

The Explorer is a viewer. Every number it shows is either recorded by a run (its ledger, listeners,
saved states) or defined by the model (the ParCa cache, the flat files). It computes nothing that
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
  (`python -m v2ecoli.browser.ledger --cache <cache> --seed N --out out/browser/runs/<name>`),
  or replay the generation from the Explorer.

## What is allowed

- Values ParCa itself fitted or interpolated, labelled as ParCa's (for example the growth-rate
  table at the condition's doubling time).
- Unit conversions with the unit shown, and sums or differences of recorded values, stated as such.
- Showing fewer recorded points than exist (for a long lineage), only if the panel says how many
  of how many are drawn. Every point drawn is a recorded value at a recorded time, and a mean or
  total quoted beside it is over every recorded tick, not only the drawn ones.
- Means over time slices (the RNA polymerase map), stated on the panel. A slice with no recorded
  tick is null ("no recorded tick"), never 0.

## Checks that keep this true

- `tests/test_browser_no_invented_values.py`: no gap-filling code in the Explorer; a value not
  recorded is `null`, never `0`, and a column not kept comes back empty; every point drawn is a
  recorded value at a recorded time. A real exception to the code check is added to its list,
  with the reason.
- `python -m v2ecoli.browser.check_browser` walks the pages in a real browser before a PR.
