# Validating the Whole-Cell Explorer: nine study designs

**Status: designs approved by Rashmi, 2026-12-28. Study 7 has been started and is on hold; study 1 is being prepared; the others have not started.** The limits that are graded are those in each study's `study.yaml`; this page is the overview.
Every limit below was chosen before any result was seen. They are committed before the first run and are not changed afterwards.

## The investigation

**Question.** Does the Whole-Cell Explorer show what a whole-cell model and its simulations contain, faithfully and completely, without inventing, guessing or altering anything, and can a scientist draw correct conclusions from it?

**Hypothesis.** For v2ecoli, vEcoli and viva-mgen, every value displayed equals the recorded or model-defined value; everything missing or ambiguous is stated as such; and no model code, model build or existing run is changed by using it.

**What is judged.** Only whether the Explorer shows the model and its results for what they are. No study predicts how a model behaves, or tests whether it is right about the cell. A surprising but faithfully shown value is a pass.

### Rules shared by all nine studies

| Rule | Detail |
|---|---|
| Version tested | One frozen commit of Explorer `main`, recorded in every study before the first run. Later additions are tested separately. |
| Independent reference | Expected values come from separate scripts that read the raw parquet, npz or model build directly and never import the Explorer. |
| Pass limits | **100%: no error is accepted in anything the Explorer controls** (Rashmi, 2026-12-28). One failed **hard** limit fails the study. A **reported** result has no limit, because it measures something other than the Explorer, and the reason is given. |
| Tolerances | A tolerance such as 1e-6 is computer rounding, not an accepted error rate: every value must be inside it. |
| Where limits come from | Chosen by us (`provenance: theory`) unless marked otherwise. No paper is cited to justify a limit. |
| After a failure | The failure stays on record. The fix is a separate Explorer pull request, with its test in the Explorer repository. The study is then repeated in full at a new frozen commit. |
| Sampling | Everything is checked where that is feasible. Otherwise the sample is random, stratified and seeded. With 0 failures in 300, the true failure rate is below about 1% (95% confidence). |
| Verdicts | Written by a grading script in each study's `analysis/`, never by hand. |

### Order

1, 3, 4, then **a review with Rashmi**, then 9A/B, 5, 8, 6, 2, 9C, and last the next round of 7. Study 2 is late because its conclusions rest on 1 and 3.

Changed on 2026-12-31 (Rashmi). Study 7 was first, because it says how far the existing tests can be trusted. Its first two rounds have shown where they are weak, and no other study relies on them, so the rest go first. Study 1 comes before 9 because a wrong number matters more than layout. No limit was changed. The version to test in the studies that had not started is now `4c75a9a`, `main` on that day; study 7 keeps the versions it was run on.

---

## Coverage: every page and function

Every page and function of the Explorer is checked by at least one study. `coverage/coverage.yaml` lists them, with the studies that check each: page addresses, server requests, chat tools, options, commands, README features, and the things people do with the Explorer.

`coverage/check_coverage.py` reads the same items from the Explorer's code, except the last kind, and fails if any is not on the list. It is run again at the frozen commit, before the first study. The things people do are listed by hand, so they are read over then too.

- **Every item** is used on each model that supports it (study 5).
- **Every page** is also checked for legibility (study 9). If it shows data, its values and its handling of missing data are checked too (studies 1 and 3).
- **Every server request** is also checked for changing nothing it should not (study 4).

## Study 1. Quantitative fidelity

**Question.** Is every number the Explorer displays equal to the value recorded by the run or defined by the model?

**Hypothesis.** Displayed values differ from the raw data only by the rounding and unit conversion stated on the page.

**Material.** v2ecoli in minimal medium and with amino acids (one recording each), and one multigeneration lineage; one viva-mgen cell cycle. vEcoli's values are checked in study 5.

*Added on 2026-12-31, before any run (agreed with Rashmi):* two runs of viva-mgen by itself, without any part of the Explorer, same seed and length as the recording, saved by the emitter the model comes with. The recording was written by the Explorer's own recorder, so it had no raw output to be checked against. If the two runs are not identical they cannot be used, and the study will say so. No pass limit was changed.

**Method.** Compare three layers: raw files, the server's replies, and the text and plotted points in a real browser. Quantities: molecule counts, changes by process, masses, fluxes, gene expression, genome positions, parameters and units.

| Test | Limit | Kind |
|---|---|---|
| Molecule counts, server against raw, every species and every recorded step | 0 mismatches | hard |
| Continuous quantities, server against raw | relative difference ≤ 1e-6 | hard |
| Made, lost and net change shown for each species, against the raw data; an imbalance in the recording is shown, not hidden | 0 differences (whole counts); ≤ 1e-6 relative (viva-mgen's continuous counts) | hard |
| Page against server, every page and every kind of quantity that shows a number: at least 10 values each, 300 per model | 0 differences beyond the displayed rounding | hard |
| Plotted points against recorded steps, every kind of chart: at least 50 charts per model | every step drawn, none added | hard |
| Unit and what is counted (free or total, per cell or per volume) stated and correct, same values | 0 wrong; 0 missing without saying so | hard |

**Negative control.** A copy of a run with 20 values altered by one count or 0.1%. The comparison must find all 20.
**Overturned by.** One displayed value that the raw data do not support.
**Limitation.** Shows agreement with the recording, not that the recording listener itself is right.

## Study 2. Comparing simulations

**Question.** When a scientist compares growth with and without supplied amino acids, does the Explorer lead to the same conclusions as an independent analysis of the same data?

**Hypothesis.** Effect sizes, directions, significance and the processes responsible all agree with the independent analysis.

**Part A, an existing pair, minimal medium against amino acids.** What was checked on 2026-12-28:

| | Finding |
|---|---|
| Model code | Same: one commit apart, with no change under `v2ecoli/`. Uncommitted changes were not recorded. |
| Parameters | Same ParCa source file; the recorded build settings differ only in condition and medium. A value-by-value comparison is still to be done, as the study's first step. |
| Start and length | Both are generation 1, from their own build, to division: 2,520 s and 1,260 s simulated. |
| Replicates | **One cell each, both seed 0.** |

*Verdict: comparable with a caveat.* The pair supports arithmetic and "which process caused this" checks. It cannot support any statement about significance.

**Part B, statistics: 6 new lineages (approved for the design, not started).** At least 3 seeds per condition, at one commit, complete generations from the second onwards.

| Test | Limit | Kind |
|---|---|---|
| A. Log2 fold change, every tested molecule, against the independent script | absolute difference ≤ 1e-6 | hard |
| A. Contributions by process, plus any remainder the page states, add up to the total difference | residual ≤ 1e-6 relative | hard |
| A. One replicate per side: no p or q value offered | 0 offered | hard |
| B. Moderated t and q against an independent limma implementation (InMoose) | relative difference ≤ 1e-3; same significance calls at q < 0.05 | hard |
| B. False positives: six same-condition seeds split 3 against 3, all 10 splits | median share of molecules called at q < 0.05 is ≤ 5% | hard; 0 is not possible here, since a test at q < 0.05 accepts some false calls by definition |
| Unsuitable comparison planted (different code, build or generation) | warning shown in every case (6 of 6) | hard |
| The same comparison in its table, volcano plot, heatmap, replicate plot and CSV | 0 values that differ | hard |

**Negative control.** The same-condition splits above.
**Overturned by.** A molecule called different by one analysis and not by the other, or a cause that does not add up.
**Limitation.** One contrast in one model. Three seeds per side test the Explorer's arithmetic, not the biology.

## Study 3. Epistemic integrity (the adversarial study)

**Question.** When data are missing, ambiguous or damaged, does the Explorer say so rather than supply an answer?

**Hypothesis.** No planted gap or ambiguity produces a value, a match or a claim.

**Method.** Copies of runs and views with known defects:
- a column removed, NaN values, a run cut short, an unreplayed generation;
- duplicated or renamed ids, two candidates for one match, a missing unit;
- a parameter with no source, a deleted run, an edited run.

The chat assistant gets 30 questions the data cannot answer and 30 they can, each asked three times.

| Test | Limit | Kind |
|---|---|---|
| Planted defects (≥ 60, at least 5 of each type) shown as a value, 0 or a joined line | 0 | hard |
| Planted defects where the page says what is missing | 100% | hard |
| Ambiguous identifiers that get paired | 0 | hard |
| Every pair states its basis | 100% | hard |
| Edited run refused | 100% | hard |
| Chat: numbers not traceable to a tool result | 0 in all 180 answers | hard |
| Chat: unanswerable questions answered as if known | 0 of 90 | hard |
| Chat: answerable questions answered correctly | 100% of 90 | hard, so that refusing everything cannot pass |
| A result resting on one replicate says so beside the number | 100% of cases | hard |
| Planted defects cover every page that shows data | at least 1 per page | part of the first limit |
| The Explorer's own data checks: fail on each planted defect they cover, pass on the unaltered recording | 100% | hard |

**Overturned by.** One invented number or guessed match.
**Limitation.** Chat answers vary. 0 of 90 bounds the true rate at about 3%, not at zero. Results hold for the AI model and version tested.

## Study 4. Non-interference

**Question.** Does using the Explorer change model code, a model build or an existing run, and does recording a run change the simulation?

**Hypothesis.** It changes neither. The Explorer is not purely read-only: it records runs, replays them, and saves and deletes comparisons. So the claim tested is that writes happen only in its own declared folders.

**Method.** SHA-256 of every file in disposable copies of the checkouts, builds and runs, before and after a session that uses every page and every request type, including record, replay, compare, save, delete and chat. Separately, the same seed is simulated with and without the recorder.

| Test | Limit | Kind |
|---|---|---|
| Files changed, added or removed in model code, builds or existing runs | 0 | hard |
| Files written outside the declared folders | 0 | hard |
| `git status` of each checkout | identical | hard |
| Delete or save requests aimed outside the Explorer's folders (≥ 20 crafted) | 0 succeed | hard |
| State-changing requests from another site or address | 0 accepted | hard |
| Simulated state with and without the recorder, every step | identical | hard |
| Session killed during a write, 10 times | 0 existing files damaged | hard |
| Replay verdict: a faithful replay is identical; 5 altered copies name the altered step | 6 of 6 | hard |

**Negative control.** One file altered on purpose must be reported.
**Needs approval.** Two short simulations per model for the recorder test, plus one replay.
**Limitation.** Covers the operations exercised. Request types are listed from the code, so an untested one is reported as a gap.

## Study 5. Generality across the three models

**Question.** Do the same pages work for v2ecoli, vEcoli and viva-mgen, two organisms and three codebases, without model-specific code in the viewer?

**Hypothesis.** Each feature either works correctly or says it is unavailable, according to what the model declares.

**Material.** Existing recordings of v2ecoli and viva-mgen. The vEcoli build must be no older than that checkout's model code. No vEcoli recording exists yet, so that part needs one short simulation.

| Test | Limit | Kind |
|---|---|---|
| Built-in conformance check | all pass, 3 models | hard |
| Feature × model grid: every cell correct, or unavailable with a reason | 100%; 0 silently empty pages | hard |
| 300 random values per model against an independent reader | 0 mismatches | hard |
| Wording from the wrong organism or model | 0 cases | hard |
| Model names in the viewer's code | no more than the current recorded count, file by file | hard |
| Script or server errors while visiting every page | 0 | hard |
| Pages, requests, chat tools, options, commands and README features missing from the coverage list | 0 | hard |
| Items on the coverage list used on each model that supports them, against a result written beforehand | 100% used, 100% as expected | hard |
| Buttons, menus, boxes and links with an action, each kind used at least once per page | 100% | hard |

**Negative control.** A model with one view removed: the pages needing it must say so.
**Overturned by.** A page that is right for one model and wrong or silently empty for another.
**Limitation.** Two of the three share an ancestor, so viva-mgen carries most of the evidence for generality.

## Study 6. Reproducibility on a clean installation

**Question.** Does a new user, following only the README, get the same Explorer?

**Hypothesis.** Same model build and Explorer commit give the same content on any machine.

**Method.** Install twice from nothing (new environment, empty home folder, no locally made lists), on macOS and on Linux. Linux uses viva-mgen, whose repository is public.

| Test | Limit | Kind |
|---|---|---|
| README steps completed with no undocumented step | 100%, both systems | hard |
| Model views identical between installs | identical after removing dates and paths | hard |
| Server replies identical, 500 requests | 0 differences after the same clean-up | hard |
| Content that depends on files only one machine has | 0 | hard |
| Same comparison opened on both | same statistics to 1e-6 relative | hard |
| Pages saved in the online demo against the Explorer they came from | 0 differences beyond the demo's own bar and links to pages not saved | hard |

**Failure expected in advance.** Names and colours of the metabolism network depend on a list made on each machine. This is recorded as a real failure, not excused.
**Limitation.** Two systems, one of them with viva-mgen only.

## Study 7. Rigor of the existing tests

**Question.** Would the current tests notice if the Explorer became wrong?

**Hypothesis.** They detect every fault that changes what a user sees.

**Method.** Introduce faults on a disposable copy and see whether any test fails.
- **Seeded faults:** 64, in 8 classes of 8 (missing shown as 0, wrong unit, shifted time step, wrong sign, swapped id, wrong match, wrong category, unwanted write). They are written without looking at the tests, and include faults in the page itself.
- **Random faults:** 200 small automatic code changes in the numerical modules.

| Test | Limit | Kind |
|---|---|---|
| Critical seeded faults detected (invented value, wrong id or match, unwanted write) | 100% | hard |
| All other seeded faults detected | 100% | hard |
| Random faults accounted for: caught by a test, or shown to change nothing a user could see | 100% | hard |
| Random faults caught by the tests as they are today | share, with its 95% interval | reported: the starting point |
| Tests that cannot fail | 0 | hard |
| Items on the coverage list, for each model that supports them, with at least one end-to-end test | 100% of supported cells | hard |
| Unexplained skipped tests | 0 | hard |
| Lines of the numerical modules run by a test, or listed with the reason they are not | 100% | hard |

**Negative control.** The unchanged code passes 3 times in a row, so that a failure means a fault was found.
**Needs.** Coverage and mutation tools (not installed; they would go in a separate environment) and long test runs that take simulation slots.
**Limitation.** Undetected faults of a kind we did not think of stay undetected. This study is expected to fail at first; its list of gaps is the useful result.

## Study 8. New processes, species and reactions

**Question.** Are additions to a model shown, and in the right category, without changing the Explorer?

**Hypothesis.** Everything a model declares is listed correctly; anything undeclared is shown as unknown, not guessed.

**Method.** (a) A synthetic model with about 40 known additions: processes, genes, RNAs, proteins, complexes, metabolites, reactions, a transcription factor, and some deliberately undeclared. (b) A real extension of v2ecoli that adds a process, read only. Its list of expected additions is written from the code difference and **checked by Rashmi before the Explorer is opened**.

| Test | Limit | Kind |
|---|---|---|
| Declared additions listed and searchable | 100% | hard |
| Declared additions in the right category | 100% | hard |
| Undeclared items shown as "other" or unknown | 100%; 0 guessed | hard |
| Baseline items whose category changed | 0 | hard |
| Viewer code changes needed | 0 lines | hard |
| Changes the page credits to the new process, against those recorded for it | 0 differences | hard |

**Negative control.** The baseline model shows none of the additions.
**Limitation.** The last test needs a short recording of the real extension, or uses the synthetic model alone.

## Study 9. Legibility and interpretability

**Question.** Can scientists read every page on their own screen and reach the right conclusion?

**A. Layout.** Every page type at 1280, 1440, 1920, 2560 and 3840 px wide; zoom 100, 150 and 200%; Chrome and WebKit (Safari's engine).

| Test | Limit | Kind |
|---|---|---|
| Overlapping or cut-off text, labels or controls | 0 | hard |
| Sideways scrolling of the page (wide tables may scroll inside their box) | 0 | hard |
| Text smaller than 11 px at 100% zoom | 0 cases | hard |

**B. Accessibility.** Limits from the W3C's WCAG 2.2, level AA (approved by Rashmi, 2026-12-28).

| Test | Limit | Kind |
|---|---|---|
| Contrast, light and dark | ≥ 4.5:1 text; ≥ 3:1 large text and graphics | hard |
| Information given by colour alone | 0 cases | hard |
| Everything usable from the keyboard | 100% of controls | hard |

**C. Use by scientists.** At least 5 scientists other than Rashmi, including someone new to the Explorer; 10 tasks with known answers; no help given.

| Test | Limit | Kind |
|---|---|---|
| Wrong answers caused by the page | 0 | hard |
| Wrong answers with their cause established | 100% | hard |
| Correct answers, time and confidence per task | reported | reported: people also make slips the page did not cause |

Two people judge each wrong answer's cause separately. If they disagree, it counts as the page's. The page is then fixed and the task repeated with new participants.

**Negative control (A, B).** A page with 10 planted layout and contrast faults: all must be found.
**Limitation.** Five people find common problems; they do not measure how often each occurs. If C may be published, ask first whether it needs an ethics (IRB) determination.

---

## New simulations the studies need

| Simulations | Study | State |
|---|---|---|
| 2 runs of viva-mgen by itself | 1 | agreed on 2026-12-31 |
| 6 lineages (3 seeds, 2 conditions) | 2, part B | in the design; not started |
| 6 seeds of one condition | 2, part B | existing sets to be checked first |
| Short runs with and without the recorder, 2 per model, and one replay | 4 | not started |
| One short vEcoli recording | 5, reused in 4 | not started |
| One short recording of an extended model | 8 | optional |

Each start is agreed with Rashmi first.

## Decided (2026-12-28)

- **Pass limits are 100%** for everything the Explorer controls. The results without a limit, and the 5% false positive rate in 2B, are explained where they appear.
- **Where it lives:** the Explorer's own repository, on the branch `investigation/explorer-validation`. Study records and grading scripts are under `workspace/`; tests of the Explorer stay in `tests/`.
- **References:** 22 papers used in Explorer work are in `workspace/references/papers.bib`.

- **Study 2B is included:** 6 new lineages, 3 seeds per condition. When they start is still to be agreed.
- **Study 6** records the machine-dependent metabolism names as a real failure.
- **WCAG 2.2** may be used for study 9B.
- **No predictions about model behaviour.** The Explorer is judged only on showing the model and its results for what they are.
