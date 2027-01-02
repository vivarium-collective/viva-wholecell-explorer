# Adding a model to the Whole-Cell Explorer

How the Explorer reads a model, and how to connect a new one through its builders. For using the Explorer,
see the [README](../README.md).

## How the Explorer reads a model

<img src="img/how-it-works.png" width="920" alt="How the Explorer reads a model. On the model's side, run in the model's own environment: the model repository (v2ecoli, vEcoli, viva-mgen) holds the model build and the simulation. Builders, one per view and per model, export the build as versioned JSON views: name_index (molecules, reactions), process_catalog (processes and their wiring), regulation (genes, RNAs, transcription factors), model_facts (the model's lists) and model_identity (organism, database), keyed by the build and the builders' code. A recorder hooks every process's update during a simulation and writes a recording: every change each process made to each molecule, and the cell's measurements, checked against the cell at every step. On the Explorer's side, with no model code: viva-wholecell-explorer, a local web server and page, reads the views and recordings and serves searchable molecule, gene, reaction and process pages, lists of the model's contents, a molecule's count over a run with the processes that changed it, the process map, measurements, lineages and comparisons, offering only what the model supports. It is read by a browser, the vivarium-workbench, or a chat assistant. A conformance check confirms that the views, a recording and the Explorer's pages agree, for every model.">

The viewer never imports model code. Everything it knows about a model comes from **views**:
versioned JSON written by the builders, which run inside the model's repository with its own Python.
Each view is keyed by the model build, the model's code, the builders and the simulation's settings.
A simulation produced on any branch is therefore displayed with that branch's own processes and
settings, and a single Explorer can compare simulations from different branches.

| Model | Recognised by | Supported |
|---|---|---|
| **v2ecoli** | a v2ecoli checkout | model pages, process catalog, runs (full history and distilled), recording, replays |
| **vEcoli** | a vEcoli checkout | the same: replays use the run's own Nextflow command, through vEcoli's runner |
| **viva-mgen** | a viva-mgen checkout; its model build is its `datasets/` folder | model pages: molecules, genes and their RNAs and proteins, complexes, reactions, transcription factors, processes; recording (a whole cell cycle, in minutes), molecule counts over time with the processes that changed them, the process map, plots and measurements, the whole-cell page, the model pipeline. Not yet: replays, media |

## Connecting a new model

A model is added as a **family**: the package that marks a checkout of it (in
`viva_wholecell_explorer/checkout.py`), and its builders in `viva_wholecell_explorer_builders/<family>/`.
Each builder writes one view, run with the model's own Python:

| View | What it gives the Explorer |
|---|---|
| `name_index` | every molecule and reaction: names, kinds, compartments, starting counts, what catalyses what; an amount the model keeps under a name that is no single gene's own (`kept_as`: why, and the genes it concerns) |
| `process_catalog` | every process: its class, the stores its ports are wired to, its settings and source |
| `regulation` | genes, their RNAs and proteins, transcription factors, complexes |
| `model_facts` | the model's lists (amino acids, NTPs, exchanges ...) that pages group things by; where the origin is on the genome (`genome`: `origin`, `length`, and `before`, added to a place counter-clockwise of it; and `sites`: the `origin` and the `terminus`, each `at` its middle and, where known, `from` and `to` its ends, said on hover; and `other_genes`: genes on the genome the model does not simulate, each `id`, `symbol`, `from`, `to`, `forward`, `kind`, left out where not known; and `gene_pages`, where the linked database has a page for each gene: its `url` with `{}` for the gene's id, the ids `missing` from it, and the `note` said of those), so the Cell player can give genome positions and the Genome page can draw every gene (it is offered when `CHROMOSOME` names an `origin`) |

Three more (`parca_sources`, `cache_check`, `workflow_branch`) describe a ParCa model build and the code
it was made from.

A family may also declare its whole-cell page in `whole_cell.py` (plain data, no model code): the panels,
each quantity's recorded column, label and unit, with where in the model each meaning comes from.
Its `CELL` says what the Cell player draws of the cell: its size, machinery and, optionally, its shape (a rod of
known width), envelope and a `slice`. The slice draws the cell as a slice through its middle, to scale: its thickness,
what is drawn in the cytoplasm and on the DNA, and each thing's size across, with its source. Each thing drawn is its
recorded count × the slice's share of the cell's volume. v2ecoli's `whole_cell.py` is the example.
Its `PROCESSES` says which processes the Cell player's Process card can draw, and how. An "assembly" is a complex
formed from its subunits, one picked at a time. Each process names:
- the listener column with how many times each of its reactions happened at each step;
- the type of its reactions in the name index, whose order is the column's;
- its own name in the run's record, which the events × stoichiometry are checked against.

For an assembly, a binding and a relay (below), the chromosome marks the genes that encode the proteins and RNAs in it,
with their transcription starts, where the model has them.

A "binding" is a reversible reaction, for a process that records what it did to molecules rather than how many times
each reaction happened. The card reads a reaction's net events (forward − back) from the recorded change of a molecule
that no other reaction of the process makes or uses, never from a fit; a reaction without one says so. Besides its
reactions' type and its name in the run's record, it names the listener column of its rates (`rates`, one per molecule,
per second) and the model facts' ids that give the column's order (`rates_of`), for runs without that record.

A "relay" is a group passed along proteins (a two-component system: a sensor passes its phosphate to its regulator), for
a process that solves its reactions together and records only the change in each molecule. How often each reaction
happened cannot be known from that, so the card shows, for each protein, the net number of copies that went from the form
without the group to the form with it. It names the model facts that list its systems (`systems`: each its proteins in the
order the group goes, with their two forms) and the words for the group (`group`). It needs a run with its own record of
each process's changes.

An "occupancy" is a set of factors drawn anew onto their sites at each step (transcription factors on promoters). The card
shows a factor's active and inactive copies when the process ran, the chance each promoter is bound, and how many were;
the cell shows every promoter it can bind, filled where it is bound. It names:
- the model facts that list the factors, each with its active and inactive molecule (`factors`), in the order of the
  regulation view's `tfs`;
- the listener columns, one value per factor, of the chance (`chance`), the promoters it could bind (`sites`) and those it
  bound (`bound`), and the column of each unit's promoter copies (`site_copies`);
- the chromosome layer that lists what is bound where (`layer`, with its `unit` and `which` columns);
- the process that releases them (`release`).

The number bound is read from the run's own record of the process's changes, and the listener's is checked against it.
The card states the chance as active ÷ (active + inactive) copies and checks that too: a model with another rule needs
its own words there.

A "sites" is one protein on its binding sites along the chromosome, in groups (DnaA on its boxes), for a model that lists
every site at each step and draws at random which of a group are filled. The card shows how many sites of each group hold
each form of the protein, a row for each origin in a group counted per origin, and the free copies; the chromosome shows
every site at its place. It names:
- the listener columns with one entry per site (`columns`: its `coordinate`, `domain`, `pool` and `form`, 0 for an empty
  one) and the column of how many there are (`total`), which a step's lists must match to be drawn;
- the protein's `forms` (the number in the `form` column, and its molecule) and the `pools` (the number in the `pool`
  column, the forms that bind it, and `per_origin`);
- the processes that release bound copies besides the binding one (`releases`): the change in bound copies is checked
  against the free ones these took and gave back. Where the protein also binds other sites the same processes free it
  from, `elsewhere` names what puts it there and what releases it at the next step, and those copies are left out;
- the whole-cell quantity that rises when an origin is replicated (`origins`);
- what to say for a run in which nothing is ever bound (`unbound`).

A "track" is molecules that start on a transcription unit, move along it and leave at its end (RNA polymerases), one unit
picked at a time. The card shows the unit's share of all starts before and after the crowding limit, how many started, are
on it and left (finished, cut short by a replication fork, stopped early), and the unit to scale with each one at its
recorded place on each copy (played slowly, each glides from one recorded place to the next). How many are on it is
checked against those that started less those that left. The starts and ends are read from the run's per-unit records (`regulation.ExpressionSeries`). It names:
- what moves, in the singular and the plural (`what`), and the free ones' molecule (`free`);
- what each makes on its way, in the singular and the plural (`makes`), only where its length is the distance the maker has
  come from the unit's start: it is then drawn growing from each one. Leave it out otherwise;
- the process that then takes those RNAs apart (`fate`), as the run's record names it: an mRNA unit's card goes on to its
  copies in the cell, how many were cut and removed at each time step, and its half-life in the model beside the one its
  copies had. These are worked out from the run's per-unit counts and checked against its count of RNAs degraded for each
  gene. It assumes that a cut mRNA leaves the translatable count at once and is removed in the step after it is both cut and
  full length: leave it out where that is not so. For a unit of other RNAs, how many of each were degraded
  at each time step;
- the chromosome layer that lists them (`layer`), with its `id`, `initiations` and `count`: which unit each is on is worked
  out from these (`polymerases.py`), and one there since birth is said to be unknown;
- the column of the chance of stopping early (`stop_chance`), all 0 in a run where the model has it switched off;
- the counts of a time step over the whole cell, a chart each in a section of their own below the unit's (`cell`: `column`, `label`,
  and `about` where the label needs more).

A "template" is molecules that start at a gene on an mRNA, read along it and leave with a finished protein (ribosomes), one
protein picked at a time. The card shows how many started, are making the protein (on finished mRNAs and on those still being
made), finished and were lost with their mRNA. The chromosome and the cell draw the protein as when it is followed. The starts and how many there are come from the run's
per-protein records (`regulation.ExpressionSeries`), and those that finished from what the process added to the protein in
the run's record. Those lost are worked out from these. It names:
- what reads, in the singular and the plural (`what`);
- the column of how many were lost with their mRNA over the whole cell (`lost`): those worked out for every protein, added
  up, are checked against it;
- what a reader should know of how the model does it, shown behind the card's button (`notes`);
- what then becomes of the proteins (`fate`, optional): the process that degrades them (`writer`), the column of the amino acids
  used in the time step (`used`), and what to know of how the model does it (`notes`). The card then
  also charts the protein's copies, all and free, and those degraded at each time step, and says its half-life in the model (with its source) and in the run;
  in the cell, copies break up as they are degraded. How many were comes from the run's record of what each process changed; a run
  without one says so. What each protein is made of (`model_facts`, `protein_parts`: `ids`, `codes`, `water`, `of`) is for a check
  over all proteins: that the amino acids given back and the water taken are those of the proteins degraded;
- the counts over the whole cell, as for a "track" (`cell`).

A "pieces" is RNAs that are cut into the mature RNAs on them, one RNA picked at a time. The card shows the RNA to scale with
the mature RNAs on it and what is trimmed off, how many are finished and not cut yet, were cut in this time step and in the last
minute, and the enzymes it needs. The chromosome and the cell show it being made, as the "track" that makes it does. How many
were cut comes from the run's per-unit records (`regulation.ExpressionSeries`), and what is on each RNA, and which enzymes it
needs, from the `model_facts` view (`rna_roles`: `makes`, `cistrons`, `cut_by`). Two checks run over all the RNAs: that those waiting at the end of
a time step are the ones cut in the next, and that the nucleotides trimmed are the run's own count. It names:
- the column of how many of each enzyme there are (`enzymes`), and the `model_facts` list that gives its order (`enzymes_of`);
- the column of the nucleotides trimmed off all the RNAs cut (`trimmed`).

A "rounds" is rounds of chromosome replication. The card shows what starts a round and how near it is, where each round's
forks are over the run, and how much each has copied; the chromosome and the cell show the forks in their round's colour. The
forks are those of the `chromosome` view (`forks`): the ones that appear together, on every copy that has them, are one
round. It names:
- the whole-cell quantity that counts the origins (`origins`);
- what starts a round (`starts`). The first whose settings the run was made with (`where`: a setting and the values that
  turn it on) is used, so the last one has none. Each start in the run is checked against it, and the card says when they do not agree:
  - by a "share": the column of the amount for each origin ÷ what is needed (`share`), the column of what is needed
    (`needed`), and what it is (`what`, `unit`);
  - by "sites": an origin starts once its own sites are all filled. The "sites" process (`process`), its group counted per origin
    (`pool`), the form that counts (`form`), what to call them (`called`), and the names of the settings that hold how long they
    must be filled (`hold`) and the wait after that (`delay`), in seconds. A setting the run did not record is left out, not
    assumed.

A family also gives a `model_identity` view: its organism (in the model's own words), its logo, the
database its ids link to (or none) and a few things to try first. The page assumes no organism.

Models from v2ecoli's ParCa lineage (v2ecoli, vEcoli) share v2ecoli's builders where they have none of
their own. Any other family has only the views it builds; for a view it does not build, the page goes
without. viva-mgen (`viva_wholecell_explorer_builders/mgen/`) is the example of such a family.

The page offers only what the model supports (the server says which, in `/api/meta`): simulations where
the family has a recorder (`replays.RECORDERS`); the whole-cell page where the family declares its panels
(`whole_cell.py`: each panel's recorded columns, labels and units, read as plain data); and the pages that
read a ParCa build (media and conditions, ParCa's parameter tables, replays) for the ParCa lineage. For any other model they are hidden, and opened by their
address they say why.

A family's recorder writes the same ledger as the *E. coli* models': every change each process made to
each molecule, checked against the model's own amounts at every recorded step. viva-mgen's
(`ledger_mgen.py`) keeps amounts as real numbers where the model does (its proteins), sums the changes
over 60-second bins, and writes the cell's scalar observables as `measurements.npz`.

### Checking a model

`python -m viva_wholecell_explorer.conformance` checks that the Explorer shows a model correctly. Run it
with the model's own Python; it builds the model's views, starts an Explorer, and reads its pages:

```
python -m viva_wholecell_explorer.conformance --model-repo <checkout> --cache <build> [--run <recording>]
```

It checks the views (every molecule has a name, a kind and its compartments; every species belongs to one
entry; reactions, catalysts, complexes and regulation name molecules that have pages; every process is
wired), a recording (every step closes; every species it recorded has a page, or the recording says why;
starting amounts are the model's), and the pages themselves (every molecule page loads; a page shows the
ledger's counts, unrounded; a molecule the run did not record says why, and lists leave it blank).
What the model's own data says, such as a reaction naming a molecule the cell keeps no amount of, is
reported as a notice, not a failure. `tests/test_conformance.py` runs it on each model the machine has
and, in CI, proves each check catches the mistake it is for.
