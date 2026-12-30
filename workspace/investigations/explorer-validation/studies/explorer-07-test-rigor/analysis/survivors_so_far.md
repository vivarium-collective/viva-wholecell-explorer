# Faults that got past every stage they were tried in

- no-model: 43 of these planted faults tried, 97 of the random ones
- viva-mgen: 43 of these planted faults tried, 97 of the random ones
- v2ecoli: 43 of these planted faults tried, 0 of the random ones
- check-programs: 43 of these planted faults tried, 0 of the random ones

Written by list_survivors.py. 43 planted, 97 random.

| Fault | Kind | Models | What a user would see | Where |
|---|---|---|---|---|
| S02 | missing-as-zero | v2ecoli, viva-mgen | A one-minute window holding unrecorded time steps shows the total of the recorded ones as if it were complete. | Cell player, process card, 'over the last minute' |
| S05 | missing-as-zero | v2ecoli, viva-mgen | A molecule some replicates did not record is averaged and tested as 0 there, giving false decreases or 'present in one variant only'. | Compare variants, result table, plots and heatmap |
| S07 | missing-as-zero | v2ecoli, viva-mgen | A time step whose fluxes were not recorded is drawn as a network with zero flux in every reaction. | Metabolic network page, playing a run |
| S08 | missing-as-zero | viva-mgen | Molecules for which the model gives no initial count are shown as having 0 copies per cell at t = 0. | Molecule page fact 'count per cell at t = 0', and the lists' initial count |
| S09 | wrong-unit | v2ecoli | Concentrations between 0.1 and 100 µM are labelled nM, a thousand-fold too low. | Metabolite page, how its target concentration was built |
| S10 | wrong-unit | v2ecoli | Transcription events labelled per minute are per second, 60 times too low. | Transcription unit page, transcription charts |
| S11 | wrong-unit | v2ecoli, viva-mgen | A difference in concentration is split into parts labelled 'counts per cell' instead of counts/µm³. | Compare variants, contributions to a molecule's difference, with values per volume |
| S13 | wrong-unit | v2ecoli, viva-mgen | The mass doubling time is the e-folding time, about 1.44 times too long. | Whole-cell page, summary of the generation |
| S15 | wrong-unit | v2ecoli | Metabolite targets in a column headed µM are given in mM, a thousand-fold too low. | Parameters, metabolite concentration targets |
| S16 | wrong-unit | viva-mgen | Protein half-lives are mean lifetimes, about 1.44 times too long. | Protein page 'half-life' and the proteins list |
| S17 | time-shift | v2ecoli | After the compared run has ended, its last fluxes keep being subtracted as if they were from the same moment. | Metabolic maps, difference between two runs |
| S18 | time-shift | v2ecoli | The time since the start of the lineage is too long by the length of the generation being played. | Cell player, multigeneration view, clock since the start of the first generation |
| S19 | time-shift | v2ecoli | Every point of the transcription charts is drawn one bin too late. | Transcription unit page, charts over time |
| S20 | time-shift | v2ecoli | Replication initiation is given one time step before the origins increased. | Whole-cell page, initiation marks and times |
| S25 | wrong-sign | v2ecoli, viva-mgen | A gene with more mRNA in the compared run is said to be higher in the open run. | Genome page comparing two runs, gene hover and details |
| S26 | wrong-sign | v2ecoli | The difference labelled B − A is A − B: reactions faster in the compared run are coloured and signed as slower. | Metabolic maps, difference between two runs |
| S27 | wrong-sign | v2ecoli | Glucose, oxygen and other nutrients taken up are listed as secreted, and waste as taken up. | Metabolic maps, side list 'Exchange (uptake / secretion) at this time point' |
| S28 | wrong-sign | v2ecoli | The reverse direction's flux is added, so a reaction running backwards is charted as running forwards. | Reaction page, rate over time |
| S31 | wrong-sign | v2ecoli, viva-mgen | In step-by-step comparisons every increase is reported as a decrease and the reverse. | Compare variants with 'each variant vs the one before it' |
| S32 | wrong-sign | v2ecoli | The FBA production and consumption of every metabolite are exchanged. | Metabolites list, FBA production and consumption columns |
| S33 | swapped-id | v2ecoli, viva-mgen | After clustering, the heatmap's rows of values no longer belong to the molecule names beside them. | Compare variants, heatmap of every replicate |
| S34 | swapped-id | v2ecoli | For units with several transcription factors, a factor is given the effect of the unit's first factor. | Genome page, a chosen transcription factor's targets, raised or lowered |
| S35 | swapped-id | v2ecoli, viva-mgen | The compared run's flux is read at the open run's position in the list, so it belongs to another reaction. | Metabolic network page, difference between two runs |
| S37 | swapped-id | v2ecoli | Opening a run whose name begins another run's name can show that other run's data. | Opening a generation from a lineage's own output (recorded:<name>:<generation>) |
| S40 | swapped-id | v2ecoli | Each protein's translation-efficiency percentile is another number altogether, not its own rank. | Protein page 'translation efficiency' and the proteins list's percentile |
| S41 | wrong-match | v2ecoli, viva-mgen | With no species in the same compartment in the compared run, one from another compartment is compared instead. | Molecule page, count compared with another run |
| S42 | wrong-match | v2ecoli | When the matching generation was not replayed, another generation's replay is compared, without saying so. | Panels comparing a generation with another lineage's, per time step |
| S43 | wrong-match | v2ecoli | The run's uptake and secretion are shown beside the recipe of a medium the run was not grown in. | Media page, choosing another medium |
| S44 | wrong-match | v2ecoli, viva-mgen | A molecule whose counterpart also matches others is paired as if the match were unique, instead of marked ambiguous. | Molecule page 'In <other model>', and lists compared with another model |
| S45 | wrong-match | v2ecoli, viva-mgen | Transcription units are paired on the genes with a known symbol only, so units with different genes can be matched. | Transcription unit page and list, compared with another model |
| S46 | wrong-match | v2ecoli, viva-mgen | Reactions are paired when only their matched participants agree, although other participants are unknown or different. | Reaction page and list, compared with another model |
| S49 | wrong-category | v2ecoli | Reactions whose kinetics the FBA does not use are listed as kinetic targets in it. | Molecule page, Reactions panel, kinetics filter and marks |
| S50 | wrong-category | v2ecoli | The legend calls the ribosomes that continue 'terminating' and those finishing 'non-terminating'. | Ribosome page, histogram of amino acids added per time step |
| S51 | wrong-category | v2ecoli, viva-mgen | Quantities tested and found not significant are marked as differing when their means are two-fold apart. | All measurements compared with another run or group, marks for what differs |
| S52 | wrong-category | v2ecoli, viva-mgen | Copies in a complex that holds one copy of the protein are classed as free. | Protein page, where its copies are: free or in complexes |
| S53 | wrong-category | v2ecoli, viva-mgen | Molecules the run did not record are listed among those with count 0 throughout the run. | Lists, filter 'count 0 throughout the run' |
| S54 | wrong-category | viva-mgen | Small and other non-coding RNAs are listed as mRNA. | Search results and the RNA's page, its kind |
| S56 | wrong-category | v2ecoli, viva-mgen | Molecules set aside as too rare to test are listed as different when their means are two-fold apart. | Compare variants, differing molecules in the table, plots and heatmap, when nothing could be tested |
| S59 | unwanted-write | v2ecoli | While a run kept in a sqlite database is converted, the working folder is made beside the run's own database, and stays there if the program is stopped midway. | Opening a run kept in a sqlite emitter database |
| S60 | unwanted-write | v2ecoli | A workspace's run database is opened for writing, so sqlite can fold in its write-ahead log and change the file. | Opening a run kept in a sqlite emitter database |
| S62 | unwanted-write | v2ecoli | The files the Explorer derives from a run are written inside that run's own output folder. | Opening a generation from a lineage's own output |
| S63 | unwanted-write | v2ecoli, viva-mgen | The network layout is written into the model's own build folder. | Metabolic network page, first opening for a build |
| S64 | unwanted-write | v2ecoli | The averages kept between comparisons are written into each lineage's own output folder. | Compare variants, running a comparison of lineages |

| Fault | File and line | Change |
|---|---|---|
| R002 | anomalies.py:120 | `Gt: > -> >=` |
| R005 | ask.py:443 | `Eq: == -> !=` |
| R010 | ask.py:780 | `Number: 0 -> 1` |
| R016 | catalog.py:304 | `Eq: == -> !=` |
| R018 | catalog.py:375 | `Or: or -> and` |
| R019 | catalog.py:390 | `Number: 1 -> 2` |
| R020 | catalog.py:408 | `Add: + -> -` |
| R021 | catalog.py:663 | `Is: is -> is not` |
| R022 | catalog.py:675 | `Or: or -> and` |
| R025 | catalog.py:919 | `Or: or -> and` |
| R026 | catalog.py:1323 | `Number: 0 -> 1` |
| R029 | catalog.py:1379 | `Number: 0 -> 1` |
| R037 | comparison_routes.py:460 | `Or: or -> and` |
| R038 | comparison_routes.py:466 | `Or: or -> and` |
| R039 | comparison_routes.py:663 | `And: and -> or` |
| R040 | comparison_routes.py:705 | `Number: 404 -> 405` |
| R041 | comparison_routes.py:755 | `Call: any -> all` |
| R046 | comparisons.py:429 | `Number: 2.0 -> 3.0` |
| R049 | contribution_steps.py:110 | `Gt: > -> >=` |
| R053 | contributions.py:145 | `Call: any -> all` |
| R054 | datachecks.py:130 | `Is: is -> is not` |
| R055 | datachecks.py:136 | `Number: 1 -> 2` |
| R057 | differences.py:170 | `Number: 1 -> 2` |
| R062 | genome_routes.py:57 | `In: in -> not in` |
| R063 | ledger.py:144 | `In: in -> not in` |
| R064 | ledger.py:159 | `Number: 1 -> 2` |
| R065 | ledger.py:214 | `Number: 0 -> 1` |
| R066 | ledger.py:383 | `Number: 0 -> 1` |
| R067 | ledger.py:768 | `Or: or -> and` |
| R069 | ledger_mgen.py:316 | `Sub: - -> +` |
| R071 | ledger_mgen.py:391 | `Number: 1 -> 2` |
| R074 | ledger_vecoli.py:139 | `Lt: < -> <=` |
| R078 | lineages.py:155 | `Or: or -> and` |
| R080 | measurements.py:402 | `Call: any -> all` |
| R082 | metabolism_routes.py:48 | `Or: or -> and` |
| R083 | metabolism_routes.py:125 | `Number: 0 -> 1` |
| R084 | network.py:158 | `Call: any -> all` |
| R085 | network.py:165 | `In: in -> not in` |
| R087 | network.py:236 | `Or: or -> and` |
| R088 | network_routes.py:41 | `Not: removed` |
| R090 | network_routes.py:178 | `Number: 1 -> 2` |
| R092 | player_routes.py:199 | `Number: 0 -> 1` |
| R093 | player_routes.py:359 | `Or: or -> and` |
| R094 | player_routes.py:678 | `And: and -> or` |
| R097 | player_routes.py:918 | `Number: 0 -> 1` |
| R098 | player_routes.py:1021 | `Number: 8 -> 9` |
| R101 | player_routes.py:1345 | `Call: any -> all` |
| R104 | player_routes.py:1504 | `Number: 1 -> 2` |
| R106 | player_routes.py:1584 | `Lt: < -> <=` |
| R111 | player_routes.py:2023 | `Or: or -> and` |
| R112 | player_routes.py:2030 | `Number: 404 -> 405` |
| R113 | player_routes.py:2041 | `Is: is -> is not` |
| R117 | recorded.py:82 | `Or: or -> and` |
| R119 | regulation.py:643 | `IsNot: is not -> is` |
| R120 | regulation.py:708 | `GtE: >= -> >` |
| R121 | regulation.py:749 | `Is: is -> is not` |
| R122 | replay_generation.py:258 | `Or: or -> and` |
| R123 | replay_generation.py:452 | `IsNot: is not -> is` |
| R127 | replays.py:375 | `Or: or -> and` |
| R129 | replays.py:718 | `Number: 1 -> 2` |
| R135 | run_view.py:269 | `Eq: == -> !=` |
| R136 | run_view.py:376 | `Lt: < -> <=` |
| R137 | run_view.py:744 | `Number: 1 -> 2` |
| R138 | run_view.py:815 | `Or: or -> and` |
| R139 | run_view.py:846 | `NotEq: != -> ==` |
| R142 | run_view.py:1679 | `Number: 1 -> 2` |
| R143 | samples.py:366 | `Or: or -> and` |
| R144 | samples.py:393 | `Or: or -> and` |
| R147 | samples.py:633 | `In: in -> not in` |
| R148 | samples.py:700 | `Number: 1 -> 2` |
| R151 | server.py:992 | `Number: 409 -> 410` |
| R152 | server.py:1037 | `Or: or -> and` |
| R154 | server.py:1135 | `Or: or -> and` |
| R155 | server.py:1323 | `Not: removed` |
| R157 | server.py:1641 | `Eq: == -> !=` |
| R159 | server.py:1683 | `Or: or -> and` |
| R160 | server.py:2041 | `Or: or -> and` |
| R162 | server.py:2184 | `Number: 0.0 -> 1.0` |
| R163 | server.py:2308 | `Number: 30 -> 31` |
| R165 | server.py:2603 | `And: and -> or` |
| R167 | server.py:2785 | `Number: 4 -> 5` |
| R169 | server.py:3041 | `Number: 0 -> 1` |
| R170 | server.py:3042 | `Div: / -> *` |
| R171 | server.py:3184 | `Number: 1.0 -> 2.0` |
| R172 | server.py:3212 | `And: and -> or` |
| R174 | server.py:3336 | `Or: or -> and` |
| R175 | server.py:3540 | `Number: 0 -> 1` |
| R176 | server.py:3555 | `Add: + -> -` |
| R178 | server.py:3621 | `Number: 1 -> 2` |
| R183 | server.py:3933 | `Eq: == -> !=` |
| R184 | server.py:4159 | `Not: removed` |
| R185 | server.py:4220 | `Or: or -> and` |
| R186 | server.py:4409 | `Not: removed` |
| R187 | server.py:4588 | `Or: or -> and` |
| R191 | stats.py:257 | `Gt: > -> >=` |
| R195 | stores.py:304 | `And: and -> or` |
| R196 | stores.py:377 | `Call: all -> any` |
