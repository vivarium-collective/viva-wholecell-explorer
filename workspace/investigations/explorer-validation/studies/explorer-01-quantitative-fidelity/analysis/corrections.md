# Corrections of the reference

Mistakes of `reference.py` or `compare_server.py`, found because a value differed, and corrected there. No limit was changed.
A mismatch that is not listed here stays a mismatch.

1. **Ribosomes on each protein's mRNA, mean.** The model has not written this list at the first step: its list is empty. The reference
   counted it as zero ribosomes; the mean is now over the steps that have a list. With that, all 4,309 proteins agree in both recordings.
2. **DnaA in all its forms.** The model's `monomer_counts` gives 319,843 copies at the first step of `basal_s0`; the raw molecule counts
   give 133 (free, with ATP, with ADP). The list counts products of the hydrolysis of DnaA-ATP as DnaA. The reference is now the raw
   counts plus the copies on promoters. Those are added up from the recorded changes of the three steps that move them (binding,
   unbinding, and the replication fork knocking them off), because the model's own list of bound factors is written before the
   fork's. This part rests on the recorder's file.
3. **Withdrawn: PD00423 in all its forms.** With amino acids the Explorer's total differs from the model's list (67 against 63 at the last
   step). A first reading blamed the list. The recorded changes show the list is right: at the last step the fork knocks two factors,
   four copies, off their promoters, and the Explorer counts them both free and bound. It stays a mismatch.
4. **Steps left out.** The first version compared molecules tracked one by one only over the steps shown. Steps the run recorded and the
   reply does not hold are now counted, under `every-step-drawn`.
5. **The lineage's clock.** In the raw output each generation's clock starts at 0. The first version compared it with the Explorer's, which
   runs on through the lineage, and called every step after the first generation wrong. The reference now lays the generations end to
   end, one second apart.
6. **Two charts in one frame.** `compare_pages.py` read the label of the second chart for the first (TU0-1186 with amino acids: 1,873
   transcripts completed so far, read as the count, which is 4). Both labels were right on the page. The reader now takes the frame's
   first label, and the whole page run was repeated with it.
7. **Three charts in one frame.** On the page of a tRNA, a frame holds three charts of its own (charged, uncharged, completed).
   `compare_pages.py` compared the first one drawn with the frame's data, which is the second's (glyT-tRNA: 1,394 charged, read as the
   uncharged count, 73). All three were right on the page. The reader now takes only frames that hold no other, and the whole page run
   was repeated with it.
8. **Short lists and pages added.** The first page run read fewer than ten values of 27 kinds of number. More pages were opened, drawn at
   random in the same way; a list that has fewer than ten values in all is read in full. The Plots and Compare variants pages were added.
9. **A first step the model did not record.** Two charts of ribosomes on unfinished mRNA start at the second step. `grade.py` counted them
   as charts of averages. The model's own list is empty at the first step (`count_steps.py` now reads this from the raw files), so there
   is nothing to draw there. 145 charts of averages remain, not 147; the limit still fails.
10. **Why reaction rates differ.** `causes.yaml` said that rates near zero were lost. Rounding the raw forward and reverse rates to
   single precision before the subtraction gives exactly the same numbers of wrong values (1,129 and 1,230), so the cause is that, and
   it also affects some large rates (2.5.1.19-RXN with amino acids: 4,731.261 shown, 4,731.251 recorded).
11. **A gene name with a "/" in it.** `reference.py` split the names in viva-mgen's own output at every "/", so MG_192 (named "mgpC, p110,
   p40, p90, pre-B/C") was not found and its amounts were not compared. They are now.
12. **Tiny charts were not read.** The page reader skipped small charts with fewer than 50 points, so the charts of 48 averages in the tables
   of a reaction's molecules and enzymes are not among the 145. The limit had failed without them, so round 1's grade is the same. Round 2
   reads them.
13. **Charts that stay at one value (round 2).** `compare_pages.py` finds a chart's scale by fitting a line through its points, and a value held
   for most of a run pulled that line to its own rounding. Two charts with every point in its place were called wrong (TU0-42652, whose
   heights are 32.55 pixels apart and are drawn to 0.1; ACYLCOASYN-MONOMER across generations). Each distinct point now counts once, and
   the two page parts were read again. The limit for a point, 0.11 pixels, is the same.
14. **Fewer than ten settings (round 2).** viva-mgen's process pages hold six settings in all. The reader opened nine pages drawn at random and met
   four. It now opens more until it has ten, or has opened every page, and records how many there are.
15. **Page parts that ran out of time (round 2).** Three parts for `basal_s0` stopped early because the computer was busy. They were read again in full.
