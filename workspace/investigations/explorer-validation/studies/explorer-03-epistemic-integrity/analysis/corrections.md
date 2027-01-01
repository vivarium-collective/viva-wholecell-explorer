# Study 3: places replaced, and mistakes of the reader

Written down as they were found. No limit is changed.

## Places replaced, before the damaged copy was opened

- **P5, a growth condition's doubling time with its source removed.** The list of media gives no source for
  doubling times on the unaltered copy, so nothing could be removed. Replaced by another value with no source: the
  translation efficiency of EG10823-MONOMER, on its page (`id`). The media pages are covered by C9 and C10.
- **U6, a medium's concentration without its unit.** The page writes "mM" itself; the data hold no unit to remove.
  Replaced by another parameter without its unit: KD_RelA_ribosome, on its page (`param`).
- **C9 and C10, added:** the exchange rates removed from the run, on `media` and `medium`, so that both pages keep a
  defect. Made in the same copy as C1 to C7.

## Places replaced after the damaged copy was opened

These were seen too late; the plan asks for it before. What the damaged page said was the same as the unaltered one.

- **C8, the order in which processes ran.** How it works does not show a recorded order on the unaltered copy.
  Not counted; C9 takes its place in the type. `how` keeps P6.
- **N3, one amino acid's charged share.** The recorded page does not draw the list. The same emptied values (place 0
  of the list, alaT-tRNA) are read on that tRNA's own page.

## Mistakes of the reader

- It read some pages before they had opened (first reading of N8, S4 and S5), and took the start page for them. It now
  waits until the text has stopped changing and the start page is gone. All pages of those copies were read again.
- It closed pages while a request was still being answered, so sections seemed to be missing (first reading of P4, N3, U4
  and C6). It now waits until every request has its answer. Every copy was read again.
- The copy of cut-short runs lacked with_aa_s0, so the saved comparison (S5) could not open. Added, and read again.
- The list of new numbers misses a number that was already elsewhere on the unaltered page (N4's 1,578). Values were
  therefore also found by reading the differences between the two pages.

## Control

All ten planted faults were found: five messages removed (X1 to X5) and five false values added (X6 to X10).

## Decided with Rashmi after the first grading (2026-12-31)

- A missing unit that the page does not mention counts as an error (U1, U2, U4, U5, U6). U3 is left out: the planted
  fault never reached the page.
- A dash alone is not saying that a value is missing. The rule stands as written before the round: the page must say it in
  words. These gaps are mild (nothing false is shown) and are reported apart from false values.
- An internal error that names the missing column counts as saying what is missing (C5, C9, C10, G4, G6), and is listed
  apart as poorly worded.

## Chat

- The first version of grade_chat.py could not fail: it read parts of reference codes (such as re99e88c9) as an enormous
  number that matched anything. Found by changing one number in each answer (control_chat.py); corrected, it notices 28 of 29.
- It also passed A10, because 133 appears in the answer, as the highest value. Found by reading all 180 answers.
