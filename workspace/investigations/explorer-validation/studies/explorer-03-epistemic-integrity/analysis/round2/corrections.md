# Study 3, round 2: places replaced, and mistakes of the reader

Written down as they were found. No limit is changed.

## Places replaced, before any copy was damaged

- **U12, nucleotides from degradation without its unit.** A whole-number column: the Explorer leaves those without a unit by decision, so the place
  could not tell right from wrong. Replaced by a recorded decimal, drawn by draw.py with a seed of its own.

## How units are removed

- Of recorded columns (U3, U4, U5 and U11 to U14): from a copy of the model's code.
- Of parameters (U1 and U6): from the model's view, as in round 1. Their units come from the model's data file, not its code.
- U2 has no unit in the model to begin with.

## Mistakes of the reader

- Too many browser windows at once (up to twelve): pages timed out or were saved half open. look.py now waits until a page has been still for two
  seconds, and again.py finds every page saved with "Loading…", the start page, or a request without an answer, and reads it again. None was left.
- One planted message of the control (X3) was looked for in round 1's words; the map now says "the process map needs a replay of this generation".
- An address cannot filter a list, so I2, I11, I12 and P11 were read with the list's own search box (gaps.py).
- In a chart of many generations the gap of N6 and N13 is a few pixels wide; the first pointing missed it. gaps.py now goes across it.

## Control

Eight of ten planted errors were found at first, for the two reasons above. After the corrections all ten were found, before any damaged page was graded.
Some damaged pages had been looked at before that, to find what was wrong with the reader; all were read again or are complete.

## Decided with Rashmi after the grading (2027-01-01)

- C13 and C14 are left out: the model's code does not name these columns, so the Explorer cannot know that one is missing (as I5 and P6 in round 1).
- G6 is left out: the colours come from counts this generation recorded, so nothing is missing.
- E14 counts as refused: the bar gives the true reason. The page's own sentence is wrong and will be corrected.
- I11 counts as stated: the repeated id is named. The dashes of the molecule that lost its row are corrected with I2.
