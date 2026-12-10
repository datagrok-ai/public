# Review: 08-end-to-end (From data to answers)

Reviewed 2026-12-06/07 by an independent reviewer who did not make the clips. Every delivered take was checked in
full (the renderer's note timeline for reading time and late notes, plus frames at each step and every few seconds),
then checked again after the final pass, when every clip was filmed once more with the final tools. The checks follow
the viewers' feedback: reading time 2x, notes beside the cursor, a note up until its action happens, hidden dropdowns,
drops and file drags shown, no redundant actions, no test or customer names on screen.

| NN | Clip (length) | Verdict |
|---|---|---|
| 01 | From a file to a shared dashboard (2:39) | PASS after a fix: a redundant re-pick of DIS_POP is gone, the colleague is the demo user Sam Rivera, and leftover test dashboards are hidden. The viewers' earlier points (Color selector, histogram column picked on camera) are solved. |
| 02 | Explore a new dataset (2:03) | PASS after a fix: the histogram note claimed the price spread before price was picked; it now says "add a histogram, then pick price". Closing the panel has its own note. |
| 03 | Compare groups (1:53) | PASS after a fix: "within every race the men's box sits higher" was not true for one race; it now says "In most races". A test layout card is gone. |
| 04 | Clean and reshape a table (2:09) | PASS after a fix: the BMI formula has its own note and time to read it; a customer item left the Data menu. |
| 05 | Combine two tables to answer a question (1:59) | PASS. "Camembert Pierrot sells the most: 1,577 units" matches the tooltip. |
| 06 | From molecules to a shortlist (2:05) | PASS after a fix: the "most potent sit on the left" claim came before the activity column was picked; it now comes after the pick. |

Verdicts: 6 PASS.

## Still worth knowing

- Product: the box plot's category tooltip counts unfiltered rows ("Black, 157 rows" while the filtered RA set has
  96 Black patients) (03).
- Product: the current-object label at the top right reads "null" after the correlation cell is opened (02).
