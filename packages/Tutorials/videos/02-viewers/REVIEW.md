# Review: 02-viewers (Viewers)

Reviewed 2026-12-06/07 by an independent reviewer. Each clip was watched as frames every 3 s, together with the
renderer's note timeline, and checked against the viewers' feedback:
- notes stay up twice their reading time;
- notes sit beside the cursor;
- a note stays up until its action happens;
- hidden dropdowns, drops and file drags are shown;
- no redundant actions;
- no test or customer names on screen.

Every clip had a full review. Then, after the recorder's last fixes, every clip got a final take, which was checked
again for names, note and key-cap placement, and regressions.

| NN | Clip (length) | Verdict |
|---|---|---|
| 01 | Add viewers to a table (1:38) | PASS |
| 02 | Configure a scatter plot (1:59) | FIX → PASS: one note put Color and Size "at the top right"; now each has its own note beside its selector (right edge, top). The Pearson setting, which showed no visible change, was dropped. |
| 03 | Configure a histogram (1:29) | PASS. The split note now sits by the small split selector. |
| 04 | Configure a bar chart (1:36) | PASS |
| 05 | Configure a line chart (1:30) | PASS |
| 06 | Viewers work together (0:59) | PASS |
| 07 | Change a viewer's settings (1:20) | PASS. Clearing the settings search between two searches is now filmed (Ctrl + A, Del). |
| 08 | Summarize a table with a pivot table (1:10) | FIX → PASS: the first note said a pivot table "sums up" rows while the cells are averages; it now says "summarizes". The Aggregate note now says to drag a header onto it. |
| 09 | Choose what a tooltip shows (0:59) | PASS |
| 10 | Copy a viewer or its look (0:49) | PASS |
| 11 | Show only some rows in a viewer (0:55) | PASS |
| 12 | Use the legend (0:55) | FIX → PASS: the Ctrl key cap covered the legend item being clicked; it now sits beside it. |

Verdicts: 12 PASS. All clips delivered.

## Still worth knowing

- 03: pressing the range handle shows a bin tooltip (853 rows) for a moment. It is harmless.
- Product: selecting rows by their headers switches the context panel away from the viewer's settings (11).
