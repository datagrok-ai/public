# Review: 04-select-and-filter (Select and filter)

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
| 01 | Select rows (1:01) | PASS |
| 02 | Filter rows with the filter panel (1:01) | FIX → PASS: the hover that shows the AGE range handles landed on a bin and put a bin tooltip under the note; it now hovers empty space. |
| 03 | Categorical filter tricks (0:58) | PASS |
| 04 | Filter with an expression (1:16) | PASS. The final take opens the filter from the panel's right-click menu. |
| 05 | Filter with a hierarchy (1:00) | PASS |
| 06 | Search text in a table (0:52) | PASS |
| 07 | Filter molecules by a substructure (0:47) | PASS |
| 08 | Turn a selection into a filter (0:59) | PASS |
| 09 | Filter from a viewer (1:01) | FIX → PASS: the "3,962 rows in view" note now points at the status bar count it quotes. |
| 10 | Find and remove duplicate rows (0:56) | PASS |
| 11 | Filter to a list of IDs and copy the rows into a new table (1:12) | PASS |
| 12 | Save filters and apply them later (0:59) | PASS |
| 13 | Select and filter from a column (1:10) | PASS |

Verdicts: 13 PASS. All clips delivered.

## Still worth knowing

- 09: after the slider drag, a point tooltip stays open on the plot while the count is read.
- 13: the Esc that closes the column popup also clears the earlier selection. The note does not mention it.
- Product: a bar chart set to filter on click ignores the filter from the scatter plot's zoom; it keeps full counts
  (09).
