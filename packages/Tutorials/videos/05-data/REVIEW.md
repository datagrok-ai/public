# Review: 05-data (Work with data)

Reviewed 2026-12-06/07 by an independent reviewer. Each clip was watched as frames every 3 s, together with the
renderer's note timeline, and checked against the viewers' feedback:
- notes stay up twice their reading time;
- notes sit beside the cursor;
- a note stays up until its action happens;
- hidden dropdowns, drops and file drags are shown;
- no redundant actions;
- no test or customer names on screen.

Every clip had a full review. 01-11 then got a final take after the recorder's last fixes, which was checked again
for names, note and key-cap placement, and regressions. 12-16 were filmed late in the night and fully reviewed.

| NN | Clip (length) | Verdict |
|---|---|---|
| 01 | Add a calculated column (1:26) | PASS |
| 02 | Aggregate rows (1:06) | PASS |
| 03 | Combine tables by joining or stacking them (2:05) | FIX → PASS: the scroll's key cap drew its arrow as an empty box ("Wheel □"); it now reads "Wheel down". |
| 04 | Link tables (1:16) | PASS |
| 05 | Column properties (1:26) | PASS. Refilmed at the end so the rename shows "price" selected under a "Ctrl + A" cap before "Price" is typed. |
| 06 | Edit cells and rows, find and replace, edit many rows at once (2:35) | PASS |
| 07 | What is in the Data menu (1:12) | PASS |
| 08 | Export data (0:57) | PASS |
| 09 | Split a column by a separator or a pattern (1:22) | FIX → PASS: the clip re-picked "name" in the RegExp dialog, which was already selected; that pick was dropped. |
| 10 | Unpivot columns into rows (1:20) | PASS. Four identical Merge picks under one note; slow but clear. |
| 11 | Categorize numbers into ranges (0:50) | PASS |
| 12 | Cluster data (0:56) | PASS. The note now says "(2 here)", the number the clip sets. |
| 13 | Fill in missing values (1:14) | PASS |
| 14 | Compare two versions of a table (1:32) | FIX → PASS: the Values note pointed at OK, and the current-row tint made a changed row look "new"; OK now has its own note, and the current row moves first. |
| 15 | Anonymize data (1:07) | FIX → PASS: the first and last notes covered the headers and first rows they talked about; they now point mid-table. |
| 16 | Compare two columns (1:09) | PASS |

Verdicts: 16 PASS. All clips delivered.

## Still worth knowing

- Product: Split Column by RegExp names its new columns r, r (2), r (3) (09).
- Product: Ctrl+Z after removing a column puts it back at another position (06).
- Product: the column properties dialog shows an internal tag, ".semantic-detection-duration" (05).
- Product: in Compare Tables, new rows are tinted the same green as the grid's current row (14).
- Product: Cluster Data with the default 3 clusters on iris splits setosa in two (12; the clip uses 2).
