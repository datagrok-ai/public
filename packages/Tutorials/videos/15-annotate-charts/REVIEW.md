# Review: 15-annotate-charts (Annotate and explain charts)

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
| 01 | Draw reference lines with formula lines (1:26) | PASS |
| 02 | Mark a group of points with an annotation region (1:00) | PASS |
| 03 | Label points with structures (1:17) | PASS. The size note now explains why fewer labels show: "bigger structures, so fewer fit". |
| 04 | Color points by conditions (1:29) | PASS |
| 05 | Compare each group with a control (0:58) | PASS |
| 06 | Shade a range of values on a chart (1:09) | PASS |
| 07 | Add a note that explains a chart (1:00) | FIX → PASS: the sample text vanished unseen when the Markdown was typed; the note now says "Replace the sample", and a Ctrl + A cap shows the select-all. |

Verdicts: 7 PASS. All clips delivered.

## Still worth knowing

- 01: the line's Title field shows the formula as a hint, drawn dark enough to look like a value. Typing the title
  replaces it with no select-all, which is right, because the field is empty.
- 04: with light grey chosen for 40-65, those grid cells look almost uncolored; the plot shows the color well.
