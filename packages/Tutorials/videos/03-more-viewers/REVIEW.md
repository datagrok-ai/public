# Review: 03-more-viewers (More viewers)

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
| 01 | Compare groups with a box plot (1:50) | FIX → PASS: the clip picked HEIGHT as the value although the box plot already showed it; that pick was dropped. |
| 02 | Show shares with a pie chart (1:23) | PASS |
| 03 | Small multiples with a trellis plot (1:39) | PASS |
| 04 | Show a hierarchy with a tree map or a sunburst (2:04) | FIX → PASS: "A sunburst shows the same levels" appeared while it showed different ones; it now says "draws the levels as rings", and the levels are set after. |
| 05 | Find related columns with a correlation plot (1:31) | PASS |
| 06 | Compare many columns with a PC plot (1:12) | PASS |
| 07 | Summarize every column with the Statistics viewer (1:12) | PASS |
| 08 | Show flows with a Sankey diagram (1:09) | PASS. Some node labels overlap (product). |
| 09 | Compare rows across many columns with a radar (1:33) | PASS |
| 10 | Show rows as cards with the Tile Viewer and the Form (1:30) | PASS |
| 11 | See where points crowd with a density plot (1:08) | FIX → PASS: the clip re-picked Latitude for Y, which the plot already used; now only X is picked and the note says Y is Latitude. |
| 12 | See a whole table at once with a heat map (1:18) | FIX → PASS: the "Sorted by price" note and a column tooltip covered the top rows it talked about; the note now sits at the bottom. |
| 13 | See every pair of columns with a matrix plot (1:08) | PASS |
| 14 | Show links between things with a network diagram (1:19) | PASS |
| 15 | See dates on a calendar (1:01) | PASS |

Verdicts: 15 PASS. All clips delivered.

## Still worth knowing

- Product: sorting the heat map by a column also scrolls the grid sideways (12).
