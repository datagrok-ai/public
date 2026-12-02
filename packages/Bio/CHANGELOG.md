# Bio changelog

## v.next

* Renderers: Hovering a bonded monomer of a BILN cell repaints that cell alone, not the whole grid, so the molecule column To Atomic Level made no longer shows the hovered row's monomer highlight in every row; leaving the grid from the monomer still clears the highlight. Test: `renderers: connections`, a hover repaints the hovered cell only

## 3.1.0 (2026-12-01)

* Init: Waits for Chem's init and its chemical engine (`Chem:getChemModule`: in Crux mode, until Crux has loaded) instead of fetching Chem's RDKit module only to have Chem initialised: Bio's own code no longer asks for RDKit.js's module at start-up (Chem's init, which Bio's runs, still loads RDKit.js in both modes), and the monomer libraries, loaded next, convert their inline SMILES by the engine in effect rather than by RDKit while Crux is still loading
* Tests: `moleculesToHelm` compares molecules by Chem's engine in effect (`Chem:getChemModule`: Crux, or RDKit in RDKit mode) instead of RDKit.js

## 3.0.0 (2026-11-27)

* core#1765: Detectors: Declared the column types the semantic type detectors check, so the platform no longer calls them for other columns
* Sequence space: UMAP's Random Seed applies with Use WebGPU too: the same seed gives the same coordinates (on the same GPU). Test: `sequenceSpace`, sequenceSpace: same seed, same coordinates, on the GPU and on the CPU

* Monomer libraries: Running a single Bio test category no longer resets the user's library selection. The category put the user's libraries back at its end, but the settings waited for the 10-second sync and the session closed first; the next start then cleared the test libraries' "explicit" list, which it did on every start whether or not one was stuck, and every library was loaded. The settings are now sent at once (`@datagrok-libraries/bio`), and the start fixes only a non-empty list
* Molecules to HELM: Runs in the browser on Chem's Crux workers (Chem's macromolecule assembler, `toHelm`), not as the server-side Python script (`scripts/mol-to-helm.py`, removed with its `molToHelmConverterPy` API). A long column shows its progress and the page stays responsive. On a test server, 1,000 peptides convert in about 0.1 s, against about 7 s for the script. Bio's sample peptides (HELM.csv, the cyclic, bicyclic, CHEM and BILN sets) all come back as the same molecule; with the script, the bicyclic set (0 of 6) and the CHEM set (2 of 9) did not. The library is the one To Atomic Level uses (duplicate preferences applied), so a molecule and its regenerated sequence agree, and a worker compiles it once for both directions. Bicyclic and multi-chain peptides, disulfides and side-chain links come back as connections, and an unknown piece comes back as inline SMILES on the backbone or a CHEM entity off it. The three functions (Molecules to HELM, Molecule to HELM Single, Molecules to HELM Column), their inputs and the `regenerated sequences` column stay the same. A molecule that does not convert leaves its cell empty (the script wrote `Error: ...` there), and a warning says how many did not. Test: `moleculesToHelm`
* MSA: Fixed the dialog showing every engine parameter twice (Gap Open, Gap Extend, ... of Datagrok MSA): opening it built the engine's inputs twice at once, and the edits made in the first copy were dropped, the engine ran with the defaults. Test: `MSA`, dialogShowsEngineInputsOnce
* [core#1407](https://github.com/datagrok-ai/core/issues/1407): Monomer manager: The creation date is set through the date column alone, so the row values hold no milliseconds for it
* Monomer hover: The monomer under the pointer lights up in its molecule at twice the strength of the whole-molecule colouring (Highlight monomers), so it stands out (in `@datagrok-libraries/bio`)
* Macromolecule renderer: Fixed the current row being drawn faded once a sequence is clicked (Compare with current): a single-line or chain-per-line row faded every monomer it shares with the reference, itself included; the current row is drawn whole, as a multiline row was (in `@datagrok-libraries/bio`)
* Monomer hover, To Atomic Level: Fixed the monomer highlight drawing every peptide monomer red: the colour of a library monomer written as `rgb(...)` (every natural amino acid) was read as hex and fell back to red; any colour `DG.Color.fromHtml` reads is taken now (in `@datagrok-libraries/bio`)
* Macromolecule renderer: Reports where it drew a monomer in a cell (`getMonomerPoint(gridCell, position)` of `MonomerPlacer`, the inverse of its hover hit test), so a test or a filmed demo can point at one monomer (in `@datagrok-libraries/bio`)
* Diversity Search: Fixed the subset picking look-alike sequences (ten peptides of one family in FASTA_PT_activity): the distance of a pair whose first row came after the second was read from another pair's place in the distance matrix
* Tests: Added demo clips of the package (`bdd/features/demos`, filmed with `grok-bdd guide`) for a showcase video: sequence formats, BILN connections, notation conversion, alignment and differences, and more
* Macromolecule renderer: Connections drawn as lines. A BILN row's cyclizations and bonds between chains (disulfides, lactams, staples, head-to-tail rings, bonds to a scaffold) are drawn as brackets over the monomers, which print their plain symbols instead of marks like `C(1,3)`, when the row is tall enough (three lanes fit the default 30 px rows); otherwise the marks stay. In tall rows, two chains, ladders and branches go one line per chain; a scaffold bonded to three monomers is one comb; hovering a bonded monomer marks its partners and its tooltip lists the bonds; multiline rows bracket the bonds within a line and number the bonds a line break cuts, when that room costs no line of the sequence. New package setting `ShowConnections` (on by default) and the column's Renderer Settings input "Show Connections" (the `.mm.cellRenderer.showConnections` tag). Test: `renderers: connections`
* Macromolecule renderer: The package's `FontSize` is the default of every column without its own font size (the renderer used 12), `MaxMonomerLength` 'long' means no shortening in BILN columns too (they read it as 4), and changes of these settings reach open grids without a reload. Test: `renderers: connections`, package defaults
* Macromolecule renderer: A font size set on a column reaches every grid that shows it; the first grid to redraw consumed the change. Test: `renderers: connections`, font size in two grids
* Multiline Rendering: Marks chain breaks with `|`, as the single line does
* Detectors: A column is detected as BILN when at least half of the sampled values are one chain or carry a connection mark in every chain; one value with a free chain left the whole column undetected. Test: `detectors`, BILN with a free chain in one value
* Samples: `BILN_W_HELM.csv` wrote the dashed monomers `D-Hyp` and `D-Pen` unbracketed in two rows, which BILN reads as two monomers each; they are bracketed now, and those rows' HELM and molfiles rebuilt
* Samples: New `BILN_complex.csv`, 132 peptides in BILN with their connections (188 bonds): disulfide-rich hormones and toxins, head-to-tail and side-chain rings, lasso and lariat peptides, multi-chain insulins, lipidated branches, a lysine dendrimer, 3-arm scaffolds, conjugates written as HELM writes them (each part its own chain: a quencher on a spacer on a Lys, a FRET substrate, PNA on a carrier peptide, a peptide-drug conjugate with a Val-Cit linker, an albumin binder, a K48 diGly linkage), linear drugs, and rows of long non-natural monomer names. They use 103 non-natural monomers of the default library, where one is missing a stand-in says so in the `notes` column. Test: `detectors`, samplesBilnComplexCsv
* Macromolecule renderer: Chains bonded side by side (the last monomer of one bonded to the first of the next, as HELM writes a conjugate's CHEM parts, each its own chain) are drawn as one line: a short line between the two monomers in place of the chain break and of a bracket, its ends at the R-groups' heights (R1 at the foot of the letters, R2 at the top, a side chain in the middle). Hovering either monomer marks the other and lists the bond. In tall rows the joined chains count as one line, so a conjugate of two CHEM parts on a peptide's Lys goes on two lines; a ring written as two chains so joined is drawn under its line. A monomer bonded to three or more others keeps its comb. The bond tooltip writes longer symbols in brackets (`[sCy5]1`, not `sCy51`) (in `@datagrok-libraries/bio`). Test: `renderers: connections`, chains bonded side by side
* Macromolecule renderer: Fixed a gap after every long monomer label (`3amPh6MeTzBCN-  sCy5`) where the browser's monospace font is narrower than 0.6 em, e.g. Consolas on Windows (0.55 em): the cells placed each monomer 0.6 em per character, but print it in the font; they now place it by the font's own advance, measured once per font (in `@datagrok-libraries/bio`). Test: `renderers: monomerPlacer`, a long monomer's place

* Dependencies: Pinned `uuid` to ^11.1.1 through `overrides`, so the `uuid` 8.3.2 that exceljs 4.4.0 brings is no longer resolved (GHSA-w5hq-g745-h8pq)
* Docker: Moved the PepSeA image onto Wolfi with mafft 7.525 built from source and no pip in the final image; it reports no known vulnerabilities (was 2797)

## 2.28.6 (2026-11-03)

* [public#4508](https://github.com/datagrok-ai/public/issues/4508): Bio: Similarity Search viewer throws TypeError when its view is closed mid-search
* HELM substructure filter: The HELM editor is destroyed when its dialog closes, however it closes (it kept its document listeners, and after Escape the monomer that follows the mouse stayed on the page)
* Macromolecule renderer: Fixed some monomers sitting above or below the others after the font size changed (e.g. to 18 and back): the monomers of the cell drawn first after the change kept the old font's height. Test: `renderers: monomerPlacer`, font size change
* Molecular 3D Structure panel: Fixed the panel showing an empty white box after some sequences: each panel's 3D viewer (NGL) kept its WebGL context (a page keeps 16), so the panel on screen lost its own; the viewer is released once the panel leaves the page, and a structure it cannot read shows a message. Test: `toAtomicLevel-ui` panel-3d-stage-released-off-page
* Dependencies: `@datagrok-libraries/hwe` 1.1.1 (`parseHelm` about 15-20% faster with the same results; a `trailing-monomer-separator` warning)
* Macromolecule renderer: Fixed multiline sequences in a column wider than the grid wrapping at the visible part of the cell, so the lines jumped while scrolling horizontally; they wrap at the cell's bounds. Test: `renderers: monomerPlacer`, multiline
* Speed (the same results): opening a large Macromolecule column and the MSA header take less time. The column's monomer statistics count without a prototype-chain test per monomer (100,000 rows: HELM peptides 39 → 30 ms, siRNA 99 → 72 ms, antibody chains 250 → 173 ms); the MSA header counts a chunk's residues in typed arrays, on open and on every filter change (one 50-position chunk of 100,000 antibody chains 194 → 54 ms, separator 223 → 77 ms, siRNA 185 → 55 ms); BILN monomers are read without regular expressions when they have no brackets or cyclization marks (100,000 rows: reading every monomer 612 → 60 ms, splitting 322 → 177 ms; on the stand the BILN column statistics 387 → 65–96 ms); FASTA with multi-character monomers splits 1.5× faster; monomer library and set files are fetched at once at startup. On the stand (100,000 rows, open to first paint, median of 4 interleaved runs): aligned FASTA 340 → 217 ms, separator 566 → 464 ms, HELM peptides' statistics 514 → 413 ms
* Macromolecule cell renderer: Draws with less work per monomer, the same picture: no copy of the print options; the column's settings, the row and its highlight read once per cell instead of once per monomer (each is a call into the platform); each monomer's colour computed once per cell (stand, 200 cells of a 1,200 px wide antibody-chain column: 118–120 → 21–24 ms, about 5×)
* Docker: Rebuilt the PepSeA image on python 3.11 with patched dependencies (starlette 1.3.1, fastapi 0.133+, pydantic 2, setuptools 78.1.1+, wheel 0.46.2+, ujson 5.12.1+; urllib3 no longer installed); MAFFT comes from Ubuntu (7.490) since mafft.cbrc.jp is unreachable from CI
* To Atomic Level: Both modes run on Chem's macromolecule assembler (Crux, in both chemical engines), one assembler for every notation: Non-linear only picks the layout (the depiction); the linear layout (Datagrok's poses) falls back, per row, to the non-linear one for cycles, cross-links, CHEM monomers and mixed polymer types instead of dropping their connections. The JavaScript linear assembly and its Web Workers, the HELM converter's own parser and monomer wrappers, RDKit's V2000→V3000 and beautify steps and OpenChemLib's stereo pass are gone, and Bio no longer depends on openchemlib. Speed (median of 3 runs, the whole function, either engine): linear 7–14× faster on 5–6k-row columns (5,043 HELM peptides 2.5 s → 0.27 s; 6,035 antibody VH chains 27.4 s → 2.0 s), non-linear 6–9× (5,043 peptides 6.7 s → 1.0 s; 6,035 VH chains 100 s → 12.6 s; 2,916 cyclic peptides 2.6 s → 0.30 s), HELM to Molecule about 17× (540 peptides 16.1 s → 0.92 s); siRNA rows no longer come back empty (210 of 3,080 before)
* To Atomic Level: Fixed stereo: the sugars keep their C1' and C3' centres (only C4' was kept), and meI, meT and the other monomers whose wedges moved keep theirs; every specified centre is absolute (one ABS group)
* To Atomic Level: Fixed the linear path losing the non-aromatic double bonds of dehydro and alkene monomers (Dha, Tyr_ab-dehydroMe, Phe_ab-dehydro, Bmt): a wrong formula on 513 of HELM.csv's 540 rows
* To Atomic Level: An unknown monomer, an ambiguity, a repeat range, a `?` endpoint or a BLOB fails its row only (an empty cell and a warning; more than 5 % of the rows show the warning balloon) instead of the whole column; fixed repeats expand
* To Atomic Level: Fixed connections at positions of 100 and more and R10+ attachment points being dropped, multi-chain peptides fused into one chain by the linear path, siRNA duplexes with `pair` hydrogen bonds failing in Non-linear, mixed polymer types and chains out of numeric order joining the wrong chain, annotated chains, and an X cap written into the molecule as an atom
* To Atomic Level: No longer renames the sequence column and adds a temporary HELM column while converting a non-HELM column in Non-linear mode
* Monomer hover: A row's monomer map comes from the assembler when the row is first hovered (the highlight shows once it arrives) and, with Highlight monomers on, for the rows drawn. Molecule columns made by the old conversion no longer match the hover: re-convert them (saved HitTriage campaigns); the Atomic Level demo's file is regenerated
* Molecular Structure panel: Linear by default, with the assembler's per-row non-linear fallback; the limit is raised from 35 monomers (105 for HELM RNA) to 120 (360); longer FASTA and separator sequences scroll in 30-monomer windows (35 before). The full-screen dialog (a click on the molecule) draws at twice the resolution, uncached (nothing is kept after it closes), with a 3× magnifying lens under the mouse
* To Atomic Level, Convert To Atomic Level: The Non-linear and Highlight monomers descriptions say what they do now
* HELM to Molecule: Removed the `chiralityEngine` input, which no longer did anything (stereo is always absolute); a caller that passes it is not refused
* Molecular Structure, Molecular 3D Structure: A sequence that cannot be converted shows its message in the panel only, no warning balloon (the balloon stays for whole-column conversions)
* Molecular 3D Structure: The V3000 to V2000 step for NGL is the assembler's (no OpenChemLib)
* Molecular Structure panel: Fixed the monomer limit missing HELM's fixed repeats: `PEPTIDE1{A'3000'}$$$$` (one position, 3,000 monomers) was built and drawn as a 15,000-atom molecule; repeats count expanded now
* Molecular Structure, Molecular 3D Structure: A sequence that gives no molecule says why ("No structure generated: unknown monomer PEPTIDE:Xyz", hwe's error, ...), not only "No structure generated"
* Molecular 3D Structure: An embedding that fails, gives nothing or takes over a minute (RDKit mode's server script has no deadline) shows a message instead of an empty viewer or an endless spinner
* Monomer hover: Rows of more than 400 monomers get no monomer map: the maps are built on the main thread, where a long non-linear row took seconds and gigabytes, and one of ~2,000 monomers ran Crux out of memory, which switched it off for the session
* HELM to Molecule: Runs on Chem's workers (as To Atomic Level does) instead of the main thread: the page no longer freezes on large columns, and a row too large for memory fails alone; the molecules are the same
* To Atomic Level: Fixed an R2 connection to a repeated monomer going to its first copy: `PEPTIDE1{A.(G)'3'}` closed head to tail failed with "R-group R2 ... used twice"; R2 goes to the last copy now, as the sequence written out
* To Atomic Level: An empty polymer (`PEPTIDE1{}|PEPTIDE2{A.C}`) fails its row with "polymer PEPTIDE1 has no monomers" instead of an internal "invalid chain start" message
* seq2atomic, To Atomic Level Single sequence: Fixed a FASTA sequence with more than two gaps (`AC---DE`) being read as BILN, and BILN (`A-C-D-E`, `meI-C-A-D`) failing with "Unexpected units biln": both gave no structure
* seq2atomic: Honours `nonlinear`
* Monomer libraries: HELMCoreLibrary.json: Fixed `r` (ribose), whose 2' centre made it arabinose: r(A) is adenosine now
* Tests: Added the category `toAtomicLevelCrux`, a reproducing test for each fix above; the atomic-level tests check molecules on their own molblock graph or by canonical SMILES through Chem instead of calling RDKit. the to-atomic-level goldens are regenerated from Crux: 16 rows keep stereo the old linear path lost, 4 keep their dehydro double bonds, the rest are the same molecules
* Removed unused code: the HELM converter's OpenChemLib-era methods (`molV3KtoMolV3KOCL`, `getMolV3000ViaOCL`, `convertToSmiles`), the RDKit plumbing nothing read (`_package.rdKitModule`, the RDKit module parameters of SeqHelper and sequenceToMolfile), old unregistered demos and helpers, and seven unused test files
* Monomer Collections: Allowed a user with Edit on the AppData share the collections are kept in to edit and delete any collection, not only its author; the reason everyone else sees names both
* Monomer Collections: Added a centred empty state with Clear search for a search that matches no collection, as the domain lists have
* Monomer Collections: Fixed a collection renamed to its own name with `.json` typed after it ("Foo.json") being deleted; a typed `.json` is now dropped from every collection name
* Manage Monomers: Fixed the editor showing an earlier row's monomer when that row (one without a natural analog) loaded slower than the row picked last
* Monomer Collections: Allowed a user with Edit on the AppData share the collections are kept in to edit and delete any collection, not only its author; the reason everyone else sees names both
* Manage Monomers: The R-group chips are u2's `ChoiceChip` (same look, menu, keyboard and reasons); the hand-built chip, its menu wiring and its 11 CSS rules are gone
* Monomer Collections: The New, Edit, Duplicate and Merge dialogs build their inputs under the dialog, so they go with it and no longer fail with a u2 `owner-missing` error where u2 is strict (dev, tests)
* [core#1146](https://github.com/datagrok-ai/core/issues/1146): Manage Monomers sets its column widths once semantic types are detected and scrolls to a saved monomer right after, instead of after 200 and 500 ms; the MSA header refreshes on filter at once; demos: no waits before applying a layout, and the siRNA demo detects types before its layout
* [core#1146](https://github.com/datagrok-ai/core/issues/1146): Substructure filters: Fixed a second change event emitted a task after each edit; Monomer libraries: Fixed a 60 s timer left running after every awaited load; Duplicate monomers: refreshes right after the preference is saved; MSA header: Drawn right after the grid is added instead of a second later (it is set up again when columns or semantic types change, so nothing waits on the second)
* Activity Cliffs: The Activities input defaults to a column named like an activity or potency, else the first float column, instead of the first numeric one (Length on the FASTA sample)
* Substructure filter, Subsequence Search: The typed text is matched as it is: `(` or `[` no longer fail with "Invalid regular expression", and `.` or `*` no longer act as wildcards
* Motif Search: An invalid regular expression is reported in a warning and gives no rows instead of throwing
* Macromolecule 3D structure: the coordinates come from Chem's `embed3d` (it follows Chem's engine setting: Crux's ETKDGv3 embedding with a 10 s deadline in Crux mode, so a long peptide no longer hangs the server's Python kernel) instead of Bio's own `Embed` script, now removed
* [core#1067](https://github.com/datagrok-ai/core/issues/1067): Subsequence Search: Fixed an error when the current table has no macromolecule column
* Tests: Added BDD scenarios for a FASTA file opened by drop and by a double click in Browse, and for a FASTA table and a Sequence Space result (GROK-19928) coming back from a saved project
* [core#988](https://github.com/datagrok-ai/core/issues/988): Renderers: Fixed a scatter plot tooltip failing with "method not found on null" on a sequence difference column when no grid shows the table
* [core#880](https://github.com/datagrok-ai/core/issues/880): Save as FASTA: Fixed an error when clicking OK with no sequence column selected
* Manage Monomers: Replaced the editor's tabs with one layout: the sketcher first, taking the height the fields leave down to a floor; the fields scrolling on their own — the symbol, name and types two to a row (one to a row in a narrow dock), the R groups as small chips that wrap (a click opens a menu of the 15 common caps, each with its friendly name and SMILES and the current one checked, so changing a cap takes two clicks; Edit definition opens the fields a library stores under the chips), and Details (natural analog, ID, colors, properties); and, pinned at the bottom, Save, a line saying where it saves or why it cannot yet, and the Details toggle with the colors as dots and the property count. Details opens above its toggle. Every field keeps its underline, as wide as the others in its column, with its caption right-aligned beside it as in every platform form; nothing clipped in a narrow dock
* Manage Monomers: The editor follows the grid's current row until the user changes the monomer or starts a new one, and again after a save; a saved monomer becomes the grid's current row again; saving over a symbol or a structure the library has asks first, the loaded monomer included
* Manage Monomers: Aligned the whole editor on one label column; captions drop the editor's own word (Library, Symbol, Name, Polymer, Type, Analog, ID); Save's tooltip names the field ("Name: Value can't be empty")
* Monomer Collections: Rebuilt the view with u2: search, New Collection and Refresh in the ribbon, the count in the status bar, cards that show up to 24 monomers and say how many more, Edit and Delete disabled with the reason for collections of other authors, and one set of dialogs (New, Edit, Delete, Duplicate, Merge) shared with the context panel; OK says why it is disabled
* Manage Monomers: Rebuilt the monomer editor with u2: each R group is a choice of the 15 common cap groups (H, OH, Allyl, Br, Cl, Alkyne, Azide, I, F, NH2, Me, Ac, OMe, SH, Et) read from the library definition however it is written; Save says why it is disabled; dialogs offer CANCEL
* Manage Monomers: Fixed the copilot's monomer details leaving out the cap SMILES of every library monomer
* Manage Monomers: Fixed Fix All turning every nested meta value (monomer colors included) into text; it now says how many monomers it fixed
* Manage Monomers: The editor fits narrow screens (captions go above inputs), and Save/Add follows the chosen polymer type
* Manage Monomers: The CSV export's Capped Molecule, the monomer details and the natural-analog suggestion close each R group with its actual cap (OMe, Ac, Azide, ...), not its name in brackets, which was no molecule
* Manage Monomers: Switching or creating a library clears the editor, a new library name gets its .json, meta values keep their types on save, the editor shows the colors the grid draws and writes them only when changed, and a closed editor panel comes back with Add or Edit
* [public#4226](https://github.com/datagrok-ai/public/issues/4226): Menu: Similarity Search, Diversity Search, Composition, Convert Sequence Notation, Compare sequences, MSA, Apply Numbering Scheme, Manage Annotations, Scan Liabilities and Subsequence Search are disabled until the current table has a macromolecule column, and Activity Cliffs, Sequence Space and Extract Region unless the current view is such a table, instead of failing or warning
* Manage Monomers: Fixed an error logged when the monomer table reloads within half a second of a save (the scroll to the saved monomer ran on the replaced table)
* WebLogo: Counts each sequence once per render instead of once per position, and averages, sums, minima and maxima of the value column directly (100,000 sequences: 3.5 s to open and 11.5 s with a value column before)
* Apply Numbering Scheme: Applies results row by row without keeping every row's parsed map and cells, and writes per-row annotations with one change event (100,000 rows crashed the tab); the same single event for Scan Liabilities
* Apply Numbering Scheme, MSA: An engine's description shows its first sentence, the rest in the tooltip
* WebLogo: Fixed the position width becoming infinite when the viewer first renders with no positions (data still loading), which left the slider collapsed at 0 until dragged; a saved infinite or zero width falls back to the default
* MSA: A long engine description wraps instead of widening the dialog
* Apply Numbering Scheme: An engine from another package (e.g. HMM's ANARCI) is the default when installed; the built-in immunum stays available as the fallback
* Apply Numbering Scheme: Fixed an engine with options (HMM's ANARCI) offering only IMGT when the dialog was opened again
* WebLogo: Added the Profile property: draws a sequence profile supplied by another package (functions with `meta.role: webLogoProfile`, e.g. HMM's profile HMM logos) with the viewer's own layout, scrolling and colors; when the column is aligned to the profile, clicking a letter selects the rows that have it there (in `@datagrok-libraries/bio`)
* Annotations: Moved the annotation storage helpers (`annotation-manager.ts`) to `@datagrok-libraries/bio` so other packages write annotations the same way; Bio re-exports them
* Tests: The BDD features no longer repeat what the package tests cover (project round trips, notation permutations, renderer checks); the MSA dialog's engine switch on a HELM column is claimed again (it contacts no container)
* Demo: Fixed Similarity, Diversity clustering the next demo's table ("Could not resolve column sequence") when that one opened within a second
* GROK-21049: Activity Cliffs: Fixed the "Column already exists" error when run alongside another embedding analysis
* Demo: Fixed Similarity, Diversity returning before its layout was applied, which then landed on whatever view was open next
* Tests: Added package tests for Scan Liabilities (rule hits and positions, the annotation and count columns), Similarity against another row and a shorter or longer reference (GROK-20963), Sequence Space and Activity Cliffs on HELM and MSA, an antibody numbering's project round trip and an MSA column of multi-letter monomers converted to HELM; the BDD features keep the dialogs and leave these numbers to the tests, and the project round-trip tests delete their projects
* To Atomic Level, monomer hover: Fixed a column converted with an older library failing ("no monomer library ...: setLibrary first") once eight newer libraries had been sent to Chem's assembler, which keeps only the last eight (every PolyTool conversion and rule preview sends an override library of its own): the library is sent again

## 2.28.4 (2026-09-29)

* MSA header: Numbered positions by the column's position names on the ruler and in the WebLogo tooltip, so a region extracted from a numbered aligned column (Extract Region, or Extract CDR3 from the cell menu) keeps the scheme's numbering, e.g. CDR3 from 105 instead of 1 (in `@datagrok-libraries/bio`)
* MSA header: Fixed long columns sometimes left without the header: it now repaints once installed, shows on a column wider than the view, and a new column no longer shrinks the shared header height; a scrolled-away header no longer blocks clicks on other columns' headers (in `@datagrok-libraries/bio`)
* Tests: Added `render/msa-header.feature` — both chains get the header, and CDR3 extracted either way is ruled from 105; the header reports its tracks, ruler names and positions through the grid's status

* Manage Monomer Libraries: Deleting a library removes its file first, so its row leaves the list as soon as the file is gone instead of after a settings save and a reload of every library
* Similarity scoring: Fixed blank scores for sequences whose length differs from the reference's; the score covers the reference's positions, as identity does (in `@datagrok-libraries/bio`)
* Tests: BDD suite closed its gaps against the TestTrack cases and the old Playwright specs: HELM and MSA runs of Analyze and Convert, the empty current row (GROK-16111), Molecules to HELM, the FASTA file handler and exporter, project round-trips, monomer library CRUD, BILN rendering; every feature states what it does not translate
* Fixed sequence and monomer context panels staying on the previous cell when a grid cell is clicked within two seconds of expanding a section (core grid fix).
* Tests: Atomic-level conversion selects the standard HELM library so custom monomers on the stand cannot change the fixture's chemistry, and restores the previous selection afterwards.
* Tests: Monomer library uploads support stands with only Files storage as well as stands with multiple storage providers.
* Fixed WebAssembly asset URLs in package workers so sequence-space clustering loads the DBSCAN binary from the published package.

* Tests: Added the package's Gherkin features under `bdd/` (analyze, transform, calculate, search, annotate, top menu, service surface, monomer libraries and collections, cell renderers and cell actions) on `@datagrok-libraries/bdd`
* Tests: Kept the sequence helper in the page in the init step (returned to Node it serialized the RDKit heap, ten seconds per feature) and listed each top-menu group's commands in one walk
* Monomer libraries: Fired the `bio-monomer-lib-loaded` custom event after every library load and awaited the library update before reporting the load complete
* Monomer Collections: Named the cards for automation and marked the selected ones with `aria-selected`
* Diversity Search: Fixed the "importScripts failed to load" errors of the distance-matrix workers spawned beyond the job's size and terminated mid-load (in `@datagrok-libraries/ml`)
* WebLogo, Similarity Search, Diversity Search: Exposed widget status (hit areas and readings), a render-pending flag and a rendered event for automation
* Subsequence Search: Fixed the filter dropping keystrokes typed while a search was applied
* Manage Annotations: Named the annotation list, its rows and the delete icon
* Registered `getHelmMonomers` under its plain name and gave `Match with Monomer Library` its dialog title
* Extract Region: Fixed disabled Start/End position selectors for columns without region annotations
* AI: Exposed AI view functions on the monomer-management views — Manage Monomer Libraries (activate/deactivate, delete, merge, resolve duplicates), Manage Monomers (browse, edit-form fill/save, delete, create library), and Monomer Collections (list, create, update, delete).

* To Atomic Level panel: Added scrollable windowed structure view for long linear single-chain sequences — shows a 20-monomer window with a slider and 1-based start/end position indicators
* Flow: Added table-aware twins of the `Bio | Transform` entries, which mutate the input frame and return void (or hand the same frame back) — unusable on a pipeline canvas, where the node shows a bare pass-through arrow instead of a named result: Extract Sequence Region, To Atomic Level Column, Molecules to HELM Column, and Split to Monomers Columns (which returns the per-position monomer columns as a table of their own). All share the original implementation
* Flow: Added Convert Sequence Notation `(table, sequence, targetNotation{fasta,separator,helm}, separator?) -> column`, wrapping `ISeqHandler.convert()`. Notation conversion previously existed only behind a dialog
* Flow: Added Tag as Macromolecule `(table, sequence) -> column`, which runs sequence detection on a plain string column. Nothing could tag a column built inside a flow, so every semType-dependent bio function silently no-opped on derived data
* Flow: Added Motif Search `(table, sequence, motif) -> dataframe`, returning the matching rows; reuses `linearSubstructureSearch`
* Flow: Added Apply Antibody Numbering `(table, sequence, scheme{imgt,kabat})`, the canonical non-interactive entry point — it applies the annotations and the aligned column to the table. `immunumAntibodyNumbering` is the ENGINE, and its DataFrame of position maps and annotation JSON is dialog plumbing, not a pipeline result
* Scripts: Renamed the sequence generator function to `Generate Sequences`. Its previous name camelized to `SequenceGenerator`, colliding with the sibling `sequence_generator.md` (a script with no `#name:` falls back to its filename), so the real generator was pushed to a server-assigned `SequenceGenerator_1` while the parameterless doc entity held the name callers reach for — including the generated `package-api.ts`

## 2.28.3 (2026-07-12)

* Docker: Cleared reported CVEs — added `apt upgrade` for base-image OS packages (also inherits the patched `datagrok/python` base)
* GROK-18695: PepSeA Docker: raised security floors for the web stack (fastapi/starlette/h11/uvicorn/gunicorn/ujson/certifi/urllib3/requests/idna/pydantic/numpy) over the pinned PepSeA requirements (VEX)
* Moved the Bio Playwright E2E suite into the package (playwright/); helpers from @datagrok-libraries/test/src/playwright
* GROK-19794: MSA dialog: Fixed misaligned Alignment Parameters gap inputs (now share the dialog form's label alignment and width)

## 2.28.2 (2026-06-22)

* Migrated to the standalone HELM Web Editor (`@datagrok-libraries/hwe`), replacing the legacy `helm-web-editor` / `js-draw-lite` dependencies; fixed HELM substructure filter editor sizing.
* Fixed monomer library not fully resetting on reload — stale SMILES-to-monomer cache is now cleared so updated libraries take effect immediately.
* To Atomic Level widget: molecule size is now configurable via column tags, with a clearer message when the monomer limit is exceeded.

## 2.27.15 (2026-06-10)

* Support complex entities in linear translation workflow, like, multiple linkers, conjugates, multi-phosphates, etc.

## 2.27.11 (2026-05-15)

* Sequence Space / Sequence Activity Cliffs editors: bail with a clear error when no current table or Macromolecule column is available (prevents NullError in DimReductionBaseEditor)
* HELMCore monomer library: assigned chemistry-keyed colors to RNA sugars, linkers, and conjugates.

## 2.27.4 (2026-04-29)

* Support for non canonical RNA and correct splitting in helm

## 2.27.0 (2026-04-09)

* Engine based MSA

## 2.26.5 (2026-04-01)

### Features

* Added monomer canonicalization support

### Bug Fixes

* GROK-19928: Sequence space and Activity cliffs now correctly save and restore in datasync projects

## 2.26.4 (2026-03-20)

### Features

* Liabilities: Added separator support
* Sequence Difference Renderer: Added support for custom notations
* Added draggable sequence column header
* Improved explicit notation conversion and detection
* Added sequence column input with region cutting

### Bug Fixes

* VD Regions viewer no longer shows errors
* Custom difference columns are now correctly restored
* Tag pickup for datasync projects now works correctly

## 2.26.0 (2026-03-04)

* Antibodies support: Numbering schemes, highlighting, allignment, liabilities detection, extracting regions, and more.

## 2.25.15 (2026-02-26)

* Monomer collections
* Handling edge cases of r groups in monomer libraries
* Fixing some issues with custom notation provider

## 2.25.12 (2026-02-20)

* Isotope support in monomers
* More R group validation and auto fixing
* Support for custom notation provider from-helm converter

## 2.25.11 (2026-02-18)

* Support for complex R-groups in monomer libraries, like allyls and others

## 2.25.10 (2026-02-17)

* Softer detectors for provider specific notations
* HELM workflow for custom providers

## 2.25.9 (2025-12-02)

* Fix Substructure filter for datasync

## 2.25.2 (2025-11-03)

* Update Bio Lib API
* Sequence header: Enable for shorter and non-MSA sequences
* Monomer manager: Chech both capped and uncapped monomers when matching mols with libraries, provide multiple sources for matching
* Mol-To-Helm converter: Add initial version of Molecules to sequence converter

## 2.25.1 (2025-10-30)

* Rework User lib settings storage to accomodate shortened duplicate preferences
* Detectors: Improve BILN with SMILES/CHEMS detection
* Support BILN with SMILES/CHEMS rendering, conversion and Helm converter
* Monomer libraries: Fix dialogs for adding/removing libraries

## 2.25.0 (2025-10-29)

* CHEMS and SMILES support in HELM

## 2.24.0 (2025-10-28)

* Monomer library management rework: Transition to library providers, instead of single file based monomer libraries. Support multiple library providers.
* NB! BREAKING CHANGE to the monomer library management API. Update your code accordingly.

## 2.23.2 (2025-10-17)

* Fix Helm converter to support multi type polymers

## 2.23.1 (2025-10-16)

* Monomer Cell: Support polymer type source
* Support multy polymer type helm
* Speedup Monomer lib loading

## 2.23.0 (2025-10-03)

* Full BILN support: conversion to/from HELM/separator/fasta/molecular form, parsing, rendering, monomer library handling.

## 2.22.12 (2025-09-30)

* Match with Monomer Library tool
* Fix monomer lib loading for tests
* Converter improvements

## 2.22.2 (2025-06-11)

* Harmonized options for Similarity/Diversity viewers
* Force detection of macromolecules for arbitrary columns

## 2.22.0 (2025-06-03)

* MSA header tracks (Conseration and WebLogo)
* Tooltips for WebLogo header
* Speedup calculations for conservation and weblogo, corrected limits

## 2.21.11 (2025-05-29)

* Add faster methods for getting monomers at given positions

## 2.21.10 (2025-05-22)

* Fix all monomers script
* Optional Sequence scrolling header for short sequences

## 2.21.9 (2025-05-15)

* Correct scrolling header alignment with sequences.
* Correct detection of max length sequence
* Better display of current position
* Fix keyboard navigation for sequence position scroller

## 2.21.7 (2025-05-14)

* Enable Header scrolling for non-MSA

## 2.21.6 (2025-05-14)

* Sequence position scrolling header

## 2.21.5 (2025-05-12)

* Shifted sequence rendering support

## 2.21.4 (2025-05-12)

* Support monomer renderer in viewers

## 2.21.3 (2025-05-01)

* Similarity search viewer: Fix for clearing selection
* Substructure filter: Corrected even management for setting separator

## 2.21.2 (2025-04-28)

Monomer Manager:

* Style fixes
* Calculations of missing monomer properties when saving/loading monomer libraries
* Date column fixes
* Null meta fixes

## 2.21.1 (2025-04-22)

* Weblogo: Fix behavior, correct fitting, reaction to slider, property harmonization
* Better formatting of source monomer lib name
* Support of sequence space for custom notation

## 2.21.0 (2025-04-14)

* Move separator refinement to seq-handler stage
* Add support for custom notation macromolecule difference rendering

## 2.20.5 (2025-04-14)

* Non blocking behavior of OCL mol converter

## 2.20.4 (2025-04-08)

* Fix linearization, wrong rgroups and notation problems for toAtomicLevel 

## 2.20.2 (2025-03-31)

* Detectors: more sensitive for very likely column names
* Add to atomic level panel widget

## 2.20.1 (2025-03-29)

* Improve Activity cliffs demo
* Fix Sim/Div viewers

## 2.19.0 (2025-02-20)

* Correct conversion and highlighting of toAtomicLevel
* Added context actions

## 2.18.4 (2025-02-17)

* ToAtomicLevel support for DNA/RNA
* Monomer manager: Fix correcting R-group lines

## 2.18.3 (2025-02-10)

Correct molblock conversion in monomer library extraction

## 2.18.2 (2025-01-22)

Improve grid cell renderer

## 2.18.1 (2024-12-30)

* Removed dependency from Helm package
* Moved substructure filter types to bio library
* Updated tests

## 2.17.6 (2024-12-11)

* Add monomer manager app view with library dashboards
* Improve detectors
 
## 2.17.5 (2024-12-09)

Monomer manager: Correct loading.

## 2.17.3 (2024-11-27)

Monomer managers as apps

## 2.17.2 (2024-11-19)

* Support Sequence renderer resizing 

## 2.17.1 (2024-11-15)

* Fix Tests
* Fix Fix monomer manager styles
* Fix Monomer manager incorrect loading
* Add R-groups validations

## 2.17.0 (2024-11-06)

Cell renderer: Harmonize macromolecule renderers

## 2.16.9 (2024-11-01)

Correct package initialization

## 2.16.8 (2024-10-31)

### Bug fixes

* Fix SeqHandler check for custom notation
* Fix SeqHandler adding splitter, getHelm, isCustom

## 2.16.7 (2024-10-30)

### Bug fixes

* Fix splitterAsHelm for multiple simple polymers, add test

## 2.16.6 (2024-10-22)

### Bug fixes

* Fix toAtomicLevel using pseudo molfile with removed gaps
* Fix toAtomicLevel Helm parser to clean symbols square brackets
* Fix toAtomicLevel using column's overridden monomer lib
* Fix OverriddenMonomerLibrary for added monomers as not missed
* Fix SeqHandler getValue of type MacromoleculeValueBase
* Fix monomerLibraries override test

## 2.16.5 (2024-10-18)

### Bug fixes

* WebLogo: fix compatibility with column types and fix aggregations
* Monomer manager: Fix validations

### Features

Monomer manager: Add new empty monomer

## 2.16.4 (2024-10-16)

### Bug fixes

* Fix helm parser for separate simple polymers, add tests
* Fix adding MonomerPlacer lengths tests
* Fix monomer lib getTooltip for gaps

## 2.16.3 (2024-10-15)

### Bug fixes

* Fix weblogo slider not visible

## 2.16.2 (2024-10-11)

### Bug fixes

* Fix moving setUnits methods to SeqHelper

## 2.16.1 (2024-10-11)

### Bug fixes

* GROK-16782: Fix bio-substructure-filters tests

## 2.16.0 (2024-10-10)

### New features

* Add SeqHandler factory to SeqHelper

### Bug fixes

* Fix monomer lib loading timout
* Fix natural nucleotides' colors
* Fix SeqHandler.getHelm to return SemanticValue
* Fix moving harmonized sequence notation provider to Helm

## 2.15.13 (2024-10-08)

Monomer manager: Fix Molv2k Rgroup line generation

## 2.15.12 (2024-10-07)

Fix weblogo colors

## 2.15.11 (2024-10-04)

Monomer renderer: Choose correct colors for background

## 2.15.10 (2024-10-04)

Monomer manager: Better discoverabilty of errors.

## 2.15.9 (2024-10-03)

### New features

* Add monomer lib getMonomerTextColor

### Bug fixes

* Fix sample monomer Aca colors
* Fix Difference, Monomer renderers to use getMonomerTextColor
* Fix MacromoleculeCustomCellRenderer console error on onMouseLeave

## 2.15.8 (2024-10-02)

### New features

* Add use monomer lib colors for Monomer Difference Macromolecule
* Add use monomer lib colors fpr WebLogoViewer

### Bug fixes

* Fix test splitters.splitToMonomers for default monomer lib
* Fix monomer lib colors for natural monomers
* Fix monomer colors for empty monomer lib

## 2.15.7 (2024-10-02)

Adjust monomer colors for very 'white' colors.

## 2.15.6 (2024-09-27)

### Bug fixes

* Fix detectMacromolecule forbidding monomers '2,...', add test
* Fix using IMonomerLibHelper.loadMonomerLibForTests
* Fix cell renderer to reset reference sequence on reset current row
* GROK-16699: Fix PepSeA container return meaningful error messages, unskip test
* Fix test data monomers add aG, azG
* Fix unskip toAtomicLevel tests depending on HelmHelper
* Fix detectMacromolecule for harmonized sequences, add test

## 2.15.5 (2024-09-25)

### New features

* Add custom notation, fix tests
* Add overriding monomer library for toAtomicLevel

### Bug fixes

* Fix skipping tests depending on new Helm

## 2.15.4 (2024-09-24)

### New features

* Add monomer hover handling for substruct
* Add highlight param for toAtomicLevel
* Add HelmHelper parse and removeGaps methods
* Add naturalMonomerColors for monomers of MonomerLib
* Add MonomerLib.getWebEditorMonomer (for color)
* Add function Identity for Add new Column

### Bug fixes

* Fix toAtomicLevel for sequences with gaps
* Fix ISeqSplitted remove .canonicals and .originals
* Fix toAtomicLevel tests for linear with gaps

## 2.15.3 (2024-09-22)

Add monomer background coloring

## 2.15.2 (2024-09-18)

Add monomer coloring for fasta/separator from monomer library

## 2.15.1 (2024-09-10)

### Bug fixes

* Fix benchmark tests to sync calls
* Bump dependencies versions

## 2.15.0 (2024-09-04)

Monomer manager

### Features

* Add getHelm for Cyclized notation provider
* Add detector for Dimerized notation provider
* Add Monomer library manager view with duplicate preferences
* Add Monomer manager for editing/adding/removing monomers
* Add monomer lib for PolyTool rules

### Bug fixes

* Fix tests benchmark
* Fix typo Needleman-Wunsch
* Fix test flapping benchmark separatorDnaShorts50Few50
* Fix toAtomicLevel workers error DG is not defined
* Fix biosubstructure filter
* Fix SeqHandler.getHelm lost cycles, add tests
* Fix SeqlHelper.helmToAtomicLevel to work without table

## 2.14.3 (2024-08-27)

### Bug fixes

* Order Top menu
* Fix to Atomic Level hide highlight column
* Fix to Atomic Level for column
* Bump dependencies version, fix tests

## 2.14.2 (2024-08-23)

### Features

* Add highlighting monomer at atomic level

### Bug fixes

* Add tests for toAtomicLevel UI
* Fix demo Helm, MSA, Sequence Space viewer adding

## 2.14.1 (2024-08-14)

Fix monomer substitution matrix calculation

## 2.14.0 (2024-08-06)

### Features

* Add loading monomer sets from .json files

### Bug fixes

* Fix cell renderer dirty flag and reset

## 2.13.8 (2024-08-08)

* Downgrade API version

## 2.13.7 (2024-08-08)

* Adjust monomer max lengths for monomer renderer

## 2.13.6 (2024-07-29)

* SequenceChemSimilarity: warning in case reference monomer not found in monomer library

## 2.13.5 (2024-07-23)

### Bug fixes

* Fix tests for Helm package init wait
* Add detectMacromolecule tests for fasta single char unknown alphabet
* Fix detectMacromolecule checkBadMultichar wo RegExp and fail early
* Fix use allowUnionTypes to allow union types in JSON schema
* GROK-15793: Fix Calculate Identity, Similarity error Index out of bounds
* Add progress indicator for loading monomer libraries
* Fix detectMacromolecule to reject FASTA with numeric monomer

## 2.13.4 (2024-07-02)

### Bug fixes

* GROK-15798: Fix To Atomic Level for units FASTA, UN alphabet
* Fix detectMacromolecule to check for bad monomers on separator
* Fix for review camelCase properties

## 2.13.3 (2024-06-28)

### Bug fixes

* Fix MaxMonomerLength package setting, and column setting
* Fix loading monomer libs for explicit stuck from tests

## 2.13.2 (2024-06-26)

### Features

* Add package settings for MonomerWidthMode

### Bug fixes

* Fix cell renderer for long mode
* Fix Cell Renderer column widget for MonomerWidthMode
* Enable package settings editor widget

## 2.13.1 (2024-06-25)

Bump dependencies versions JSDraw.Lite and HELMWebEditor

## 2.13.0 (2024-06-24)

### Bug fixes

* PolyTool: files moved to SequenceTranslator
* GROK-15994: Bio: Color missing monomers
* Use types from js-draw-lite, helm-web-editor
* Fix error on access to MaxMonomerLength package settings
* Fix getMonomer for PolymerType unspecified as any
* Fix monomer lib validation
* GROK-15995: Colors for libraries monomers
* Fix error on open Manage Monomer Libraries
* Fix WebLogo in a column header tooltip

## 2.12.23 (2024-05-30)

### Bug fixes

* to Atomic level: fix the issue with isotopes

## 2.12.22 (2024-05-28)

### Bug fixes

* GROK-15525: MSA: Add check unsuitable data to avoid running MSA with them
* GROK-15796: Bio: Fix cell renderer for convert to Helm
* GROK-15798: Bio: Fix To Atomic Level for units FASTA and alphabet UN
* Fix converter MSA to fasta invalid tags, fix tests

## 2.12.21 (2024-05-20)

Fix cell renderer for column width changed

## 2.12.20 (2024-05-16)

### Bug fixes

* Fix monomer tooltip layout
* Fix monomer name for gaps and any monomer

## 2.12.19 (2024-05-16)

### Bug fixes

* Fix tests cell renderer monomer placer for default monomer lib
* Add tests for monomer placer hitBounds
* Fix cell renderer to limit for visible monomers
* Fix MacromoleculeColumnWidget to limit WebLogo for visible
* Fix WebLogo to limit seq splitting on end position specified
* GROK-15678: Bio: Fix bio-substructure-filter tests on Helm
* GROK-15293: Fix MSA Dialog error while picking empty value in Sequence

## 2.12.18 (2024-05-13)

### Bug fixes

Bio: Fix MonomerLibManager composition with files and events
Bio: Unveil cell renderer errors for tests

## 2.12.17 (2024-05-01)

### Features

* Add MonomerLib.getSummary
* Use Pistoia typization

### Bug fixes

* Fix rendering on grid and without (row tooltip, scatter plot)

## 2.12.16 (2024-04-25)

Bio: Fix crushing substructure filter.

## 2.12.15 (2024-04-19)

Bio: Some optimization in Polytool

## 2.12.14 (2024-04-18)

Bio: Fixed stereochemistry in Polytool

## 2.12.13 (2024-04-15)

Bio: Fix cell renderer for scatter plot, add test

## 2.12.12 (2024-04-15)

### Features

* Polytool: working with molV3000

## 2.12.11 (2024-04-12)

### Features

* Add displaying a monomer's origin lib

### Bug fixes

* Fix the cell-renderer tooltip not showing a hovered monomer

## 2.12.10 (2024-04-11)

### Bug fixes

* Bio: Fix detector for non-fasta seqs of the same length

## 2.12.9 (2024-04-10)

### Bug fixes

* Fix SDF to JSON for Biovia lib

## 2.12.8 (2024-04-09)

### Features

* To atomic level: STEABS block contains less than 80 symbols per row

## 2.12.7 (2024-04-08)

### Features

* Ability to link monomers in molV3000 format

## 2.12.6 (2024-04-07)

### Bug fixes

* Fix detectMacromolecule to invalidate on custom notation

## 2.12.5 (2024-04-05)

### Features

* Add KNN computation on webGPU for UMAP (sequence space).

## 2.12.4 (2024-04-05)

### Features

* Add support for custom notations, splitters
* Add notation provider, splitter for cyclized macromolecules

### Bug fixes

* Fix cell renderer for original and tooltip with canonical
* Fix WebLogo for positions out of seq length

## 2.12.3 (2024-04-03)

Updated version of openchemlib in dependencies

## 2.12.2 (2024-04-03)

Harmonized MM distance function with monomer similarity matrices.

## 2.12.1 (2024-04-02)

### Bug fixes

* Fix bioSubstructureFilter with two columns
* Fix bioSubstructureFilter error on filters reopen
* GROK-15292: Fix bioSubstructureFilter for reset

## 2.12.0 (2024-03-30)

### Features

* #2707: Add original and canonical to monomer

## 2.11.42 (2024-03-27)

### Bug fixes

* Fix MacromoleculeColumnWidget error with WebLogo disabled
* Fix WebLogo for GAP_SYMBOL
* Fix CompositionAnalysisWidget for gaps

## 2.11.41 (2024-03-26)

### Features

* Polytool: ability to use special engine to create molV3000 with CFG flags in the atoms block

## 2.11.40 (2024-03-22)

### Features

* Polytool rules file handling

## 2.11.39 (2024-03-11)

### Bug fixes

* GROK-15150: Fix display hidden/showed inputs

## 2.11.38 (2024-03-08)

### Bug fixes

* GROK-14910: PepSeA verbose output
* MSA ensures docker container for PepSeA
* Sample files harmonized

## 2.11.37 (2024-03-08)

### Bug fixes

* Check Bio publishing, PepSeA docker

## 2.11.36 (2024-02-28)

### Bug fixes

* GROK-15086: Fix GetRegion, Notation: result column does not render

## 2.11.35 (2024-02-26)

### Features

* #2706: Polytool: init rule based generation

## 2.11.34 (2024-02-20)

### Bug fixes

* Downgrade datagrok-api dependency version to 1.17.4

## 2.11.32 (2024-02-20)

### Bug fixes

* GROK-11982: Bio: Fix duplicates WebLogo on layout, test
* GROK-11983: Bio: Fix duplicates WebLogo on project, test

## 2.11.31 (2024-02-19)

### Features

* GROK-14230: Bio: Add basic UI for monomer lib files adding / validation

## 2.11.30 (2024-02-15)

### Features

* GROK-14598: Bio: Substructure filter sync between cloned views, tests

### Bug fixes

* GROK-14916: Bio: Fix biosubstructure filter for sequences of Helm
* GROK-14913: Bio: Fix To Atomic Level for sequences with gaps, tests

## 2.11.28 (2024-02-07)

### Features

### Bug fixes

* Fix detectMacromolecule allowing double quoted sequences and gaps.
* Fix for min seq length 10, tests.
* Fix user library settings for tests
* Fix test substructureFilter/helm
* Fix README.md images, GIFs size

## 2.11.0 (2023-10-25)

### Features

* Add VdRegionsViewer `filterSource` property.
* Add ToAtomicLevel for non-linear HELM structures.
* Add WebLogo aggregation function.
* Add WebLogo position tooltip with composition table (for count).
* Add PolyTool with Helm2Molfile support

### Bug fixes

* Fix GetRegion to detect semantic type and renderer for created column.
* Fix GetRegion dialog column name field for default value.
* Fix WebLogo viewer for gaps with Helm.
* Fix cell renderer for empty values MSA.
* Fix detectMacromolecule to ignore empty seqs.
* Add property fitWidth for VdRegionsViewer.
* Fix VdRegionsViewer fit width accounting position margin of WebLogo.
* Fix similarity/diversity viewer tests.
* Fix reset filters for Substructure Search filter.
* Fix Macromolecule cell renderer width limit for `devicePixelRatio` less than 1.
* Fix VdRegionsViewer `positionHeight` transmit to enclosed WebLogo.
* Fix added by Split to monomers columns to be not used as a filter.
* Fix WebLogo with `filterSource` of `Selection` to work from project.
* Fix WebLogo with `filterSource` of `Selection` display all in case of empty selection.
* Fix VdRegionsViewer for initial `filterSource`.
* Fix Macromolecule cell render to skip on closed grid.
* Fix WebLogoViewer for empty column (annotated).
* Fix WebLogoViewer and VdRegionsViewer deadlock.
* Fix Activity Cliffs error on Helm dataset
* Fix Macromolecule tooltip, context widget for detach
* Fix WebLogo optimize with postponed update positions
* Fix error in bioSubstructureFilter for Helm

## 2.10.0 (2023-09-06)

### Features

* GetRegion for Macromolecule:
  * Added dialog Top menu Bio | Convert | GetRegion.
  * Added maintaining `.positionNames` tag for GetRegion derived column.
  * Added using `.regions` tag annotation for GetRegion dialog.

### Bug fixes

* Fixed UnitsHandler.posList length.
* Fixed mistyping top menu path for Identity scoring.
* Fixed Get Region missed in short top menu.
* Fixed tests detectMacromoleculeBenchmark to specify test failed.

## 2.9.0 (2023-08-30)

### Features

* WebLogo: add property `showPositionLabels`.
* WebLogo: optimized with `splitterAsFastaSimple`.
* WebLogo: disable `userEditable` for `fixWidth`.
* VdRegionsViewer: optimized preventing rebuild on `positionWidth` changed and resize.
* VdRegionsViewer: to fit WebLogo enclosed on `positionWidth` of value 0.
* Introduced sequence identity and similarity scoring.

### Bug fixes

* Fix vdRegionsViewer viewer package function name consistency.
* GROK-13310: Bio | Tools: Fix Split to monomers for multiple runs.
* GROK-12675: Bio | Tools: Fix the Composition dialog error on the selection column.
* Allow characters '(', ')', ',', '-', '_' in monomer names for fasta splitter.
* WebLogo: Fix horizontal alignment to the left while `fixWidth``.
* WebLogo: Fix layout for `fixWidth`, `fitArea`, and normal modes.
* VdRegionsViewer: Fix postponed rendering for tests.
* MacromoleculeDifferenceCellRenderer: Fix to not use `UnitsHandler`.

## 2.8.2 (2023-08-01)

This release focuses on improving the monomer cell renderer.

*Dependency: datagrok-api >= 1.13.3*

### Features

* Added sample datasets for natural and synthetic peptide sequences.
* Added sample dataset for cyclic sequences with HELM notation.

### Bug fixes

* GROK-13659: Bio | Tools: Fix MaxMonomerLength for Macromolecule cell renderer.

## 2.8.1 (2023-07-24)

This release focuses on improving the monomer cell renderer.

*Dependency: datagrok-api >= 1.13.3*

### Features

* Monomer cell renderer now defaults to 6 characters per monomer.

## 2.8.0 (2023-07-21)

This release focuses on improving feature stability and usability.

*Dependency: datgarok-api >= 1.13.3*

### Features

* Add Copy group to Macromolecule cell context menu.
* Add DefaultSeparator package property settings.

### Bug Fixes

* Fix VdRegionsViewer filter source checkbox tooltip, workaround.

## 2.7.2 (2023-07-21)

This release focuses on improvements and bug fixes.

*Dependency: datagarok-api >= 1.13.3*

### Features

* Set default values in all dialogs where appropriate.
* Detected Helm monomer type for separator data and made it usable for MSA.
* Added alignment options to **Kalign**.
* Added separator support for **Sequence Space** and **Activity Cliffs**.
* Tooltip: shows monomer atomic structure for macromolecules.
* For macromolecule cells, added the ability to show composition ratios in the property panel.
* **Top menu**: organized the items into groups **SAR**, **Structure**, **Atomic level**, and **Search**.

### Bug Fixes

* GROK-13048: Activity cliffs identification for macromolecules.
