# Chem behavioral tests

Gherkin features under `features/`, compiled by `@datagrok-libraries/bdd` (`public/libraries/bdd`)
into the Playwright specs under `generated/` — committed, never edited by hand. They translate the
TestTrack Chem section (`packages/UsageAnalysis/files/TestTrack/Chem/`), one feature per case or
group of cases, each saying in its description what it claims and what it leaves out. 101 features,
47 of them `@journey` (the data opened once, the scenarios in order as soft steps).

| Folder           | Features | What it claims |
|------------------|----------|----------------|
| `analyze/`       | activity cliffs (with and without an activity), chemical space, elemental analysis, empty input, MMP, R-groups, SAR Matrix (fragments, R-group columns, a Series column, the Summary, components, a compound never assayed) | each analysis from the top menu on SMILES, V2000 and V3000 molecules: the dialog's defaults, the columns and viewers it adds, the readings the result publishes (`cliffs`, `only cliffs`, the MMP `substitutions` and `pairs`, the SAR Matrix viewer's `matrices`, `series`, `make list`, …, waited for and held against what the Summary shows by `bindings/sar-matrix.ts`), and R-Groups Analysis on an all-empty molecule column handled without an error |
| `calculate/`     | clustering, MPO, properties | the columns and the table BitBIRCH, Cluster MCS and the similarity matrix add (their values are Chem's package tests); MPO Score over a profile; chemical properties, toxicity risks and InChI |
| `demos/`         | reactions in Crux | showcase clips (`@guide @demo`, filmed with `grok-bdd guide`, `features/demos/INDEX.md` in reel order), each a test too: reaction cells drawn in Chem's molecule style, routes as one chain, the Reaction pane with atom mapping and full screen, templates as generic schemes with their notes in the pane, and the Chemical Engine switched to RDKit and back in Chem's settings (put back at feature end); the showcase table is `fixtures/BDD-reactions-showcase.csv`, opened from the project (`bindings/reactions.ts`) |
| `filters/`       | substructure card, card state, card interplay, column popup | the substructure card's search types, the sketcher and "Filter as you draw", a card from a cell, after a reset and on a cloned view, with other cards, and a column popup's filter moved to the panel — read through the card's readings on the filter panel (`structure of <column>`, `search type of <column>`) |
| `guides/`        | R-groups from MCS; the SAR Matrix Summary (filmed at several widths with `BDD_GUIDE_VIEWPORT`); Crux (`crux/`): drawing, rings and templates, wedges and R/S, E/Z, atropisomers, enhanced stereo, query atoms and bonds, a substructure filter, R-groups, abbreviations, atom properties, explicit hydrogens, dative bonds, select and move, copy and paste | how-to videos (`grok-bdd guide`, the `/bdd-answer` skill), each a test too; the Crux ones start with Crux open in a dialog sized for the video (`the Crux sketcher is open on …`, silent, the video framed to it) and caption their precise steps (an atom's index, a reading) with `# caption:` comments (`features/guides/INDEX.md`) |
| `io/`            | import-export | SDF and MOL2 files opened by their Chem importers and drawn; Save as SDF in V2000 and V3000 and for the filtered rows only, checked in the downloaded file |
| `mpo/`           | profile editor | the MPO Profiles app from the Browse tree: create, edit, save, the pMPO model file, delete |
| `panels/`        | info panels, molecule panels, floating pane | the Chemistry, Biology, Structure, mixture and highlight panes of a molecule's context panel; a pane dragged out of it, which becomes a viewer of the current molecule until closed, docks into the view and comes back with a layout |
| `projects/`      | chem-state | a saved project brings back the substructure filter and the Scaffold Tree |
| `render/`        | cell actions, molecule rendering | copy as SMILES, molfile V2000/V3000, SMARTS and PNG, export as SVG, and sort by similarity from a molecule cell; a molecule drawn in a viewer's tooltip, mixture cells typed (what the renderers draw is Chem's package tests) |
| `scaffold-tree/` | scaffold tree, functions, colors and limits | building, checking, editing and filtering; coloring, blocked generation with its reason, two tables — through the viewer's `nodes`, `scaffold of node N`, `hits of node N` readings and hit areas |
| `search/`        | similarity, diversity, substructure from the menu | the viewers' properties (metric, fingerprint, limit, size, row source) against the cards they show (`search-results` and `chem-search` readings) |
| `sketcher/`      | cell editor, Crux as a choice, Crux in the hosts, Crux in Chem's hosts, the Sketcher app | Apps \| Chem \| Sketcher (`sketcher-app`): opened from Apps and from a link (a fresh page load too), Crux in query mode filling the view at three window sizes with no scrollbar, the drawing the current object, the address rewritten as the drawing's link, and every Export format in both styles saved and read from the downloaded file (`bindings/sketcher-app.ts`); the sketcher opened from a molecule cell; Crux, Chem's own sketcher, picked in the sketcher's options menu and kept after a reload, and Crux in the cell editor, the substructure filter and the host's field: OK without an edit, geometry-only edits, the preview under the pointer, OK right after a stroke, the current object, Copy as and paste back (read through Crux's status, `bindings/crux.ts`); and Crux in Chem's other hosts (`crux-chem-hosts`), drawn on: Recent and Favorites, a molblock cell, a molecule's Sketch, the filter card (drawn, cleared, reset, kept through Clone View, a layout, a project; `molecule of <column>` is the string it filters by), the top menu's search, the column popup, the Scaffold Tree's check, Similarity Search's reference, the Rendering and Highlight panes, R-Groups Analysis and Deprotect |
| `transform/`     | notation, convert notation once, names to smiles, reactions | the conversions and the columns they add (the molecules in them are Chem's package tests) |
| `footguns/`      | corrections, detection notes, engine poison, enumeration filters, flags footer, reaction editor, reactions panel, sketcher block, sketcher warn, templates | the foot-gun checks: what the molecule and reaction cell editors, reaction cells and the Reaction panel, templates and the enumerator's filters block or warn about, where the flags show, the detector's notes |
| `leaks/`         | leaks and speed | what repeated use and pathological input must never do (Crux mode) |

One scenario is `@known-failure` (GROK-20956, RDKit's own molblock round trip; it goes with an
RDKit_minimal upgrade); the library's [known-failure audit](../../../libraries/bdd/KNOWN_FAILURES.md)
names the step it stops at and the two defects fixed on 2026-09-23.
Not here: what runs a server-side Python script or container in RDKit mode (Curate, Mutate, Butina,
Generate Conformers, Descriptors, Map Identifiers, Synthon Search, the 3D Structure and Gasteiger panes;
in Crux mode, the default, Crux runs them in the browser, with the script or container behind it) and
the Identifiers pane's outside lookups — the library's `CLAUDE.md`, "What never becomes a feature".

**Features that draw or type a molecule pin the sketcher** (`the molecule sketcher is
"OpenChemLib"`, or `"Crux"`, the platform's default, for those that draw in Crux): the choice is the
account's, kept on the server, and an account that picked Ketcher elsewhere would otherwise change what
those features see. The account's own choice comes back when the feature ends.
`BDD_MOLECULE_SKETCHER=Crux npx grok-bdd run generated` runs the whole suite with another sketcher
pinned instead; `filters/ketcher-sketch.feature`, which drives Ketcher's own template toolbar, is tagged
`@sketcher-controls` and skips under it.

What the stand needs: Chem published from the same checkout (the viewers' readings are in its
source), Python scripting in RDKit mode (the Scaffold Tree generates its tree with a script there; in
Crux mode, the default, a Crux worker builds it), the ChEMBL database
and the Chembl package for Names To Smiles, and EDA for the pMPO training set
(`System:AppData/Eda/drugs-props-train.csv`). The datasets are the package's own files under
`System:AppData/Chem/` and the demo files under `System:DemoFiles/chem/` (`bindings/datasets.ts`).

Run from the package directory against a stand with Chem published. Chem is a package of the
`public/` pnpm workspace, so it resolves the library with nothing to link:

```bash
cd public && grok setup                               # once per checkout: the pnpm workspace
cd libraries/bdd && npm run build                     # the library; dist/ is not committed
cd ../../packages/Chem/bdd
npx grok-bdd run generated --workers=2 --reporter=line
npx grok-bdd run generated/filters                    # one folder
```

The Chem bindings are the package's own screen parts and checks (`bindings/`): Chem's elements
(`elements.ts`) and datasets (`datasets.ts`), RDKit comparisons of molecule columns
(`molecules.ts`), the Scaffold Tree and MMP readiness barriers (`scaffold-tree.ts`), the SAR
Matrix's (`sar-matrix.ts`), the Chemical Engine's panes (`engine.ts`), the MPO profiles on the
server (`mpo.ts`), the dialogs whose OK button has to be caught as it appears (`dialogs.ts`),
Ketcher's template toolbar (`ketcher.ts`), Crux (`crux.ts`) and the reaction demos' table, atom mapping, engine and
settings group (`reactions.ts`). The substructure card's search
type and cutoff controls are the library's (`tiers/viewers/filter-panel.ts`). The sketcher reports
its atoms and bonds as hit areas (`atom 0`, `bond 0`) and its `ready`, `pending`, `smiles`, `atoms`,
`bonds` and `mode` readings, so the viewers tier's area and reading steps take it as `crux sketcher
widget`; that widget, Crux's own controls by their test ids and the molecule readings (`the "smiles"
reading of … should be the molecule …`, `the molecule in row … should be …`) are the library's
`molecules` tier (`bdd.config.json`), shared with the other packages' suites whose hosts open Crux.
`crux.ts` keeps what is Chem's own: what no gesture shows (the change events of the next Crux, the
molecules made the current object) read in the page, the options menu's Recent and Favorites. The
SketcherBase contract itself is Chem's package tests (`Crux sketcher`, `src/tests/crux-sketcher-tests.ts`).
