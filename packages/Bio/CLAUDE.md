# CLAUDE.md

## Overview

**Bio** (`@datagrok/bio`) is the main Datagrok plugin for **bioinformatics** — automatic detection, rendering, editing, analysis, and conversion of macromolecule sequences (peptides, DNA, RNA, HELM, BILN). It provides semantic type detection, custom cell renderers, viewers (WebLogo, VD Regions), analysis tools (sequence space, activity cliffs, MSA, similarity/diversity search), monomer library management, substructure filtering, and atomic-level conversion.

Category: **Bioinformatics**. Top menu: `Bio | ...`.

## Key Dependencies

- `@datagrok-libraries/bio` — **core shared library**: macromolecule types, HELM types, splitters, palettes, the assembly input for Chem's macromolecule assembler (seq→molfile), cell renderer engines, monomer hover, seq-helper/seq-handler interfaces
- `@datagrok-libraries/ml` — distance matrices, dimensionality reduction (UMAP/tSNE), activity cliffs, KNN, MCL clustering, macromolecule distance functions
- `@datagrok-libraries/math` — DBSCAN worker, WebGPU utilities
- `@datagrok-libraries/utils` — BitArray, type declarations, SVG utilities
- `@datagrok-libraries/chem-meta` — RDKit API types (`RDModule`)
- `@datagrok-libraries/tutorials` — tutorial framework
- `@biowasm/aioli` — WebAssembly runtime for kalign (MSA)
- `immunum` — WebAssembly antibody/TCR numbering (IMGT/Kabat) — run in a worker via `src/utils/antibody-numbering/`
- `ajv` / `ajv-errors` — JSON schema validation for monomer libraries

### Relationship to `@datagrok-libraries/bio`

This **package** implements interfaces defined in the **library**. Many capabilities follow a service pattern: the library defines an interface + `getXxxHelper()` factory, and this package registers the concrete implementation via `DG.Func.find()`.

| Interface (in bio lib) | Implementing class (this package) |
|---|---|
| `ISeqHelper` | `SeqHelper` (in `src/utils/seq-helper/seq-helper.ts`) |
| `IMonomerLibHelper` | `MonomerLibManager` (in `src/utils/monomer-lib/lib-manager.ts`) |

Other packages depend on these implementations: **Helm**, **Peptides**, **BiostructureViewer**, **Dendrogram**, **HitTriage**, etc.

## Architecture

### Entry Point — `src/package.ts`

`PackageFunctions` class registers all platform-visible functions via `@grok.decorators`:

**Initialization:**
- `initBio` — `@init`: waits for Chem's init and its engine (`Chem:getChemModule`: in Crux mode until Crux has loaded), package properties, monomer library (via `MonomerLibManager`), monomer sets, creates `SeqHelper` singleton

**Registered Functions (Top Menu `Bio | ...`):**

| Menu Path | Function | Purpose |
|---|---|---|
| `Bio \| Analyze \| Activity Cliffs...` | `activityCliffs` | Detects sequence pairs with similar structure but significant activity difference |
| `Bio \| Analyze \| Sequence Space...` | `sequenceSpaceTopMenu` | UMAP/tSNE 2D projection of sequences by pairwise distance |
| `Bio \| Analyze \| MSA...` | `multipleSequenceAlignmentDialog` | Multiple sequence alignment via kalign (WASM) for canonical sequences, or dynamically discovered engines (e.g. PepSeA Docker) for non-canonical |
| `Bio \| Analyze \| Compare sequences...` | `compareSequencesTopMenu` | Pairs two macromolecule columns and produces an alignment-difference column |
| `Bio \| Analyze \| Composition` | `compositionAnalysis` | Docks a WebLogo viewer for sequence composition |
| `Bio \| Transform \| Convert Sequence Notation...` | `convertDialog` | FASTA ↔ SEPARATOR ↔ HELM ↔ BILN conversion |
| `Bio \| Transform \| To Atomic Level...` | `toAtomicLevel` | Converts sequences to V3000 molfiles |
| `Bio \| Transform \| Split to Monomers...` | `splitToMonomersTopMenu` | Splits aligned sequences into per-position columns |
| `Bio \| Transform \| Molecules to HELM...` | `moleculesToHelmTopMenu` | Converts peptide molecules to HELM on Chem's Crux workers (`utils/molecules-to-helm.ts`, Chem's macromolecule assembler `toHelm`) |
| `Bio \| Calculate \| Extract Region...` | `getRegionTopMenu` | Extracts sub-region from macromolecule column |
| `Bio \| Calculate \| Identity...` | `sequenceIdentityScoring` | Fraction of matching monomers vs reference |
| `Bio \| Calculate \| Similarity...` | `sequenceSimilarityScoring` | Sum of monomer fingerprint similarities vs reference |
| `Bio \| Search \| Similarity Search` | `similaritySearchTopMenu` | K-nearest neighbor sequence search |
| `Bio \| Search \| Diversity Search` | `diversitySearchTopMenu` | Maximally diverse subset selection |
| `Bio \| Search \| Subsequence Search ...` | `SubsequenceSearchTopMenu` | Substructure filter (regex for FASTA/separator, `Chem:searchSubstructure` by Chem's engine in effect for HELM) |
| `Bio \| Manage \| Monomer Libraries` | `manageLibrariesView` | Full monomer library management UI |
| `Bio \| Manage \| Monomers` | `manageMonomersView` | Individual monomer CRUD editor |
| `Bio \| Manage \| Match with Monomer Library...` | `matchWithMonomerLibrary` | Matches molecules to library monomers |
| `Bio \| Annotate \| Apply Numbering Scheme...` | `applyNumberingScheme` | Assigns antibody numbering (IMGT/Kabat/Chothia/AHo) via any registered engine |
| `Bio \| Annotate \| Scan Liabilities...` | `scanLiabilities` | Scans macromolecule sequences for deamidation / oxidation / other liabilities |
| `Bio \| Annotate \| Manage Annotations...` | `manageAnnotations` | View and manage sequence annotations on macromolecule columns |

**Registered Viewers:**
- `WebLogo` → `WebLogoViewer` — sequence logo with entropy/full-height modes
- `VdRegions` → `VdRegionsViewer` — antibody V-domain region viewer (FR1-4, CDR1-3)
- `Sequence Similarity Search` → `SequenceSimilarityViewer`
- `Sequence Diversity Search` → `SequenceDiversityViewer`

**Cell Renderers:**
- `fastaSequenceCellRenderer`, `separatorSequenceCellRenderer`, `bilnSequenceCellRenderer`, `customSequenceCellRenderer` → `MacromoleculeSequenceCellRenderer` (for `Macromolecule` columns, units: fasta/separator/biln/custom)
- `MacromoleculeDifferenceCellRenderer` — renders sequence diffs
- `monomerCellRenderer` → `MonomerCellRenderer` — renders individual monomer cells

**Property Panels:**
- `macroMolColumnPropertyPanel` — renderer settings (font size, color coding, reference seq, multiline)
- `compositionAnalysisWidget` — monomer composition table for a cell
- `toAtomicLevelPanel` — 2D molecule widget from sequence
- `sequence3dStructureWidget` — 3D NGL viewer widget from sequence
- `libraryPanel` — link to monomer library manager
- `getRegionPanel` — extract region UI
- `sequenceTooltip` — WebLogo column tooltip

**File Handlers:**
- `importFasta` — opens `.fasta`, `.fna`, `.fa`, etc. files
- `importBam` — stub for BAM files

**Property Panels (additional, undocumented above):**
- `Monomer` info panel — `getMonomerInfoWidget()` from `src/widgets/monomer-info-widget.ts` (renders monomer details for `Monomer` semtype cells)
- `Bioinformatics | Manage Monomer Libraries` — link/widget pair surfaced as a column-level panel and as `Manage Monomer Libraries` (panel) for in-place library management

**Apps & extra registrations:**
- `Monomer Manager Tree Browser` — tree-grouped monomer browser app
- `Monomer Collections` — application for managing curated monomer-set collections (backed by `src/utils/monomer-lib/monomer-collections-view.ts` + `monomer-collection-handler.ts`)
- `Molecule to HELM Single` — single-molecule peptide → HELM converter (single-row companion to `Molecules to HELM...`)
- `SDF to JSON Library` — converts an SDF table into a HELM JSON monomer library
- `seqIdentity` — column-vs-reference identity score function

**Transforms (DG.Func internal API for analysis pipelines):**
- `seqActivityCliffsTransform`, `seqActivityCliffsInitFunction` — replay-friendly wrappers around Activity Cliffs
- `sequenceSpaceTransform` — replay wrapper around Sequence Space

**Other:**
- `bioSubstructureFilter` — macromolecule substructure filter
- `saveAsFasta` — file exporter (As FASTA...)
- `Encode Sequences` / `Helm Fingerprints` — preprocessing functions for dimensionality reduction
- `getSeqHelper`, `getMonomerLibHelper`, `getBioLib`, `getSeqHandler` — service accessors for other packages
- `refineNotationProviderForBiln` — BILN notation refiner
- `addCopyMenu` — context menu "Copy as..." for different notations

**Exports**: `_package` (instance of `BioPackage`), auto-generated function wrappers

### Package Singleton — `src/package-types.ts`

`BioPackage` (extends `DG.Package`) — the package singleton managing:
- `seqHelper: ISeqHelper` — sequence operations facade
- `monomerLib: IMonomerLib` — current merged monomer library
- `monomerSets: IMonomerSet` — monomer set preferences
- `properties: BioPackageProperties` — package settings as loaded at init (FontSize, MaxMonomerLength, ShowConnections, TooltipWebLogo, DefaultSeparator); renderers read the live values through `utils/renderer-defaults.ts` (`getBioRendererDefaults()`)
- `completeInit()` — wires up all singletons after loading

### Semantic Type Detector — `detectors.js`

`BioPackageDetectors.detectMacromolecule(col)` — **synchronous** detector (714 lines) that classifies string columns as `Macromolecule`:
1. Rejects non-string columns, URL-like data, and columns resembling SMILES/SMARTS/numbers
2. Tests for **HELM** notation first (starts with `PEPTIDE1{`, `RNA1{`, etc.)
3. Detects **separators** by analyzing character frequency distributions
4. Detects **BILN** notation (separator `-` with connection patterns like `(1,2)`)
5. Classifies **alphabet** (DNA, RNA, PT=peptide, UN=unknown) via cosine similarity to known monomer sets
6. Determines **alignment** (SEQ vs SEQ.MSA) by checking if all sequences have the same length
7. Sets column tags: `units` (fasta/separator/helm), `aligned`, `alphabet`, `separator`, `.alphabetIsMultichar`
8. Column name heuristics (`peptide`, `sequence`, `oligo`, etc.) lower detection thresholds

Key methods: `detectSeparator()`, `detectAlphabet()`, `getAlphabetSimilarity()`, `getStats()`, `checkBadMultichar()`

## Source Structure

### Viewers (`src/viewers/`)

| File | Class | Purpose |
|---|---|---|
| `web-logo-viewer.ts` | `WebLogoViewer` | Canvas-based sequence logo viewer (~1430 lines). Renders monomer frequency/composition per position. Modes: Entropy (information content height) and Full (equal height). Supports aggregation by column, horizontal range slider, tooltips, click-to-filter. Properties: sequenceColumnName, positionWidth, startPosition, endPosition, mode, etc. The `profile` property draws a profile supplied by another package instead of the column's composition: the first function with `meta.role: webLogoProfile`, `(table, column, profile) => WebLogoProfile` (`libraries/bio/src/viewers/web-logo.ts`), returns per-position monomer heights and optionally the column position aligned to each (for click-to-select); e.g. HMM's profile HMM logos. |
| `vd-regions-viewer.ts` | `VdRegionsViewer` | Antibody V-domain regions viewer (~530 lines). Displays FR1-4, CDR1-3 regions for Heavy/Light chains in a grid, each cell containing a child WebLogo. Supports IMGT-style nomenclature, fit-to-width, chain/region filtering. |
| `utils.ts` | — | Single helper: `isReallyChanged(a, b, eps)` |

### Analysis (`src/analysis/`)

| File | Purpose |
|---|---|
| `sequence-space.ts` | `getEncodedSeqSpaceCol()` — encodes sequences to UTF chars for distance computation, builds scoring matrix/gap penalty options for Needleman-Wunsch, Hamming, Levenshtein, Monomer Chemical Distance |
| `sequence-activity-cliffs.ts` | Activity cliff utilities: `getSequenceMoleculeDistances()`, `getSequenceMoleculeSimilarities()`, `createTooltipElement()`, `createPropPanelElement()`, `drawDifference()` (renders visual sequence diff), `createLinesGrid()` |
| `sequence-similarity-viewer.ts` | `SequenceSimilarityViewer` — KNN-based viewer finding K most similar sequences to current row. Caches sparse KNN matrix. |
| `sequence-diversity-viewer.ts` | `SequenceDiversityViewer` — selects maximally diverse sequence subset via full distance matrix. Random sampling for large datasets (>10k rows). |
| `sequence-search-base-viewer.ts` | `SequenceSearchBaseViewer` — abstract base for similarity/diversity viewers. Properties: distanceMetric, fingerprintType, gapOpen, gapExtend. |

### Widgets (`src/widgets/`)

| File | Purpose |
|---|---|
| `bio-substructure-filter.ts` | `BioSubstructureFilter` — collaborative filter for macromolecule columns. Routes to FASTA text filter, separator filter, or HELM editor filter based on notation. |
| `bio-substructure-filter-helm.ts` | `HelmSubstructureFilterEditor` — HELM-specific filter with embedded HELM web editor for query drawing |
| `composition-analysis-widget.ts` | `getCompositionAnalysisWidget()` — monomer composition table with color-coded counts for a single cell value |
| `representations.ts` | `getMacromoleculeColumnPropertyPanel()` — UI for renderer settings: font size, max monomer length, gap length, color coding scheme, reference sequence, multiline mode |
| `to-atomic-level-widget.ts` | `toAtomicLevelSingle()` (seq→molfile), `toAtomicLevelWidget()` (2D molecule drawing), `molecular3DStructureWidget()` (3D NGL viewer) |
| `sequence-scrolling-widget.ts` | `handleSequenceHeaderRendering()` — MSA column header with WebLogo + conservation tracks, viewport-aware lazy caching (50-position chunks), click to dock position statistics viewer. Installs the headers of every long non-HELM, known-alphabet column of a grid in one synchronous pass (re-run on columns added/removed, semantic types detected, the grid's table changed) and repaints the grid after it; the ruler names positions by the column's `.positionNames`, so regions extracted from a numbered aligned column keep the scheme's numbering |
| `monomer-info-widget.ts` | `getMonomerInfoWidget()` — info-panel widget for `Monomer` semtype cells; renders the monomer card with structure, library origin and R-group info |

### Utilities (`src/utils/`)

#### Core Utilities

| File | Purpose |
|---|---|
| `cell-renderer.ts` | `MacromoleculeSequenceCellRenderer` — main cell renderer for macromolecule columns. Delegates to `MonomerPlacer` back-end from bio library. Also `MacromoleculeDifferenceCellRenderer` / `MacromoleculeDoubleCellRenderer` for showing diffs between two aligned sequences. |
| `monomer-cell-renderer.ts` | `MonomerCellRenderer` — renders individual monomer cells with color from library. Extends `MonomerCellRendererBase`. |
| `renderer-defaults.ts` | `getBioRendererDefaults()` — the sequence renderers' package defaults (FontSize, MaxMonomerLength with 'long' = 50, ShowConnections) read live from `_package.settings`; `parseBioRendererDefaults()` the pure parsing. Bio's renderer providers (`cell-renderer.ts`, `biln.ts`) pass them to `MonomerPlacer` as props |
| `monomer-cell-renderer-base.ts` | `MonomerCellRendererBase` — abstract base that async-loads monomer library, invalidates grid on lib change |
| `convert.ts` | `convert()` — dialog for notation conversion (FASTA ↔ SEPARATOR ↔ HELM ↔ BILN). `convertDo()` performs actual conversion via `ISeqHandler`. |
| `get-region.ts` | `getRegionDo()` — extracts positional sub-region from macromolecule column via `ISeqHandler.getRegion()` |
| `get-region-func-editor.ts` | Custom function-editor UI for the `getRegion` DG function (allows interactive position-range selection) |
| `split-to-monomers.ts` | `splitToMonomersUI()` — splits aligned sequences into per-position `Monomer` columns using `splitAlignedSequences` |
| `sequence-to-mol.ts` | `sequenceToMolfile()` — converts a macromolecule column (any notation, read as it is) to an atomic-level molfile column on Chem's macromolecule assembler (`assembleSeqColumn`, linear layout with per-row fallback or non-linear), adds it with the hover link and the highlight tag |
| `calculate-scores.ts` | `calculateScoresWithEmptyValues()` — wraps `calculateIdentityScoring`/`calculateChemSimilarityScoring` from bio lib, handles empty values |
| `save-as-fasta.ts` | `saveAsFastaUI()` — dialog + download for FASTA export. `buildFasta()` builds the string. |
| `biln.ts` | `BilnNotationProvider` — notation provider for BILN sequences with splitter, HELM converter, cell renderer back-end |
| `compare-sequences.ts` | Backs `Bio | Analyze | Compare sequences...` — pairs two macromolecule columns (column picker + reference column), produces an alignment-difference column rendered with `MacromoleculeDifferenceCellRenderer` |
| `context-menu.ts` | `addCopyMenuUI()` — adds "Copy as FASTA/SEPARATOR/HELM/BILN" to cell context menu |
| `check-input-column.ts` | `checkInputColumnUI()` / `checkInputColumn()` — validates column has `Macromolecule` semtype |
| `detect-macromolecule-probe.ts` | Adjustable detector probe — exposes the macromolecule detector under a tunable threshold for development/testing |
| `macromolecule-column-widget.ts` | Column-level widget (panel) summarising a macromolecule column (notation, alphabet, monomer histogram, etc.) |
| `sequence-column-input.ts` | Wraps `createSequenceColumnInput()` from the bio library into a Bio-package-friendly DG input variant |
| `ui-utils.ts` | `getMacromoleculeColumns()`, `safeReplace()`, `setGridColWidth()` |
| `types.ts` | Shared types: `DfPair`, `ActivityCliffsData`, `MsaOptions` (kalign/pepsea params), `AARDict` |
| `constants.ts` | Constants: `SEM_TYPES`, `PEPSEA_VERSION`, `DEFAULT_MSA_PARAMETERS`, amino acid groupings |
| `agg.ts` | `getAggregatedValue()` — generic aggregation helper using `DG.DataFrame.aggregate()` |

#### Multiple Sequence Alignment

| File | Purpose |
|---|---|
| `multiple-sequence-alignment.ts` | `runKalign()` — core MSA via **kalign** (WebAssembly/Aioli). Supports per-cluster alignment, gap penalties, selected-rows-only mode. Used for canonical sequences (DNA/RNA/PT). |
| `multiple-sequence-alignment-ui.ts` | `multipleSequenceAlignmentUI()` — MSA dialog with column selection, mode switching (kalign for canonical, dynamically discovered engines for non-canonical), per-cluster alignment, selected-rows-only. |
| `pepsea.ts` | `alignWithPepsea()` / `runPepsea()` — MSA for HELM peptides via **PepSeA Docker container** (mafft/linsi/ginsi methods). Registered as a `sequenceMSA` engine via `pepseaMsa()` in `package.ts`. |

##### Adding a New MSA Engine

Non-canonical MSA engines are discovered dynamically via `DG.Func.find({meta: {role: 'sequenceMSA'}})`.
To add a new alignment engine (in this or any other package):

1. Register a function with `meta.role: 'sequenceMSA'` and `outputs: [{name: 'result', type: 'column'}]`.
2. The **first parameter** must be a `column` input with `semType: 'Macromolecule'` — the sequences to align.
3. All **remaining parameters** are engine-specific configuration (method, gap penalties, etc.) and will be rendered automatically in the MSA dialog under "Alignment parameters".
4. The function must **create and return** the aligned output column with appropriate metadata tags (`meta.units`, `semType`, `aligned`, `alphabet`, `separator`, etc.). Different engines can produce different output notations (e.g. PepSeA produces separator notation with `.` delimiter).
5. The MSA dialog handles clustering and row selection — the engine function receives a single column to align.
6. *Canonical sequences*: by default engines are offered only for non-canonical columns (HELM, separator with an unknown alphabet), which they receive as HELM. An engine with `meta.acceptsCanonical: 'true'` is also offered for canonical DNA/RNA/protein columns (next to Kalign, which stays the default) and receives them as FASTA (e.g. HMM's `alignToProfile`, hmmalign).

Example (decorator style):
```typescript
@grok.decorators.func({
  name: 'My Aligner',
  description: 'Custom MSA engine',
  meta: {role: 'sequenceMSA'},
  outputs: [{name: 'result', type: 'column'}],
})
static async myAligner(
  @grok.decorators.param({type: 'column', options: {semType: 'Macromolecule'}}) sequenceCol: DG.Column<string>,
  @grok.decorators.param({type: 'double'}) gapOpen: number = 1.0,
): Promise<DG.Column<string>> {
  // Align sequences, create result column with metadata tags, return it.
}
```

See `pepseaMsa()` in `package.ts` and `alignWithPepsea()` in `pepsea.ts` for a complete reference implementation.

#### Antibody Numbering

| File | Purpose |
|---|---|
| `utils/annotations/numbering-ui.ts` | `showNumberingSchemeDialog()` — generic dialog for applying antibody numbering. Discovers registered engines via `DG.Func.find({meta: {role: 'antibodyNumbering'}})` (engines of other packages first, so an installed one is the default and the built-in immunum the fallback), reads the selected engine's `scheme` parameter `choices` to populate the scheme dropdown (updates when the engine changes), shows the engine's extra parameters as options, runs the chosen engine, and applies the result (regions/annotations + aligned column). |
| `utils/antibody-numbering/number-antibody.ts` | `numberAntibodyColumn()` — built-in Bio engine. Runs immunum in a worker, builds the result DataFrame in the shape the dialog expects (`position_names`, `chain_type`, `annotations_json`, `numbering_detail`, `numbering_map`). |
| `utils/antibody-numbering/immunum-client.ts` | Worker client: spawns a **fresh worker per call** and terminates it before returning so the WASM instance is freed. Request/response is one `MessageChannel` round-trip. |
| `utils/antibody-numbering/immunum.worker.ts` | Worker entry — fetches `immunum_bg.wasm` from the dist/ directory (resolved via `self.location`), initializes the module, caches an `Annotator` per (scheme, chains) tuple for the lifetime of the worker, converts immunum's `Map<posCode, residue>` + `query_start` into the per-row result shape. |
| `utils/antibody-numbering/immunum-glue.js` | Browser/worker-safe port of `node_modules/immunum/immunum.js`. Byte-identical wasm-bindgen glue — only the Node-only `require('fs').readFileSync` top-level loader is replaced with an explicit `initImmunum(bytes)` entry point. |
| `utils/antibody-numbering/types.ts` | `ImmunumNumberingRow`, `ImmunumWorkerRequest`/`ImmunumWorkerResponse`, `IMMUNUM_SCHEMES`. |

#### Sequence Annotations & Liabilities (`utils/annotations/`)

| File | Purpose |
|---|---|
| `annotation-manager.ts` | Re-exports `@datagrok-libraries/bio/src/utils/macromolecule/annotation-manager` (moved to the library so other packages write annotations the same way): the per-column annotation list in the column's `.annotations` tag (JSON `SeqAnnotation[]`), per-row hits in the hidden companion column, add/remove/merge helpers |
| `annotation-manager-ui.ts` | `showAnnotationManagerDialog()` — UI for viewing/editing the annotations on a macromolecule column (region, motif, liability entries) |
| `annotation-actions.ts` | Toolbar/context-menu actions that hook annotation creation off cell selection or position ranges |
| `liability-scanner.ts` | `scanLiabilitiesOnColumn()` — scans macromolecule sequences for sequence-liability motifs (deamidation, oxidation, glycosylation, etc.); records hits as `SeqAnnotation`s with `LiabilitySeverity` |
| `liability-scanner-ui.ts` | `showLiabilityScannerDialog()` — backs `Bio | Annotate | Scan Liabilities...`. Picks rule sets and writes results back via `AnnotationManager` |
| `numbering-ui.ts` | (described above under Antibody Numbering) |

Annotations rendered in the grid are drawn by `AnnotationRenderer` (`@datagrok-libraries/bio/src/utils/cell-renderer-annotations.ts`) on top of the standard macromolecule renderer; in the MSA scrolling header they appear via `AnnotationTrack` (`@datagrok-libraries/bio/src/utils/annotation-track.ts`).

**Expected output shape (per antpack/AntPack convention, see `utils/antibody-numbering/number-antibody.ts`):**

A `DG.DataFrame` with 5 string columns, one row per input sequence:

| Column | Example | Purpose |
|---|---|---|
| `position_names` | `"1, 2, 3, ..., 27A, ..."` | Comma-separated scheme position codes, in order |
| `chain_type` | `"Heavy"` / `"Light"` / `""` | UI-facing chain group (immunum `H` → Heavy; `K`/`L` → Light) |
| `annotations_json` | JSON array of FR/CDR region defs | Scheme-specific FR1-4 / CDR1-3 with `start`/`end` as *position codes* (not char indices); resolved via `numbering_map` |
| `numbering_detail` | JSON `[{position, aa}, ...]` | Per-residue position → amino acid |
| `numbering_map` | JSON `{posCode: charIdx}` | Char index into the **extracted** (gap-free, uppercased) input sequence |

The numbering-ui dialog remaps `numbering_map` indices from ungapped to gapped via `buildUngappedToGappedMap()` so aligned MSA source columns still line up.

##### Adding a New Antibody Numbering Engine

Antibody numbering engines are discovered dynamically via `DG.Func.find({meta: {role: 'antibodyNumbering'}})`.
To add a new engine (in this package or any other):

1. Register a function with `meta.role: 'antibodyNumbering'` that takes `(df: DG.DataFrame, seqCol: DG.Column<string>, scheme: string)` and returns a `DG.DataFrame`.
2. Declare the **supported schemes** on the `scheme` parameter via the `choices` option (e.g. `{choices: ['imgt', 'kabat'], initialValue: 'imgt'}`). The dialog reads these at open time and when the user switches engines, so only schemes your engine actually supports show up in the dropdown.
3. The returned DataFrame **must** have the 5 string columns listed above with exactly those names — the numbering-ui dialog reads them by name.
4. `position_names` / `numbering_detail` / `numbering_map` must agree: every code in `position_names` must key `numbering_map` and have a matching entry in `numbering_detail`.
5. `annotations_json` is a JSON-serialized array of region definitions with `start` / `end` as scheme position codes (strings like `"1"`, `"105"`), **not** char indices. Use `SCHEME_REGIONS` from `@datagrok-libraries/bio/src/utils/macromolecule/numbering-schemes` for the canonical boundaries.
6. *Optional engine options*: any parameters after `scheme` (e.g. preferred species, a score threshold) are shown by the dialog under the scheme, built from their declarations (`choices`, `initialValue`, `caption`, `description`), and passed by name. Give each a default so callers that pass only `(df, seqCol, scheme)` keep working.

Reference implementation: `immunumAntibodyNumbering()` in `package.ts` and `numberAntibodyColumn()` in `utils/antibody-numbering/number-antibody.ts`.

Existing engines:
- **Bio** — `immunumAntibodyNumbering` (WASM, in-worker, IMGT/Kabat only — advertised via the `scheme` param's `choices`)
- **AntPack reference** — historical Python reference for the expected DataFrame shape (5 columns: `position_names`, `chain_type`, `annotations_json`, `numbering_detail`, `numbering_map`). Not currently shipped in `scripts/`; the same shape is asserted by `utils/antibody-numbering/number-antibody.ts` and the `antibody-numbering-tests.ts` test suite

#### Annotations — `src/utils/annotations/`

| File | Purpose |
|---|---|
| `numbering-ui.ts` | `showNumberingSchemeDialog()` — generic dialog that discovers `meta.role: 'antibodyNumbering'` engines, populates the scheme dropdown from the chosen engine's `scheme` param `choices`, runs the engine, and applies its result (annotations + aligned column). See "Adding a New Antibody Numbering Engine" |
| `annotation-manager.ts` | Re-export of the library's annotation storage helpers (per-row `RowAnnotationData` in the companion column). Backbone for the `manageAnnotations` UI |
| `annotation-manager-ui.ts` | UI for `Bio | Annotate | Manage Annotations...` — table + buttons for creating / editing / removing per-row annotations |
| `annotation-actions.ts` | Annotation actions registry — bulk operations (clear, copy from another column, etc.) and the right-click action set wired into the cell renderer |
| `liability-scanner.ts` | Liability rules engine — scans macromolecule sequences for chemistry liabilities (deamidation `NG`, oxidation `M`, …) and emits `SeqAnnotationHit[]` keyed by `LiabilitySeverity` |
| `liability-scanner-ui.ts` | `Bio | Annotate | Scan Liabilities...` dialog — selects target column, runs the scanner, writes results into the `AnnotationManager` |

#### Seq Helper — `src/utils/seq-helper/`

| File | Purpose |
|---|---|
| `seq-helper.ts` | `SeqHelper` (implements `ISeqHelper`) — central facade for sequence operations: `helmToAtomicLevel()` / `helmToAtomicLevelSingle()` (HELM column / single-row → V3K molfile), `getSeqHandler()`, `getSeqMonomers()`, `setUnitsToFastaColumn()` / `setUnitsToSeparatorColumn()` / `setUnitsToHelmColumn()`, `getHelmToMolfileConverter()` |
| `seq-handler.ts` | `SeqHandler` (implements `ISeqHandler`) — per-column handler for splitting, notation conversion (FASTA/SEP/HELM/BILN), region extraction, stats, alphabet detection. Contains joiner functions. |
| `index.ts` | Barrel re-export of `SeqHelper` |

#### Monomer Library — `src/utils/monomer-lib/`

| File | Purpose |
|---|---|
| `lib-manager.ts` | `MonomerLibManager` (implements `IMonomerLibHelper`) — **singleton** managing the entire monomer library system. Discovers `IMonomerLibProvider` instances (file-based + custom), loads/merges libraries per user settings, exposes `onChanged` observables. Singleton via `getInstance()`. |
| `monomer-lib.ts` | `MonomerLib` (extends `MonomerLibBase`, implements `IMonomerLib`) — merged library from multiple sources. Handles duplicate tracking, user duplicate preferences, summary stats. |
| `monomer-lib-base.ts` | `MonomerLibBase` — base implementation: monomer lookup, symbol listing, missing monomer creation, R-group extraction from SMILES, tooltip rendering, color computation with contrast logic |
| `monomer-colors.ts` | Static color mappings for natural monomers (nucleotide chromatogram palette, amino acid GrokGroups palette) |
| `monomer-collection-handler.ts` | Backs the `Monomer Collections` app — manages curated subsets of monomers (collection CRUD, persistence to AppData) |
| `monomer-collections-view.ts` | View for browsing / editing monomer collections; loads from `files/monomer-collections/` JSON files |
| `consts.ts` | Test constants: `LIB_SETTINGS_FOR_TESTS`, `LIB_MONOMER_COUNTS` |
| `smiles2Monomer.ts` | `smiles2Monomer()` — converts inline SMILES (CX-SMILES with R-group labels) to `Monomer` objects with auto-derived R-groups |
| `web-editor-monomer-dummy.ts` | Placeholder `WebEditorMonomer` implementations (inline SMILES, gap, ambiguous, missing, broken) |
| `web-editor-monomer-of-library.ts` | `getWebEditorMonomerOfLib()` — constructs HELM web editor monomer from real `Monomer` object in library |

##### Library File Manager — `src/utils/monomer-lib/library-file-manager/`

| File | Purpose |
|---|---|
| `ui.ts` | UI for library management: `showManageLibrariesDialog()` (checkbox per library with edit/delete), `showManageLibrariesView()` (full view with duplicate manager), `getMonomerLibraryManagerLink()` (panel widget) |
| `monomers-lib-provider.ts` | `MonomerLibFromFilesProvider` — reads/writes monomer library JSON files from `System:AppData/Bio/` file shares. CRUD operations, HELM JSON schema validation |
| `file-validator.ts` | AJV-based JSON schema validation for monomer library files |
| `style.css` | Library manager styles |

##### Monomer Manager — `src/utils/monomer-lib/monomer-manager/`

| File | Purpose |
|---|---|
| `monomer-manager.ts` | `MonomerManager` — full CRUD UI for monomers within a library. Grid view with context menus, create/edit dialog with SMILES↔molfile standardization, `standardizeMonomerLibrary()` library JSON normaliser |
| `duplicate-monomer-manager.ts` | `DuplicateMonomerManager` — UI for resolving duplicate monomer conflicts across libraries. Monomer cards grouped by symbol, user picks preferred source |
| `match-molecules.ts` | `matchMoleculesWithMonomers()` — matches molecules in a column against monomers from the selected libraries by canonical SMILES (used by `Bio | Manage | Match with Monomer Library...`) |
| `const.ts` | Constants used by the monomer manager UI (column-name conventions, default R-group definitions) |

#### HELM to Molfile — `src/utils/helm-to-molfile/`

| File | Purpose |
|---|---|
| `utils.ts` | `getMolColumnFromHelm()` (HELM → non-linear V3K molfile column; behind `HELM to Molecule`) |
| `converter/converter.ts` | `HelmToMolfileConverter` — the `IHelmToMolfileConverter` implementation kept as a wrapper over the assembler (its own HELM parser, monomer wrappers and the RDKit/OpenChemLib steps were removed): made by the async `SeqHelper.getHelmToMolfileConverter()`, which readies the assembler's main-thread module and the library, its methods stay synchronous on the assembler's sync twins; `convertToMolfileV3K()` with per-row maps, `convertToMolfileV3KColumn()`, `convertToRdKitBeautifiedMolfileColumn()` (the `HELM to Molecule` path); `helmListColumn()` / `asHelmColumn()` |

#### Substructure Search — `src/substructure-search/`

| File | Purpose |
|---|---|
| `substructure-search.ts` | `SubstructureSearchDialog` — UI for subsequence/substructure search. `linearSubstructureSearch()` — regex match on FASTA/separator. `helmSubstructureSearch()` — converts to monomer-level pseudo-molfiles, delegates to `Chem:searchSubstructure`. `invalidateMols()` — caches monomeric molfile column. |

#### Calculations — `src/calculations/`

| File | Purpose |
|---|---|
| `monomerLevelMols.ts` | `getMonomerLevelMols()` — creates pseudo-molfile column where each monomer becomes a unique pseudo-atom (mass-labeled `At`), for use in substructure search and fingerprinting |

### Other Source Files

| File | Purpose |
|---|---|
| `seq_align.ts` | `SequenceAlignment` — Needleman-Wunsch / Smith-Waterman pairwise alignment with BLOSUM matrices (45/50/62/80/90) |
| `function-edtiors/split-to-monomers-editor.ts` | `SplitToMonomersFunctionEditor` — custom dialog for Split to Monomers function |
| `apps/web-logo-app.ts` | `WebLogoApp` — test app that opens a table with a docked WebLogo viewer |
| `apps/get-region-app.ts` | `GetRegionApp` — test/demo app for region extraction with named positions |

### Demos (`src/demo/`)

| File | Demo |
|---|---|
| `bio01-similarity-diversity.ts` | Similarity & diversity search side-by-side |
| `bio01a-hierarchical-clustering-and-sequence-space.ts` | UMAP sequence space + hierarchical clustering |
| `bio01b-hierarchical-clustering-and-activity-cliffs.ts` | Activity cliffs: opens the saved demo project and its cliffs grid |
| `utils.ts` | Shared: `demoSequenceSpace()` (UMAP/tSNE + scatter), constants |

## Automation surface (`bdd/`)

The package's behavioral tests are Gherkin features under `bdd/features/` on
`@datagrok-libraries/bdd` (`bdd/README.md`: how to run them; the library's README for the
vocabulary). What the package exposes for them, and must keep:

- `WebLogoViewer.getWidgetStatus()`: `parts.canvas`; hit areas `view`, `position <label>` and
  `monomer <M> at position <label>` (CSS px of the canvas, the last laid-out range); readings
  `positions shown`, `rows shown`, `rows selected`. `isRenderPending` is true from a render
  request to the paint; `onRendered` fires after every render pass.
- A sequence cell's renderer back (`MonomerPlacer`, kept in the grid column's `temp.rendererBack`, or in the
  table column's for a notation provider such as BILN's; Helm's `HelmGridCellRendererBack` for HELM) answers
  `getMonomerPoint(gridCell, position)`: where it drew that monomer, px from the cell's top left, the point its
  hover hit test maps back to it. The bdd step `user hovers over monomer N of the "cell R of <col>" area of grid`
  (the bdd library's viewers tier, `bindings/tiers/viewers/widgets.ts`) rests the pointer there and waits for
  the monomer's tooltip.
- The MSA header over a long sequence column (`MSAScrollingHeader`, installed by
  `widgets/sequence-scrolling-widget.ts`) adds to the grid's status, while the header is on screen,
  the readings `header tracks of <col>` (the tracks shown, top to bottom: `Conservation, WebLogo,
  Annotations`) and `header positions of <col>` (the names on its ruler), and a
  `position <name> of <col> header` hit area over each visible position's WebLogo stack. Positions
  are named by the column's `.positionLabels` / `.positionNames` tags (1-based indices without them).
- `SequenceSearchBaseViewer` (similarity and diversity search): `isRenderPending` while a render
  (the compute included) is on its way, `onRendered` after each; readings `source column` and
  `limit`, plus `target row` / `neighbours` / `neighbour set` (similarity: the neighbour rows as
  one string) and `subset size` / `subset` / `distinct sequences` (diversity).
- Names: the Manage Annotations dialog's list is `data-u2="list"` / `data-u2-name="annotations"`,
  each row `data-u2="item"` named by the annotation id, the delete icon
  `name="icon-delete-annotation"`; dialogs and inputs carry the platform's `dialog-<Title>` /
  `input-host-<Caption>` names, so a caption change is a feature change.
- `Bio:getHelmMonomers` is registered under that name (it was `Bio: getHelmMonomers`);
  `matchWithMonomerLibrary` has the friendly name `Match with Monomer Library` (its dialog).
- `MonomerLibManager.loadMonomerLib` fires the `bio-monomer-lib-loaded` custom event after every
  load (`@datagrok-libraries/bio/src/monomer-works/lib-events.ts`: `onMonomerLibLoaded`,
  `fireMonomerLibLoaded`; args `{libraries, reload}`) — the signal a feature or another package
  waits on after a library is toggled, added or deleted; the load awaits `updateLibs` first.
- Monomer Collections cards are `data-u2="card"` named by the collection's display name with
  spaces as dashes (`Canonical-AAs`, `New-Collection`) and carry `aria-selected`.
- The Manage Monomer Libraries view keeps the platform's names: `<file>.json` checkboxes (the
  label is the file name), `Add` / `Merge` buttons, `Delete` and `Edit monomer library` icons
  by aria label, the `Warning` delete dialog; with two storage providers on the stand `Add`
  asks which one in the `Select storage for new monomer library` dialog. `bdd/fixtures/` holds
  the HELM JSON library the features upload (`bdd-test-lib.json`, one PEPTIDE monomer `BDD`).
- The grid's `cell type of <column>` reading (core `getWidgetStatus`) is how the features name
  the renderer a column got: `helm`, `sequence`, `Monomer`.

## Tests (`src/tests/`)

Test entry point: `src/package-test.ts` — imports all test files, exports `test()` and `initAutoTests()`.

| File | What it tests |
|---|---|
| `_first-tests.ts` | Package import sanity |
| `detectors-tests.ts` | Macromolecule detection on various data |
| `detectors-weak-and-likely-tests.ts` | Edge cases for detector heuristics |
| `detectors-benchmark-tests.ts` | Detector performance benchmarks |
| `splitters-test.ts` | Sequence splitting for different notations |
| `seq-handler-tests.ts` | SeqHandler operations |
| `seq-handler-splitted-tests.ts` | Splitted sequence handling |
| `seq-handler-get-region-tests.ts` | Region extraction |
| `seq-handler-get-helm-tests.ts` | HELM conversion from other notations |
| `renderers-test.ts` | Cell renderer behavior |
| `renderers-monomer-placer-tests.ts` | MonomerPlacer rendering engine |
| `renderers-connections-tests.ts` | Category `renderers: connections`: connections drawn as lines (flat positions, lanes, rings, combs, fit by height, one line per chain, chains bonded side by side as one line), canonical symbols when drawn, the column tag over the package default, multiline chain breaks, stacked hit bounds, the bond tooltip, a font size reaching every grid, package defaults (`renderer-defaults.ts`) |
| `converters-test.ts` | Notation conversion |
| `bio-tests.ts` | General bio functionality |
| `helm-tests.ts` | HELM-specific operations |
| `msa-tests.ts` | Multiple sequence alignment |
| `pepsea-tests.ts` | PepSeA Docker MSA |
| `antibody-numbering-tests.ts` | Immunum antibody numbering worker + DataFrame shape (IMGT/Kabat, heavy/light, empty-input handling) |
| `liability-scanner-tests.ts` | Scan Liabilities rules: hits and their positions, the annotation and summary count columns |
| `to-atomic-level-tests.ts` | Sequence → molfile conversion (goldens regenerated from Crux, 2026-11-02), HELM RNA chemistry checked on the molblock graph, hover maps |
| `to-atomic-level-ui-tests.ts` | `sequenceToMolfile` linear/non-linear heavy-atom and bond counts |
| `to-atomic-level-crux-tests.ts` | Category `toAtomicLevelCrux`: reproducing tests of the bugs the assembler fixes (connections ≥ 100, mixed types, annotated chains, siRNA pairs, per-row errors, R10, X caps, sugar stereo, wedge-shift monomers, dehydro double bonds, gap map, multi-chain linear, fixed repeats) |
| `utils/molblock-graph.ts` | Engine-free chemistry checks on molblocks (atom/bond graph, SSSR, the SMARTS features the tests count), `canonicalSmiles()` through `Chem:convertMolNotation` |
| `assembly-input-tests.ts` | Category `assemblyInput`: the macromolecule assembler's input (bio lib `assembly-input.ts`, `library-json.ts`): notations to `AsmSequence`, library keys, per-row errors, `buildSeqBatch`, pack/unpack, the effective library JSON and override keys |
| `activity-cliffs-tests.ts` | Activity cliff detection |
| `sequence-space-test.ts` | Sequence space UMAP/tSNE |
| `similarity-diversity-tests.ts` | Similarity/diversity viewers |
| `substructure-filters-tests.ts` | Substructure filter |
| `monomer-libraries-tests.ts` | Monomer library loading/merging |
| `scoring.ts` | Identity/similarity scoring |
| `WebLogo-positions-test.ts` | WebLogo position handling |
| `WebLogo-project-tests.ts` | WebLogo save/load projects |
| `WebLogo-layout-tests.ts` | WebLogo layout/resize |
| `viewers.ts` | Viewer integration tests |
| `fasta-handler-test.ts` | FASTA file import |
| `fasta-export-tests.ts` | FASTA file export |
| `Palettes-test.ts` | Color palette tests |
| `biln-tests.ts` | BILN notation |
| `mm-distance-tests.ts` | Macromolecule distance functions |
| `checkInputColumn-tests.ts` | Input validation |
| `projects-tests.ts` | DG project save/restore round-trip for macromolecule columns |
| `activity-cliffs-utils.ts` | Shared helpers used by `activity-cliffs-tests.ts` (no `test()` blocks) |
| `sequence-space-utils.ts` | Shared helpers used by `sequence-space-test.ts` |
| `types.ts`, `utils.ts` | Test-suite shared types and helpers (fixture loading, dataframe builders, expectation utilities) |
| `utils/detectors-utils.ts`, `utils/sequences-generators.ts`, `utils/test-logger.ts` | Detector probe + synthetic-sequence generators + structured test logging |

## Initialization Flow

1. Platform loads `detectors.js` → `detectMacromolecule()` classifies string columns as `Macromolecule` (synchronous, ~714 lines)
2. `initBio()` called on package init:
   a. Waits for Chem's init and its engine (`Chem:getChemModule`; Chem's init loads RDKit's WebAssembly module, and in Crux mode the call waits for Crux)
   b. Loads package properties (`BioPackageProperties`)
   c. Creates `MonomerLibManager` singleton → discovers library providers → loads/merges monomer libraries from `System:AppData/Bio/` files
   d. Loads monomer sets (async, non-blocking)
   e. Creates `SeqHelper` singleton
   f. Calls `_package.completeInit()` to wire everything together
   g. Calls `handleSequenceHeaderRendering()` to set up MSA column header tracks

## Package Properties (Settings)

| Property | Type | Default | Description |
|---|---|---|---|
| `FontSize` | int | 12 | Font size for monomer symbols in renderer |
| `MaxMonomerLength` | string | "4" | Max displayed monomer symbol length ("long" = unlimited) |
| `TooltipWebLogo` | bool | true | Show WebLogo in column header tooltip |
| `ShowConnections` | bool | true | Draw BILN cyclizations and inter-chain bonds as lines in sequence cells when rows are tall enough (column override: the `.mm.cellRenderer.showConnections` tag, Renderer Settings "Show Connections") |
| `DefaultSeparator` | string | "." | Default separator for notation conversion |

## Data Files

- `files/monomer-libraries/` — HELM monomer library JSON files (HELMCoreLibrary, polytool-lib, sample-lib)
- `files/monomer-sets/` — Monomer set definitions (PEPTIDE, RNA)
- `files/monomer-collections/` — Curated monomer collection JSON files (consumed by `Monomer Collections` app via `monomer-collection-handler.ts`)
- `files/samples/` — Sample data files for all notation types (FASTA, SEPARATOR, HELM, BILN, MSA)
- `files/tests/` — Test data files
- `files/schemas/` — JSON schemas for monomer sets
- `files/icons/` — Viewer icons
- `files/cache_config.json` — Per-function cache TTL/size configuration for the package

## Quick Lookups

| Looking for... | Check first |
|---|---|
| Function/panel/viewer registration | `src/package.ts` (`PackageFunctions` class) |
| Package singleton, init flow | `src/package-types.ts` (`BioPackage`) + `initBioInt()` in `src/package.ts` |
| Semantic type detection | `detectors.js` (`detectMacromolecule`) |
| Sequence operations facade | `src/utils/seq-helper/seq-helper.ts` (`SeqHelper`) |
| Per-column sequence handling | `src/utils/seq-helper/seq-handler.ts` (`SeqHandler`) |
| Monomer library management | `src/utils/monomer-lib/lib-manager.ts` (`MonomerLibManager`) |
| Monomer library data model | `src/utils/monomer-lib/monomer-lib.ts` (`MonomerLib`) |
| Monomer library UI | `src/utils/monomer-lib/library-file-manager/ui.ts` |
| Monomer CRUD editor | `src/utils/monomer-lib/monomer-manager/monomer-manager.ts` |
| Cell renderer (sequence columns) | `src/utils/cell-renderer.ts` |
| Cell renderer (monomer columns) | `src/utils/monomer-cell-renderer.ts` |
| WebLogo viewer | `src/viewers/web-logo-viewer.ts` |
| VD Regions viewer | `src/viewers/vd-regions-viewer.ts` |
| Substructure search/filter | `src/substructure-search/substructure-search.ts` + `src/widgets/bio-substructure-filter.ts` |
| Activity cliffs | `src/analysis/sequence-activity-cliffs.ts` |
| Sequence space (UMAP/tSNE) | `src/analysis/sequence-space.ts` |
| Similarity/diversity viewers | `src/analysis/sequence-similarity-viewer.ts` / `sequence-diversity-viewer.ts` |
| MSA (kalign) | `src/utils/multiple-sequence-alignment.ts` |
| MSA (PepSeA Docker) | `src/utils/pepsea.ts` + `pepseaMsa()` in `src/package.ts` |
| Adding MSA engines | See "Adding a New MSA Engine" in Multiple Sequence Alignment section |
| Antibody numbering dialog | `src/utils/annotations/numbering-ui.ts` (`showNumberingSchemeDialog`) |
| Antibody numbering (immunum WASM in worker) | `src/utils/antibody-numbering/` (`immunum.worker.ts`, `immunum-client.ts`, `number-antibody.ts`, `immunum-glue.js`) |
| Adding antibody numbering engines | See "Adding a New Antibody Numbering Engine" in Antibody Numbering section |
| Annotation manager + liability scanner | `src/utils/annotations/` (`annotation-manager.ts`, `annotation-manager-ui.ts`, `liability-scanner.ts`, `liability-scanner-ui.ts`) |
| Notation conversion | `src/utils/convert.ts` |
| Compare two macromolecule columns | `src/utils/compare-sequences.ts` |
| Seq → molfile conversion | `src/utils/sequence-to-mol.ts` |
| HELM → molfile (assembler wrapper) | `src/utils/helm-to-molfile/converter/converter.ts` |
| FASTA import/export | `src/utils/save-as-fasta.ts` + bio lib `FastaFileHandler` |
| Pairwise alignment | `src/seq_align.ts` (`SequenceAlignment`) |
| BILN notation support | `src/utils/biln.ts` |
| MSA header with WebLogo | `src/widgets/sequence-scrolling-widget.ts` |
| Atomic level widgets | `src/widgets/to-atomic-level-widget.ts` |
| Monomer info panel | `src/widgets/monomer-info-widget.ts` |
| Macromolecule column property panel | `src/utils/macromolecule-column-widget.ts` |
| Detector probe (tunable) | `src/utils/detect-macromolecule-probe.ts` |
| Monomer Collections app | `src/utils/monomer-lib/monomer-collections-view.ts` + `monomer-collection-handler.ts` |
| Library file provider + validator | `src/utils/monomer-lib/library-file-manager/` (`monomers-lib-provider.ts`, `file-validator.ts`, `ui.ts`) |
| Match molecules → monomers | `src/utils/monomer-lib/monomer-manager/match-molecules.ts` |
| Demo scripts | `src/demo/` |
| Test entry point | `src/package-test.ts` |
| Auto-generated wrappers | `src/package.g.ts` / `src/package-api.ts` |
| Python/R scripts | `scripts/` — `sequence_generator.py` (+ `sequence_generator.md`), `embed.py`, `read-tree-pkl.py`, `generate_fasta_csv_for_alphabets.R` |
