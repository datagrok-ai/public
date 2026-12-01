# Chem Package

## Summary

The Chem package (`@datagrok/chem`, v2.1.0) is the primary cheminformatics extension for Datagrok.
It provides molecule rendering, substructure/similarity search, fingerprint computation, property
calculation, R-group analysis, scaffold trees, activity cliffs, matched molecular pair analysis,
multi-parameter optimization (MPO), reaction enumeration and transformation, BitBIRCH/MCS
clustering, pharmacophore features, structural alerts, ChemProp ML, and chemical space
visualization — all running in the browser (RDKit's WebAssembly, or Crux's in Crux mode: "Chemical engine" below)
with optional Docker-based server computation. Handles datasets of up to 10 million molecules.

User documentation: [Cheminformatics](../../../help/datagrok/solutions/domains/chem/chem.md)

## Architecture

### Key files

| File                                                     | Description                                            |
|----------------------------------------------------------|--------------------------------------------------------|
| `src/package.ts`                                         | Entry point — registers all functions, viewers, panels via `PackageFunctions` class |
| `src/chem-searches.ts`                                   | Fingerprint & similarity search orchestration          |
| `src/constants.ts`                                       | Enums, tags, configuration constants                   |
| `src/scripts-api.ts`                                     | Namespace wrapper for calling package functions        |
| `src/demo/demo.ts`                                       | Demo entry points (overview, MMPA, similarity, scaffold, etc.) |
| `src/demo/sar-matrix-tour.ts`                            | The guided tour of the two SAR Matrix demos: its cards, their texts and anchors |
| `src/rendering/rdkit-cell-renderer.ts`                   | Molecule grid cell renderer (by the chemical engine in effect) with LRU caching |
| `src/rendering/rdkit-reaction-renderer.ts`               | Reaction rendering — multi-step routes, branched/convergent paths via `BRANCH_DELIMITER` and `parseMultiStepReaction` |
| `src/rendering/render-molecule.ts`                       | High-level molecule rendering helper                   |
| `src/rendering/mixture-cell-renderer.ts`                 | Cell renderer for chemical mixtures                    |
| `src/rendering/mol3d-hover-handler.ts`                   | 3D molecule hover/preview handler                      |
| `src/rendering/atom-picker-controller.ts`                | Atom picker controller (interactive atom selection)    |
| `src/widgets/chem-substructure-filter.ts`                | Substructure filter with sketcher integration          |
| `src/widgets/scaffold-tree.ts`                           | Scaffold tree viewer (with node reordering)            |
| `src/widgets/scaffold-tree-filter.ts`                    | Scaffold-tree-driven filter                            |
| `src/widgets/properties.ts`                              | Chemical properties panel                              |
| `src/widgets/biochem-properties-widget.ts`               | Biochem properties panel                               |
| `src/widgets/drug-likeness.ts`                           | Lipinski rule compliance panel                         |
| `src/widgets/toxicity.ts`                                | Toxicity risk assessment panel                         |
| `src/widgets/identifiers.ts`                             | Identifier mapping (PubChem, ChEMBL, etc.)             |
| `src/widgets/structure2d.ts`                             | 2D structure viewer                                    |
| `src/widgets/structure3d.ts`                             | 3D structure viewer (NGL)                              |
| `src/widgets/synthon-search.ts`                          | Synthon-based searching                                |
| `src/widgets/structural-alerts.ts`                       | Structural alerts panel                                |
| `src/widgets/pharmacophore-features.ts`                  | Pharmacophore features panel                           |
| `src/widgets/molfile.ts`                                 | Molfile inspector                                      |
| `src/widgets/col-highlights.ts`                          | Per-column molecule highlight overlay                  |
| `src/panels/chem-column-property-panel.ts`               | Column property panel for chemical columns             |
| `src/panels/inchi.ts`                                    | InChI / InChI Key panel                                |
| `src/panels/structural-alerts.ts`                        | Context panel for structural alerts                    |
| `src/panels/pharmacophore-features.ts`                   | Context panel for pharmacophore features               |
| `src/analysis/activity-cliffs.ts`                        | Activity cliff detection & visualization               |
| `src/analysis/chem-similarity-viewer.ts`                 | Interactive similarity search viewer                   |
| `src/analysis/chem-diversity-viewer.ts`                  | Diversity analysis viewer                              |
| `src/analysis/chem-search-base-viewer.ts`                | Shared base for similarity/diversity viewers           |
| `src/analysis/chem-space.ts`                             | Chemical space (t-SNE/UMAP) dimensionality reduction   |
| `src/analysis/r-group-analysis.ts`                       | R-group decomposition                                  |
| `src/analysis/mpo.ts`                                    | Multi-parameter optimization (data-driven scoring)     |
| `src/analysis/deprotect.ts`                              | Deprotection (functional group removal) analysis       |
| `src/analysis/molecular-matched-pairs/`                  | MMPA: fragments, generations, differences, viewer      |
| `src/analysis/bit-birch/`                                | BitBIRCH clustering (WASM-based)                       |
| `src/mpo/`                                               | MPO profile manager, profiles view, scores viewer, context panel, profile handler/creator |
| `src/utils/reaction-enumeration/`                        | Forward-reaction library enumeration over BBs and SMARTS templates (see "Reaction enumeration" below) |
| `src/utils/reactions/`                                   | Reaction transformation/two-component reactions: browser, editor, storage, UI |
| `src/rdkit.worker.ts`                                    | Top-level RDKit worker entry                           |
| `src/rdkit-service/rdkit-service.ts`                     | Web Worker manager for parallel RDKit operations       |
| `src/rdkit-service/rdkit-service-worker-substructure.ts` | Substructure search worker                             |
| `src/rdkit-service/rdkit-service-worker-similarity.ts`   | Fingerprint computation worker                         |
| `src/crux/crux-searches.ts`                              | Crux engine switch + Crux counterpart of `chemSubstructureSearchLibrary` |
| `src/crux/crux-search-types.ts`                          | Crux's Exact, Stereo agnostic, (Not) included in and Similar searches (jobs: `src/crux/jobs/search-types.ts`) |
| `src/crux/crux-service.ts`, `src/crux/crux.worker.ts`    | The Crux worker pool: column indexes in segments, and the moved features' column jobs (`src/crux/jobs/`, one file per area) |
| `src/engine/`                                            | The Chemical Engine switch: the setting (`chem-engine.ts`), the Crux file's loader (`crux-module.ts`), the fallback to RDKit (`fallback.ts`), jobs by engine (`worker-jobs.ts`, `analysis-jobs.ts`, `molecule-jobs.ts`); `README.md` maps every feature |
| `src/python-free.ts`                                     | Chem's Python scripts and the container's conversions on Crux in Crux mode; the scripts (suffixed `Python`) are the RDKit side |
| `src/crux/crux-sketcher.ts`                              | The Crux sketcher: `SketcherBase` over the vendored Crux Sketch |
| `src/open-chem/ocl-sketcher.ts`                          | OpenChemLib sketcher wrapper                           |
| `src/open-chem/sdf-importer.ts`                          | SDF file import                                        |
| `src/open-chem/ocl-service/`                             | OCL property calculations in workers                   |
| `src/docker/api.ts`                                      | Communication with chem-chem Docker container          |
| `src/descriptors/descriptors-calculation.ts`             | Docker-based descriptor computation                    |
| `src/utils/chem-common-rdkit.ts`                         | RDKit module initialization and management             |
| `src/utils/chem-common.ts`                               | Cross-module common helpers                            |
| `src/utils/chem-common-ocl.ts`                           | OpenChemLib common helpers                             |
| `src/utils/convert-notation-utils.ts`                    | SMILES/SMARTS/MolBlock conversion                      |
| `src/utils/mol-creation_rdkit.ts`                        | Molecule creation on either engine's module (handles malformed input) |
| `src/utils/sdf-utils.ts`                                 | SDF file handling                                      |
| `src/utils/most-common-subs.ts`                          | Maximum Common Substructure (MCS)                      |
| `src/utils/elemental-analysis-utils.ts`                  | Elemental analysis utilities                           |
| `src/utils/atom-index-mapper.ts`                         | Atom index mapping helpers                             |
| `src/utils/chem-atom-picker-utils.ts`                    | Atom picker utility functions                          |
| `src/utils/similarity-utils.ts`                          | Similarity computation utilities                       |
| `src/utils/mixfile.ts`                                   | Chemical mixture (mixfile) parsing                     |
| `src/file-importers/smi-importer.ts`                     | SMILES/SMARTS file import                              |
| `src/file-importers/mol2-importer.ts`                    | Tripos MOL2 format import                              |


### Web worker architecture

`RdKitService` manages `hardwareConcurrency - 2` web workers (at least one, at most 16: a page holds only ~120
WebAssembly memories). Work is distributed in striped batches
(worker 1 gets rows 0, n, 2n…; worker 2 gets rows 1, n+1, 2n+1…). Progress is tracked via events
with termination signals. The RDKit wasm is fetched and compiled once on the main thread and handed to every worker
(`initRdKitFrom` in `rdkit-service-worker-api.ts`), so workers neither download nor compile it. `CruxService`
(`src/crux/crux-service.ts`) is Crux's pool of as many workers, each handed its next chunk when the last is done.

### Chemical engine (RDKit | Crux)

The `ChemicalEngine` package property ("Chemical Engine": `Crux` default, `RDKit`) picks the engine behind Chem's own
chemistry; `src/engine/` is the one place that reads it (`chem-engine.ts`). Crux is one wasm file, `vendor/chem-wasm/`
(crux-core's `crates/chem-wasm`; `VERSION.chem-wasm` names its revision and build, `NOTICE.chem-wasm` its licences,
both emitted to `dist/`), answering RDKit.js's calls: fetched and compiled once, on first use (`crux-module.ts`; RDKit
mode fetches it only for `molzip`, the macromolecule assembler, FCFP or chiral fingerprints and `getCruxModule` /
`convertNotationByCrux` (the Markush Enumerator's), Crux's in both modes, and for the reaction editor, Export
reaction..., the Reaction Sketcher app and the Sketcher app's link of a query), instantiated on the main
thread for one molecule's work and handed to the Crux workers (`src/crux/`) for a column's. In Crux mode nearly all of
Chem's chemistry runs on Crux (drawing, conversions, every search type, fingerprints, descriptors, properties, alerts,
MMPA, R-groups, MCS, reactions, 3D, InChI, the scaffold tree, synthon search, the Python scripts), each with its RDKit,
script or container path behind it per molecule or per call (most through `fallback.ts`, logged once per call name;
`src/engine/README.md`, "Removing RDKit", names those the platform's log does not get). Every engine
branch is at a feature's entry, through `cruxOrRdKit` / `cruxOrRdKitAsync` or the main-thread helpers
(`byEngineModule`, `renderingModule`), so removing RDKit means deleting those branches. What runs where, feature by
feature, and how a feature moves behind the setting: [`src/engine/README.md`](src/engine/README.md). Other packages get
the engine in effect's module from `getChemModule` (async: waits for Crux in Crux mode) and `getChemModuleSync` (the
module in effect now), RDKit's from `getRdKitModule` in both modes, Crux's from `getCruxModule` in both modes (and
`convertNotationByCrux` for a column: SequenceTranslator's Markush Enumerator); in Crux mode the moved functions' pictures and values
come from Crux. Code outside the engine layer (`src/engine/`, `src/rdkit-service/`, `src/rdkit.worker.ts`, RDKit's
loader in `utils/chem-common-rdkit.ts`) reaches RDKit only through it (`byEngineModule`, `rdkitModule()`,
`engine/rdkit-side.ts`): removing RDKit means deleting that layer's RDKit parts. Tests: `chemical engine` (and its `: column jobs`, `: python scripts`), `crux analyses`, `crux
substructure search` (and `: search types`), `crux: biopolymer`. Whole suites in Crux mode on a stand: `misc/crux/engine-setting.sh set
Crux` (the package settings on the server), `restore` after.

### Crux substructure engine

The Chemical Engine (`ChemicalEngine`) picks the engine of Contains / Not contains searches inside
`chemSubstructureSearchLibrary` (`getSubstructureSearchEngine`: Crux in Crux mode, RDKit in RDKit mode; a value a
server saved for the retired `SubstructureSearchEngine` property is not read) — every
caller (filter, scaffold tree, `searchSubstructure`, filter operators) goes through it; tests override it with
`setSubstructureSearchEngine`.
Crux ([crux-core](https://github.com/datagrok-ai/crux-core), Rust → wasm) indexes a column once, in
segments that double in size per round over `hardwareConcurrency - 2` workers (at most 16, `MAX_WORKERS`: each holds
a WebAssembly memory, and a page has room for about 120 of them) and are built by the first
search that reaches them; a changed column rebuilds only the segments whose molecules changed. The query is the
molecule `getQueryMolSafe` builds, as for RDKit (a typed query whose SMILES reading has radicals, like `[OH]` or
`[CH3]`, is read as SMARTS by both engines): each crux worker builds it on Chem's Crux module and searches with
`Collection.substructureSearchMol`, which matches what RDKit's `get_substruct_match` matches (explicit H, `R`/`r`/`v`/
`h`/`x`, isotopes, radicals; rings are the SSSR of the sanitized molecule; stereo ignored, as there). Crux searches every
query its module reads (`CruxService.readsQuery`, on the main thread), a CXSMILES with query features in its
extension too (query atom labels, `m:`, `rb:`, `u:`, `s:`, ...: read as RDKit 2026.03 since crux-core e881b8e98);
one it does not read runs on RDKit.
The other search types run on Crux too (`src/crux/crux-search-types.ts`, the workers' jobs
`src/crux/jobs/search-types.ts`): Exact, Stereo agnostic, Included in and Not included in over the same index segments,
each segment's worker keeping per row what RDKit mode's search reads from the molecule `getMolSafe` reads (its
canonical SMILES, its SMILES without stereo, its pattern fingerprint), RDKit on the main thread for the rows Crux cannot
read; Similar by the engine's fingerprints (`chemGetFingerprints`) and Chem's Tanimoto. Tests: `crux substructure
search: search types`. A molblock column's molecules are read by the crux worker that indexes them, as Chem's `getMolSafe` reads
them (H atoms kept), so a crux search starts no RDKit worker; the RDKit pool starts only for a query that falls back to
RDKit or a failed search. crux reads
molecules like Chem's RDKit, including its `kekulize: false` retry (`setLenient(true)` in `crux.worker.ts`); rows it
still cannot parse are matched on the main thread by Crux's module, read as `getMolSafe` reads a cell (a molecule, else
the query it is), by RDKit's only where Crux reads none (D9, 2026-11-30; before, by RDKit, which throws on such a cell
for queries with H counts, X, R or charges). Crux searches do not queue on the chem critical section,
so a filter search replaced by a newer one on the column stops itself (the RDKit path drops it when it gets the
section). If a crux search fails (a worker out of memory, say), crux restarts, freeing its memory, and the search runs
on RDKit. In Crux mode the substructure filter does not start the RDKit worker pool; the first thing that needs it
does. crux keeps ~380 bytes per indexed molecule; indexes are dropped with their table, and past 3M rows the least
recently used ones go first.

Working notes — setup on a new machine, verification scripts, measurements, open items with their analysis — are
in [`misc/crux/README.md`](misc/crux/README.md); parity with RDKit, dataset by dataset and query set by query set, in
[`misc/crux/PARITY.md`](misc/crux/PARITY.md).

### Crux sketcher

`Crux` is a molecule sketcher (`meta.role: moleculeSketcher`), the Sketcher setting's default (`DEFAULT_CHEM_SKETCHER`
in `src/package.ts`, as the API's `DG.chem.DEFAULT_SKETCHER`): a user who never picked a sketcher gets it, unless
their groups' Sketcher setting names another.
`src/crux/crux-sketcher.ts` is `CruxSketcher`, a `SketcherBase` over Crux Sketch's `createSketcher()`; it opens in query
mode where the host is the substructure filter (`isSubstructureFilter`). Crux Sketch is vendored in
`vendor/crux-sketch/`: the files of crux-sketch's `packages/sketch/dist/` as they are (its `VERSION` names the crux-sketch
and crux-core revisions), bundled like any dependency, the sketcher a chunk of its own loaded at its first use, its
WebAssembly (the sketch engine, and the CDXML and InChI modules, each lazy) emitted beside Chem's chunks; nothing of it
loads until a Crux sketcher opens. It is a different module from `vendor/chem-wasm/` (Chem's Crux engine), built
from another crux-core crate. To update it: copy the new dist into `vendor/crux-sketch/` (keep `VERSION`, update it),
regenerate the Crux Sketch block of `CREDITS.md` from crux-sketch's notices, set the InChI module's file name
(`inchi-<hash>.js`) in `src/crux/jobs/inchi.ts`, which the Crux workers load for a column's InChIs, build, and run the
`Crux sketcher`, `sketcher testing` and `chemical engine` categories. Tests: `src/tests/crux-sketcher-tests.ts`.

### Docker integration

The `chem-chem` Docker container provides server-side computation:
- `/chem/descriptors` — chemical descriptor calculation
- `/chem/descriptors/tree` — descriptor metadata
- `/chem/molecules_to_canonical` — SMILES canonicalization
- `/chem/molecules_to_inchi` — SMILES to InChI
- `/chem/molecules_to_inchi_key` — SMILES → InChI Key
- `/chem/inchi_to_smiles` — InChI to SMILES
- `/chem/inchi_to_inchi_key` — InChI → InChI Key

Requests are gzipped for efficiency. See `src/docker/api.ts`. In Crux mode descriptors and Map Identifiers'
conversions run on Crux; the container is their RDKit-mode path and fallback.

### JS API

The `dg.chem` namespace (`public/js-api/src/chem.ts`) exposes:

| Function / Class                  | Description                                            |
|-----------------------------------|--------------------------------------------------------|
| `chem.Sketcher`                   | Molecule sketcher widget (supports OCL, Ketcher, etc.) |
| `chem.getSimilarities(col, mol)`  | Similarity scores for a column against a molecule      |
| `chem.findSimilar(col, mol)`      | Top-N molecules by similarity with cutoff              |
| `chem.diversitySearch(col)`       | Select diverse molecule subset                         |
| `chem.searchSubstructure(col, q)` | Substructure search returning BitSet                   |
| `chem.rGroup(df, col, core)`      | R-group decomposition                                  |
| `chem.mcs(df, col)`               | Maximum Common Substructure                            |
| `chem.descriptors(df, col, desc)` | Chemical descriptor calculation                        |
| `chem.svgMol(smiles, w, h)`       | Render molecule to SVG                                 |
| `chem.canvasMol(...)`             | Render molecule to canvas via Chem's engine in effect (Crux, or RDKit) |
| `chem.drawMolecule(mol, w, h)`    | Create molecule visualization element                  |
| `chem.convert(s, from, to)`       | Convert between SMILES/SMARTS/MolBlock                 |
| `chem.checkSmiles(s)`             | Validate SMILES string                                 |
| `chem.Notation` enum              | `Smiles`, `Smarts`, `MolBlock`, `V3KMolBlock`, etc.    |

RDKit JS API interfaces are in `@datagrok-libraries/chem-meta` (`libraries/chem-meta/src/rdkit-api.ts`):
`RDModule`, `RDMol`, `MolList`, `RDReaction`, `RDSubstructLibrary`, `RGroupDecomp`.

### Public functions (package.ts)

All functions are registered through the `PackageFunctions` class using `@grok.decorators.*`
(`func`, `app`, `init`, `autostart`, `editor`, `fileExporter`). Examples by area:

Core rendering: `chemCellRenderer`, `rdKitCellRenderer`, `rdKitReactionRenderer`,
`rdKitMixtureRenderer`

Search: `getMorganFingerprints`, `getMorganFingerprint`, `getSimilarities`, `getDiversities`,
`findSimilar`, `searchSubstructure`, `synthonSearchFunc`, `sortBySimilarity`,
`similaritySearchTopMenu`, `diversitySearchTopMenu`, `similarityMatrixTopMenu`

Analysis & viewers: `rGroupsAnalysisMenu`, `chemSpaceTopMenu`, `scaffoldTreeViewer`,
`scaffoldTreeFilter`, `substructureFilter`, `activityCliffs`, `clusterMCSTopMenu`,
`bitbirchClusteringTopMenu`, `pharmacophoreFeaturesTopMenu`, `structuralAlertsTopMenu`,
`elementalAnalysis`, `deprotect`

Apps (`#app` role, browseable in Browse tree): `reactionEnumeratorApp` (Reaction Enumerator,
"Chem | Reactions"), `transformationReactionsApp`, `twoComponentReactionsApp`, `mpoProfilesApp`; the demos
(`demoChemicalSpace` and the other `demo...` functions, `meta.demoPath`)

MPO: `mpoCalculate`, `mpoWidget`, `mpoProfileEditor`, `mpoTransformFunction`, `checkJsonMpoProfile`

ChemProp ML: `trainChemprop`, `applyChemprop`, `trainModelChemprop`, `applyModelChemprop`,
`getChempropError`

Conversion / utilities: `convertMolNotation`, `convertNotation`, `recalculateCoords`,
`getRdKitModule`, `getChemModule`, `getChemModuleSync`, `getCruxModule`, `convertNotationByCrux`, `getMolFileHandler`, `canvasMol`, `drawMolecule`, `getCLogP`,
`getMolecularFormula`, `addInchisTopMenu`, `addInchisKeysTopMenu`, `freeTextToSmiles`,
`namesToSmiles`, `removeDuplicates`, `removeWaterAndSaltsTopMenu`, `validateMolecule`,
`saveAsSdf` (file exporter)

Editors: `SearchSubstructureEditor`, `ActivityCliffsEditor`, `ChemSpaceEditor`, `MMPEditor`,
`deprotectEditor` — function-call dialogs registered via `@grok.decorators.editor`

### Key constants and tags

Fingerprint types: Morgan (2048 bits, radius 2), RDKit, MACCS, AtomPair, TopologicalTorsion, Pattern

Substructure filter modes (`SubstructureSearchType`): Exact, Stereo agnostic, Contains, Included in, Similar, Not
contains, Not included in

Column tags: `.%scaffold-col`, `.%chem-scaffold-align`, `.%chem-scaffold-highlight`,
`chem-apply-filter-sync`, `.%chem-space-embedding-col`

### Dependencies

| Dependency                       | Purpose                                                      |
|----------------------------------|--------------------------------------------------------------|
| `@datagrok-libraries/chem-meta`  | RDKit JS API interfaces, molfile parsing                     |
| `@datagrok-libraries/ml`         | ML utilities, activity cliffs                                |
| `@datagrok-libraries/math`       | High-performance math                                        |
| `@datagrok-libraries/statistics` | Statistics, MPO                                              |
| `@datagrok-libraries/utils`      | BitArray, caching                                            |
| `@datagrok-libraries/gridext`    | Grid extensions used by chem viewers                         |
| `@datagrok-libraries/tutorials` | Tutorial framework integration                               |
| `openchemlib` (catalog: 8.21.0)  | Alternative renderer & sketcher (the platform's global `OCL`) |
| `ngl` (catalog: 2.5.0)           | 3D structure visualization (the platform's global `NGL`)     |
| `js-yaml` (^4.1.1)               | YAML config parse/serialize (Reaction Enumerator)            |
| `pako` / `jszip`                 | Gzip + zip handling for Docker payloads and bundled assets   |
| `typescript-lru-cache`           | LRU caches in cell renderers                                 |
| RDKit WASM                       | RDKit mode's engine and Crux's fallback (`src/RDKit_minimal.js`, its wasm; main thread + workers) |
| Crux WASM (`vendor/chem-wasm/`)  | The default chemical engine (main thread + workers)          |

### File format support

Input: SMILES, SMARTS, Molblock V2000/V3000, InChI, MOL2, SDF
Output: SMILES, Molblock, SDF, PNG/SVG rendering

## Usage

Samples: [Chemistry API samples](../../packages/ApiSamples/scripts/domains/chem/)

```typescript
// Substructure search
const hits = await grok.chem.searchSubstructure(col, 'c1ccccc1');

// Similarity search
const similar = await grok.chem.findSimilar(col, 'CCO', {limit: 10, cutoff: 0.5});

// R-group decomposition
const rgroups = await grok.chem.rGroup(df, 'smiles', 'c1ccccc1');

// Render molecule
const svg = grok.chem.svgMol('CCO', 200, 150);

// Convert notation
const molblock = grok.chem.convert('CCO', DG.chem.Notation.Smiles, DG.chem.Notation.MolBlock);
```

## Tests

Test files are in `src/tests/` (~75 files). Coverage includes: rendering, substructure/similarity
search and filters, MMPA, SDF / MOL2 importers, notation conversion, scaffold tree (incl. node
reordering), reaction enumeration, atom picker (2D + 3D hover, escape), pharmacophore features,
synthon search, ChemProp, vector functions, save-as-SDF, sketcher, projects/clone-layout, and
top-menu/menu test suites for chem-space, cliffs, R-groups, similarity/diversity, etc.

Engine tests switch engines through `src/tests/engine-utils.ts` (only the tests of the switch itself call
`setChemicalEngine`): `inEngine(ChemicalEngine.Crux, ...)` for a Crux leg against pinned values; `inEngine(ChemicalEngine.RDKit, ...)` and `inBothEngines(...)` for RDKit legs and parity;
`expectNoFallback`, `withCruxUnreadable` and the `...ForTests` failure hooks for fallback tests. When RDKit goes, the
RDKit legs, the parity comparisons and the fallback tests go (its header says how). `setChemicalEngine` reaches the
test bundle's code only: call `PackageFunctions`, not `grok.functions.call` (the published package, in the stand's
engine). Timing tests run with `--benchmark` only (`if (!DG.Test.isInBenchmark) return;` and `{benchmark: true}`).

## Reaction enumeration

Module: `src/utils/reaction-enumeration/`. Exposed as the **Reaction Enumerator** app
(`reactionEnumeratorApp`, browsePath `Chem | Reactions`). Forward-reaction library enumeration:
takes a table of SMARTS reaction templates + a building-block library and produces a product table
with full synthesis routes.

| File                                              | Purpose                                                                    |
|---------------------------------------------------|----------------------------------------------------------------------------|
| `reaction-enumeration/config.ts`                  | YAML-backed `EnumeratorConfig` types, defaults, `cloneConfig`, parse/emit  |
| `reaction-enumeration/enumerate.ts`               | Core algorithm: round loop, template parsing, route reconstruction, `formatRoute` |
| `reaction-enumeration/filters.ts`                 | Product-spec filters (atom counts, charges, isotopes, exclusion SMARTS), `computeMolStats` |
| `reaction-enumeration/config-form.ts`             | Full-config dialog (every YAML field) — opened via "Edit full config…"     |
| `reaction-enumeration/enumerator-app.ts`          | App view: data + config inputs, debounced preview grid, run/cancel         |
| `files/enumerations/bb.csv` / `reactions.csv` / `ex_smarts.csv` | Bundled default building blocks, reactions, exclusion SMARTS  |
| `files/enumerations/aa_bb.csv` / `aa_reactions.csv` | Amino-acid library + peptide-coupling/disulfide reactions for tests        |

Key concepts:
- **depth_first** vs **breadth_first**: in depth_first round R > 1, each step combines EXACTLY ONE
  round-(R-1) product with original BBs (linear chain extension, no merging two complex products).
  Breadth-first allows any combo from rounds 0..R-1 (convergent routes possible).
- **Route format**: every step is emitted as its own `reactants>>product` segment, joined by
  `BRANCH_DELIMITER` (`--**--`) defined in `src/rendering/rdkit-reaction-renderer.ts`. The renderer's
  `parseMultiStepReaction(string): string[][]` consumes this format. In RDKit mode the cell renderer draws each
  step in a numbered panel, with separators between panels and width-aware row wrapping. Retained
  substrates are aligned using RDKit; molblocks and coordinate-bearing CXSMARTS are cached per route.
  In Crux mode Crux draws the route (`src/rendering/crux-reaction-drawing.ts`).
- Tests: `src/tests/reaction-enumeration-tests.ts` — covers parsing helpers, route formatting,
  cross-round route reconstruction, depth-first linear-extension constraint, AA library end-to-end.
