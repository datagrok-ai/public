# Chem's chemical engine: RDKit and Crux

The package setting **Chemical Engine** (`ChemicalEngine`: `Crux`, the default, or `RDKit`) picks the engine behind
Chem's own chemistry. Crux ([crux-core](https://github.com/datagrok-ai/crux-core), Rust compiled to one wasm file,
`vendor/chem-wasm/`) answers RDKit.js's calls with the same names, arguments and return shapes, and adds calls of its
own (descriptors, properties, QED, the scripts' replacements). In Crux mode a feature that has moved runs on Crux, with
its old RDKit path behind it for what Crux cannot do; in RDKit mode it runs as before. Other packages get the engine
in effect's module from `getChemModule` / `getChemModuleSync`, RDKit's from `getRdKitModule` in both modes, and Crux's
from `getCruxModule` in both modes (with `convertNotationByCrux` for a column: what runs on Crux whatever the setting,
SequenceTranslator's Markush Enumerator).

The history of each move, its parity numbers and timings are in `CHANGELOG.md`.

## What lives where

| File | What it holds |
|---|---|
| `engine/chem-engine.ts` | The setting (`requestedEngine`, `isCruxRequested`, the tests' `setChemicalEngine`); the engine in effect (`engineInEffect`: Crux once its module is ready), `engineGeneration` and `onEngineSwitch` for caches and repaints; `byEngineAsync` (a call by the setting's engine); the main-thread helpers `renderingModule`, `byEngineModule`, `withMol`, `cruxReady`; `rdkitModule` (RDKit's module for an RDKit side, read lazily) and `engineLoaded`; `engineModule` / `engineModuleSync` (`Chem:getChemModule` / `Chem:getChemModuleSync`: the engine in effect's module for other packages); `cruxModule` (`Chem:getCruxModule`: Crux's in both modes) |
| `engine/rdkit-side.ts` | What is RDKit's alone, for code outside the layer: the pool (`rdkitPool`, `startRdKitPool`, `rdkitPoolStarted`), `convertMolNotationByRdKit`, the reaction cells' RDKit reading and drawing, `rdkitMatcher` (the search's verdict on rows Crux cannot parse), `v3000SmilesByRdKit`, `rdkitCoreMolblock`, `identifiersByRdKit` |
| `engine/crux-module.ts` | The loader of the Crux file: compiled once (the workers get the compiled module), one main-thread instance (`cruxModuleSync`); a failed load leaves RDKit (one retry after a minute), a wasm trap (or a stack overflow out of a wasm call: `isWasmTrap`, crux-api.ts) that no fresh instance gets past (`crux/crux-recover.ts`) leaves RDKit for the session (`noteCruxError`) |
| `engine/fallback.ts` | The fallback: `cruxOrRdKit` / `cruxOrRdKitAsync` (the RDKit side when the Crux side throws), `rdkitForRows` (a column job's RDKit side for the rows Crux left), `warnCruxFallback` (logged once per call name, to the console and the platform's log; a test's own fallbacks are counted but not logged, `quietFallbacksForTests`, so the log holds real use's alone) |
| `engine/worker-jobs.ts` | Column jobs by engine: fingerprints, structural alerts and pharmacophores, notation conversions, InChI; `cruxInput` (a column as the Crux workers get it); `convertMolNotationByCrux` (`Chem:convertNotationByCrux`: Crux in both modes) |
| `engine/molecule-jobs.ts` | Column jobs by engine: CoordGen coordinates, flattening, beautifying, elemental analysis, the R-group dialog's cores, the SAR matrix's atom counts, `validateMolecules`' texts |
| `engine/analysis-jobs.ts` | Analyses by engine: MMPA fragments, R-groups, MCS, cluster MCS and R-groups, fragment linking; `molzip` (Crux in both modes) |
| `engine/biopolymer.ts` | The macromolecule assembler (`Chem:getMacromoleculeAssembler`, chem-meta's `IMacromoleculeAssembler`; Crux in both modes): a column on the workers (`CruxService.assembleMacromolecules`, each worker's monomer library sent once), one row on the main thread's module; `ready(key, json)` loads that module and compiles the library for the synchronous twins (`assembleOneSync`, `assembleSync`, `markStereoAbsoluteSync`, `toV2000Sync`: main thread only, for Bio's legacy synchronous APIs; they throw before `ready`) |
| `crux/crux-service.ts` | The Crux worker pool (`CruxService`, `getCruxService` in `crux-searches.ts`): `jobInChunks` (a column in chunks across the workers), `idleWorkerJob` (one long call with its own deadline), clusters one per job, typed methods; the search index's segments; time limits, worker restarts |
| `crux/crux.worker.ts` | The worker: the search segments (`build`, `search`, `drop`) and `JOBS`, every job table by name |
| `crux/jobs/*.ts`, `crux/crux-analysis-jobs.ts` | The job tables, one per area (`calculations`, `batch`, `molecule-jobs`, `search-types`, `python-free`, `synthon-search`, `biopolymer`, `inchi`, `reactions`; the analyses), each job a `WorkerJob` |
| `crux/crux-api.ts` | Crux's calls beyond RDKit.js's; the job shape (`WorkerJobContext`, `WorkerJob`, `throwIfTrap`) |
| `crux/crux-recover.ts` | The Crux module, recovering (main thread and workers): a trap in any call makes a fresh instance from the compiled module, rebuilds the objects the call uses from their journals and tries the call once more; a second trap refuses that call alone (a plain error, so the RDKit worker code's per-molecule `catch` goes on, on a whole instance); Crux is switched off for a trap only when no fresh instance can be made (`failed()`, then `noteCruxError`). Replaces the worker's trap watch |
| `crux/crux-searches.ts`, `crux/crux-search-types.ts` | The substructure search on Crux: Contains / Not contains on the index; Exact, Stereo agnostic, (Not) included in, Similar |
| `crux/crux-inchi.ts`, `crux/jobs/inchi.ts` | InChI by the split: InChI's input from Crux, the InChI library in crux-sketch's module (a molecule's on the main thread, a column's in the Crux workers, each loading the same module) |
| `rdkit-service/` | RDKit: the pool (`rdkit-service.ts`, `rdkit-service-worker-client.ts`, `rdkit-service-worker-api.ts`, `../rdkit.worker.ts`) and the worker code (`rdkit-service-worker*.ts`, `query-features.ts`), which the Crux workers also run, on the Crux module |
| `utils/chem-common-rdkit.ts` | RDKit's main-thread module and pool (`getRdKitModule`, `getRdKitService`); drawing (`drawMoleculeToCanvas`, by engine); `canonicalWith`, `readsAsMolecule`, `sameMolecule` (by engine) |
| `utils/mol-creation_rdkit.ts` | Reading molecules and queries with either engine's module (`getMolSafe`, `getQueryMolSafe`, `readsAsQuery`, `clusterMcsSmiles`); validating a molecule (`validationMessage`: the engine's error log over getMolSafe's reads, the one function of `validateMolecule` on the main thread and of `validateMolecules` on either pool's workers) |
| `utils/convert-notation-utils.ts` | `_convertMolNotation` (by engine) and `convertWith` (by one module: `engine/rdkit-side.ts` `convertMolNotationByRdKit` gives it RDKit's, in both modes) |
| `rendering/rdkit-cell-renderer.ts`, `rendering/mixture-cell-renderer.ts` | The Molecule and mixture cell renderers, by the engine in effect (the "RDKit" names stay: other packages use them); `_fetchMolByEngine` holds the per-molecule fallback |
| `rendering/rdkit-reaction-renderer.ts`, `rendering/reaction-depiction.ts`, `utils/reactions/reaction-drawing.ts` | Reaction drawing, by the engine in effect: in Crux mode the cells, the Reaction panel and the reaction previews (the Transformation and Two-Component dialogs' and views', full screen, the reaction browser's cards, the reaction editor's: `drawReactionPreview`) draw through Crux (`rendering/crux-reaction-drawing.ts`, `widgets/reaction-panel.ts`; the panel shows in Crux mode only), in RDKit mode RDKit draws the cells and the previews as before |
| `utils/reactions/reaction-mapping.ts`, `crux/jobs/reactions.ts` (`map reaction`) | Atom mapping, in the Reaction panel only: RXNMapper in the Crux file, on a Crux worker, its weights `files/rxnmapper/pytorch_model.bin` (its notice `utils/reactions/NOTICE.rxnmapper`); RDKit has no mapper |
| `rendering/atom-picker-controller.ts`, `rendering/mol3d-hover-handler.ts` | The 2D↔3D atom picker and hover, by engine (`mapAtomIndices2Dto3DByEngine`) |

RDKit mode loads the Crux file only for what is Crux's in both modes (`molzip`, the macromolecule assembler; FCFP and
chirality fingerprints, which Chem's RDKit.js lacks; `getCruxModule` and `convertNotationByCrux`, the Markush
Enumerator's; the reaction editor and Export reaction..., `rendering/crux-reaction-drawing.ts` `cruxForReactions`;
the Reaction Sketcher app; the Sketcher app's link of a query). Crux mode loads it at the package's init; a switch at run time draws with RDKit until it is
ready, then the renderers empty their caches and the grids repaint.

## Moving a feature behind the setting

1. Keep the RDKit path as it is: it stays RDKit mode's path and the fallback. Name RDKit-only code so it can be found
   (`…ByRdKit`, an `rdkit` closure, a function in `rdkit-service/`).
2. Write the Crux path beside it with the same inputs and outputs (the same JSON, columns, types and nulls). The
   only Crux module that leaves Chem is the main thread's recovering one (`Chem:getChemModule`,
   `Chem:getChemModuleSync`): after a wasm trap the objects made from it are rebuilt on a fresh instance wherever they
   are held (`crux/crux-recover.ts`); a worker's module and its objects never leave Chem. A helper both paths use takes
   the module (`RDModule`, RDKit.js's shape) as a parameter and never reaches RDKit itself.
   **One layer:** code outside the engine layer (`engine/`, `rdkit-service/`, `rdkit.worker.ts`, RDKit's loader in
   `utils/chem-common-rdkit.ts`) reaches RDKit only through it: the main-thread helpers below (which read RDKit's
   module lazily, only when its side runs), `rdkitModule()` for an RDKit side at a feature's entry, and
   `engine/rdkit-side.ts` for what is RDKit's alone (its pool, RDKit-only conversions and answers). No
   `getRdKitModule()`, `_rdKitModule`, `getRdKitService()` or `initRdKitService()` outside it (the registered
   `getRdKitModule` function for other packages excepted).
3. Branch once, at the feature's entry, in one of three shapes:
   - **One molecule on the main thread** (a panel, a drawing, a check): `byEngineModule(call,
     (module, crux) => ...)`, the job written once against the module (`withMol(module, crux, molecule, read)` parses
     the molecule); null (or a throw) from Crux's runs it on RDKit.
   - **A column** (work that would freeze the page and is the same per molecule): a job in a table of `crux/jobs/`
     (`(ctx, chunk, ...args) => result`), sent by `CruxService.jobInChunks`, typed arrays back where they pay; on the
     main thread a `…ByEngine` function: `byEngineAsync(call, crux, rdkit)` (Crux mode: `crux()`, `rdkit()` when it
     fails; RDKit mode: `rdkit()`), with `cruxInput` for the column and `rdkitForRows` for the rows Crux leaves.
   - **One long call** (an embedding, a conformer search): a job sent by `CruxService.idleWorkerJob(op, args,
     timeoutMs)` with its own deadline in its options, behind `byEngineAsync` as a column's.
4. Caches holding engine objects compare `engineGeneration()` and empty themselves when it changes.
5. Tests in the `chemical engine` category (or the feature's own), through `src/tests/engine-utils.ts`:
   `inBothEngines` (the same run in each engine, compared), `inEngine`, `expectNoFallback`, `expectFallback` (one
   fallback made on purpose, and its reason), `withCruxUnreadable` (a molecule the Crux workers cannot read); a
   fallback a test makes on purpose stays off the platform's log. Its header says what each becomes when RDKit goes.

A whole suite in Crux mode: `setChemicalEngine(ChemicalEngine.Crux)` in code, or the package setting on the server
(`misc/crux/engine-setting.sh set Crux`, `restore` after).

## What follows the setting

Behind every Crux path below, besides what is listed: RDKit for the whole call when Crux fails, and for a molecule
Crux cannot read. A CXSMILES with query features in its extension (query atom labels, `rb:`, `m:`, `u:`, `s:`, bond
lists, link nodes) is Crux's like any other molecule: Crux reads every field of the extension as RDKit 2026.03 does
(crux-core e881b8e98; until then `cruxReadsCxExtension` sent it to RDKit in both modes).

| Area (where it branches) | Crux mode | RDKit behind it |
|---|---|---|
| Drawing: the cell renderer, `drawMolecule`, `canvasMol`, the mixture renderer (`rendering/rdkit-cell-renderer.ts`, `utils/chem-common-rdkit.ts`) | the Crux module; caches per engine | per molecule, per scaffold Crux cannot read |
| Descriptors (`descriptors/descriptors-engine.ts`) | the tree on the main thread's module, the values on the workers | the chem-chem container |
| Scaffold tree (`getScaffoldTree`, `package.ts`) | a Crux worker, `scaffold_tree.py`'s JSON | the script |
| Substructure search, every type, and the filter's query names (`crux/crux-searches.ts`, `crux/crux-search-types.ts`) | the workers over the column's index segments; Similar by the engine's fingerprints | the RDKit search per query Crux cannot read, per failed search; per row Crux cannot read |
| Fingerprints, similarity, diversity, chemical space (`engine/worker-jobs.ts`) | the workers (`crux/jobs/batch.ts`); caches per engine (`~<column>.Morgan.Crux`) | the RDKit pool; none for FCFP and chirality (Crux's in both modes) |
| Structural alerts, pharmacophore features (`engine/worker-jobs.ts`) | the workers, a chunk per Crux call | the RDKit pool; per SMARTS Crux reads nothing from |
| Notation conversions, `canonicalize`, `grok.chem.convert` (`utils/convert-notation-utils.ts`, `engine/worker-jobs.ts`) | a molecule on the main thread's module, a column on the workers | RDKit's module or pool |
| `isSmiles`, `isSmarts`, `removeDuplicates`, the cell editor's check (`package.ts`, `utils/chem-common-rdkit.ts`) | the main thread's module | RDKit's module |
| `validateMolecule`, `validateMolecules` (`package.ts`, `utils/mol-creation_rdkit.ts` `validationMessage`, `engine/molecule-jobs.ts`) | Crux's own error log (RDKit 2026.03's lines): a molecule on the main thread's module, a column on the workers (`crux/jobs/molecule-jobs.ts`) | RDKit's module or pool (RDKit 2024.09's lines) when Crux throws (a Crux file without the log, a read Crux refused) |
| InChI and InChIKeys (`engine/worker-jobs.ts`, `crux/crux-inchi.ts`, `crux/jobs/inchi.ts`) | InChI's input from Crux, the library in crux-sketch's module (a column's both in the Crux workers) | the RDKit pool |
| CoordGen, Flatten, `beautifyMols`, elemental analysis (`engine/molecule-jobs.ts`) | the workers (`crux/jobs/molecule-jobs.ts`) | the RDKit pool, or the main thread's loop |
| MMPA, R-groups, MCS, cluster MCS, fragment linking, the MMP viewer's generations (`engine/analysis-jobs.ts`) | the RDKit worker's own code on the workers (`crux/crux-analysis-jobs.ts`); MCS and R-groups leave out a row Crux reads no molecule from, as RDKit's code leaves out one RDKit reads none from (D6, 2026-11-30: no RDKit probe of those rows) | the RDKit pool per call, molecule, row or cluster |
| An activity cliff's MCS (`analysis/activity-cliffs.ts`) | RDKit's Rascal MCES on a worker | FMCS (`getMCS`, by the engine: Crux's on the workers, the RDKit pool behind it) |
| The R-group dialog, the SAR matrix, the Scaffold Tree viewer, the MMP viewer's pictures (`analysis/`, `widgets/scaffold-tree.ts`) | columns on the workers, single structures on the main thread's module | RDKit's module per structure |
| The reaction editor's and the import's check of a named reaction (`validateReactionSmarts`, `utils/reactions/reaction-storage.ts`; D4, 2026-11-30: RDKit in both modes until then) | the main thread's module's `get_rxn` | RDKit's module where Crux reads no reaction |
| Reactions (`utils/reactions/reaction-engine.ts`) | `get_rxn`, `run_reactants` on the main thread's module; Deprotect's column on the workers (`crux/jobs/reactions.ts`) | RDKit's module per molecule or run (a fallback only where RDKit does the molecule: one neither engine reads fails alike in both modes) |
| Reaction drawing: the cells, the Reaction panel, the reaction previews (`rendering/rdkit-reaction-renderer.ts`, `widgets/reaction-panel.ts`, `utils/reactions/reaction-drawing.ts`) | the main thread's module (`ChemReactionScheme`, `rendering/crux-reaction-drawing.ts`); a cell Crux reads no reaction from is written as its text | RDKit's module per preview Crux reads no reaction from (`reaction preview`); none for a cell or the panel |
| Properties, Drug Likeness, Toxicity (`widgets/properties.ts`, `widgets/drug-likeness.ts`, `widgets/toxicity.ts`) | crux's `chemProperties`, `chemQed`, `chemAlerts` | OpenChemLib (Toxicity Alerts... is Crux's only) |
| 3D coordinates (`Chem:embed3d`, `widgets/structure3d.ts`) | crux's `chemEmbed3d` on an idle worker, its own deadline | the script (none for a timeout) |
| One molecule on the main thread: `getCLogP`, the sketcher's free text, the atom picker, panels (`widgets/`, `rendering/`) | the main thread's module (`byEngineModule`) | RDKit's module |
| The Python scripts replaced (`python-free.ts`: Curate, Mutate, Generate Conformers, Gasteiger charges, Butina, InchiToMol, Calculate logP, Murcko Scaffolds, Filter by Catalogs, Map Identifiers; `widgets/synthon-search.ts`: Synthon Search) | crux's replacements of the scripts (`crux/jobs/python-free.ts`, `crux/jobs/synthon-search.ts`) | the script, renamed with the suffix `Python`, per call |
| `molzip` (`engine/analysis-jobs.ts`) | the workers, in both modes | none: it throws when Crux does not load |
| Bio's macromolecule assembly (`Chem:getMacromoleculeAssembler`, `engine/biopolymer.ts`) | the workers for a column, the main thread's module for one row, in both modes | none: it throws when Crux does not load |
| Other packages' Crux in both modes (`Chem:getCruxModule`, `engine/chem-engine.ts` `cruxModule`; `Chem:convertNotationByCrux`, `engine/worker-jobs.ts` `convertMolNotationByCrux`): SequenceTranslator's Markush Enumerator (the user's M4, 2026-12-01: Chem's RDKit.js drops the E/Z of a double bond whose neighbours are all R-labels) | the main thread's module; the workers for a column; in both modes | none: they throw when Crux does not load |

Known differences, both deliberate: Crux is RDKit 2026.03, Chem's RDKit.js is 2024.09, so where they differ (some
canonical SMILES' stereo marks or atom order, atom-pair and torsion fingerprints of a few molecules, an MCS SMARTS'
atom order, a molecule's SMARTS without its atoms' H counts: `[#7]` for `[nH]`) Crux gives 2026.03's answer. The
property table's MW is the average molecular weight in both modes (RDKit's MolWt; in RDKit mode OpenChemLib's average
weight, within 0.01 of it; until 2026-11-04 RDKit mode gave OpenChemLib's monoisotopic mass).

Known differences that are not (`src/tests/edge-cases-tests.ts` pins them, night 2026-11-02): a dative bond (`N->[Pt]`)
is a single bond to Crux's matchers and descriptor graph, so a single-bond SMARTS matches it (rotatable bonds, H-bond
donors and acceptors, Morgan and pattern bits of such a molecule differ from RDKit's; crux-core engine gaps EG-15 and
EG-30); and the substructure search of a cell RDKit reads only as a query (an uncharged quaternary N, a pentavalent C, a
SMARTS) matches that query in Crux mode, where RDKit mode's prescreen by the query's pattern fingerprint misses most of
them (it finds such a cell for `N`, but not for `CN`). Since D9 (2026-11-30) Crux's main-thread module matches such
a cell (`crux/crux-searches.ts` `rowMatcher`; read by every search, its reading kept only until the first search or
build on the column's index ends with none other running, `keptFor`), RDKit's only where Crux reads none: RDKit.js
throws on these cells for a
query with H counts, `X`, `R`/`r`/`@` or a charge, which sent the whole search to RDKit (pinned in the same file).

## What other packages see

RDKit mode changes nothing they receive. In Crux mode, the pictures and values of the moved functions come from Crux:

| What they call | Crux mode |
|---|---|
| `getChemModule()` (async: waits for Crux in Crux mode), `getChemModuleSync()` (the module in effect now) | the engine in effect's module, RDKit.js's shape: Crux's recovering main-thread module once it has loaded (RDKit's while it loads, `getChemModuleSync` only, or when it failed to load; before Chem's init has loaded RDKit's module, `getChemModuleSync` throws "RdKit Module is not initialized" unless Crux has loaded). A caller that keeps the module follows a switch of the setting only when it asks again: Helm (at Helm's init) and KetcherSketcher (at its first sketcher's init) ask once per page, so a change of the Chemical Engine setting applies to them after a reload; Chem's own features, SequenceTranslator and Chembl (per call) follow it at once |
| `getRdKitModule()` (no other package in this repository calls it since 2026-12-01; Chem's own BDD bindings and Playwright tests do, and the bio library's deprecated `getRdKitModule` wraps it for packages outside the repository) | RDKit, never a Crux object |
| `drawMolecule`, `canvasMol`, the Molecule cell renderer | Crux's picture |
| `chemDescriptors`, `chemDescriptorsTree`, `getScaffoldTree`, `getProperties`, `getChemPropertyFunction` | Crux's: the same names, types and nulls |
| `searchSubstructure`, `filterBySubstructure`, the substructure filter | Crux's search: the same hits (Similar: Crux's fingerprints) |
| `getFingerprints`, `getMorganFingerprints`, `getSimilarities`, `findSimilar`, `getDiversities`, `getStructuralAlerts` | Crux's |
| `getMCS`, `clusterMCS`, `rGroupDecomposition`, MMP analysis | Crux's |
| `convertMolNotation`, `canonicalize`, `grok.chem.convert`, `isSmiles`, `validateMolecule`, `validateMolecules`, `getInchis`, `getInchiKeys`, `removeDuplicates` | Crux's strings |
| `beautifyMols`, `getCLogP`, `embed3d` | Crux's |
| The replaced scripts' functions (`Curate`, `Mutate`, `GenerateConformers`, `ButinaMoleculesClustering`, `InchiToMol`, `CalculateLogP`, `MurckoScaffolds`, `FilterByCatalogs`, `Chem:SynthonSearch`) | Crux's: the scripts' names, inputs and outputs |
| `molzip` | Crux's in both modes |
| `getMacromoleculeAssembler` (Bio's sequences to MOL blocks, monomer maps, ABS stereo, V2000) | Crux's in both modes |
| `getCruxModule()` (async: waits for Crux), `convertNotationByCrux` (SequenceTranslator's Markush Enumerator) | Crux's in both modes |
| every other function that reads molecules | the engine in effect, through the engine layer (the table above), RDKit only behind Crux; OpenChemLib's in both modes where it reads them with OpenChemLib (`getMolecularFormula`, Toxicity Risks) |

## What stays RDKit, by design or for now

| What | Why |
|---|---|
| `getRdKitModule()` for other packages and Chem's own BDD bindings and Playwright tests | it gives RDKit's module by name; it goes once nothing calls it (a deprecated alias first) |
| The chem-chem container's other identifiers, Toxicity Risks... (OpenChemLib) | not RDKit |

## Removing RDKit

Crux is the default (since 2026-11-02). When RDKit.js goes, the change is deletion, in this order:

1. **Close the gaps first**, each a fallback that would otherwise have nothing behind it: moves for what calls
   `getRdKitModule()` (this repository's other packages: closed, 2026-12-01, they use `getChemModule`,
   `getCruxModule` and Chem's functions; Chem's BDD bindings and Playwright tests still call it; CXSMILES query
   features in Crux's reader: closed, crux-core e881b8e98; reaction drawing: closed, Crux draws every reaction
   picture in Crux mode, the 59 templates of the reaction library among them). The platform log's
   `Crux fallback: <call>` warnings show what else RDKit still does in practice, but not all of it: these RDKit
   paths write no such line (a console line at most): the substructure search's RDKit run for a query Crux reads
   none of (a debug line) or after a failed Crux search (`crux/crux-searches.ts`), its verdicts on the rows the Crux
   workers cannot read (`rowMatcher` where Crux's main-thread module reads none either, `crux/crux-search-types.ts`
   `rdkitAnswer`), the Identifiers panel's `identifiersByRdKit`, R-groups' `rdkitCoreMolblock`, the scaffold tree's
   `v3000SmilesByRdKit` and the substructure filter's last resort for its query's SMARTS (`convertMolNotationByRdKit`).
2. **Make Crux the only engine**: the setting goes (`package.json` `ChemicalEngine`, `chem-engine.ts`' reading of it);
   `isCruxRequested()` and `engineInEffect() === Crux` are true.
3. **Delete every RDKit side**, mechanically:
   - `byEngineAsync(call, crux, rdkit)`, `cruxOrRdKit(call, crux, rdkit)`, `cruxOrRdKitAsync(...)` → `crux()`;
   - the `rdkit` closure of each `…ByEngine` function (and any `if (!isCruxRequested()) return rdkit();`) → gone;
   - `await rdkitForRows(...)` → gone (the rows stay Crux's answer: none);
   - `byEngineModule(call, job)` → `job(cruxModuleSync(), true)`; `renderingModule` → the Crux module;
   - every caller of `rdkitModule()` and of `engine/rdkit-side.ts` outside the layer (each an RDKit side at a
     feature's entry: the compiler lists them once the two go);
   - the `if (crux)` branches inside drawing and conversions (`drawMoleculeWith`, `convertWith`, `withMol`: the
     `crux` flag) → the Crux branch;
   - the fallbacks that are not one call: the cell renderer's per molecule (`_fetchMolByEngine`, `_rendererGetOrCreate`, `_molToSvg`),
     descriptors' container rows, the 3D embedding's (`cruxEmbed3d`), `rdkitCoreMolblock`
     (R-groups' Core column), `v3000SmilesByRdKit` (the scaffold tree's sample), both in `engine/rdkit-side.ts`;
   - each replaced Python script (`*Python`) and its call.
4. **Delete the RDKit-only files and functions** (the table below).
5. Remove RDKit.js itself (`src/RDKit_minimal.js`, its wasm, `rdkit_lib_version.js`, the package init's RDKit load).

| File or area | What goes | What stays |
|---|---|---|
| `engine/chem-engine.ts` | `ChemicalEngine`, `requestedEngine`, `setChemicalEngine`, `isCruxRequested`, `engineInEffect`, the generation and switch listeners, `byEngineAsync`, `renderingModule`, `byEngineModule`, `withMol`'s `crux` flag | `chemSetting`, `cruxReady` (as "the module is loaded") |
| `engine/rdkit-side.ts` | the whole file (`rdkitPool`, `startRdKitPool`, `rdkitPoolStarted`, `convertMolNotationByRdKit`, `v3000SmilesByRdKit`, `rdkitCoreMolblock`, `rdkitMatcher`, `identifiersByRdKit`, `readReactionByRdKit`, `drawReactionByRdKit`) | — |
| `engine/fallback.ts` | the whole file (`cruxOrRdKit`, `cruxOrRdKitAsync`, `rdkitForRows`, `warnCruxFallback`, the counts and the reporter) | — |
| `engine/crux-module.ts` | the failure-to-RDKit logic (`cruxLoadFailed`, the retry, `noteCruxError`'s switch to RDKit; a load failure becomes an error); `getRdKitWebRoot` (Chem's web root from the package) | the loader |
| `engine/worker-jobs.ts`, `engine/molecule-jobs.ts`, `engine/analysis-jobs.ts` | each function's `rdkit` closure, `byEngineAsync` and `rdkitForRows` calls; `fingerprintsByEngine`'s `engine` parameter and `fingerprintsKey`'s RDKit suffix; `cruxInputSkippingUnreadable`'s skip, `forCrux` and `setCruxUnreadableForTests` (the fallback's tests); `coreMolblocksByCrux`'s `undefined` rows | the Crux sides, renamed without `ByEngine` |
| `crux/crux-searches.ts` | `SubstructureSearchEngine`, `get`/`setSubstructureSearchEngine`, `rowMatcher`'s `rdkitMatcher` behind it, `runCruxSearch`'s `rdkitSearch` | the search, `rowMatcher` on Crux's module |
| `crux/crux-search-types.ts` | `rdkitAnswer`, `SegmentState`'s RDKit keys, the `rdkitSearch` parameters | the search types |
| `crux/crux-service.ts`, `crux/crux.worker.ts`, `crux/jobs/`, `crux/crux-analysis-jobs.ts` | the jobs' `rest` / `unread` rows (what the RDKit side did) | the pool, the worker, the jobs |
| `rdkit-service/` | the pool: `rdkit-service.ts`, `rdkit-service-worker-client.ts`, `rdkit-service-worker-api.ts`, `../rdkit.worker.ts`; the worker code's pool-only parts (the molecule cache, `WORKER_CALL`, `validateMolecules`) | the worker code (`rdkit-service-worker*.ts`, `query-features.ts`): the Crux workers run it on the Crux module (move it under `crux/`) |
| `utils/chem-common-rdkit.ts` | `initRdKitModuleLocal`, `initRdKitService`, `getRdKitModule`, `getRdKitService`, `_rdKitModule`, `_rdKitService`, `moduleInitialized`, `cancelChemOp`, `checkMoleculeValid` | drawing, the render options, `canonicalWith`, `readsAsMolecule`, `sameMolecule`, the web root |
| `utils/mol-creation_rdkit.ts` | — (it takes the module) | all of it (rename) |
| `utils/convert-notation-utils.ts` | `convertWith`'s `crux` flag (`convertMolNotationByRdKit`, in `engine/rdkit-side.ts`, goes with the reaction renderer's RDKit side; the substructure filter's last resort for its query's SMARTS becomes `_convertMolNotation`) | `_convertMolNotation` on the Crux module |
| `package.ts` | the RDKit load in `init`; `getScaffoldTree`'s `pythonTree`; `getRdKitModule` once no package calls it (a deprecated alias first) | the registrations; `rdkitModule()` at the entries (above) |
| `python-free.ts` | each `cruxOrPython` call's script side, `pythonScript`, `scriptOutput`, `PYTHON_SCRIPTS`; the `*Python` scripts; Map Identifiers' container endpoints | the Crux paths (`ChemistryGasteigerPartialCharges` is a Flow node type: a decision) |
| `rendering/` | the cell renderer's RDKit branches (above), `IMolRenderingInfo.engine` and the engine prefix of its cache keys; the reaction renderer's RDKit side (`_drawReaction`, `_prepareSteps`, `_reactionToSmarts`, `renderReactionToCanvas`, `reactionCache`) and `reaction-depiction.ts` | drawing, the caches; the reaction renderer's Crux side |
| `widgets/` | `identifiers.ts`' RDKit side; the OpenChemLib side of drug likeness, properties and toxicity; `structure3d.ts`' script fallback; the substructure filter's `startRdKitPool()` and `isUnchanged`'s RDKit side; `synthon-search.ts`' script call; `scaffold-tree.ts`' `v3000SmilesByRdKit` and its `byEngineModule` fallbacks | the panels and viewers |
| `descriptors/descriptors-engine.ts` | the container's tree and values, `fromContainerWhereUnread` | Crux's descriptors |
| `analysis/` | SAR Matrix: `withEngineMol`'s fallback, `canonicalCache`'s `crux` flag, the `engineGeneration()` key prefix, the RDKit warm-up; activity cliffs: `cliffMcs`' FMCS, `drawMolecules`' SMARTS branch, `pairKey`'s prefix; R-groups: `rdkitCoreMolblock`, the cancel race and its RDKit worker restart (`cancelChemOp`) | the analyses |
| `utils/reactions/`, `utils/reaction-enumeration/` | `EngineReaction`'s RDKit side and `onReactionEngine`'s fallback (both read `rdkitModule()` there: no reaction entry point takes a module, Deprotect's included); `validateReactionSmarts`' RDKit side; `drawReactionPreview`'s RDKit side and `setCruxUnreadablePreviewsForTests` | `drawReactionPreview` (Crux's side) |
| `utils/fingerprint-options.ts` | `needsCrux` (always Crux) | the options |
| `tests/` | the RDKit legs, the parity and fallback tests (`engine-utils.ts`' header says what each helper's callers become) | the Crux tests |
