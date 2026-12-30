# ml changelog

## 6.13.1 (2026-12-30)

* Hamming and Monomer chemical distance: Positions where both sequences have a gap no longer count, neither as a match nor in the length, and a gap against a monomer is a full difference. Applies when the options name the gap character (`gapChar`); without it the distances are as before. The GPU does the same from math 1.3.3
* core#533: Reduce Dimensionality, MCL: Plot into the view of the table run on: a table with no name no longer throws `Not a table id: null`, and one sharing its name with another open table no longer plots into that table's view
* core#2634: Activity cliffs: A cliff made current after its molecule column was removed no longer throws scrolling the table to it
* core#2634: Activity cliffs: A cliff clicked on the plot just before its view closed no longer throws on the closed plot

## 6.13.0 (2026-12-10)

* Activity cliffs: A pair is a cliff only when its activities differ by more than the min activity difference, 0 by default (the editor's Min activity difference input; `runActivityCliffs` and `getActivityCliffs` take it last, as `minActivityDifference`): pairs of the same activity and pairs with a missing activity are no longer cliffs, and -1 keeps every pair as before. Float activities within a millionth of the larger one count as the same (a file's 0.3 and a formula's are 1.2e-8 apart); integers compare exactly. `activitiesDiffer` is the rule

## 6.12.2 (2026-12-09)

* Dimensionality reduction dialogs (Chemical Space, Sequence Space, Activity Cliffs): Ran on the CPU since they moved to `FuncCallParamsEditor` (2026-07): Use WebGPU turned on after the dialog had synced its options with the funccall, which kept `useWebGPU: false`. `DimReductionBaseEditor.onParamsChanged` fires when the WebGPU check is done, and open UMAP settings show its result; `UMAPOptions.useWebGPU` is null until then, and the check (`gpuChecked`) keeps a value set before it. Chemical Space of 100K molecules from the dialog: 215 s → 4 s on an Apple M5 Pro (with math 1.3.2)

## 6.12.1 (2026-12-01)

* [public#4473](https://github.com/datagrok-ai/public/issues/4473): MCL: The worker reports its errors, so a failed clustering rejects instead of never finishing; the viewer shows the error, and no columns is refused with a clear message
* [public#4732](https://github.com/datagrok-ai/public/issues/4732): MCL editor: `getParams()` returns the MCL settings (replaces `params`); multi-column editor: `onColumnsChanged` fires after the column options are rebuilt

## 6.12.0 (2026-11-27)

* Multi-column dimensionality reduction: The UMAP random seed applies on the GPU too: the same seed gives the same coordinates (on the same GPU). If the GPU fit fails, the CPU fit that replaces it gives what a CPU run with that seed gives

* [public#4473](https://github.com/datagrok-ai/public/issues/4473): MCL editor: number columns get their per-column parameters; it skipped them for the vector path of Reduce Dimensionality, so MCL clustered no column and never finished
* core#1146: Multi-column dimensionality reduction no longer waits 300 ms before fitting (a timer cannot make the garbage collector run)
* Activity cliffs: The Activities input defaults to a column named like an activity or potency (Activity, IC50, Ki, ...), else the first float column, instead of the first numeric one (an ID on most tables)
* UMAP: The CPU fit runs its epochs in slices of about a frame instead of one timer per epoch; on a few hundred rows the fit took ~3 s, mostly the browser's timer clamp
* Activity cliffs: Fixed "Cannot read properties of null (reading 'getSortedOrder')" thrown a second after a click in the cliffs table when the view was closed meanwhile
* Activity cliffs: the scatter plot reports the number of cliffs found as a `cliffs` status reading (what its "N cliffs" button shows), whether only cliffs are shown, and the cliff-count button carries a name
* `SearchBaseViewer`: Added `isRenderPending` / `onRendered`; a render that throws no longer leaves the viewer pending for ever
* Added `searchResultsStatus` — the `search-results` status a card-based search viewer registers: `card <row>` hit areas plus `cards`, `current card`, `selected cards`, `target column` and `limit`, over cards marked with `data-row` and `d4-current` / `d4-selected` (Chem's similarity and diversity viewers)

## 6.10.16 (2026-09-08)

* Distance matrix: Fixed `DistanceMatrixService` spawning a worker per CPU thread before knowing the job's size and terminating the unused ones mid-load — every such worker's chunk import surfaced as an uncaught NetworkError on the page; workers are now spawned for the job
* Activity cliffs: Fixed the build for consumers on TypeScript 5.x — the MCL worker's Float32Arrays did not unify with `Matrix` coming from utils' emitted `.d.ts`, which is what kept the Bio package from compiling

## 6.10.14 (2026-06-23)

DistanceMatrixService: added `calcMedoids` — for each cluster, ranks members by mean distance to the rest (rank 1 = medoid) and returns their mean distances, using a dedicated worker pool that reduces distances to row sums on the fly, without materializing the distance matrix

## 6.10.13 (2026-01-04)

GROK-20199: Bio | Diversity Search: Fix console errors for datasets that do not contain macromolecules

## 6.10.11 (2026-03-27)

Dimentionality reduction: pass embeddings and cluster columns names as optional parameters

## 6.10.3 (2025-06-30)

Activity cliffs: Fixed activities choice in the function editor

## 6.10.1 (2025-05-07)

Activity cliffs: Fixed bug with re-applying cliffs filter on re-drawing scatter plot

## 6.8.3 (2025-03-07)

Vector distance support on webGPU and without

## 6.8.2 (2025-02-28)

MCL: Sparse matrix pruning to avoid browser crash

## 6.8.1 (2025-02-03)

MCL: Add History support

## 6.8.0 (2025-01-06)

Refork MCL Viewer

## 6.7.4 (2024-10-08)

MCL: Better layout for similar size clusters

## 6.7.3 (2024-10-01)

GROK-16730: Demo: Activity cliffs: Fixed 'Cannot read properties of null'

## 6.7.2 (2024-09-19)

Activity cliffs: Resolve issue where multiple empty panels appear when clicking on cliffs link in demo

## 6.7.1 (2024-09-18)

Fix ts compatibility

## 6.6.25-rc (2024-09-06)

Preparing 1.21.1 release

## 6.6.24 (2024-09-02)

Fix typos, publish

## 6.6.23 (2024-08-28)

Add History support and enable gpu by default if available

## 6.6.22 (2024-08-23)

Add tableView for reduce dimensionality ui options

## 6.6.21 (2024-08-14)

Fix Worker import

## 6.6.20 (2024-08-14)

MCL Optimization: Remove use of extra column major map sparse matrix.

## 6.6.19 (2024-08-09)

Activity cliffs: make docked grid available in browse view for demo purposes

## 6.6.18 (2024-08-09)

Activity cliffs: ability to run as demo in Browse view

## 6.6.17 (2024-08-08)

Add limit to intercluster connections in mcl

## 6.6.16 (2024-08-07)

Correct NW Calculation on webGPU on CPU

## 6.6.15 (2024-08-06)

MCL layout with force directed graph and atlas

## 6.6.14 (2024-07-09)

Use only numeric columns without datetime for Activities in activity cliffs editor

## 6.6.13 (2024-07-09)

Reverse order of MCL Clusters

## 6.6.12 (2024-06-24)

Fix activity cliffs styles

## 6.6.11 (2024-06-11)

* Fix dialog styles
* Initialization of MCL viewer

## 6.6.10 (2024-05-27)

Activity cliffs: ability to use with layouts and progects

## 6.6.9 (2024-05-27)

Add inflation factor to MCL

## 6.6.8 (2024-05-16)

Fix inconsistent KNN size in webGPU.

## 6.6.7 (2024-05-09)

* Fix GPU description getting if value is nullish.

## 6.6.6 (2024-05-09)

Disable webGPU input in case if none is available.

## 6.6.5 (2024-04-25)

Add webGPU MCL implementation.

## 6.6.4 (2024-04-23)

Improvements to dimensionality reduction.

## 6.6.3 (2024-04-16)

Dimensionality reduction: Better dialog.

## 6.6.2 (2024-04-15)

Dimentionality reduction: create table view only in case plotEmbeddings parameter is true

## 6.6.1 (2024-04-15)

Fix webGPU numeric distance with 0 range

## 6.6.0 (2024-04-14)

### Features

* Add webGPU Sparse matrix calculation.
* Add webGPU UMAP implementation.
* Add webGPU option for activity cliffs + MCL

## 6.5.1 (2024-04-05)

Fix function editor for seq/chem space

## 6.5.0 (2024-04-05)

Add webGPU KNN calculation option to UMAP.

## 6.4.13 (2024-03-07)

Add Connectivity to MCL, Harmonized macromolecule distance functions.

## 6.4.12 (2024-03-06)

### Bug fixes

* Fix `values` type to ArrayLike for DistanceMatrixService.calc

## 6.4.11 (2024-02-27)

Add support for post-processing function in dimensionality reduction. The method `Dimensionality Reduction`
(see Top Menu > ML > Dimensionality Reduction) now allows to apply post-processing functions to the resulting
embeddings.

## 6.3.39 (2023-07-21)

This release focuses on improving usability.

*Dependency: datagarok-api >= 1.15.0*

### Features

Moved the `DistanceMatrix` class from [bio](https://github.com/datagrok-ai/public/tree/master/libraries/bio) to ml lib.
