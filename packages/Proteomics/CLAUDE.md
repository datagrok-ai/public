# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Purpose

Datagrok extension for mass-spectrometry proteomics analysis. Imports search-engine output
(MaxQuant, Spectronaut, FragPipe, generic CSV/TSV), runs the analysis pipeline
(annotate groups -> normalize -> impute -> differential expression -> enrichment),
and adds the matching viewers (volcano, heatmap, PCA, QC dashboard, enrichment charts).
Exposed in the platform under the top-menu **Proteomics**.

Minimum platform: a **1.28 build from 2026-10-29 on**, prereleases included. That build has the
u2 engine 1.2 (`DG.U2.version`), which u2 v1 requires, and the QC dashboard's Correlation Plot relies
on 1.28's fix (computing only the requested columns, and `autoColorRange`). A version-string check
would wrongly reject a 1.28 prerelease, so check `DG.U2.version` instead.

Auth / credentials: none. The package only calls public REST APIs (UniProt, g:Profiler).
No R or server compute: the statistics run in the browser.

## Architecture

Functional pipeline. Each step mutates a shared `DG.DataFrame` in-place and records its
completion as a `proteomics.*` tag on the DataFrame. Downstream functions read those tags
as preconditions. There is no separate state store.

- **`src/package.ts`** — entry point. `PackageFunctions` class with `@grok.decorators.func`
  / `init` / `panel` methods. Each handler validates that a table is open, checks any
  required `proteomics.*` precondition tag, then delegates to `analysis/` or `viewers/`.
  The **Proteomics** menu is built two ways (see "Menu architecture" below).
- **`src/menu.ts`** — builds the full **Proteomics** ribbon menu (Import + Annotate /
  Analyze / Visualize / Share) on a table view's `ribbonMenu`, with the `isEnabled` grey-out:
  sample-level items disable themselves on a Spectronaut Candidates table (no per-sample
  intensities). The `buildProteomicsTopMenu` autostart in `package.ts` calls
  `buildProteomicsRibbonMenu` once per Proteomics table view.

### Menu architecture (read before touching the menu — non-obvious, verified live)

The **Proteomics** menu lives in two independent hosts. A decorator `top-menu` populates
`grok.shell.topMenu` (the **left-bar main menu**) ONLY; it does NOT populate a table view's
ribbon. So:

- **Left-bar main menu** = decorator `top-menu` strings on the `importX` handlers in
  `package.ts`, e.g. `Proteomics | Import | Spectronaut Candidates...`. This is the
  always-available entry point — reachable with **no table open** (the ribbon shows no
  package menu on the Home/start view). Declaration order = menu order (Candidates first,
  then Report). Only Import is here, because import is the only thing you do without a table.
- **Ribbon (table view)** = built programmatically in `menu.ts` onto `view.ribbonMenu`, and
  only when a Proteomics table (`proteomics.source` tag) is active. It builds the WHOLE menu
  including its own Import group — the decorator Import does not reach the ribbon, and a
  view's own `ribbonMenu` 'Proteomics' group is what the ribbon shows. Built once per view;
  do NOT rebuild on view activation (`isEnabled` re-evaluates on open — rebuilding the menu
  duplicates it, which was a real bug).

To add a menu item: if it's an importer, add a decorator `top-menu` handler in `package.ts`
(left-bar menu) AND an `imp.item(...)` line in `menu.ts` (ribbon). Otherwise add the handler
in `package.ts` and an item in the right group in `menu.ts` (pass `sampleOnly` as the
`isEnabled` option if it needs per-sample data). Don't give the analysis groups decorator
`top-menu` strings — they'd show in the left-bar menu with no table context and can't grey
out.
- **`src/analysis/`** — pure computation that mutates the DataFrame and sets a completion
  tag. One file per step: `experiment-setup.ts` (groups + `getGroups`/`setGroups`),
  `normalization.ts`, `batch-correction.ts` (ComBat, in the stats worker), `imputation.ts`,
  `differential-expression.ts`, `pca.ts`, `enrichment.ts`.
  `log2-scale.ts` is the exception — a post-import corrective (Analyze | Set Log2 Scale...) that
  rebuilds the `log2(...)` columns from the pristine originals and *clears* the downstream completion
  tags (base data changed → pipeline must re-run).
- **`src/stats/`** — the statistics, free of `datagrok-api` so the DE Web Worker
  (`analysis/de-worker.ts`) can run them: `Float64Array` + NaN for missing. limma, DEqMS and
  vsn are Crux's clean-room MIT crates (`moderated`, `deqms`, `vsn`), ComBat is Crux's
  `neurocombat` (a port of MIT neuroCombat), and the SPC Nelson rules (`analysis/spc.ts`,
  async because they call `loadStats()`) are Crux's clean-room `spc`, all compiled to wasm from
  `wasm-src/` (Rust, a git dependency on the private datagrok-ai/crux-core pinned by rev;
  `wasm-src/build.sh` rebuilds the committed `wasm/` artefacts, `wasm/NOTICE` carries the
  third-party notices). `wasm.ts` instantiates it once per thread (`loadStats()`), resolving
  the binary from the running script's URL. Do not port GPL/LGPL R code into the package:
  keeping it MIT is why the statistics live in Crux. Any change, including a crux-core rev
  bump, must keep `tools/stats-validation/validate.sh` (R reference) passing.
  `welch-linear.ts` is Spectronaut's Candidates test (Welch t on LINEAR quantities, log2 ratio
  of arithmetic means, q = min(1, pi0 × BH) with an uncapped pi0 = #{p > 0.5} / 0.5m). It reads
  the original intensity columns, not the `log2(...)` copies, so it ignores normalization and
  imputation by design. `spectronaut-compare.ts` checks it against a real Report + Candidates
  pair (`SPECTRONAUT_REPORT` / `SPECTRONAUT_CANDIDATES` in `validate.sh`).
  `analysis/all-comparisons.ts` (Analyze | Compare All Conditions, Spectronaut Reports only)
  runs it on every condition pair and builds a frame with Spectronaut's Candidates column
  names, then `finalizeSpectronautCandidates` (the Candidates parser minus the text read)
  makes it indistinguishable from an imported Candidates file — `proteomics.source` is
  `spectronaut-candidates`, `de_method` is `spectronaut-ttest`. Pair orientation: earlier
  condition = numerator, Spectronaut's rule; it orders by its Condition Setup, which the
  Report lacks, so we use the Report's column order.
- **`src/parsers/`** — vendor file -> filtered, log2-transformed, semantic-typed DataFrame.
  `maxquant-parser.ts`, `spectronaut-parser.ts` (PG report — per-sample quant),
  `spectronaut-candidates-parser.ts` (Candidates report — pre-computed DE; emits the
  canonical `log2FC` / `p-value` / `adj.p-value` / `significant` shape and sets
  `proteomics.de_complete`, so the pipeline skips Annotate/Normalize/Impute/DE),
  `fragpipe-parser.ts`, `generic-parser.ts`, `directlfq-parser.ts` (precursor-level long-form
  reports of Spectronaut, DIA-NN, MaxQuant evidence and the other formats directLFQ recognizes:
  Crux `directlfq` in the stats worker estimates the protein intensities; reports over
  `DIRECTLFQ_MAX_BYTES` (150 MB, ~8.4 bytes of wasm memory per byte) are refused with a
  pointer to `tools/spectronaut-aggregate.sh`), plus `shared-utils.ts` (log2 transform,
  log2-status detection, delimiter detection, primary-id column extraction). Parsers return
  unnamed DataFrames; the import handler in `package.ts` sets `df.name` from the filename.
- **`src/viewers/`** — `DG.Viewer` factories that read an already-analysed DataFrame.
  `volcano.ts`, `heatmap.ts`, `pca-plot.ts`, `qc-dashboard.ts` (+ `qc-computations.ts` for
  MA / CV / missingness math), `enrichment-viewers.ts`.
- **`src/panels/uniprot-panel.ts`** — context-panel widget that fetches per-protein metadata
  on cell click. Registered via `@grok.decorators.panel` with a `semType` filter.
- **`src/utils/proteomics-types.ts`** — `SEMTYPE` constants. **Single source of truth** for
  every `Proteomics-*` semantic type string. Use these; never inline the strings.
- **`src/utils/column-detection.ts`** — `findColumn(df, semType, nameHints)` and
  `findProteomicsColumns(df)`. **Use these instead of `df.col('Gene names')`** so the
  package keeps working on tables from new vendors that haven't been semantically tagged.
- **`detectors.js`** (package root, plain JS — not under `src/`) — semantic-type detectors
  loaded by the platform before the webpack bundle. Mirrors the `SEMTYPE` constants. If you
  add a new semantic type, add a detector here too.

### Pipeline shape (read before editing)

```
parse* (parsers/)
  -> grok.shell.addTableView(df)
  -> showAnnotationDialog (analysis/experiment-setup)  sets proteomics.groups
  -> showNormalizationDialog (analysis/normalization)  sets proteomics.normalized
  -> showBatchCorrectionDialog (analysis/batch-correction) sets proteomics.batch_corrected (optional)
  -> showImputationDialog    (analysis/imputation)     sets proteomics.imputed
  -> showDEDialog            (analysis/differential-expression) sets proteomics.de_complete (+ proteomics.de_method)
  -> createVolcanoPlot / createExpressionHeatmap / showEnrichmentDialog
```

Workflow state is **only** on the DataFrame as tags (see "Tags" below). Group assignments
are JSON-encoded in `proteomics.groups` — always go through `getGroups(df)` / `setGroups(df, g)`
in `analysis/experiment-setup.ts`; do not parse the tag yourself.

PCA is the one viewer that produces a **new** sample-level DataFrame (rows = samples, not
proteins). It must open in its own table view — never add the PCA viewer to the protein
table view. See the `showPcaPlot` handler in `package.ts` for the pattern.

### Function-naming convention (load-bearing)

The package splits the common shapes by prefix. Match the prefix when adding new code:

| Prefix | Shape | Side effect |
|---|---|---|
| `showX(df)` | opens a `ui.dialog(...)` | mutates `df` on OK |
| `openX(df)` | creates a table view / dashboard | adds to the shell |
| `createX(df, opts?)` | returns a `DG.Viewer` | none — pure factory |
| `parseXText(text)` | returns a `DG.DataFrame` | none — caller adds to shell + sets name |

Menu paths that open a dialog end with `...`; immediate-action items do not.

## Glossary

| Concept | Code | Meaning |
|---|---|---|
| Intensity column | `DG.Column` with `semType = SEMTYPE.INTENSITY` | One sample's per-protein abundance. Raw or log2-transformed; analysis steps operate on the `log2(...)` variants. |
| Group assignment | `GroupAssignment` interface (`analysis/experiment-setup.ts`); JSON in `proteomics.groups` tag | Maps two named groups (e.g. Control / Treatment) to the intensity columns belonging to each. Required input for normalization, imputation, DE, PCA, enrichment. |
| DE result | `log2FC`, `p-value`, `adj.p-value`, `significant` columns added by `runDifferentialExpression` / `writeDEResults` | Per-protein output of differential expression. Volcano/heatmap require these — they check `proteomics.de_complete`. |
| Fallback chain | `vsnNormalize` in `analysis/normalization.ts` | VSN falls back to quantile normalization when vsn cannot fit (e.g. fewer than 42 proteins). |
| Cross-DF link (enrichment) | `enrichDf.onCurrentRowChanged` subscription in `viewers/enrichment-viewers.ts` | Selecting a GO/KEGG term row in the enrichment DataFrame highlights the linked proteins in the protein DataFrame's volcano/heatmap. |

### DataFrame tags

All workflow state lives in tags prefixed `proteomics.`. Checking and setting these tags is
how the pipeline coordinates between steps — there is no other state store.

| Tag | Value | Set by |
|---|---|---|
| `proteomics.source` | `'maxquant'` / `'spectronaut'` / `'spectronaut-candidates'` / `'fragpipe'` / `'generic'`; from the directLFQ importer also `'diann'` / `'directlfq'` (a format with no vendor parser, or a Spectronaut report without R.Condition / R.Replicate) | parsers |
| `proteomics.quantification`, `proteomics.directlfq_input` | `'directlfq'`, directLFQ's input type (e.g. `spectronaut_precursor`) | `directLfqFrame` (`parsers/directlfq-parser.ts`): the protein intensities are directLFQ's, not the engine's |
| `proteomics.groups` | JSON `GroupAssignment` | `setGroups()` after Annotate Experiment |
| `proteomics.organism` | g:Profiler code (e.g. `rnorvegicus`) | `setOrganism()` — auto-detected at import from the data's organism column (`detectOrganismCode`), confirmable in Annotate Experiment, and persisted on Enrichment OK; read by enrichment + subcellular-location gene fallback |
| `proteomics.normalized` | `'true'` | any normalization method |
| `proteomics.preNormalized` | `'true'` | Spectronaut parser (input was already normalized) |
| `proteomics.batch_corrected` | `'true'` | `correctBatchEffects` (`analysis/batch-correction.ts`): ComBat rewrote the `log2(...)` columns in place, groups kept as a covariate |
| `proteomics.imputed` | `'true'` | any imputation method |
| `proteomics.de_complete` | `'true'` | DE pipeline completion, or Spectronaut Candidates parser (already-computed DE) |
| `proteomics.de_method` | `'limma'` / `'deqms'` / `'spectronaut-ttest'` (Spectronaut's test, computed here) / `'spectronaut'` (imported Candidates) / `'precomputed'` (demo); `'t-test'` only on frames saved before 1.4 | DE on completion (which method actually ran) |
| `proteomics.fdr_method` | `'BH'` / `'Storey'` | DE dialog on completion (`analysis/fdr.ts` — Storey rewrites `adj.p-value` + `significant` from the raw p-values) |
| `proteomics.enrichment` | `'true'` | enrichment DataFrame marker |
| `proteomics.volcano_fc_threshold` / `proteomics.volcano_p_threshold` | number | `createVolcanoPlot` / `recomputeVolcano` — the cutoffs the volcano was last drawn with, so `refreshVolcanoContrast` redraws with the user's choices, not the defaults |
| `proteomics.direction_mixed_labels` | `'{up}\t{down}'` or empty | `refreshVolcanoContrast` — direction labels while several Candidates comparisons are visible (see "Multi-contrast Candidates frames") |
| `proteomics.volcano_metric` (`SIGNIFICANCE_METRIC_TAG`) | `'adj.p-value'` / `'p-value'` | `setSignificanceMetric` (`analysis/fdr.ts`), from Analyze → Significance Metric or Volcano Options — the FRAME's significance metric despite the name (kept for saved projects): `findProteomicsColumns().pValue` returns the raw p-value when it is `'p-value'`, so volcano, enrichment, export and heatmap all follow it |
| `proteomics.volcano_top_n` / `proteomics.volcano_x_max` / `proteomics.volcano_y_max` | ints | `viewers/volcano.ts` — persisted volcano options (top-N label count, axis bounds) |
| `proteomics.enrichment_smart_filtered` (+ `_kept`, `_total`, `_dropped_parents`, `_cap`) | `'true'`, counts | `runEnrichmentPipeline` on the enrichment frame when the smart pathway filter dropped rows; read by the enrichment view banner |
| `proteomics.enrichment_wired` | `'true'` | `publishing/post-open-recovery.ts` — enrichment↔volcano wiring already attached on this reopened frame |
| `proteomics.spc_run_meta`, `proteomics.spc_run_meta_seed` | JSON | `analysis/spc.ts` / Spectronaut parser — per-run instrument metadata for SPC |
| `proteomics.spc_metrics`, `proteomics.spc_status`, `proteomics.spc_rules_tripped` | JSON / string | `computeSpcMetrics` / `setSpcStatus` — SPC evaluation result on the frame |
| `proteomics.published*`, `proteomics.supersedes`, `proteomics.superseded_by` | strings | `publishing/publish-state.ts` (`PUBLISHED_TAGS`) — provenance of a shared analysis snapshot; the constants there are the source of truth |

## Row-scale performance (read before writing any per-row loop)

Real reports run to ~500K protein groups. Every `col.get(i)`, `col.isNone(i)`,
`bitSet.get(i)` and `bitSet.set(i, …)` is one JS↔Dart round trip, so a loop shaped
`for (let i = 0; i < df.rowCount; i++)` over those accessors costs hundreds of
thousands of native calls — per sample column, per debounced filter change. That is
the difference between an interactive volcano and a frozen tab. Sources: Davit
Rizhinashvili, 2026-09-02; mechanics verified in `js-api/src/dataframe/bit-set.ts`.

**Never scan rows for something the frame already knows:**

| Instead of | Use | Cost |
|---|---|---|
| `for (i…) if (df.filter.get(i)) matched.push(i)` | `df.filter.getSelectedIndexes()` | one native call, cached `Int32Array` |
| `for (i…) if (df.filter.get(i)) n++` | `df.filter.trueCount` | cached, O(1) |
| `for (i…) if (col.isNone(i)) n++` | `col.stats.missingValueCount` | cached |
| `for (i…) distinct.add(col.get(i))` (string col) | `col.categories` | the dictionary already exists |
| `for (i…) target.set(i, src.get(i))` | `target.copyFrom(src)` / `and` / `or` / `andNot` | bitwise, O(rows/32) |
| `for (const i of idx) bitSet.set(i, true)` | `DG.BitSet.create(n, (i) => …)` or `bitSet.init(f)` | fills a JS buffer, ships in ONE native call |
| `col.get(i)` / `col.isNone(i)` in a hot loop | `col.getRawData()` + the type's null sentinel | plain typed-array read |
| per-row `col.set(i, v)` | `col.init(f)` | see `feedback_dg_column_bulk_init` |

**Reading raw buffers.** `getRawData()` returns `Float32Array`/`Float64Array` for floats
(null = `DG.FLOAT_NULL`), `Int32Array` for ints (null = `DG.INT_NULL`), and for STRING
columns an `Int32Array` of indices into `col.categories` (the null slot is the empty-string
category). Guard on `col.type` before assuming a layout. For string work the winning shape
is: run the expensive test **once per distinct category**, then do one cheap pass over the
raw index buffer — see `excludeRowsByValue` in `src/parsers/shared-utils.ts`, which every
vendor parser's contaminant/decoy filter goes through.

**`findNext` vs `getSelectedIndexes`.** `BitSet.findNext(i, true)` is the right iterator when
you want to stop early or the set is sparse, but it is one native call per set bit. When you
need all set indices, `getSelectedIndexes()` is one call for the whole list — prefer it.

**Resolve columns outside the loop.** `df.col(name)` is itself a native lookup; hoist it (and
its raw buffer) above any `rowCount` loop. An `intensityCols` loop nested inside a row loop
with `df.col(colName)` in the middle is rows × samples native lookups.

**Never revert `df.filter` behind the user's back.** Until 2026-09-08
`dockComparisonFilterIfMultiContrast` snapshotted `df.filter` on every debounced
`onFilterChanged` and immediately restored it, rewriting the hidden rows into `df.selection`
— a "highlight, don't hide" treatment meant for the Display Name / Source ID search boxes.
But `df.filter` is the *combined* filter, so it swallowed the Comparison checkboxes too: on
the Cytokinetics 45-contrast file, ticking one comparison left all 440,910 rows plotted and
9,798 merely *selected*, and the volcano never moved. Filters now just filter. The scatter's
`showFilteredOutPoints` keeps the rest of the cloud in gray, which delivers the
highlight-not-hide intent through the platform rather than by fighting it. If per-column
search-highlight is ever wanted back, give it its own input that writes `df.selection` — do
not route it through `df.filter`.

## Multi-contrast Candidates frames (read before touching the volcano)

A Spectronaut Candidates export can stack many comparisons in ONE frame — one row per
protein per contrast. The parser can only name a single contrast at import
(`firstNonEmpty` reads the FIRST row's Condition Numerator / Denominator), so
`proteomics.groups` starts out holding one arbitrary comparison out of however many the file
carries. That one pair feeds three visible things:

- the volcano title (`synthesizeVolcanoTitle`),
- the `direction` column's category strings (`Enriched in {g1}` / `Enriched in {g2}`),
- and therefore the Visible Proteins counter's per-category rows, which read
  `colorCol.categories`.

`refreshVolcanoContrast(df, sp, comparisonCol)` in `viewers/volcano.ts` keeps those honest,
driven from `dockComparisonFilterIfMultiContrast`'s filter subscription:

- **Exactly one comparison filtered in** → `proteomics.groups`, the direction labels + color
  map, and the title all move to it. It returns `true`, and the caller must then call
  `refreshVolcanoCounter()` — the counter's own subscription is debounced at 50ms while this
  runs at 100ms, so it would otherwise have already repainted with the old labels.
- **Several still visible** → the title becomes `Volcano Plot: {N} comparisons` (N = the
  comparisons still visible, not the file's total), and the direction labels become
  `mixedDirectionLabels`: with a shared denominator, `Enriched in {num1}, {num2}` (or
  `Enriched in numerator ({N} comparisons)` past three) / `Enriched in {denominator}`;
  otherwise `Enriched in numerator` / `Enriched in denominator`. They live in the
  `proteomics.direction_mixed_labels` tag, which every `ensureDirectionColumn` call honors
  (so Volcano Options or a QC view keeps them) and the single-comparison path clears.
  `proteomics.groups` is left on the last single contrast — no pair describes the mix.

Two constraints on anything added here: the refresh is a full-frame rewrite of the
`direction` column, so it MUST early-out when the contrast is unchanged (it compares the
groups AND the rendered title for one comparison, the mixed-labels tag for several), and it
must redraw with the persisted `VOLCANO_FC_TAG` /
`VOLCANO_P_TAG` thresholds rather than the package defaults, or a user's Volcano Options
cutoffs silently reset on their next filter click.

## u2 (the new UI library)

The analysis and options dialogs are built on `@datagrok-libraries/u2`: a `Form` of u2 inputs
(`ChoiceInput`, `NumberInput`, `BoolInput`, `DateTimeInput`, and `columnInput` / `columnsInput`
from `@datagrok-libraries/u2/dg`), values read with `input.peek()` (`input.value` inside a `computed`,
assigned to set it, `input.signal` to wire it), opened through `showU2Dialog` in
`src/utils/u2-dialog.ts`. Build new dialogs the same way. The dialog takes over the form and every
u2 input inside it and disposes them when it closes, so create the inputs where the dialog is
built and put each one in the form (inputs laid out in a custom grid join it with
`form.add(input, host)`; see the SPC baseline dialog). Read the values in `onOK` before any
`await`: once the dialog closes they are disposed. Validation goes in the `problem` option, a
`computed` that answers why OK cannot run (or `null`): it disables OK (`okDisabled`) and shows the
reason above the buttons (`statusLine`). An input's `disabled` likewise takes the reason the user
reads, never a boolean. u2 needs the platform's u2 engine 1.2 (`DG.U2.version`) or it refuses to
build its controls. An `onOK` that returns a promise keeps the dialog open
and busy until it settles; a rejection keeps it open with the message. Long runs (DE, Enrichment)
instead close at once and report in the taskbar: `onOK` reads the inputs and fires the work with
`void`. u2 installs its own stylesheet, so never import `@datagrok-libraries/u2/css/*`.
u2 needs `externals: {'datagrok-api/u2core': 'DG.U2'}` in `rspack.config.js` (present). The library changes often; check its CHANGELOG (`libraries/u2/CHANGELOG.md`) when a build breaks after a merge.

## Behavioral tests (`bdd/`)

Gherkin features under `bdd/features/`, compiled by `@datagrok-libraries/bdd` into Playwright
specs in `bdd/generated/` (committed, never hand-edited). They drive the real UI on a stand:
import through the main menu, filter cards, legend items, and the volcano's readings —
including the Visible Proteins counter, which publishes `visible proteins` and
`visible proteins: {category}` through `addStatusProvider`. Fixtures are generated by
`bdd/fixtures/make-candidates.py` with exact per-comparison counts, so claims are exact.

```bash
npx grok-bdd compile                                  # after editing a feature
DATAGROK_URL=http://localhost:8080 npx grok-bdd run --reporter=list
```

Never put R, UniProt, g:Profiler or Ensembl in a feature (the library's hard rule: those are
`src/tests/` package tests). Gene symbols in fixtures must not be `ENS…`/`MGP_` ids, or the
import calls Ensembl. A step that acts does not wait: end the Background with a claim (e.g.
the volcano's `rows shown`) before a scenario acts on the table. Change the Comparison filter
through its card (`user adds a categorical filter on … keeping …`); writing the filter bitset
directly is overwritten by the docked filter panel.

## Conventions specific to this package

- **Look up columns via `findColumn` / `findProteomicsColumns`**, never by raw name. Imports
  from new vendors may not be semantically typed yet, so the helper falls back to name
  hints. Hard-coded `df.col('Gene names')` will silently miss valid columns.
- **Use `SEMTYPE.*` from `src/utils/proteomics-types.ts`** for every `Proteomics-*` string.
  These are the single source of truth and are mirrored in `detectors.js`.
- **Set the matching `proteomics.*` tag** when finishing an analysis step. Downstream
  viewers gate on it. If you add a new step, pick a tag name now and document it here.
- **Idempotency on re-run.** DE is guarded by checking `proteomics.de_complete` in the
  menu handler. Normalization/imputation are not currently guarded — if you add a step that
  adds columns, follow the `ensureFreshFloat` pattern in `viewers/qc-computations.ts`
  (remove the column if it exists, then add it) so re-running doesn't produce duplicates.
- **PCA opens in a separate table view.** Its sample-level DataFrame has a different row
  count from the protein DataFrame, so `createPcaPlot` returns `{viewer, pcaDf}` and the
  caller does `grok.shell.addTableView(pcaDf)` before docking the viewer. Do not add a PCA
  viewer to the protein table view.
- **Heatmap clones the DataFrame for filter isolation.** `createExpressionHeatmap` uses
  `df.clone(filter)` so its top-N sort/filter doesn't leak into the volcano sharing the
  same source DataFrame.
- **Adding a new semantic type:** update `SEMTYPE` in `src/utils/proteomics-types.ts` **and**
  add a detector in `detectors.js`. The README's "Semantic Type Detection" table is part of
  the public contract.
- **Adding a new parser, analysis step, or viewer:** new file under the matching directory,
  register the handler in `src/package.ts` (and the menu item in `src/menu.ts`), add the
  precondition tag check, add a test under `src/tests/`.
- **Column names:** the DE result columns are `DE_COLUMNS` in `src/utils/proteomics-types.ts`;
  the adjusted p-value is resolved by `findAdjustedPValueColumn`; the column the analysis gates
  on is `findProteomicsColumns().pValue` (adjusted unless the frame's significance metric is
  `p-value` — both p-value columns share one semType, so a semType lookup cannot tell them
  apart). Label thresholds with `significanceLabel(df)`, never a hard-coded "Adj. p-value".
- **Send unique values to external services.** A multi-comparison frame repeats each protein
  once per comparison; g:Profiler, UniProt and Ensembl calls go through Sets of genes /
  accessions, and enrichment sends up and down as one g:GOSt multi-query so the background is
  sent once. Read numeric buffers through `floatRaw` in `src/utils/raw-buffers.ts` so an
  INT-typed column's null never reads as −2147483648.
