# Proteomics changelog

## v.next

* core#2407: Volcano, enrichment, Compare All Conditions: Read only the categories they need instead of creating every distinct string
* core#2407: Detectors: The protein ID detector reads the 20 rows it checks, not the whole column
* [public#5022](https://github.com/datagrok-ai/public/issues/5022): Volcano: Fixed proteins labeled with the wrong group ("Enriched in A" for proteins higher in B) in the demo and when the comparison put group 2 on top; the MA plot now subtracts in the same direction
* [public#5024](https://github.com/datagrok-ai/public/issues/5024): Volcano, QC: Labeled the threshold lines in plain text ("log2FC = 1", "Q-value = 0.05", "M = 0") instead of their formulas
* [public#5023](https://github.com/datagrok-ai/public/issues/5023): UniProt panel: Fixed group labels overlapping under the Per-Group Quantities bars

## 1.4.1 (2026-12-11)

* Dialogs: Built every dialog's inputs under the dialog, so closing frees them and the current u2 no longer reports them
* core#1765: Detectors: Declared the column types the semantic type detectors check, so the platform no longer calls them for other columns
* core#637: PCA plot: Fixed confidence ellipses not being drawn: their colors were HTML strings with a near-zero opacity; they now take ARGB colors with a 15% fill
* core#1146: Publish: Removed the 100 ms waits between adding views and viewers, saving and reopening

## 1.4.0 (2026-10-30)

- **Needs a 1.28 build from 2026-10-29 or later**, prereleases included: one whose `DG.U2.version`
  is 1.2.0 or higher. The dialogs moved to u2 v1; on an older build they say "update the platform"
  instead of opening.
- **Dialogs on the current u2.** Differential Expression and Enrichment close on OK and run
  in the taskbar; the other dialogs stay open with a busy OK until they finish, and keep the
  error if one fails. DEqMS keeps OK disabled until a peptide count column is chosen. The
  package's own dialog clean-up is gone now that u2 disposes a closed dialog itself.
- **Spectronaut t-test as a DE method.** Differential Expression offers Spectronaut's own
  Candidates statistics: a Welch t-test on the linear intensities, the log2 ratio of the group
  means, and Storey q-values. It reproduces a Spectronaut Candidates export from the matching
  Report to float precision (45 comparisons, 382,840 proteins), so results can be reconciled
  with a Spectronaut user's numbers. limma stays the default.
- **Compare All Conditions.** From a Spectronaut Report, Analyze | Compare All Conditions runs
  that test on every pair of conditions, or every condition against a reference, and opens the
  stacked result like an imported Candidates file, with the multi-comparison volcano and its
  Comparison filter.
- **limma runs in the browser and is the default DE method.** Crux's clean-room MIT
  implementation of limma's `lmFit` + `eBayes` (WebAssembly, validated against R limma 3.68 to
  ~3e-9) replaces both the R limma script and the Welch t-test fallback, so limma results no
  longer depend on the R environment.
- **DEqMS runs in the browser too.** Crux's clean-room DEqMS replaces the R script (validated
  against DEqMS 1.30 to ~5e-13). It also fixes an R DEqMS defect: when any protein had zero
  residual df, R paired the variance trend with the wrong proteins. If DEqMS cannot run, the
  dialog now says why instead of silently switching to limma.
- **VSN runs in the browser.** Crux's clean-room vsn (validated against R vsn to ~5e-9 glog2)
  replaces the package's last R script, so the package needs no R environment.
- **Multi-comparison volcano names what it shows.** With several comparisons filtered in, the
  title counts the visible ones (it counted every comparison in the file) and the legend names
  the visible numerators against the shared denominator, instead of whichever single
  comparison was last active.
- **Enrichment follows the Comparison filter.** The query is the filtered comparison's genes and
  the background every detected gene; previously the up/down lists pooled all comparisons, so a
  gene up in one and down in another landed in both. The dialog states what it queries and warns
  when several comparisons are pooled.
- **Storey q-values as an FDR method.** Differential Expression offers Storey q-values beside
  Benjamini–Hochberg for limma and DEqMS: BH scaled by the estimated share
  of true nulls (less conservative when many proteins change).
- **kNN imputation no longer freezes the tab on large studies.** On 70 samples × 9,800 proteins it
  took 52 s of uninterrupted work; it now finishes in about 21 s and yields to the browser as it
  goes, so the progress bar moves and the page stays responsive. Results are unchanged (checked
  against the previous algorithm, ties included).
- **Choose q-value or raw p-value for the whole analysis.** Analyze | Significance Metric (and
  the same choice in Volcano Options) picks the column the analysis gates on: the volcano, the
  `significant` column, enrichment, the exported enrichment inputs and the heatmap's top-N all
  follow it. Useful on Candidates reports, which carry both Spectronaut's Qvalue and Pvalue.
- **Differential expression solves faster.** On 500K proteins limma takes about 0.5 s instead of
  0.8 s and DEqMS about 0.8 s instead of 1.0 s, with bit-identical results: work that depends
  only on a protein's residual df or peptide count is done once per distinct value.
- **The volcano redraws faster.** Applying Volcano Options or re-running DE on 500K proteins
  redraws in about 0.4 s instead of 0.9 s: the volcano no longer rebinds its axes to the same
  columns, and the DE and −log10 values are written as whole buffers.
- **Enrichment sends the background once.** The up and down gene lists go to g:Profiler as one
  multi-query request instead of two, so the background list crosses the wire once; results are
  identical (g:Profiler corrects each list independently). Every external call (g:Profiler,
  UniProt, Ensembl) sends each gene or accession once, however many comparisons repeat it.
- **Dialogs rebuilt on u2**, the new UI library: Annotate Experiment, Set Log2 Scale, Normalize,
  Impute, Differential Expression, Significance Metric, Enrichment Analysis, Export Enrichment
  Inputs, Volcano Options, Heatmap Options, Import Generic Matrix, Share Analysis for Review and the
  SPC Dashboard and baseline dialogs — every dialog in the package. Same inputs. The package
  depends on `@datagrok-libraries/u2`.
- **Behavioral tests** (`bdd/`): Gherkin scenarios run against a live stand cover the
  multi-comparison volcano, the Visible Proteins counter, the Enrichment dialog's scope and the
  significance metric.
- **Enrichment now gates on the adjusted p-value.** Column lookup returned the raw p-value
  whenever both were present, so the up/down gene lists sent to g:Profiler (and the exported
  enrichment inputs) were larger than the volcano's significant set.
- **Heatmap rows are hierarchically clustered.** The previous clustering call could never
  succeed and silently fell back to p-value order; rows are now ordered client-side by
  complete-linkage clustering on the z-score profiles.
- **Differential expression can be re-run** after Set Log2 Scale (or deliberately) — the
  result columns are replaced instead of colliding on a duplicate name.
- **Numerical fixes:** a protein constant in both groups no longer contributes a NaN p-value
  to the BH correction; VSN treats non-detects as missing instead of zeros; the PCA solver runs
  to convergence on larger sample counts; Set Log2 Scale no longer double-logs normalized data.
- **Interactive performance on large reports:** UniProt panel lookups, enrichment-term
  selection, the imputation and normalization dialogs, PCA, QC, and the
  abundance viewers read raw buffers instead of per-row accessors; volcano subscriptions are
  released when the viewer closes.
- **Faster imports and SPC on large reports:** the Spectronaut Report pivot, gene-label
  resolution, the Candidates orientation pass, enrichment gene mapping and Compute SPC Status
  read columns once instead of per row. The enrichment↔volcano link is released when either
  table closes, including on a reopened shared project. A Report quantity that isn't a number
  is now treated as missing instead of being stored as NaN.
- **Share failures read plainly:** a shared copy that fails its reopen check says it was
  removed and nothing was shared; the technical detail goes to the console.
- **Raw reports are no longer mistaken for log2.** The scale check sampled the same few rows of
  every column; on a 46-sample report those were 5 low-abundance proteins, so the log2
  transform was skipped and fold changes ran to ±100,000. It now reads every value.
- **The volcano no longer hides significant proteins after DE.** A stale column maximum sized
  its Y axis to ~0, and "filter by zoom" then filtered out everything above −log10 q ≈ 1.
- **MA plot direction matches the volcano.** M is now group1 − group2, the default DE contrast;
  it was the reverse, so the direction colors sat on the wrong side of M = 0.
- **QC dashboard no longer freezes the tab on many-sample reports.** The platform Correlation
  Plot computed every numeric column of the frame on creation (8 s frozen on 46 samples). Platform
  1.28 computes only the requested samples (~150 ms), and the plot uses its Auto Color Range, so
  the scale runs from the lowest r and replicate and condition structure is visible. Requires a
  1.28 build that has the Correlation Plot fix; an early 1.28 prerelease may not.
- **Annotate Experiment picks groups by condition.** On a Spectronaut Report, each group has a
  Condition picker that fills in the group's name and runs from R.Condition, so a 46-run, 10-condition
  report no longer means finding 8 columns among 46 by hand. The runs stay editable.
- **Spectronaut Report imports keep gene names.** `PG.Genes` is carried through both import
  paths (and the duckdb aggregation script), so volcano labels, Display Name and the heatmap
  show gene symbols instead of bare UniProt accessions.
- **Dialogs say what blocks OK.** OK stays disabled, with the reason above the buttons, until a
  dialog can finish, instead of a warning after the click. Enrichment's "pick a source" check
  never held before (its OK handler is async).
- SPC dashboard: rebuilding a baseline replaces the chart panels instead of stacking them;
  drill-down opens each run's project at most once and no longer fires while arrow-keying.
- Menu: items that open no dialog no longer end in "…".
- Tooling: ESLint config added; spike tests removed from the default suite.

## 1.3.0 (2026-07-13)

- **Rank–Abundance (dynamic-range) viewer** — visualize the abundance dynamic range across the
  experiment.
- **Abundance Correlation viewer** — the separate sample-correlation views are consolidated into
  one viewer.
- **Share analyses by project** — publish a read-only analysis snapshot to a reviewer team under a
  controlled, admin-maintained project vocabulary. The Share dialog pre-selects a default reviewer
  team, and administrators add/edit/remove project names from package settings.
- **Enrichment ↔ volcano linked selection** — selecting one or more enrichment terms highlights the
  union of their member proteins on the volcano.
- **Numerical robustness** — imputation and quantile normalization now guard against NaN/Infinity on
  edge-case inputs (single-value columns, degenerate random draws).
- **Package icon** plus expanded documentation (publishing design rationale, the administrator role,
  and projects/teams/package settings).

## 1.2.0 (2026-07-07)

- **Shared enrichment charts now survive reopen** — a published/shared analysis's enrichment
  dot and bar charts no longer lose their value column (the "Column negLog10FDR does not
  exist" error) when the project is reopened, and the Up/Down term tables no longer leak
  into the project as extra tables. The charts are now self-contained on the enrichment
  frame and split by direction via a per-viewer filter.
- **Volcano opens automatically on Candidates import** — importing a Spectronaut Candidates
  file now lands you on the volcano immediately, matching the Report → Differential
  Expression path (Candidates arrive with the result already computed, so the pipeline's DE
  step is skipped).
- **Personas & capabilities documentation** — a reference describing what the proteomics
  analyst vs. the biology scientist can do and how that boundary is enforced.

## 0.2.0 (2026-07-03)

- **Organism-aware subcellular-location coloring** — the volcano's "color by subcellular
  location" now fetches UniProt annotations for the experiment's organism (persisted as a
  `proteomics.organism` tag from the Enrichment dialog), so non-human data is no longer
  mis-colored by human entries. The taxonomy filter applies only to the reviewed-by-gene
  fallback; accession lookups stay unfiltered, and all 9 supported organisms are covered.
- **Internal consistency** — significance thresholds, the direction palette, and column-name
  constants are now single-sourced instead of duplicated across files; the differential-
  expression FDR cutoff is wired through to the BH correction.
- **README** — illustrated with the main analysis view, an authored pipeline diagram, and an
  enrichment→volcano cross-link walkthrough.

## 0.1.0 (2026-06-29)

Initial release — mass spectrometry-based proteomics analysis, carrying a study from
search-engine output to biological interpretation inside Datagrok.

- **Import** — MaxQuant (`proteinGroups.txt`), Spectronaut Report (PG-level, including
  streaming aggregation of long-form precursor exports), Spectronaut Candidates
  (pre-computed differential expression), FragPipe (`combined_protein.tsv`), and a generic
  CSV/TSV column-mapping importer. Contaminant/decoy filtering, log2 transformation, and
  semantic-type tagging are applied on import.
- **Pipeline** — experiment annotation (group assignment), normalization
  (median / quantile / VSN), missing-value imputation (kNN / MinProb / mean / median /
  zero), and differential expression cascading DEqMS → limma → client-side Welch's t-test.
- **Visualization** — volcano, clustered expression heatmap, sample-level PCA, group-mean
  correlation, QC dashboard (MA / CV / missingness / intensity trend), and an SPC dashboard
  with Nelson-rule instrument monitoring.
- **Biological interpretation** — g:Profiler over-representation analysis (GO, KEGG,
  Reactome, WikiPathways across 9 organisms) with dot/bar charts cross-linked to the
  volcano, plus a UniProt context panel for per-protein metadata.
- **Sharing** — publish read-only, access-verified, versioned review snapshots
  (table + volcano + enrichment) to a reviewer group.
- R scripts (limma, DEqMS, VSN) run server-side with client-side fallbacks throughout, so
  the package is fully functional without a configured R environment.
