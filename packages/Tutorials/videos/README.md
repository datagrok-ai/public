# Datagrok how-to videos

146 short how-to videos in 17 playlists, 204:01 in all: one idea each, filmed from a Gherkin
scenario of the Tutorials bdd project (`bdd/features/howto/<section>/`, tag `@guide @tutorial`) with `grok-bdd guide`,
so every video is also a test of what it shows.

The videos are not in the repository: they are kept outside it, one folder per section, as
`<section>/<NN - Title>.mp4`. Each section's `descriptions.md` holds its playlist name and, per video, the YouTube title
and description; `REVIEW.md` the reviewer's notes. To film a clip again: `npx grok-bdd guide
features/howto/<section>/<file>` in `packages/Tutorials/bdd` (one feature per run, so nothing one clip leaves on the page
shows in the next).

Section 17 is for newcomers: how a project, its tables and their views fit together.

## 01 · Datagrok basics (8 videos, 14:54)

Descriptions: [01-getting-started/descriptions.md](01-getting-started/descriptions.md) · Review: [01-getting-started/REVIEW.md](01-getting-started/REVIEW.md) · Features: `bdd/features/howto/01-getting-started/`

| # | YouTube title | Length | Feature |
|---|---|---|---|
| 01 | Find your way around Datagrok | 3:46 | `01-find-your-way-around.feature` |
| 02 | Open your data in Datagrok: Browse, your computer, drop, paste | 1:36 | `02-open-your-data.feature` |
| 03 | Work with the Datagrok grid: sort, resize, move, hide, find columns | 2:05 | `03-work-with-the-grid.feature` |
| 04 | Format and color-code columns in Datagrok | 1:07 | `04-format-and-color-code-columns.feature` |
| 05 | The context panel in Datagrok: details of what you click | 1:18 | `05-the-context-panel.feature` |
| 06 | Arrange your Datagrok workspace: side-by-side tables and panels | 1:29 | `06-arrange-your-workspace.feature` |
| 07 | Get help in Datagrok and learn it with interactive tutorials | 1:49 | `07-get-help-and-learn.feature` |
| 08 | Search everything from the Datagrok Home page | 1:45 | `08-search-everything.feature` |
## 02 · Viewers (12 videos, 15:19)

Descriptions: [02-viewers/descriptions.md](02-viewers/descriptions.md) · Review: [02-viewers/REVIEW.md](02-viewers/REVIEW.md) · Features: `bdd/features/howto/02-viewers/`

| # | YouTube title | Length | Feature |
|---|---|---|---|
| 01 | Add viewers to a table in Datagrok | 1:38 | `01-add-viewers.feature` |
| 02 | Scatter plot in Datagrok: columns, zoom, regression line, settings | 1:59 | `02-scatter-plot.feature` |
| 03 | Histogram in Datagrok: bins, range filter, split by category | 1:29 | `03-histogram.feature` |
| 04 | Bar chart in Datagrok: category, aggregation, stacking, sorting | 1:36 | `04-bar-chart.feature` |
| 05 | Line chart in Datagrok: dates on X, split, several Y columns | 1:30 | `05-line-chart.feature` |
| 06 | Datagrok viewers are linked: hover, current row, selection, filter | 0:59 | `06-viewers-work-together.feature` |
| 07 | Viewer settings in Datagrok: title, legend, search, style | 1:20 | `07-viewer-settings.feature` |
| 08 | Pivot table in Datagrok: group, pivot and aggregate | 1:10 | `08-pivot-table.feature` |
| 09 | Choose the columns a Datagrok tooltip shows | 0:59 | `09-tooltips.feature` |
| 10 | Copy a Datagrok viewer, or copy its look to another viewer | 0:49 | `10-reuse-a-viewer.feature` |
| 11 | Show only some rows in one Datagrok viewer | 0:55 | `11-viewer-rows.feature` |
| 12 | Use a Datagrok viewer's legend: show categories, change colors | 0:55 | `12-legend.feature` |
## 03 · More viewers (15 videos, 20:57)

Descriptions: [03-more-viewers/descriptions.md](03-more-viewers/descriptions.md) · Review: [03-more-viewers/REVIEW.md](03-more-viewers/REVIEW.md) · Features: `bdd/features/howto/03-more-viewers/`

| # | YouTube title | Length | Feature |
|---|---|---|---|
| 01 | Compare groups with a box plot in Datagrok | 1:50 | `01-box-plot.feature` |
| 02 | Pie and donut charts in Datagrok | 1:23 | `02-pie-chart.feature` |
| 03 | Small multiples with a trellis plot in Datagrok | 1:39 | `03-trellis-plot.feature` |
| 04 | Tree map and sunburst: categories inside categories in Datagrok | 2:04 | `04-tree-map.feature` |
| 05 | Find related columns with a correlation plot in Datagrok | 1:31 | `05-correlation-plot.feature` |
| 06 | Parallel coordinates (PC plot) in Datagrok | 1:12 | `06-pc-plot.feature` |
| 07 | Summarize every column with the Statistics viewer in Datagrok | 1:12 | `07-statistics.feature` |
| 08 | Show flows with a Sankey diagram in Datagrok | 1:09 | `08-sankey.feature` |
| 09 | Compare rows across many columns with a radar chart in Datagrok | 1:33 | `09-radar.feature` |
| 10 | Rows as cards: the Tile Viewer and the Form in Datagrok | 1:30 | `10-tile-viewer.feature` |
| 11 | See where points crowd with a density plot in Datagrok | 1:08 | `11-density-plot.feature` |
| 12 | See a whole table at once with a heat map in Datagrok | 1:18 | `12-heat-map.feature` |
| 13 | See every pair of columns with a matrix plot in Datagrok | 1:08 | `13-matrix-plot.feature` |
| 14 | Show links between things with a network diagram in Datagrok | 1:19 | `14-network-diagram.feature` |
| 15 | See dates on a calendar in Datagrok | 1:01 | `15-calendar.feature` |
## 04 · Select and filter (13 videos, 13:14)

Descriptions: [04-select-and-filter/descriptions.md](04-select-and-filter/descriptions.md) · Review: [04-select-and-filter/REVIEW.md](04-select-and-filter/REVIEW.md) · Features: `bdd/features/howto/04-select-and-filter/`

| # | YouTube title | Length | Feature |
|---|---|---|---|
| 01 | How to select rows in Datagrok | 1:01 | `01-select-rows.feature` |
| 02 | Filter rows with the filter panel in Datagrok | 1:01 | `02-the-filter-panel.feature` |
| 03 | Categorical filter tricks in Datagrok | 0:58 | `03-categorical-filter-tricks.feature` |
| 04 | Filter with an expression in Datagrok | 1:16 | `04-expression-filter.feature` |
| 05 | Hierarchical filter in Datagrok | 1:00 | `05-hierarchical-filter.feature` |
| 06 | Search text in a table in Datagrok | 0:52 | `06-text-search.feature` |
| 07 | Filter molecules by a substructure in Datagrok | 0:47 | `07-substructure-filter.feature` |
| 08 | Turn a selection into a filter in Datagrok | 0:59 | `08-selection-to-filter.feature` |
| 09 | Filter from a viewer in Datagrok | 1:01 | `09-filter-from-a-viewer.feature` |
| 10 | Find and remove duplicate rows in Datagrok | 0:56 | `10-remove-duplicate-rows.feature` |
| 11 | Filter to a list of IDs and copy the rows to a new table in Datagrok | 1:12 | `11-filter-to-a-list-of-ids-and-copy-the-rows.feature` |
| 12 | Save filters and apply them later in Datagrok | 0:59 | `12-save-and-reuse-filters.feature` |
| 13 | Select and filter from a column in Datagrok | 1:10 | `13-select-and-filter-from-a-column.feature` |
## 05 · Work with data (16 videos, 21:31)

Descriptions: [05-data/descriptions.md](05-data/descriptions.md) · Review: [05-data/REVIEW.md](05-data/REVIEW.md) · Features: `bdd/features/howto/05-data/`

| # | YouTube title | Length | Feature |
|---|---|---|---|
| 01 | Add a calculated column in Datagrok | 1:26 | `01-add-a-calculated-column.feature` |
| 02 | Aggregate rows: group by, pivot and summarize in Datagrok | 1:06 | `02-aggregate-rows.feature` |
| 03 | Combine tables in Datagrok: join on a key or stack the rows | 2:05 | `03-combine-tables.feature` |
| 04 | Link two tables so one filters the other in Datagrok | 1:16 | `04-link-tables.feature` |
| 05 | Rename a column, set its format and units, change its type | 1:26 | `05-column-properties.feature` |
| 06 | Edit a table in Datagrok: cells, rows, find and replace, batch edit | 2:35 | `06-edit-a-table.feature` |
| 07 | A tour of the Data menu in Datagrok | 1:12 | `07-the-data-menu.feature` |
| 08 | Export a table, or only its filtered rows, from Datagrok | 0:57 | `08-export-data.feature` |
| 09 | Split a text column by a separator or a pattern in Datagrok | 1:22 | `09-split-a-column.feature` |
| 10 | Unpivot columns into rows in Datagrok | 1:20 | `10-unpivot.feature` |
| 11 | Bin a number column into ranges in Datagrok | 0:50 | `11-categorize-numbers.feature` |
| 12 | Cluster rows with k-means in Datagrok | 0:56 | `12-cluster-data.feature` |
| 13 | Fill in missing values with k-nearest neighbors in Datagrok | 1:14 | `13-impute-missing-values.feature` |
| 14 | Compare two versions of a table: added, removed, changed rows | 1:32 | `14-compare-tables.feature` |
| 15 | Anonymize a table before you share it in Datagrok | 1:07 | `15-anonymize-data.feature` |
| 16 | Check where two columns agree, row by row, in Datagrok | 1:09 | `16-compare-columns.feature` |
## 06 · Dashboards and sharing (7 videos, 11:21)

Descriptions: [06-dashboards-and-sharing/descriptions.md](06-dashboards-and-sharing/descriptions.md) · Review: [06-dashboards-and-sharing/REVIEW.md](06-dashboards-and-sharing/REVIEW.md) · Features: `bdd/features/howto/06-dashboards-and-sharing/`

| # | YouTube title | Length | Feature |
|---|---|---|---|
| 01 | Save a dashboard in Datagrok and find it again | 2:01 | `01-save-and-find-a-dashboard.feature` |
| 02 | Save a dashboard to the original or as a copy in Datagrok | 1:55 | `02-save-to-the-original-or-as-a-copy.feature` |
| 03 | Change a shared dashboard just for yourself in Datagrok | 1:48 | `03-personal-view-customizations.feature` |
| 04 | How to share a dashboard in Datagrok | 1:41 | `04-share-a-dashboard.feature` |
| 05 | Save a layout of viewers and reuse it in Datagrok | 1:17 | `05-save-and-apply-a-layout.feature` |
| 06 | Dashboard data in Datagrok: kept in sync or saved as a snapshot | 1:14 | `06-where-the-data-comes-from.feature` |
| 07 | Share a space with your team in Datagrok | 1:24 | `07-share-a-space.feature` |
## 07 · Molecules (6 videos, 8:33)

Descriptions: [07-molecules/descriptions.md](07-molecules/descriptions.md) · Review: [07-molecules/REVIEW.md](07-molecules/REVIEW.md) · Features: `bdd/features/howto/07-molecules/`

| # | YouTube title | Length | Feature |
|---|---|---|---|
| 01 | View and edit molecules in a table in Datagrok | 1:28 | `01-molecules-in-a-table.feature` |
| 02 | Substructure search and highlighting in Datagrok | 1:46 | `02-substructure-search.feature` |
| 03 | Similarity search, diversity search and chemical space in Datagrok | 1:38 | `03-similarity-and-diversity.feature` |
| 04 | Calculate molecular properties in Datagrok, then filter and sort | 1:21 | `04-calculate-properties.feature` |
| 05 | Find activity cliffs in Datagrok | 1:10 | `05-activity-cliffs.feature` |
| 06 | A tour of the Chem menu in Datagrok | 1:10 | `06-chem-menu-tour.feature` |
## 08 · From data to answers (6 videos, 12:47)

Descriptions: [08-end-to-end/descriptions.md](08-end-to-end/descriptions.md) · Review: [08-end-to-end/REVIEW.md](08-end-to-end/REVIEW.md) · Features: `bdd/features/howto/08-end-to-end/`

| # | YouTube title | Length | Feature |
|---|---|---|---|
| 01 | From a CSV file to a shared dashboard in Datagrok | 2:39 | `01-from-a-file-to-a-shared-dashboard.feature` |
| 02 | A first look at a new dataset in Datagrok | 2:03 | `02-explore-a-new-dataset.feature` |
| 03 | Compare two groups in Datagrok with a filter, a box plot and a layout | 1:53 | `03-compare-groups.feature` |
| 04 | Clean a table, add a column, summarize and chart it in Datagrok | 2:09 | `04-clean-and-reshape.feature` |
| 05 | Join two tables in Datagrok, then answer a question with a chart | 1:59 | `05-combine-two-tables.feature` |
| 06 | From 100 molecules to a shortlist of potent compounds in Datagrok | 2:05 | `06-molecules-to-a-shortlist.feature` |
## 09 · Sequences (10 videos, 14:29)

Descriptions: [09-sequences/descriptions.md](09-sequences/descriptions.md) · Review: [09-sequences/REVIEW.md](09-sequences/REVIEW.md) · Features: `bdd/features/howto/09-sequences/`

| # | YouTube title | Length | Feature |
|---|---|---|---|
| 01 | Open sequences in a table and convert their notation in Datagrok | 1:54 | `01-sequences-in-a-table.feature` |
| 02 | Align sequences and split them into positions in Datagrok | 1:54 | `02-align-sequences.feature` |
| 03 | See sequence composition with a WebLogo in Datagrok | 1:03 | `03-composition-with-a-weblogo.feature` |
| 04 | Search sequences in Datagrok: by motif, by similarity, for diversity | 1:41 | `04-search-sequences.feature` |
| 05 | Sequence space and activity cliffs for peptides in Datagrok | 1:46 | `05-map-the-sequence-space.feature` |
| 06 | Turn peptide sequences into molecules in Datagrok | 1:19 | `06-sequences-to-molecules.feature` |
| 07 | Monomers and monomer libraries in Datagrok | 1:16 | `07-monomer-libraries.feature` |
| 08 | Peptide SAR analysis in Datagrok | 1:09 | `08-peptide-sar.feature` |
| 09 | Number antibody chains in IMGT and extract CDR3 in Datagrok | 1:29 | `09-number-antibody-chains.feature` |
| 10 | Scan antibody sequences for liabilities in Datagrok | 1:00 | `10-scan-liabilities.feature` |
## 10 · Machine learning and statistics (8 videos, 13:11)

Descriptions: [10-ml-and-statistics/descriptions.md](10-ml-and-statistics/descriptions.md) · Review: [10-ml-and-statistics/REVIEW.md](10-ml-and-statistics/REVIEW.md) · Features: `bdd/features/howto/10-ml-and-statistics/`

| # | YouTube title | Length | Feature |
|---|---|---|---|
| 01 | The ML menu in Datagrok: a quick tour | 1:13 | `01-the-ml-menu.feature` |
| 02 | PCA in Datagrok: many columns into two | 1:37 | `02-pca.feature` |
| 03 | UMAP and t-SNE in Datagrok: a map of similar rows | 1:28 | `03-map-rows-with-umap.feature` |
| 04 | Train a predictive model and apply it to new data in Datagrok | 2:50 | `04-train-a-model.feature` |
| 05 | Multivariate analysis (PLS) in Datagrok: what drives a value | 1:43 | `05-multivariate-analysis.feature` |
| 06 | One-way ANOVA in Datagrok: compare a value across groups | 1:14 | `06-anova.feature` |
| 07 | Pareto front in Datagrok: the best trade-offs | 1:23 | `07-pareto-front.feature` |
| 08 | Hierarchical clustering in Datagrok: a tree beside the grid | 1:42 | `08-hierarchical-clustering.feature` |
## 11 · Scientific computing (7 videos, 10:10)

Descriptions: [11-compute/descriptions.md](11-compute/descriptions.md) · Review: [11-compute/REVIEW.md](11-compute/REVIEW.md) · Features: `bdd/features/howto/11-compute/`

| # | YouTube title | Length | Feature |
|---|---|---|---|
| 01 | Run a differential equation model in Datagrok Diff Studio | 1:19 | `01-run-a-model-in-diff-studio.feature` |
| 02 | Write your own ODE model in Datagrok Diff Studio | 1:42 | `02-write-your-own-model.feature` |
| 03 | Fit a model to data in Datagrok Diff Studio | 1:50 | `03-fit-a-model-to-data.feature` |
| 04 | Sensitivity analysis of a model in Datagrok Diff Studio | 1:49 | `04-sensitivity-analysis.feature` |
| 05 | Find and run a model in Datagrok Model Hub | 1:07 | `05-run-a-model-from-model-hub.feature` |
| 06 | Save a Diff Studio model to your files in Datagrok | 1:04 | `06-save-a-model-to-your-files.feature` |
| 07 | Export model equations to LaTeX in Datagrok Diff Studio | 1:20 | `07-export-equations-to-latex.feature` |
## 12 · Databases and queries (7 videos, 8:57)

Descriptions: [12-databases/descriptions.md](12-databases/descriptions.md) · Review: [12-databases/REVIEW.md](12-databases/REVIEW.md) · Features: `bdd/features/howto/12-databases/`

| # | YouTube title | Length | Feature |
|---|---|---|---|
| 01 | Browse a database in Datagrok | 1:22 | `01-browse-a-database.feature` |
| 02 | Run a saved database query with parameters in Datagrok | 1:17 | `02-run-a-saved-query.feature` |
| 03 | Write and save a SQL query in Datagrok | 1:02 | `03-write-a-sql-query.feature` |
| 04 | Build a database query without SQL in Datagrok | 1:14 | `04-build-a-query-without-sql.feature` |
| 05 | Add a parameter to a SQL query in Datagrok | 1:16 | `05-add-a-parameter-to-a-query.feature` |
| 06 | Save charts with a database query in Datagrok | 1:32 | `06-save-viewers-with-a-query.feature` |
| 07 | See all tables of a database schema at once in Datagrok | 1:14 | `07-see-a-whole-schema.feature` |
## 13 · Scripting and automation (6 videos, 8:17)

Descriptions: [13-scripting/descriptions.md](13-scripting/descriptions.md) · Review: [13-scripting/REVIEW.md](13-scripting/REVIEW.md) · Features: `bdd/features/howto/13-scripting/`

| # | YouTube title | Length | Feature |
|---|---|---|---|
| 01 | The Datagrok console: repeat what you did as a command | 1:11 | `01-the-console.feature` |
| 02 | Write a JavaScript script in Datagrok | 1:40 | `02-write-a-javascript-script.feature` |
| 03 | Run a JavaScript script on your table in Datagrok | 1:22 | `03-run-a-script-on-your-table.feature` |
| 04 | Run a saved script from the context panel in Datagrok | 1:04 | `04-run-a-saved-script.feature` |
| 05 | Learn JavaScript scripting from the Datagrok samples | 1:19 | `05-learn-from-the-samples.feature` |
| 06 | Give your Datagrok script a friendly form: sliders, lists, columns | 1:42 | `06-give-a-script-a-friendly-form.feature` |
## 14 · Files (7 videos, 8:13)

Descriptions: [14-files/descriptions.md](14-files/descriptions.md) · Review: [14-files/REVIEW.md](14-files/REVIEW.md) · Features: `bdd/features/howto/14-files/`

| # | YouTube title | Length | Feature |
|---|---|---|---|
| 01 | Preview files in Datagrok: tables, images, PDFs, molecules, 3D | 1:41 | `01-preview-any-file.feature` |
| 02 | Upload a file to your Datagrok files | 0:54 | `02-upload-a-file-to-your-files.feature` |
| 03 | Make folders, move and rename files in Datagrok | 1:13 | `03-organize-your-files.feature` |
| 04 | Share a folder of your files in Datagrok | 1:24 | `04-share-a-folder.feature` |
| 05 | Find a file by name in Datagrok | 1:03 | `05-search-files.feature` |
| 06 | See a file's details and download it in Datagrok | 0:56 | `06-a-file-in-the-context-panel.feature` |
| 07 | Write and save a text file in Datagrok | 1:02 | `07-write-a-text-file.feature` |
## 15 · Annotate and explain charts (7 videos, 8:19)

Descriptions: [15-annotate-charts/descriptions.md](15-annotate-charts/descriptions.md) · Review: [15-annotate-charts/REVIEW.md](15-annotate-charts/REVIEW.md) · Features: `bdd/features/howto/15-annotate-charts/`

| # | YouTube title | Length | Feature |
|---|---|---|---|
| 01 | Reference lines and curves on a Datagrok chart (formula lines) | 1:26 | `01-formula-lines.feature` |
| 02 | Mark and name a group of points on a Datagrok scatter plot | 1:00 | `02-annotation-regions.feature` |
| 03 | Show structures as labels on a Datagrok scatter plot | 1:17 | `03-label-points-with-structures.feature` |
| 04 | Color a Datagrok chart by ranges of values (conditional colors) | 1:29 | `04-color-by-conditions.feature` |
| 05 | Compare each group with a control group on a Datagrok box plot | 0:58 | `05-compare-groups-with-a-control.feature` |
| 06 | Shade and name a range of values on a Datagrok chart | 1:09 | `06-shade-a-range-of-values.feature` |
| 07 | Add a text note next to your Datagrok charts (Markup viewer) | 1:00 | `07-add-a-note.feature` |
## 16 · Dose-response curves (7 videos, 8:41)

Descriptions: [16-curves/descriptions.md](16-curves/descriptions.md) · Review: [16-curves/REVIEW.md](16-curves/REVIEW.md) · Features: `bdd/features/howto/16-curves/`

| # | YouTube title | Length | Feature |
|---|---|---|---|
| 01 | Dose-response curves in a table in Datagrok | 1:16 | `01-curves-in-a-table.feature` |
| 02 | Change how dose-response curves are fitted and drawn in Datagrok | 1:09 | `02-fit-and-display-options.feature` |
| 03 | Get IC50 and R² for every dose-response curve as columns | 1:21 | `03-statistics-as-columns.feature` |
| 04 | Leave an outlier out of a dose-response fit in Datagrok | 1:17 | `04-leave-out-an-outlier.feature` |
| 05 | Compare dose-response curves in one chart in Datagrok | 0:56 | `05-compare-curves.feature` |
| 06 | Open a GraphPad Prism (.pzfx) file in Datagrok | 1:07 | `06-open-a-prism-file.feature` |
| 07 | Dose-response curves per compound in a trellis plot | 1:35 | `07-curves-per-compound.feature` |
## 17 · Tables, views and projects (4 videos, 5:07)

Descriptions: [17-tables-views-and-projects/descriptions.md](17-tables-views-and-projects/descriptions.md) · Review: [17-tables-views-and-projects/REVIEW.md](17-tables-views-and-projects/REVIEW.md) · Features: `bdd/features/howto/17-tables-views-and-projects/`

| # | YouTube title | Length | Feature |
|---|---|---|---|
| 01 | One table, several views in Datagrok: Clone View and Add View | 1:15 | `01-several-views-of-one-table.feature` |
| 02 | Views of one table share selection and filter in Datagrok | 1:01 | `02-views-share-their-rows.feature` |
| 03 | See and close your open tables and views in Datagrok | 1:10 | `03-see-and-close-open-tables-and-views.feature` |
| 04 | Save several tables as one dashboard in Datagrok and reopen it | 1:42 | `04-save-several-tables-as-one-dashboard.feature` |
