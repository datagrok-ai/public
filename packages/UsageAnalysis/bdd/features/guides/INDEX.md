# Questions answered as guides

One line per question: the question as asked, the feature that answers it, when, and the help
page it illustrates (its `@help:` tag) if any. `grok-bdd guide <feature>` films it; the `/bdd-answer`
skill is the recipe.

| Question | Feature | Date | Help page |
|---|---|---|---|
| How do I open a CSV file from my computer? | import-local-csv.feature | 2026-09-21 | access/files |
| Where are the sample datasets, and how do I open one? | open-demo-dataset.feature | 2026-09-21 | access/files |
| I have two tables; how do I make selecting rows in the first filter the second to the same IDs? | link-tables-selection-to-filter.feature | 2026-09-21 | transform |
| How do I export a filtered list, without it exporting the unfiltered version? | export-filtered-rows.feature | 2026-09-21 | transform |
| How do I label scatter plot markers with the structure, the ID and a potency value? | scatter-plot-marker-labels.feature | 2026-09-21 | visualize/viewers |
| How do I build a dashboard on molecular data, with several viewers set up the way I want, and save it? | molecular-dashboard.feature | 2026-09-21 | visualize/viewers |
| How do I reorder columns by drag-and-drop, and how do I hide some columns? | grid-reorder-and-hide-columns.feature | 2026-09-21 | visualize/viewers |
| How do I create custom annotation regions on a scatter plot? | scatter-plot-annotation-regions.feature | 2026-09-21 | visualize/viewers |
| How do I get conditional color coding on a scatter plot, and then change the color of one of the conditions? | scatter-plot-conditional-colors.feature | 2026-09-21 | visualize/viewers |
| My box plot shows HEIGHT by RACE; how do I tell whether the races really differ, and which of them differ from Caucasian, with p-values corrected for the multiple comparisons? | box-plot-control-comparisons.feature | 2026-09-24 | visualize/viewers |
| A colleague sent me a list of compound IDs; how do I filter my table down to exactly those compounds? | filter-by-pasted-id-list.feature | 2026-09-24 | visualize/viewers |
| Demo for #dev-core: what's new in the core function view (results and viewers, re-run, table view, Save as project, links, export, fitting, Run history, Save to space) on Compute2's ObjectCooling2 | function-view-showcase.feature (@demo, 10 clips, reel `guides/function-view-what-s-new/function-view-whats-new.mp4`) | 2026-11-27 | |
| A colleague sent me a link to a script I may not open; how do I ask for access, and how does the owner grant it? | ../sharing/sharing-access-requests.feature (a test feature, filmed as it is) | 2026-11-30 | |
| How do I color a scatter plot by a gradient or by bins with my own colors, size its markers by a column, and choose the marker of each category? | scatter-plot-color-size-markers.feature (4 clips, joined into `guides/scatter-plot-color-by-a-gradient-or-by-bins-size-by-a-column/scatter-plot-color-size-markers.mp4`) | 2026-12-17 | visualize/viewers |
