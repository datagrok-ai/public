# JmpReader changelog

## v.next

* Preview: Previewing .jmp files in the context panel no longer leaks: the wait for the view to be shown is owned by the view's root through u2 `host()`, released when the pane drops the preview or the view closes; it was a `ViewHost` of a view the pane never adds (3 live u2 scopes per preview). Test: `JMP: dataframe` (20 context panel previews leave no live u2 scopes)
* Added the JMP Reader: opens JMP data tables (.jmp, JMP 10–19) as Datagrok tables, with column types, formats, value labels, row states and column properties
* Added saved analyses as viewers: Distribution, Bivariate, Oneway, Contingency, Fit Y by X, Graph Builder, Tabulate, Multivariate, Scatterplot Matrix, Matched Pairs, Chart, Fit Curve, DOE Evaluate Design, and Fit Model's Actual by Predicted from its saved prediction formula
* Added a file summary that lists each saved analysis, what it opens as or why it doesn't, and its script
