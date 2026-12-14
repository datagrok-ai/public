# EDA Pareto front — what the features do not claim

## Won't do

- **pareto-front's "On demog-1000 the unique subject id is the label", removed 2026-12-13**: the same rule as "The
  viewer picks the column of unique values as its label" (pareto-front.feature, on cars) on another table — the
  viewer's label is the column of unique values, kept at pareto-front.feature:14-23; the negative, no such column,
  at :25-34. Its Background no longer opens cars for the scenarios that open a table of their own.
- **pareto-front-objectives' "Cancelling the objective picker preserves the viewer's objectives", folded
  2026-12-13**: CANCEL changing nothing is the edge case the bdd rules leave to the dialog's code; the picker's
  CANCEL closing it is the end of "An empty numeric column is not offered as an objective", and Maximize left empty
  after a CANCEL is pareto-front-objectives.feature:45-46.
