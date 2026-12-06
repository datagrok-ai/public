# Notebooks features — what is missing

## Still open

- **A card's author** ([core#1960](https://github.com/datagrok-ai/core/issues/1960), seen 2026-12-02 on dev and the
  local stand): every notebook card shows an empty Author row linked to `/u/null`, so the feature claims no author.
  Once fixed, the scenario can claim the sample cards' author, `System`.

## Won't do

- **The notebook view** (a sample notebook opened by a double click, its HTML and edit modes, the session token kept out
  of the page): the view converts the notebook to HTML in the Jupyter container, which a feature never uses even behind
  a gate. `playwright/samples-notebooks-ui.test.ts`.
- **Running a notebook's cells**: Jupyter kernels, `playwright/samples-notebooks-run.test.ts`.
- **Creating a notebook** (Open in Notebook, New Notebook from the ribbon, Apply to a table): each opens the notebook
  view, so the Jupyter container. `playwright/create.test.ts`, `playwright/browser.test.ts`.
- **What the server holds for a notebook** (its cells, the linked table, the stored outputs): the package's API specs,
  `playwright/notebooks-lifecycle-linked-table-api.test.ts`, `notebooks-api-utils-coverage-api.test.ts`.
