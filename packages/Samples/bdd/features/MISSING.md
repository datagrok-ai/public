# Samples features — what is missing

## Won't do

- **Running the sample scripts** (R, Python, Julia, Octave, Node, Pyodide, Grok, JavaScript) and checking their outputs:
  every non-JavaScript script runs in a server container, which a feature never uses; all of them are run through the
  API by `playwright/samples-scripts-run.test.ts`. The feature opens one JavaScript script in the editor and runs none.
- **Running every sample query and checking its rows**: the rows a query returns are an API claim,
  `playwright/samples-queries-run.test.ts`. The feature runs one Postgres query in its editor, behind the connection gate.
- **Opening every sample project and checking its tables, views and viewers**: `playwright/samples-projects-open.test.ts`.
  The feature opens it-network once from the Dashboards gallery.
- **The Wells, Zbb and Pic50 projects**: their data is in the package's S3 folder (`projects/content.json`), which a
  stand without outside access does not have (none of the three is on a local stand); it-network ships its data in the
  package.
- **The notebooks of DemoNotebooks and ChemicalSpaceUsingTSNE**: a notebook view needs the Jupyter container
  (`Notebooks/playwright/samples-notebooks-*.test.ts`); their cards are the Notebooks package's feature.
