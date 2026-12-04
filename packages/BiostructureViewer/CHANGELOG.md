# Biostructure Viewer changelog

## v.next

* Molstar viewer: The Mol* plugin lifecycle moved to `viewers/molstar-viewer/plugin-lifecycle.ts`, which `utils.ts` re-exports. A package built on this one can take it from there without reaching the rest of the viewer stack, and so without inheriting a JSX build or a second copy of Mol*
* Molstar viewer: Added `followHostSize`, which keeps a plugin's picture following its host through a drag instead of leaving the canvas empty while the drawing buffer is remade, and `disableFocusRepresentation`, which stops Mol* drawing its own ball-and-stick around a clicked atom over the residues a viewer draws itself
* Protein-Ligand Interactions: `findCachedDiagram` and `mountInteractionDiagram` are public, so a caller can mount the diagram into an element of its own rather than only into a grid cell; `mountInteractionDiagram` takes an optional `PlCompute` to answer the script's question itself and fall back to the script when it does not
* Protein-Ligand Interactions: Fixed residue numbers in the ProLIF diagram and the PL Interactions column, which were renumbered from 1 within the binding site (ASP25 showed as ASP4)
* Styles: Dropped rules no source in this package uses — the objects-panel letters and the visibility rules belong to the package that draws those rows, and `bsv-sw-hidden` and the two `bsv-md-diff-*` classes are used by nothing
## 1.5.0 (2026-11-27)

* core#1765: Detectors: Declared the column types the semantic type detectors check, so the platform no longer calls them for other columns
* Biostructure viewer: Fixed the `layoutShowControls` and `layoutIsExpanded` properties not following the Mol* `Toggle Controls Panel` and `Toggle Expanded Viewport` buttons
* PDB_ID renderer: Fixed missing structure images: RCSB moved them to `cdn.rcsb.org/images/structures/pdb/`
* Biostructure viewer: Fixed a structure passed in `dataJson` or `pdb` being replaced by the table's Molecule3D column (the AutoDock panel showed the pose without its receptor); the viewer now picks its columns only after its options are applied, and only when it is given no structure
* [core#1407](https://github.com/datagrok-ai/core/issues/1407): Molstar viewer: Fixed the ligands debug record passing a function instead of the ligands' rows as its parameters
* [core#1146](https://github.com/datagrok-ai/core/issues/1146): NGL: no 50 ms wait after the stage has already rendered
* Biostructure viewer: Fixed "Invalid argument (index): null" when the viewer was added to a table with no current row yet; the structure loads once a row becomes current
* [core#988](https://github.com/datagrok-ai/core/issues/988): Renderers: Fixed a scatter plot tooltip failing with "method not found on null" on a sequence difference column when no grid shows the table
* NGL preview: Fixed "Cannot read properties of undefined (reading 'length')" from NGL when a preview was closed while its structure was still being built
* Molstar viewer: Fixed a crash when closing an unrelated view while a structure preview was open
* Biostructure, NGL: Added automation status (readings, render-pending)
* Biostructure: Fixed the Representation property skipping structures not yet interacted with in the 3D view, and a structure loaded later (current-row reload) keeping the default representation
* Fixed Show > Biostructure / Show > NGL docking the viewer's root instead of a viewer (no title bar, not listed)
* NGL: Fixed the double-click view not attaching its viewer host; the file preview view is named after the file
* GROK-21118: Fixed Open table residues leaving the compId column empty (it was an int column for residue names)
* GROK-21119: Fixed a Biostructure viewer added to a table not taking its structure (Molecule3D / PDB id) and ligand columns by itself

## 1.4.11 (2026-07-13)

* Moved the BiostructureViewer Playwright E2E suite into the package (playwright/); helpers from @datagrok-libraries/test/src/playwright
* Added Protein-Ligand Interactions feature: ProLIF-based interactive LigNetwork diagrams + per-residue breakdown in the context panel for Molecule3D, PDB_ID, and AutoDock-pose cells, with a "Compute for whole dataset" batch that produces a `PL Diagram` (rawPng) column and per-interaction-type count columns
* GROK-20115: Demo | Docking: Transform 'sequence-visual' is already present in the tree
* GROK-18695: Cleared all production-dependency npm audit advisories (54 -> 0): bumped uuid ^9->^11.1.1, d3 ^5->^7.9.0, @rcsb/rcsb-saguaro 2.0.0->^2.5.13, and pinned patched transitive versions via overrides (@ranfdev/deepobj, node-gyp, @babel/traverse, lodash, jsonwebtoken, got, tmp, node-fetch, cross-fetch, @tootallnate/once, ws, minimatch, form-data)

## 1.4.4 (2025-11-11)

* GROK-13650: DemoFiles: Bio: Some ngl formats are broken

## 1.4.3 (2025-09-16)

* Fix caching for PdbGridCellRenderer

## 1.4.2 (2025-04-17)

 * Error handling for ligands and semtype check fix

## 1.3.3 (2025-02-06)

* * [#3244](https://github.com/datagrok-ai/public/issues/3244): BsV: Does not maintain opened structure file

## 1.3.2 (2025-01-21)

Fix for renderers in non-grid views

## 1.3.1 (2025-01-09)

Support PDB-ID renderer in tooltips

## 1.2.4 (2024-11-29)

### Features

* GROK-11759: BsV: Switch molecule representation (cartoon, balls and sticks)

### Bug Fixes

* BsV: Initialize properties before setting the data
* BsV: Implement resizing for the Mol* viewer within widgets
* BsV: Resolve styling issues when building view without data

## 1.2.3 (2024-11-22)

Moved Context menu items to detector

## 1.2.2 (2024-10-32)

Fix opening files

## 1.2.1 (2024-09-26)

Bump dependencies bio lib version

## 1.1.2 (2024-09-02)

### Bug fixes

* MolstarViewer: Fixed styling issues when toggling the expanded viewport
* MolstarViewer: Enabled fullscreen mode when toggling the expanded viewport
* BiostructureViewer: Integrated the 3D structure panel into the context panel, replacing the previous docking to the view

## 1.1.1 (2024-06-10)

### Bug fixes

* Fix .pdbqt parser assuming ROOT for MODEL
* Fix .pdbqt to .pdb sorting atoms, add tests
* Fix default representation to ball+stick for small molecule
* Fix awaitNgl, test NgGlService/pdb
* Fix MolstarPreview open .mmcif

## 1.1.0 (2024-05-01)

Use generalized cell renderer on async renderer base

## 1.0.27 (2024-04-15)

Fix the description for Docking Conformations demo

## 1.0.26 (2024-03-30)

### Features

* #2707: Add original and canonical to monomer

## 1.0.25 (2024-01-29)

### Features

* MolstarViewer optimize buildView postponed, destroyView detach only

### Bug fixes

* Fix MolstarViewer tests
* Fix BiotrackViewer for arbitrary data frame error
* Fix MolstarViewer test error Unsupported file extension bcif
* Fix MolstarViewer for pdb_data test

## 1.0.24 (2024-01-24)

### Bug fixes

* Fix error on right click on row header, test

## 1.0.23 (2024-01-19)

### Features

* View for imported structures allows display controls
* Display input field to open structure on empty Biostructure viewer.
* Add pdbqt parser, convert to PDB, tests
* Pdbqt parser for models (poses) and target, tests
* Pdbqt import handler
* Context menu Download, Copy for Molecule3D grid cell
* Add Molecule3D ligands for Biostructure viewer
* Add PdbHelper converters parsePdbqt, molToPdb, pdbqtToMol with NGL
* Add NgViewer support formats other than PDB
* Add column descriptions to Demo Docking Conformations
* Add layout to Demo Docking Conformations
* Add AutoDockService
* Add Molecule3D detector for pdbqt units
* Split to Docking package

### Bug fixes

* Fix caching for PdbGridCellRenderer
* Fix MolstarViewer for Molecule ligands, tests
* Fix pdbGridCellRenderer, test
* Fix NglGlDocService to not miss tasks, refactor, handle errors, restore by timeout count limit
* Fix MolstarViewer for dataFrame detach
* Fix MolstarViewer usages to dispose WebGL on view closing. Could not create WebGL program
* Fix NglViewer ensure create, waits first render
* Fix MolstarViewer ensure create, waits canvas3dInit
* Fix AutoDock to support atoms of a ligand
* Add AutoDock test
* Fix MolstarViewer, NglViewer tests for IRenderer.awaitRendered
* Fix MolstarViewer for retaining ligand
* Add tests for pdbqt from autodock-gpu
* Add pdbqt tests and sample data
* Add func/BiostructureViewer.autoDockApp
* Fix Demo to check empty data
* Fix import pdbqt to open poses with receptor
* Fix pdbqt parser for an element and atom type
* Fix pdbqt parser to get autodock-gpu scores
* Fix PdbGridCellRenderer, NglGlDocService to not mix cells
* Fix MolstarViewer to handle ligandColumnName changed
* Add test MolstarViewer for pdb_data with cell Click
* Add test MolstarViewer for pdb_id, data provider
* Fix biostructure data provider to return JSON string
* Add test biostructure provider with binary data (bcif)

## 1.0.11 (2023-07-24)

*Dependency: datgarok-api >= 1.15.2*

### Features

* `Molecule3D`, `PDB_ID` semantic type
* [Biostructure](https://datagrok.ai/help/visualize/viewers/biostructure) viewer (Mol* based)
* [NGL](https://datagrok.ai/help/visualize/viewers/ngl) viewer
* [Molecule3D](https://public.datagrok.ai/apps/Tutorials/Demo/Bioinformatics/Proteins) cell renderer
* Biostructure and NGL viewers support [Molecule](https://datagrok.ai/help/develop/domains/chem/cheminformatics) column
  for ligands
* File handlers for file [formats supported by Molstar or NGL](https://datagrok.ai/help/access/files/supported-formats)