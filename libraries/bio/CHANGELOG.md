# bio changelog

## 6.2.4 (2026-12-30)

* `utils/macromolecule/scoring.ts`, `monomer-works/monomer-utils.ts`: Identity and Similarity leave out the positions where both sequences have a gap, from the matches and from the length: two gaps are no identical residue. A gap against a monomer is still a difference, two sequences with nothing to compare score 0, and sequences without gaps score as before
* `monomer-works/assembly-input.ts`: The assembler's input takes the gaps out of an aligned HELM row, so To Atomic Level, the structure panels and the molfile tooltip build the molecule the row's monomers make: monomers on both sides of a gap are bonded with the R-groups that reached it, and a chain of gaps alone disappears. The monomers keep their positions of the aligned column. A gap with three or more bonds is still the row's error, and the gaps of an RNA chain stay as they were
* core#2972: `RenderServiceBase.consumerCounter` is protected, so a service that drops a task still hands out a new consumer id
* core#2671: `trees/phylocanvas.ts`: `parseNewick` throws an 'Invalid Newick' error for a ',' or ')' outside of any '(' instead of dereferencing an empty ancestors stack
* core#991: Renderer backs: `getGridCellColTemp` destroys and drops a back built for another column, as when a query refresh re-binds the grid column to the new table, so hovering no longer throws 'Invalid argument (index): null'
* core#991: MonomerPlacer: a back destroyed during `init()` no longer subscribes to monomer library and highlight events

## 6.2.3 (2026-12-18)

* `utils/macromolecule/utils.ts`: `BilnSeqSplitted` keeps the brackets of an inline-SMILES monomer (`M-[*:1]C[*:2]-G`): only a symbol's own brackets are dropped, so the SMILES reaches HELM as `[[*:1]C[*:2]]` instead of `[*:1]C[*:2]`

## 6.2.2 (2026-12-11)

* `utils/fasta-handler.ts`: `FastaFileHandler` takes the last sequence to the end of the text: without a final newline it lost its last character (`>a` / `ACDEF` read as `ACDE`)

## 6.2.1 (2026-12-2)

* `MonomerPlacer`: A hovered bonded monomer repaints its cell alone, not the grid; leaving the grid for no cell also ends the monomer hover links

## 6.2.0 (2026-12-1)

* `chem/rdkit-module.ts`: Added `getChemModule()`, the module of Chem's chemical engine in effect (`Chem:getChemModule`: Crux, or RDKit in RDKit mode), which Bio, Helm and SequenceTranslator now use; `getRdKitModule()` (RDKit's module in both modes) is deprecated and no longer called in this repository

## 6.1.0 (2026-11-27)

* `monomer-works/lib-settings.ts`: `setUserLibSettings` sends the settings to the server at once (`grok.userSettings.flush()`, on platforms that have it) instead of leaving them to the 10-second sync, which a session closed sooner never ran: a Bio test category that put the user's libraries back at its end left the test libraries on the server, and the next start loaded every library
* Added `utils/cell-renderer-connections.ts`: a sequence's connections (the splitted sequence's graph info: BILN cyclizations, HELM bonds) laid out and drawn as brackets over the monomers they join. Shorter bonds sit nearer the monomers and overlapping ones on separate lanes, a chain's head-to-tail ring goes under it, a monomer bonded to three or more others is one comb, and two chains, ladders and branches can go one line per chain. `layoutConnections` decides whether they fit a cell's height
* `utils/cell-renderer-monomer-placer.ts`: `MonomerPlacer` draws a row's connections when they fit its cell and the column's new `.mm.cellRenderer.showConnections` tag (`TAGS.showConnections` in `cell-renderer.ts`), else the new optional prop `showConnections`, turns them on. Such a row prints canonical symbols (in its widths and hit tests too), marks the partners of the hovered monomer and lists its bonds in the tooltip; in multiline mode it brackets the bonds within a line and numbers the bonds a line break cuts, when that room costs no line of the sequence. With the setting off, or for rows without connections, the cells draw as before. Multiline rows of several chains get a `|` slot between the chains
* `utils/cell-renderer-monomer-placer.ts`: New optional props `fontSize` and `maxMonomerLength` carry the package defaults and are compared with the provider's once a second; `getFontSettings(col, defaultFontSize)` takes the default a column without a font size gets (12 when not given) and also returns `fontSize`. A font size set on a column reaches the renderer of every grid that shows it: the first renderer to draw cleared the changed flag for all
* `utils/cell-renderer-connections.ts`: Chains bonded side by side, the last monomer of one to the first of the next (`IDrawnConnection.inline`), are one line: `layoutConnections` returns their bonds in the layout's new `inline` list (drawn by `drawInlineJoins` in the chain break, the line's ends at the R-groups' heights: R1 at the foot, R2 at the top, a side chain in the middle) and, stacked, `chains` holds the lines' first positions (`connectionLines`, `lineOf`). A line closed head to tail is a ring under it. Not for a monomer bonded to three or more others (it keeps its comb). `drawConnections` takes an optional `fade`
* `utils/cell-renderer-monomer-placer.ts`: `MonomerPlacer` draws those bonds in the single line, the stacked lines and multiline rows (where a line break cuts one, it is numbered as before); its bond tooltip writes longer symbols in brackets. `getFontSettings` returns the font's own character advance (`monospaceAdvance`, measured once per font) instead of 0.6 em, which left a gap after every long label in a narrower monospace font (Consolas, 0.55 em)

* `utils/cell-renderer-monomer-placer.ts`: Fixed monomers drawn above or below the others after the font size changed (e.g. to 18 and back): the cell drawn first after a change printed in the old font and cached its monomers' text metrics in it, and later cells centred those monomers by them. `MonomerPlacer.render` resets before it sets the font
* Dependencies: `@datagrok-libraries/hwe` 1.1.1 (`parseHelm` about 15-20% faster with the same results; a `trailing-monomer-separator` warning)
* `utils/cell-renderer-monomer-placer.ts`: Fixed the multiline sequence renderer wrapping its lines at the grid's visible edge instead of at the cell: in a column wider than the grid, the lines re-wrapped as the grid scrolled horizontally. They now wrap at the cell's own width (the single line still lays out only what is visible)
* `utils/macromolecule/utils.ts`: faster, the same results: `BilnSeqSplitted.getCanonical` / `getOriginal` skip their regular expressions when a monomer has no cyclization mark / brackets, `splitterAsBiln` skips restoring bracketed dashes where there are none, `splitterAsFasta` loops over the matches without wu (1.7× on multi-character FASTA); `monomer-works/assembly-input.ts`: `MonomerResolver` caches by polymer type, then symbol (no key string per monomer)
* `utils/cell-renderer.ts`: `printLeftOrCentered` fills in its defaults without an object spread per printed monomer; added `getPrintColumnTemps` and the optional `PrintOptions.columnTemps`, so a caller printing a cell's monomers reads the column's temps once per cell; `MonomerPlacer` does, reads the row and its highlight entry once per cell, and looks each monomer's text colour up once per symbol per cell (the same drawing)
* Added `monomer-works/assembler.ts`: sequence to molecule through Chem's macromolecule assembler (`getMacromoleculeAssembler`, `assembleSeqColumn`, `assembleRowWithMap`, `MonomerMapProvider` for per-row hover maps on demand, `readyAssemblerLibrary` with `assembleSeqColumnSync` / `assembleRowWithMapSync` for the synchronous APIs, the `.sequence-src-layout` tag)
* Added `monomer-works/assembly-input.ts` and `library-json.ts`: the assembler's input (parsed sequences of any notation with exact library keys, per-row errors, the packed batch) and the effective monomer library as Pistoia JSON with its cache key
* `to-atomic-level.ts`: `_toAtomicLevel` runs on the assembler (the linear layout with a per-row fallback; `rdKitModule` is unused); the JavaScript assembly and `seq-to-molfile-worker.ts` are removed
* `monomer-hover.ts`: `buildMonomerHoverLink` asks the assembler for a row's map when it is needed (`rdKitModule` may be null); FASTA/separator nucleotides are no longer remapped to `pos*3+1`
* `monomer-works/assembler.ts`: `MonomerMapProvider` gives no map for a row of more than `MONOMER_MAP_MAX_MONOMERS` (400) monomers (the maps are assembled on the main thread; a long non-linear row took seconds and gigabytes there, ~2,000 monomers ran Crux out of memory)
* `monomer-works/assembly-input.ts`: `expandAsmRepeats` puts an R2 connection to a repeated monomer on its last copy (the first copy's R2 is the backbone's); other connections stay on the first copy
* `monomer-works/assembly-input.ts`: Added `getAsmMonomerCount` (a split sequence's monomers with HELM's fixed repeats expanded, for size limits); an empty polymer fails its row with "polymer <id> has no monomers" instead of "invalid chain start"
* `utils/seq-helper.ts`: `IHelmToMolfileConverter` and `helmToAtomicLevelSingle` keep their synchronous signatures, served on the assembler's main-thread module after the async `getHelmToMolfileConverter`; `helmToAtomicLevel`'s `highlight` sets the result's `.sequence-src-highlight-monomers` tag
* `utils/macromolecule/utils.ts`: `splitterAsHelm` parses with hwe (lenient): chains by their order, any position and R-group number, hydrogen bonds in `graphInfo.hbonds`, repeats and per-row errors for the assembler; a row hwe cannot read, or reads only partly, keeps what hwe read, with hwe's errors in `graphInfo.errors` and `graphInfo.recovered` set
* `utils/macromolecule/types.ts`, `consts.ts`: `NOTATION_PROVIDER_CONSTRUCTOR_ROLE` is defined in `types.ts` and re-exported from `consts.ts`, ending their import cycle (a bundle that loaded `types.ts` or `utils.ts` first threw "Cannot access 'CandidateType' before initialization")
* Removed the legacy regex HELM splitter (`RNA_HELM_TRIPLET_MONOMER_REG`, `RNA_HELM_TERMINAL_PHOSPHATELESS_MONOMER_REG`, `helmRe`, `helmPp1Re`, `ISeqGraphInfoHelm.parser`), the JavaScript assembly's leftovers and deprecated stubs (all of `to-atomic-level.ts` but `_toAtomicLevel`, `to-atomic-level-utils.ts`, `monomer-works/consts.ts`, `MolGraph`, `NucleotideRole`, `seqToMolFileWorker`, `MonomerWorks`, `encodeMonomers`, `getMolfilesFromSeq`), unused exports (`getColumnSeparator`, `HelmTabKeys`, `naturalMonomers`, `onMonomerLibLoaded`, `MonomerInputProperties`, ...) and interface members (`IHelmHelper.parse`, `removeGaps`, `originalMonomersFuncs`, `overrideMonomersFuncs`, `revertOriginalMonomersFuncs`; `IHelmToMolfileConverter.convertToSmiles`, `molV3KtoMolV3KOCL`, `getMolV3000ViaOCL`; `IMonomerLib.getSummaryDf`, `getMonomerSymbolsByRGroup`; `IMonomerLibHelper.readSingleSet`, `librarySelectionChanged`; `ISeqHandler.getMonomerAtPosition`)
* `monomer-selection-dialog.ts`: `MonomerSelectionWidget.onChanged` is called with the selection after every change
* `monomer-ui.ts`: `INewMonomerForm` reads and sets the editor's fields by name (`getFields`, `setFields`, `MonomerFormFields`) instead of exposing its inputs
* `monomer-library.ts`: `RGroup` declares the cap SMILES under both keys, `capGroupSMILES` (HELM's schema, the libraries) and `capGroupSmiles`, each optional, so code writes the schema's key without a cast
* `assembler.ts`: `setAssemblerLibrary` registers the library at every call (for a key the assembler holds, only a lookup): Chem's assembler keeps the last eight, so a key registered once could be gone and the conversion failed with "no monomer library ...: setLibrary first"

## 6.0.8

* `viewers/web-logo.ts`: `WebLogoProfile`, `WEB_LOGO_PROFILE_ROLE` and the `profile` property: WebLogo draws a profile supplied by a package instead of the column's composition
* `annotation-manager.ts`: `setRowAnnotations(..., notify)` to write many rows with one change event
* Added `utils/macromolecule/annotation-manager.ts` (moved from Bio): read and write sequence annotations (`.annotations` tag and the hidden per-row companion column)

## 6.0.4 (2026-09-08)

* Added `monomer-works/lib-events.ts`: `onMonomerLibLoaded` / `fireMonomerLibLoaded`, the `bio-monomer-lib-loaded` custom platform event Bio fires after every monomer library load, for packages that render or validate monomers without a library object of their own

## 6.0.2 (2026-07-06)

* To atomic level (linear path): support multi-chain HELM (e.g. `RNA1{...}|RNA2{...}`) — each disjoint chain is assembled independently and stacked vertically into a single molfile instead of being fused into one continuous chain.
* Monomer hover (linear path): fix the HELM monomer→atom map — infer polymer type from the parsed HELM graph (not the alphabet, which mis-detects modified RNA as UN) and build the map with per-position RNA roles and multi-chain stacking so it matches the rendered molfile.

## 5.61.2 (2025-11-03)

* Split User settings for duplicate monomer preferences into separate entries to avoid length limits.

## 5.61.1 (2025-10-30)

* Rework User lib settings storage to accomodate shortened duplicate preferences

## 5.61.0 (2025-10-29)

* CHEMS and SMILES support in HELM

## 5.60.0 (2025-10-28)

* Monomer library management rework: Transition to library providers, instead of single file based monomer libraries. Support multiple library providers.
* NB! BREAKING CHANGE to the monomer library management API. Update your code accordingly.

## 5.55.0 (2025-10-03)

* Full BILN support: conversion to/from HELM/separator/fasta/molecular form, parsing, rendering, monomer library handling.

## 5.54.1 (2025-06-25)

* To Atomic Level: Handling of terminal monomers with 1 R group, wrongly configured r-groups, and incorrect notations.

## 5.53.3 (2025-06-02)

* MSA header tracks
* Faster methods for getting regions from ISeqSplitted

## 5.52.0 (2025-05-12)

Sequence rendering with shift configuration. MSA improvements

## 5.51.1 (2025-04-22)

Update weblogo defaults 

## 5.51.0 (2025-04-08)

To Atomic level fixes for terminal monomers with 1 R group, wrongly configured r-groups and incorrect notations

## 5.50.1 (2025-02-20)

Remove helm dependency in toAtomicLevel for Linear sequences

## 5.50.0 (2025-02-20)

Support toAtomicLevel and POM conversion for all notations

## 5.49.1 (2025-02-17)

Fix helm splitter for marginal cases

## 5.49.0 (2025-02-17)

To-Tomic-level support for RNA/DNA sequences

## 5.48.3 (2025-02-05)

Remove healthCheck method from the IAutoDockService interface

## 5.48.2 (2025-01-22)

Async renderer caching improvement

## 5.48.1 (2025-01-22)

Improve cell renderer in non grid places

## 5.48.0 (2025-01-21)

Async grid renderer support for other places than grid

## 5.47.2 (2024-01-07)

Use gCell bounds to remove scroll dependency in CellRendererAsyncBase

## 5.47.1 (2024-12-30)

Moved bio substructure filter types from Bio package to bio library

## 5.46.2 (2024-12-23)

Add healthCheck method to the IAutoDockService interface

## 5.46.1 (2024-12-02)

Add terminate method to the IAutoDockService interface

## 5.46.0 (2024-11-19)

Sequence renderer: Support font resize

## 5.45.11 (2024-11-15)

Async cell renderer correct invalidation

## 5.45.10 (2024-11-07)

Remove the startDockerContainer method from the IAutoDockService interface

## 5.45.9 (2024-11-01)

Unknown pallete correct initialization

## 5.45.8 (2024-11-01)

Correct loading of unknown pallete

## 5.45.7 (2024-11-01)

Unknown pallete correct initialization

## 5.45.6 (2024-10-31)

### Bug fixes

* Fix SeqValueBase adding seqHandler, getSplitted, helm
* Fix HelmInputBase for SeqValueBase
* Fix ISeqHandler adding getHelm, splitter
* Fix INotationProvider adding setUnits, getHelm

## 5.45.5 (2024-10-24)

### Bug fixes

* Fix splitterAsHelm for multiple simple polymers
* Fix IHelmHelper adding .seqHelper
* Fix exporting HWE IBio, HelmBio

## 5.45.4 (2024-10-22)

### Bug fixes

* Fix ISeqHandler getValue of type MacromoleculeValueBase
* Fix CellRendererAsyncBase for LRU imageCache, cacheEnabled

## 5.45.3 (2024-10-16)

### Bug fixes

* Fix splitterWithSeparator
* Fix MonomerPlacer onMouseMove handling

## 5.45.2 (2024-10-11)

### Bug fixes

* Fix moving setUnits methods to ISeqHelper
* Fix dependencies version

## 5.45.1 (2024-10-11)

### Bug fixes

* Fix ISeqHelper adding getSeqMonomers

## 5.45.0 (2024-10-10)

### New features

* Add SeqHelper factory for SeqHandler moving to the Bio package

### Bug fixes

* Fix toAtomicLevel for monomers without peptide bond (NH2)
* Fix createHelmWebEditor drawOptions to options
* Fix MonomerPlacer to get tooltip from overridden monomer lib
* Fix Helm cell renderer props adding overridden monomer lib
* Fix monomer lib loading timout on palettes

## 5.44.5 (2024-10-03)

### Bug fixes

* Fix MonomerPlacer to use IMonomerLibBase.getMonomerTextColor
* Fix MonomerPlacer for changed column settings
* Fix MonomerPlacer for original monomer symbol
* Fix SeqHandler .isSeparator to account column tag

## 5.44.4 (2024-10-02)

### New features

* Add use monomer colors from monomer lib for MonomerPlacer

### Bug fixes

* Fix splitAlignedSequences for canonical monomer symbol
* Fix monomer colors for empty monomer lib
* Fix for grok.userSettings
* Fixes for eslint

## 5.44.3 (2024-10-02)

Correct color for monomer lib configs

## 5.44.2 (2024-09-27)

### New features

* Add IMonomer .override method
* Add IMonomerLibHelper .loadMonomerLibForTests method

### Bug fixes

* Fix cell renderer monomer placer to handle currentRow reset
* Fix test Helm HelmHelper.removeGaps

## 5.44.1 (2024-09-25)

### New features

* Add IMonomerLibBase interface for overriding libraries
* Add custom notation for sequences

## 5.44.0 (2024-09-24)

### New features

* Add monomer hover link
* Add getMolHighlight to build ISubstruct from monomer map
* Add HelmHelper parse and removeGaps methods

### Bug fixes

* Fix toAtomicLevel for sequences with gaps
* Fix toAtomicLevel for polymerType of sequence monomer
* Fix ISeqMonomer for biotype and add position
* Fix ISeqSplitted remove .canonicals and .originals
* Fix IMonomerLib .getTooltip for biotype of HelmType
* Fix toAtomicLevel linear for sequences with gaps

## 5.43.1 (2024-09-22)

Add monomer background coloring

## 5.43.0 (2024-09-18)

Add coloring from monomer library to separator/fasta renderer

## 5.42.15 (2024-09-10)

### Bug fixes

* Fix default lib summary for tests

## 5.42.14 (2024-09-04)

### Bug fixes

* Fix toAtomicLevel workers error DG is not defined
* Fix SeqHandler.getHelm lost cycles, add tests`
* Add options for SeqHandler.getHelm
* Fix default monomer libs for PolyTool rules

## 5.42.13 (2024-09-02)

* Add interfaces for monomer management

## 5.42.12 (2024-08-30)

Add getHelm to SeqHandler and INotationProvider

## 5.42.11 (2024-08-24)

### Bug fixes

* Bump HWE dependencies versions
* Fix for user settings for publish

## 5.42.10 (2024-08-23)

### Features

* Add SeqHandler

## 5.42.9 (2024-08-16)

### Features

* HWE option for continuous monomer numbering
* Add HelmInput mouse events redraw, showTooltip
* Bump HWE dependencies versions

## 5.42.8 (2024-08-14)

Fix monomer substitution matrix calculation

## 5.42.7 (2024-08-12)

### Features

* Monomer sets defined with .json files

### Bug fixes

* Fix cell renderer base dirty flag and reset

## 5.42.6 (2024-07-29)

### Features

* sequenceChemSimilarity: warning in case reference monomer not found in monomer library

## 5.42.5 (2024-07-23)

### Features

* Add IHelmHelper.createHelmInput, ui.input.helmAsync

### Bug fixes

* Fix identity scoring for seqs of different lengths

## 5.42.4 (2024-07-02)

Fix types ISeqMonomer from Helm

## 5.42.3 (2024-06-26)

### Bug fixes

* GROK-15996: Fix cell renderer for long mode
* Fix package-lock.json

## 5.42.2 (2024-06-25)

Bump dependencies versions JSDraw.Lite and HELMWebEditor

## 5.42.1 (2024-06-24)

Fix for JSDraw types

## 5.42.0 (2024-06-21)

Use types of forked JSDraw.Lite and HELMWebEditor

## 5.41.12 (2024-06-12)

### Bug fixes

* Fix .pdbqt to .pdb sorting atoms, add tests
* Fix cell renderer async base to reset errorCount

## 5.41.11 (2024-06-11)

### Bug fixes

Fix Pdbqt parser to assume ROOT as MODEL
Fix Pdbqt.toPdb sorting atoms, tests

## 5.41.10 (2024-06-10)

NGL typings

## 5.41.9 (2024-05-29)

Fix Monomer type

## 5.41.8 (2024-05-29)

Fix TAGS, ALPHABET enum

## 5.41.7 (2024-05-28)

### Bug fixes

* GROK-15796: Bio: Fix to Helm cell renderer for convert to Helm

## 5.41.6 (2024-05-20)

Fix monomer placer optimization for column width changed

## 5.41.5 (2024-05-16)

Fix separator splitter to ceil splitter limit
Add seq generator for various notations

## 5.41.4 (2024-05-15)

Move long/many sequence generators to bio lib
Fix SeqHandler setTags optimizing call getStats

## 5.41.3 (2024-05-15)

Fix cell renderer monomer placer hit test

## 5.41.2 (2024-05-13)

### Bug fixes

Fix MonomerLib.getSummary for backward compatibility
Fix cell renderer async base for sync rendering

## 5.41.1 (2024-05-13)

### Features

* Add types for Helm Web Editor

### Bug fixes

* Unveil cell renderer errors for tests
* Fix cell renderer for StackOverflow error on long seqs
* Optimize SeqHandler.getSplitter for split limit (separator)

## 5.41.0 (2024-05-01)

Optimize cell renderer on async renderer base

### Features

* Use ImageData for cell image cache instead of toDataURL string
* Add aux to RenderTask.onAfterRender callback (for interactivity)
* Add cell sync render cell from cache while resizing
* Prioritize render queue by task consumer id and callback
* Add types for Pistoia Helm Web Editor

### Bug fixes

* Fix rendering on grid and without (row tooltip, scatter plot)

## 5.40.8 (2024-04-16)

Fix monomer placer destroying

## 5.40.7 (2024-04-15)

Invalidate monomer placer cache on monomer lib changed

## 5.40.6 (2024-04-11)

### Features

* Add displaying a monomer's origin lib

## 5.40.5 (2024-04-10)

### Bug fixes

* Fix SDF to JSON for Biovia lib

## 5.40.4 (2024-04-09)

### Features

* Modified STEABS block generation when linking monomers (adding not more than 80 symbols per row)

## 5.40.3 (2024-04-08)

### Features

* Ability to link monomers in molV3000 format
* Adding STEABS block when linking monomers

## 5.40.2 (2024-04-07)

### Bug fixes

* Fix SeqHandler for column version

## 5.40.1 (2024-04-05)

### Features

* Add support for custom notations, splitters

### Bug fixes

bio: Fix monomer placer to render original monomers
bio: Fix SeqHandler.getRegion for out of seq length

## 5.40.0 (2024-03-30)

### Features

* #2707: Add original and canonical to ISeqSplitted

### Bug fixes

* Bio: Fix SeqHandler.splitted cache for changing data
* Bio: Fix SeqHandler.forColumn temp cache for changing column

### Breaking changes

* Rename UnitsHandler to SeqHandler, .getOrCreate() to forColumn()

## 5.39.29 (2024-03-07)

### Features

* Add NEWICK_EMPTY const

## 5.39.28 (2024-03-04)

### Bug fixes

* GROK-15086: Fix GetRegion, Notation: doesn't work

## 5.39.27 (2024-02-20)

### Bug fixes

* Downgrade datagrok-api dependency version fixed to 1.17.4

## 5.39.26 (2024-02-20)

### Bug fixes

* Downgrade datagrok-api dependency version to 1.17.4

## 5.39.24 (2024-02-14)

### Features

* Add HelmHelper, types for Helm WebEditor

### Bug fixes

* Fix To Atomic Level for sequences with gaps

## 5.39.20 (2024-01-29)

### Features

* Routines to check viewer for IViewer, IRenderer

## 5.39.19 (2024-01-26)

### Features

* Store errors of postponed rendering for tests

## 5.39.0 (2023-10-25)

### Features

* Add VdRegionsViewer `filterSource` property.
* Add WebLogo `valueAggrType`, `valueColumnName` properties.
* Add routines to get/set user monomer library settings.
* Add Molecule3DUnitsHandler
* Move NGL typings to bio lib
* Move pdb, pdbqt parser to bio lib
* Add IAutoDockService checkOpenCl, dockLigandColumn
* Add Molecule, Molecule3D units handler getAsPdb
* Add IHelmWebEditor

### Bug fixes

* Fix getSplitterWithSeparator for empty seq.
* Fix MonomerPlacer getPosition for empty seq.
* Move maxMonomerLength from column's temp to tags
* Add property fitWidth for VdRegionsViewer
* Fix UnitsHandler to not replace existing tags
* Fix VdRegionsViewer fit width accounting position margin of WebLogo
* Fix UnitsHandler to allow empty alphabet if annotated with tag.
* Fix UnitsHandler.maxLength to be zero for empty data.
* Fix monomer lib handler for PolyTool
* Fix splitter with separator for quoted gaps
* Fix default value for pdbTag prop of Biostructure
* Fix biostructure data provider to return JSON string

## 5.38.0 (2023-09-06)

### Features

* Add UnitsHandler `maxLength`, `posList`, `splitter` properties.
* Add UnitsHandler `getJoiner`, `getConverter` methods, granulate joiners and converters methods.

### Breaking changes

* Remove NotationConverter class, merge functionality into UnitsHandler.

## 5.37.0 (2023-08-30)

### Features

* Added `calculateSimilarity` and `calculateIdentity` functions.
* Added `calculateScores` function.

## 5.36.1 (2023-08-18)

### Bug fixes

* Restore utils `getSplitter` method, it is required for MacromoleculeDifference column.

## 5.36.0 (2023-08-10)

This release introduces chemical sequence similarity functionality.

### Features

* Added `sequenceChemSimilarity` function.

## 5.35.0 (2023-08-06)

Optimize with splitterAsFastaSimple returning ISeqSplitted allowing to speed up processing of
single character alphabets.

### Breaking changes

* SplitterFunc now returns `ISeqSplitted` instead of `string[]`.

### Features

* Add WebLogo property showPositionLabels.

## 5.34.1 (2023-08-01)

Patch release for a small fix for the Macromolecule cell renderer.

### Bug fixes

* GROK-13659: Bio | Tools: Fix MaxMonomerLength Macromolecule cell renderer.

## 5.34.0 (2023-07-21)

This release focuses on improving usability.

### Features

* Added `NotationConverter.getConverter()` getting a function to convert a single value.

### Breaking change

* Removed `NotationConverter.convertStringToHelm()`.
