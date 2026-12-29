# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in the SPR package. Repo-wide and packages-wide conventions live in the parent `CLAUDE.md` files — only SPR-specific rules and context are below.

## Purpose

SPR ingests Surface Plasmon Resonance files from Biacore instruments (X100 CSV, T200 TXT, and the T200 Control software's own binary `.blr` result file) and renders interactive sensorgrams in Datagrok. The user drag-and-drops or opens an export file; the package detects the format from content, parses it into long- and wide-format DataFrames, and attaches a concentration-colored scatter plot. There is no app view or wizard — the package is a set of fileViewer / fileHandler registrations that activate on the right files.

Auth / credentials: none. Operates entirely on local file content.

## Architecture

- **`src/package.ts`** — entry point. All public functions are static methods on `SPRPackage`, registered via `@grok.decorators.func`, `@grok.decorators.fileViewer`, and `@grok.decorators.fileHandler`. The two patterns paired together (`checkIs*` + `previewBiacore*` / `importBiacore*`) are the package's whole public surface.
- **`src/parsers/x100-parser.ts`** — `isX100Content(content)` (first-line regex, ASCII-tolerant, handles CR-only Mac line endings) and `parseX100Content(content)` → `{longDf, wideDf, cycleNumbers}`. Long-format Concentration/Analyte are pre-allocated empty — populated later by `mergeLayoutMetadata`.
- **`src/parsers/t200-parser.ts`** — same shape as x100-parser. T200 headers embed analyte + concentration directly, so the long-format DataFrame is fully populated from headers alone — no layout merge needed.
- **`src/parsers/blr-parser.ts`** — `isBlrBytes(bytes)` (the OLE2 signature) and `parseBlrContent(bytes)` → `{longDf, wideDf, cycleNumbers}`, the same shape as the text parsers but from bytes. A `.blr` is an OLE2 compound file, read with `cfb`: `FileTag` gives `ConcUnit`, each `_Cycle N/_Window 1/_Curve K/\u0003Keywords` the flow cell, analyte and concentration, and the curve itself is either `Segment M` streams (equally spaced) or `XYData` (explicit times, used by the subtracted pair). The subtracted curve (`Fc` like `4-3`) is the cycle's sensorgram; every curve also goes into the wide table under an X100 column name. Needs no layout workbook.
- **`src/parsers/layout-reader.ts`** — three exports: `discoverLayoutFile(file)` (returns a structured `LayoutDiscoveryResult` with the folder path, the XLSX siblings it considered, and any `grok.dapi.files.list` error — preferring stem-matched `<stem>_layout.xlsx` first, falling back to any XLSX containing 'layout'), `readLayoutXlsx(bytes)` (auto-detects MCK vs SCK format), `mergeLayoutMetadata(longDf, wideDf, metadata, cycleNumbers)` (writes Concentration/Analyte into the long DF and as tags on Y columns of the wide DF). ExcelJS is loaded lazily from the platform: `await DG.Utils.loadJsCss(['/js/common/exceljs.min.js'])` then `(window as any).ExcelJS`.
- **`src/parsers/types.ts`** — shared interfaces. `CycleData`, `ParsedSensorgram`, `LayoutMetadata`. Read first when picking up parser work.
- **`src/sensorgram-viewer.ts`** — `attachSensorgram(tv)` is the single public viewer helper: docks a Datagrok scatter plot configured for log-scale concentration coloring, falls back to Cycle coloring when Concentration data is missing or all-zero. Always reuse this — never construct scatter plot configs inline.

### File-entry pattern

Two distinct registrations per format, both required for full coverage:

| Registration | Trigger | Receives | Discovery |
|---|---|---|---|
| `@grok.decorators.fileViewer` | Alt-O / file-share browsing | `DG.FileInfo` (with `fullPath`) | Can call `discoverLayoutFile()` to find sibling XLSX |
| `@grok.decorators.fileHandler` | Drag-and-drop | `string` content only, no path | Cannot discover sibling files |

Both branches end the same way: `parse* → grok.shell.addTableView(longDf) → attachSensorgram(tv) → grok.shell.addTableView(wideDf)`. Keep that flow consistent across new format support.

X100 has only a fileViewer registered, intentionally — registering a CSV fileHandler conflicts with the platform's built-in CSV handler. See "Known gaps" below.

## Glossary

| Concept | Code type / location | Meaning |
|---|---|---|
| Sensorgram | `attachSensorgram` output | Response (RU) over Time (s), one curve per cycle |
| Cycle | `Cycle` column, `CycleData.cycleNum` | One injection in a multi-injection run. Cycle numbers are preserved as-emitted by the instrument — never renumber. |
| Cycle 1 (baseline) | first entry of `cycleNumbers` | MCK startup cycle, absent from its layout: rows map from cycle 2. A layout with a row per cycle (SCK) maps from cycle 1 — `mergeLayoutMetadata` decides by the row count. |
| Injection window | `InjectionWindow`, `detectInjectionWindow` (`src/kinetics/injection-window.ts`) | When the analyte flows (start, end) and where the regeneration cut is. T200 exports are aligned (start 0); X100 MCK cycles are read by cycle contrast; SCK runs (`injections`, one per layout concentration) by the flow spikes all cycles share. |
| Blank (double referencing) | `CycleStatus 'blank'`, `buildFitInput(…, subtractBlanks)` | A zero-concentration cycle of an analyte; subtracted from that analyte's cycles before the fit. |
| Flow cell (Fc) | `flowCell` (`'2-1'`) | Sensor channel pair from a Biacore X100. Embedded in X100 column headers (`Cycle=N_Fc=2-1_X`); set as a tag on the long DF. |
| RU | `responseCol` units tag | Response Units. Y-axis of every sensorgram. |
| MCK | `parseMckLayout` | Multi-Cycle Kinetics. X100 layout XLSX format: no header, columns A=analyte D=concentration, one row per cycle. |
| SCK | `parseSckLayout` | Single-Cycle Kinetics: one cycle injects N rising concentrations. X100 layout XLSX format: row 1 says "SCK", header row contains "Conc" cells; each data row is one cycle, its N concentrations its `steps` (long-DF tag `spr.injectionSteps`). |
| Long format | `longDf` | One row per (cycle, time-point). Columns: Time, Response, Cycle, Concentration, Analyte. **This is the canonical visualization input.** |
| Wide format | `wideDf` | Original column layout from the instrument export. For raw inspection / debugging. Concentration + analyte are stored as column *tags* on the Y columns, not as data. |
| X100 vs T200 | parsers | Different Biacore instruments with different export formats. T200 embeds metadata in headers; X100 needs a sidecar layout XLSX. |
| `.blr` | `blr-parser.ts` | The T200 Control software's own result file: an OLE2 compound file holding every cycle's curves, its keywords (analyte, concentration, flow cell) and its event log. Not an export — nothing is written in text. |
| `ConcUnit` | `blr-parser.ts`, `FileTag` stream | The unit a `.blr`'s `Sample_N_Conc#` values are in (`µM`, `nM`, ...), stated once per file; the parser converts to molar with it. A unit that is not molar (`mg/ml`), or a missing one, is never read as molar: the values stay as written, the long DF is tagged with that unit (or none), and the import warns. Benchling's allotropy, which Crux and other readers build on, hard-codes nanomolar and never reads it — do not use Crux's `.blr` concentrations as an oracle. |

## Conventions specific to this package

- **Long-format DataFrame is the visualization contract.** Anything that consumes parsed data should consume the long DF and expect the columns above. Never read the wide DF for plotting.
- **Cycle numbering is verbatim.** Detection / parse code preserves the cycle numbers the instrument emitted (including non-contiguous gaps). Don't renumber, don't densify.
- **Detection is content-based, never extension-based.** New format support adds a `checkIs*` regex on the first line plus an explicit `fileViewerCheck`. Extensions are reused (`csv`, `txt`) and disambiguated by the check function. `.blr` is the exception that proves it: the extension is Biacore's own, so the viewer is registered on it alone, and `isBlrBytes` guards the parse instead. A binary format gets no `fileHandler` either — drag-and-drop hands the handler a string.
- **Encoding tolerance is required.** Biacore X100 files arrive as classic-Mac CR-only or CRLF; T200 is ISO-8859-1. Detection regexes must be ASCII-only; parsers normalize CR/CRLF → LF before splitting.
- **`fileViewer` returns a placeholder view that closes itself** after `grok.shell.addTableView` opens the real views. Look at `previewBiacoreX100` for the pattern — don't return the data view directly.
- **ExcelJS is platform-provided, lazy-loaded** via `DG.Utils.loadJsCss(['/js/common/exceljs.min.js'])` and accessed as `(window as any).ExcelJS`. It is also declared as a webpack external (`'exceljs': 'ExcelJS'`). Don't `npm install exceljs`.
- **`detectors.js` exists but is empty.** SPR uses content-based file detection inside the parsers, not platform sem-type detectors. Leave the empty `SPRPackageDetectors` stub alone unless adding actual sem-type detection.
- **Demo fixtures live in `files/demo-data/`** under per-instrument subfolders (`biacore-x100/`, `biacore-t200/`, `biacore-blr/`). They map to `System:AppData/SPR/demo-data/...` at runtime and are the inputs every parser test depends on.

## Known gaps

- **IMPORT-01** — X100 drag-and-drop is intentionally missing because registering a CSV `fileHandler` conflicts with the platform's built-in CSV handler. Any future X100 drag-and-drop support needs a different mechanism (custom extension, wrapper format, or platform coordination).
