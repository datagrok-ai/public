# SPR changelog

## 0.0.1 (WIP)

### Added
- Biacore T200 Control result files (`.blr`) open as sensorgrams: the native file of the instrument's control software, read in the browser (an OLE2 compound file, through `cfb`). Every cycle's curves go into the wide table and the reference-subtracted one into the sensorgram, with the analyte and the concentration the run recorded, so a `.blr` needs no layout workbook and is fitted on import. Concentrations are read in the unit the file states (`ConcUnit`); Benchling's allotropy, which other readers build on, labels them nanomolar whatever the file says.
- A measured Biacore T200 run as demo data (`files/demo-data/biacore-blr/`, CC BY 4.0, credited in `CREDITS.md`): 18 cycles of two peptide analytes against streptavidin, with their buffer blanks.
- Kinetic fitting on Crux: opening an aligned Biacore export (T200) fits every analyte's concentration series globally in a browser worker and opens a Kinetics view with ka, kd, KD and its 95% interval, Rmax, the QC status and why, and a per-cycle table. The fit is pyKinGenie's (1:1, mass transport, induced fit, heterogeneous ligand), ported to Rust in crux-core and bundled as a 3 MB wasm module.
- Fit Kinetics dialog (u2) on the sensorgram ribbon: model, fitted phases, shared Rmax, 95% intervals, the injection window and the cycles in the fit. Runs whose injection cannot be read off the data (single-cycle kinetics) ask for the window here.
- Attaching a layout re-fits at once when the Kinetics view is open, and otherwise marks the fit stale with a Re-fit button.
- X100 multi-cycle runs fit on import: the analyte injection is read off how the cycles differ (the capture, drift and regeneration around it are common to all cycles), and the regeneration is cut off.
- X100 single-cycle kinetics runs fit on import: the layout gives each cycle's injection concentrations, the injections are read off the flow spikes every cycle shares (a series of equal contact times), and pyKinGenie fits each cycle as one single-cycle run with one Rmax per analyte. The Fit Kinetics dialog lists the injections as start-end pairs.
- Fixed: an SCK layout mapped each concentration to its own cycle, one cycle off; each layout row is now one cycle with its injection concentrations.
- Double referencing: each cycle has a buffer blank of its analyte subtracted before the fit (Subtract blanks in the Fit Kinetics dialog; the Cycles table shows which blank).
- The fit stops where each analyte's strongest cycle has lost its bound analyte (5 % of its injection-end response) instead of at the regeneration: on X100 capture runs the surface settles below the baseline after that, which no binding model follows. Cycles with no response above the baseline after the injection stay out of the fit, and a KD over 10× the highest concentration reads as no binding. So does a fitted Rmax under 3× the fit's residual RMS: a ligand that shows only bulk shifts (a control aptamer in a single-cycle run) no longer gets a sub-nanomolar KD.
- The other binding models report their own parameters in the Kinetics table, in its units: the two sites' KD, ka and kd and site 1's share (heterogeneous ligand), kc and krev with the overall KD (induced fit), ktr (mass transport).
- Removed the `two_to_one` model, which the dialog offered as "Bivalent analyte". It is pyKinGenie's two-site
  model — one divalent *ligand* with two equivalent independent sites, not a bivalent analyte bridging two
  ligands — and with the physical response ratio it is mathematically identical to 1:1 Langmuir: the shipped
  wasm's `binding.simulate` returns the same curve for both to within 4e-16 of signal. Its only freedom beyond
  1:1 is an Rmax ratio with no physical reading for two identical sites, and the cooperativity term that would
  give the model content was never exposed. On simulated true bivalent-analyte data it fits no better than 1:1
  (residual RMSE 1.85 vs 0.28 for the real model) while reporting an apparent KD 11x off. A genuine bivalent
  analyte model (pyKinGenie 1.2.1 `bivalent_analyte`) is a separate port, not yet done.
- Sensorgram cells (Curves) in the Kinetics and Cycles tables: each analyte's cycles, or each cycle, measured and fitted.
- Sensorgrams are colored from light to dark blue: on the default blue-white-red scale a mid-range concentration was drawn white on white.
- Fixed: after a re-fit, the Cycles table's Sensorgram cells kept showing the previous fit.
- Fixed: closing a sensorgram while it was fitting also cancelled the fits of the other open sensorgrams.
- Fixed: `SPR:fitKinetics` with an injection start and end kept the detected injection steps and data end; the data end is now found for the given injection, and a single-cycle run, which one pair cannot describe, is refused.
- Fixed: `SPR:refitKinetics` was not registered, and failed on any table but a sensorgram. It now also re-fits from a Kinetics or Cycles table, and warns on other tables.
- Fixed: an X100 run opened without its layout drew every cycle in the same gray; it is colored by cycle until a layout gives the concentrations.
- Fixed: with an X100 file opened twice, a layout attached to the second sensorgram went to the first one's wide table.
- Fixed: `SPR:fitKinetics` ignored an injection start or end given alone; the missing one is now detected.
- The Biacore X100 demo runs are synthetic (`files/demo-data/biacore-x100/generate.py`).
- `CREDITS.md`: the pyKinGenie licence notice and the source of the Biacore T200 demo data.
- `SPR:fitKinetics` returns the per-analyte table for a sensorgram long table; BDD features under `bdd/`.

### Changed
- Views are named after the imported file.
- Built with the workspace toolchain (`grok build`, pnpm).

### Removed
- The Nelder–Mead per-cycle Langmuir fit (`src/kinetics/derive-langmuir.ts`, `heuristic-seed.ts`, `synthetic-generator.ts`), superseded by the Crux global fit.

### Added (earlier)
- Inline-sensorgram demo CSV at `files/demo-data/inline-sensorgram/inline-sensorgrams.csv` — 6 compounds shaped as a med-chem SAR table: `compound_id`, `name`, `smiles`, `target`, `analyte_conc_uM`, fitted kinetic scalars (`kd_nM`, `kon_M_s`, `koff_s`, `rmax_RU`, `t_half_s`, `chi2`, `fit_model`), and a synthetic sensorgram encoded as Curves `IFitChartData` JSON. Scalars are synthetic-but-plausible.
- `docs/registered-functions.md` — one-page registry of every Datagrok function this package exposes (5 entries: 2 checks, 2 file viewers, 1 file handler).

### Fixed
- **IMPORT-04** — X100 layout discovery now reports a structured `LayoutDiscoveryResult` with per-failure-mode warnings (no server path, list error, no XLSX siblings, no match) instead of silently returning null. Demo-data tests for MCK and SCK paths verified end-to-end on localhost.

### Changed
- Missing-concentration sentinel is now `NaN` end-to-end (was `0`). The previous zero-fill conflated "no layout merged" with "control well at 0 M" in the log-scale sensorgram view.
- Sensorgram color axis is now log only when all concentrations are positive — falls back to linear for Cycle coloring or when a zero baseline is present.
- Extracted `openSensorgramViews()` helper to dedupe the X100/T200 placeholder-view lifecycle and fix the placeholder leaking on the error path. `importBiacoreT200` drag-and-drop now catches parse errors and surfaces them as `grok.shell.warning` like the file-viewer paths.
- New `parsers/constants.ts` and `parsers/utils.ts` collect repeated string literals and the duplicated first-line extractor. Dropped the unused `cycleNum` field from `LayoutMetadata`.

### Removed
- `src/tests/visualization-test.ts` — both tests were `expect(true, true)` placeholders for a viewer that has been live since v1.0.
