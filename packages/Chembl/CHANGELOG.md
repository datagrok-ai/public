# ChEMBL changelog

## 37.2.0 (2026-12-01)

* Settings: Added a settings editor (the package's Settings pane) that chooses the database behind the connections, for ChEMBL (`Chembl`, `ChemblSql`) and for UniChem (`Unichem`): your own database, given by server (`host` or `host:port`) and database name, with links to the connections for editing credentials, or the Datagrok demo database at db.datagrok.ai, with a warning that the queries then leave your instance. ChEMBL defaults to its own database, the package's container; UniChem keeps db.datagrok.ai, as there is no UniChem container. SAVE updates the deployed connections, and the package applies the settings again at startup for a user who can edit the connections, since a package publish writes the connections anew
* Settings: On a platform without the fix of core#1923, saving renames the `Chembl` connection to `Chembl_1`; the editor warns about it

## 37.1.1 (2026-12-01)

* Substructure Search (Internal) and Similarity Search (Internal) panels: The query's SMARTS or SMILES is written by Chem's engine in effect (`Chem:convertMolNotation`: Crux, or RDKit in RDKit mode) instead of RDKit.js through Chem's RDKit module, in both modes, after waiting for the engine to load (`Chem:getChemModule`); the query is read as Chem reads a molecule of unknown notation: one `get_mol` does not read (a SMARTS with query features) is read as a query (`get_qmol`), where the search failed before, and one read neither way raises an error naming it
* Chembl molregno: Waits for Chem's engine (`Chem:getChemModule`) before converting the molecules to canonical SMILES: the conversion is synchronous, and gave RDKit's SMILES while Crux was still loading

## 37.1.0 (2026-11-30)

* Tests: The tests of the ChEMBL database are skipped, with the reason, when the connection points at the container and the server reports Grok Spawner switched off or unreachable, instead of each query hanging until its test times out
* [core#860](https://github.com/datagrok-ai/core/issues/860): DB Explorer: Fixed an error when expanding the Links pane for a ChEMBL entry whose query columns carry no DbColumn tags
* Chembl: Enrichments: Fixed the "Add assay info" and "Add alerts" samples, which named columns ChEMBL does not have (the organism of an assay is `assay_organism`, and `set_name` belongs to `structural_alert_sets`), and added a test that applies every shipped enrichment
* Chembl: Replaced the FRAC classification searches, broken since ChEMBL 36 flattened `frac_classification`, with `AtcClassification` and `AtcClassificationWithSubstructure`: four WHO ATC levels, each with choices depending on the level above
* Chembl: Fixed the container never becoming healthy on a Docker host where the spawner attaches it to two networks

## 37.0.0 (2026-08-31)

* Chembl: Replaced the db.datagrok.ai demo database with a package-owned Docker container built on `datagrok/demo_db_chembl`
* Chembl: Versioned the package after the ChEMBL release it ships — ChEMBL 37 is 37.0.0

## 1.4.12 (2026-03-16)

* Chembl: Add descriptions to all queries
* Chembl: Fix validation
* Chembl: Enrichments: Added samples
* GROK-19836: UI: Demo: Chem: Database Queries: Structure is cut

## 1.4.11 (2025-01-06)

* Migrated tags to roles
* Add descriptions to all queries
* Fix validation

## 1.4.10 (2025-12-31)

* Update db-explorer library version

## 1.4.7 (2025-12-11)

* In place registration of regexp detectors for semantic types in DBExplorer integration

## 1.4.6 (2025-10-16)

* Lazy loaded DBExplorer in Chembl package

## 1.4.3 (2025-04-01)

* Fixed MolregnoInfo panel

## 1.4.2 (2025-03-31)

* Fixed error in demo when result is null

## 1.4.1 (2025-03-29)

* Correct help display in Database Queries demo

## 1.4.0 (2025-03-29)

* Datagrok api >= 1.25.0

## 1.3.0 (2025-03-25)

* Updated chemical databases demo

## 1.2.3 (2025-03-17)

* Showing update indicator in context panel when waiting for request

## 1.2.2 (2025-01-16)

* Fixed 'Compound Names' query

## 1.2.1 (2024-12-26)

* Moved Chemical Databases demo to Chembl package from Chem

## 1.1.6 (2024-12-06)

* Add Search integrated queries

## 1.1.5 (2024-10-23)

Remove dual function initialization

## 1.1.4 (2024-10-03)

Improve search integrated queries

## 1.1.3 (2024-09-27)

PowerSearch features

## 1.1.2 (2024-09-25)

Handle missing chembl connection.

## 1.1.1 (2024-09-25)

Database explorer for ChEMBL database.

## 1.0.38 (2024-07-22)

* Fixed 'Pattern Similarity With Threshold' query name

## 1.0.37 (2024-06-12)

* Updated datagrok api dependency

## 1.0.36 (2024-05-07)

### Bug fixes

* Return ChemblId instead of molregno in substructure and similarity search

## 1.0.35 (2023-11-29)

### Features

* Added script for converting list of names to smiles
