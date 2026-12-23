# SureChEMBL changelog

## 1.2.1 (WIP)

* Substructure and similarity search: The query's SMARTS or SMILES is written by Chem's engine in effect (`Chem:convertMolNotation`: Crux, or RDKit in RDKit mode) instead of RDKit.js through Chem's RDKit module, in both modes, after waiting for the engine to load (`Chem:getChemModule`); the query is read as Chem reads a molecule of unknown notation: one `get_mol` does not read (a SMARTS with query features) is read as a query (`get_qmol`), where the search failed before, and one read neither way raises an error naming it
* Docker: Moved the image onto Wolfi, carrying over only the PostgreSQL/RDKit conda env, the database and the entrypoint scripts from the Ubuntu 22.04 demo parent (zero reported CVEs); rebuilt the text indexes for the new glibc collation

## 1.2.0 (2026-11-27)

* Tests: The search tests are skipped, with the reason, when the server reports Grok Spawner switched off or unreachable instead of each waiting 20 minutes for a container that never starts
* Docker: Removed the unused `/opt/py27` data-prep env (stale pip/setuptools/wheel/certifi with no py2.7 upgrades) (VEX)

## 1.1.3 (2026-04-08)

* Chem: Smiles length limit

## 1.1.2 (2025-05-26)

* Some cache fixes

## 1.1.1 (2025-04-07)

* Adjusted container resources

## 1.0.0 (2025-03-10)

### Features

* Similarity search in locally deployed SureChEMBL database
* Substructure search in locally deployed SureChEMBL database
