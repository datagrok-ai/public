# Lib Tests changelog

## 1.10.1 (2026-11-30)

* Maintenance release: Deps updated

## 1.10.0 (2026-11-27)

* Maintenance release: build toolchain and dependency updates
* Dependencies: Pinned `uuid` to ^11.1.1 through `overrides`, so the `uuid` 8.3.2 that exceljs 4.4.0 brings is no longer resolved (GHSA-w5hq-g745-h8pq)
* GROK-21090: Model Hub: Fixed an error rendering the icon of model functions that don't belong to a package

## 1.9.8 (2026-09-23)

* Added webcomponents-vue ribbon service test suites (core, service, elements, components)
* Arrow: Added round-trip regression tests for null int, float and datetime values

## 1.9.7 (2026-08-07)

* Fixed worker fitting tests in CI builds: deterministic chunk ids keep the fitting-worker chunk name free of `node_modules`, which the server refuses to serve

## 1.9.6 (2026-08-07)

* Added a virtual-time test suite for the webcomponents ViewerHost

## 1.9.2 (2026-06-04)

- Tests for funcCall file-input save/load and named `pipelineValidator` outputs

## 1.8.0 (2025-03-19)

- Release for 1.27.0

## 1.7.8 (2025-07-28)

- Release for 1.26.0

## 1.7.0 (2025-03-30)

- Release for 1.25.0

## 1.5.0 (2025-02-19)

- Release for 1.24.0

## 1.4.3 (2025-01-29)

- Deps update

## 1.4.2 (2025-01-07)

- Updated tests for synchronouy RFV

## 1.4.1 (2024-12-25)

- Release for 1.23.0

## 1.3.0 (2024-09-05)

- Release for 1.21.0

## 1.3.0-rc (2024-09-04)

- Preparing 1.21.0 release

## 1.2.0 (2024-06-12)

- Added tests for ComputeAPI

## 1.1.3 (2024-05-09)

- Deps update (compute-utils v.1.33.5)

## 1.1.2 (2024-05-08)

- Added author
- Deps update

## 1.1.0 (2024-05-06)

- Added tests for CompoisitionPipeline
- Fixed old tests
