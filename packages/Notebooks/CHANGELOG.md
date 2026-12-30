# Notebooks changelog

## v.next

* core#2970: The editor stops reconnecting to a kernel the container no longer has, and closes its kernel connection with the view
* core#2573: Opening a deleted or inaccessible notebook says so instead of failing on an undefined notebook
* core#2562: A failed notebook conversion reports the HTTP status and the response body instead of an empty error
* core#1694: Docker: Raised nginx-mainline in the Jupyter image to 1.31.9 or later (nginx2root, CVE-2026-123007)
* Docker: Fixed the Jupyter image build: the image takes the protobuf runtime that its cld3 bindings were built against
* [public#4772](https://github.com/datagrok-ai/public/issues/4772): Restart kernel and run all does not run the cells
* [public#4773](https://github.com/datagrok-ai/public/issues/4773): Paste cell and Open as script toolbar icons do nothing
* [public#4779](https://github.com/datagrok-ai/public/issues/4779): Minor UI issues (tab name, file name, Restart dialog, + tooltip)
* [public#4790](https://github.com/datagrok-ai/public/issues/4790): Open as script names the script after the internal notebook name
* [public#4766](https://github.com/datagrok-ai/public/issues/4766): Pressing EDIT saved the notebook to the server
* [public#4768](https://github.com/datagrok-ai/public/issues/4768): Editor changes are saved to the server without Save
* [public#4769](https://github.com/datagrok-ai/public/issues/4769): Closing the editor tab loses unsaved changes without asking
* Editor: Replaced the iframe with JupyterLab running in the page, its styles scoped to the editor
* [public#4775](https://github.com/datagrok-ai/public/issues/4775): After A in command mode, the next command keys are typed into the new cell
* [public#4778](https://github.com/datagrok-ai/public/issues/4778): LaTeX formulas in Markdown cells are not rendered in the editor
* [public#4780](https://github.com/datagrok-ai/public/issues/4780): Clicking into a cell does not make it active, so toolbar actions hit another cell

## 1.8.1 (2026-11-30)

* Fixed old notebooks failing with `AttributeError` on `api.download_table` and other pre-0.1.0 `datagrok-api` calls

## 1.8.0 (2026-11-30)

* The npm package no longer includes the `bdd` test folder

## 1.7.0 (2026-11-27)

* Added the `@DATAGROK_API_URL` placeholder for the server API URL
* [public#4660](https://github.com/datagrok-ai/public/issues/4660): Fixed the session token being shown when a notebook is opened and in cell outputs

## 1.6.5 (2026-11-23)

* Notebooks: A notebook view now opens at once and shows a loader with a message while the Jupyter container starts, then renders in place; a failed start is reported in the view with a Retry button instead of an empty view
* Dependencies: Restored the security floors the pnpm migration dropped for the @jupyterlab 2.x chain (url-parse 1.5.10, marked 4.3.0, sanitize-html 2.18, codemirror 5.65), now also in effect for the workspace build through pnpm-workspace.yaml `overrides`; the bundle no longer ships url-parse 1.4.7 (GHSA-hgjh-723h-mx2j, critical), marked 0.8.2, sanitize-html 1.20.1 with postcss 7, or codemirror 5.53
* Docker: Moved the jupyter-notebook image from Ubuntu onto Wolfi (TeX Live, pandoc 3.13, antiword and gnuplot installed from upstream; moment 2.31.0 in the nbclassic static files)
* Container: Fixed the PDF export of a notebook failing in LaTeX: the hide-input-pdf template's license header used HTML-template comments, which reached the .tex file
* [public#4535](https://github.com/datagrok-ai/public/issues/4535): Notebooks: Jupyter editor opens unstyled, dist/styles/jupyter-styles.css returns 404

## 1.6.4 (2026-11-03)

* Docker: rebuilt the jupyter-notebook image with patched dependencies (underscore 1.13.8 in the nbclassic static files)
* Container: Fixed script environments failing to build when a conda package has a non-PEP 440 version (tzdata 2026e)
* GROK-20991: Fixed the package failing to load since the rspack migration (CodeMirror is not defined, process is not defined), so no notebook could be opened
* Notebooks: Read the session token from `grok.dapi.token` instead of the `auth` cookie, which is now HttpOnly
* GROK-20477: Guard mountNotebook against a null iframe browsing context and defer to the 'load' handler
* GROK-20611: Notebooks: Fixed glitchy context panel width resizing when a notebook view is open 

## 1.6.3 (2026-07-13)

* GROK-18695: Security overrides for url-parse/marked/sanitize-html/codemirror (npm audit prod vulnerabilities 25 -> 0); added a marked default-export shim for @jupyterlab/rendermime 2.x
* GROK-18695: jupyter-notebook container: Moved to python 3.11 and raised security floors (mlflow 3.x, torch 2.13 cpu, tensorflow 2.20+/keras 3, jupyter-server 2.20, nltk 3.9.4, pillow 12.2, urllib3 2.7, and the transitive VEX floors) to clear all fixable CRITICAL/HIGH CVEs
* Moved the Notebooks Playwright E2E suite into the package (playwright/); helpers from @datagrok-libraries/test/src/playwright
* jupyter-notebook container: Migrated to `datagrok-api==0.1.0` (resource-based `api.tables.download`/`upload`); updated "Open as script" parser accordingly

## 1.6.2 (2026-06-16)

* GROK-20225: Fixed HTML preview 404 by exposing only the nginx port (8090) so the proxy reaches `grok_helper`

## 1.6.1 (2026-06-13)

* GROK-19204: Fixed notebook editor losing all cell data when switching tabs
* jupyter-notebook container: Pinned `datagrok-api==0.0.7` to keep notebook boilerplate working

## 1.6.0 (2026-06-12)

* jupyter-notebook container: Merged the datagrok/jupyter_notebook base image build into the package Dockerfile, making it self-contained (no dependency on the separately built base image)

## 1.4.0 (2025-07-28)

Bug fixes, datagarok-api >= 1.26.0*

## 1.3.0 (2025-04-08)

Bug fixes, Docker container with jupyter_notebook server

## 1.2.0 (2024-10-28)

Fixed corrupted styles for the platform that used to appear after opening a notebook.

## 1.0.1 (2023-07-24)

Initial release of notebooks package

*Dependency: datagarok-api >= 1.0.0*

### Features

Package implements the [Jupyter Notebooks](https://jupyter.org/) integration.
