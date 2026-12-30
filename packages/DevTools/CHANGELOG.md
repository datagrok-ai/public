# Dev Tools changelog

## v.next

* core#3130: Signature Editor: Fixed editing a cell in the parameters grid failing on a renamed parameter, ignoring edits of the first one, and misplacing a parameter added to a script with captioned inputs
* core#2389: Test manager: A package whose tests fail to load shows the error and can be expanded again, instead of loading forever
* [core#1892](https://github.com/datagrok-ai/core/issues/1892): Test manager: Fixed the Tests details panel failing to open after an unhandled exception on a node with no results of its own

## 1.8.0 (2026-11-27)

* core#1291: Scripts: Signature Editor removes parameter defaults and options and renames the script without any changes
* Test Manager: Fixed the search box throwing on regular-expression characters such as "(" or "["; it now matches the typed text
* Test Manager: Fixed "Column 'package' not found" after running tests of a package built with an older test library
* GROK-21071: Fill the unhandled-exception results row by column name
* Scripts: Fixed the Signature Editor icon missing from a script view opened before the package started, or whose editor was built a moment after the view opened
* GROK-20621: Scripts: Error on adding a tag in the Signature Editor
* GROK-20620: Scripts: SAVE stays permanently disabled after editing a script via the Signature Editor
* GROK-20061: Scripts: Opening the Signature Editor duplicates the header of the script and throws errors
* GROK-20649: Scripts: Ribbon panel disappears when switching between tabs (Layout, Debug)
* GROK-20650: Scripts: Parameters: Incorrect style applied to the question mark on the Context Panel

## 1.7.2 (2026-07-12)

* GROK-18695: Updated npm dependencies to clear reported vulnerabilities

## 1.6.4 (2025-10-16)

* Core: Projects: Fixed data-sync projects from scripts fail

## 1.5.1 (2025-27-01)

### Bug fixes

* Build fix

## 1.3.47 (2024-09-02)

### Features

* Update package according js-api updates

## 1.3.46 (2024-06-26)

### Bug Fixes

* TM: init compute package

## 1.3.45 (2024-06-17)

### Bug fixes

* Core tests compatibility fix

## 1.3.43 (2024-04-02)

### Bug fixes

* TM: Fix error on selection non-executed test, Invalid argument (index): null

## 1.3.42 (2024-01-24)

*Dependency: datagarok-api >= 1.17.3*

### Bug Fixes

* TM: Copy URL link fix
* TM: Filter condition fix (bug with test name)
* TM: history grid style
* UI: Fix all ui inputs
* Script Editor: Fixed 'read properties of undefined (reading 'getDoc')'

### Features

* TM: category & package status
* TM: last failure/success
* GROK-14439: Save test console logs
* GROK-14063: Integrate dart tests

## 1.3.41 (2023-11-14)

*Dependency: datagarok-api >= 1.17.3*

### Bug Fixes

* Links fixed
* Dart test in TM

### Features

* TM: copy URL option
* TM: Run force option
* TM: Routing

## 1.3.40 (2023-09-20)

*Dependency: datagarok-api >= 1.16.6*

### Bug Fixes

* GROK-13970 DevTools: Run option in Dev panel does not work

## 1.3.39 (2023-08-30)

*Dependency: datagarok-api >= 1.16.0*

### Features

* GROK-13583: TM: save state
* GROK-13850: TM: improve hierarchy

## 1.3.38 (2023-07-20)

*Dependency: datagarok-api >= 1.16.0*

### Features

* GROK-13265: Core: Inspector: ability to add custom inspector panels
* GROK-13293: DevTools: Copy names in TM
* GROK-13342: Resurrect test tracking system
* GROK-12613: Signature editor refactoring

### Bug Fixes

* GROK-13232: Test Manager: bugs
* DevTools: Fix result df for different tests outputs
* GROK-13135 Databases: Cannot read properties of null
