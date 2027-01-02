# Clinical Case changelog

## v.next

* core#3514: Questionnaires: The chi-square p-value of categorical questions is p, not 1 - p, counts every group and works for any split; empty numeric results stay out of the t-test and ANOVA
* core#3514: AE Risk Assessment: Adverse events with equal rates in both arms get p = 1, not 0
* core#3457: Patient profile, Visits: A treatment without a dose no longer shows -2147483648 or 2.68e-34 as the dose
* core#2572: Questionnaires: Fixed the context panel error when the view opens before a question is selected
* core#2589: Fixed the 'AESTDY_CALCULATED already exists' error when a study is opened again while its validation is still running
* core#2964: AE Browser: Fixed the error opening the view for a study with supplemental domains (suppae, supplb, ...)
* core#2673: Visits: Shows the missing treatment arm column in DM instead of crashing
* core#2961: Questionnaires: Shows an empty p-value instead of failing when a group has a single result
* core#2951: Validation: Shows 'Validation in progress' or the validation failure instead of crashing, and opens the results when they are ready
* core#3006: Validation: A failed validation shows a Retry button; a corrupt cached result is removed so that Retry validates again

## 1.5.0 (2026-11-27)

* Docker: Rebuilt the clinical-case image on Wolfi (multi-stage, no pip or build tools in the final image) to clear the Debian CVEs; the worker starts with default queue and host names when TASK_QUEUE_NAME/CELERY_HOSTNAME are unset
* Docker: Fixed the check_health task: CDISC CORE 1.0.0 has a `version` command, not a `--version` option

## 1.4.2 (2026-11-03)

* [public#4476](https://github.com/datagrok-ai/public/issues/4476): ClinicalCase: Import study... on the start page closes the app unless the tree node was expanded
* Docker: Rebuilt the clinical-case image with patched dependencies (cryptography 48.0.1+, redis 4.5.4+); the 1.4.1 image was never pushed
* App: The landing header is u2's `AppHeader` (moved out of `@datagrok-libraries/utils`): the same icon, bullets and Learn more
* [core#993](https://github.com/datagrok-ai/core/issues/993): Timelines: Fixed an error when no event domain is selected or available
* GROK-20800: Adverse events: Fixed the treatment-arm legend sizing — it fills its container and wraps horizontally

## 1.4.1 (2026-07-13)

* GROK-18695: Forced echarts >= 6.1.0 (XSS fix), d3-color >= 3.1.0 (ReDoS fix), and uuid >= 11.1.1 under exceljs via npm overrides
* Docker: Raised security floors for cryptography (>=48.0.1) and redis (>=4.5.4) (VEX)
* GROK-19985: Validation: Throw a clear error when the clinical-case container is unavailable instead of the platform-level NoSuchMethodError

## 1.4.0 (2026-03-16)

* xpt file handler + linter fixes
* GROK-19146: File input: Ability to select directory
* Validation using CDISC core engine
* Ability to show/hide validation errors
* Import study view
* Open domains from tree
* Columns descriptions (extracted from define.xml)

## 1.3.3 (2025-10-20)

* GROK-19038: Clinical case: Invalid argument error for study

## 1.3.2 (2025-04-01)

* Modified application initial view

## 1.3.1 (2025-03-31)

### Bug fixes

* GROK-17804: Apps: Clinical case: Run error: "properties of undefined (reading 'initCompleted')"

## 1.3.0 (2025-03-31)

* Dependency: datgarok-api >= 1.25.0

## 1.0.8 (2024-07-24)

* Dependency: datgarok-api >= 1.20.0

## 1.0.7 (2024-02-12)

### Bug fixes

* AE Risk Assessment: removed lines titles from scatter plot

## 1.0.6 (2024-02-07)

### Bug fixes

* Timelines viewer not opening

## 1.0.5 (2024-02-07)

### Features

Provides tools for exploration of clinical data represented in [SDTM](https://www.cdisc.org/standards/foundational/sdtm) format.

* Study summary
* Subjects events flow in time
* Individual subject's profile
* Adverse events summary and adverse events browser
* Laboratory (results summary, Hy's law plot, baseline/endpoint plot, boxplots)
* Kaplan-Meier curves and covariates analysis
* Biomarkers distributions
* Biomarkers correlation matrixes
