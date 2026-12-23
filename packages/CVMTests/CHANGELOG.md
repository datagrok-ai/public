# CVM Tests changelog

## v.next

* core#2959: Files: Added `Files: OpenFile` 'Open nc': a NetCDF file opens as the list of its variables
* Tests: Added `Scripts: <language> calculated columns` for Python, R, Node.js, Octave and Julia (a failed row stays empty and is recalculated, the error value and error column, stop on error) and `Scripts: NodeJS kernels` (a failed script leaves its kernel to the next call), moved from the Core `ddt` tests so those run without script kernels

## 1.6.0 (2026-11-27)

* Tests: Cut about two minutes from the suite. `jsCvmCancel` now reports progress while it waits, so a cancel frees the single-task Node worker instead of leaving it asleep for the rest of the minute (the next test, `meta.server alias`, waited 55s for it), and `Cancellation` cancels on the first progress report instead of after a fixed 5s; the node worker benchmark runs before `Celery: node worker`, so its cold start is the container's first start; `Proxy WebSocket` runs before the test that stops its container; `Env: reuse existing environment` shares the pip-only environment
* Tests: Gave `Files: OpenFile` `Open big csv` the 120s budget its sibling has for the same 574k-row file; it timed out at the 30s default on CI
* Docker: Removed pip, setuptools and wheel from the cvmtests-docker-test1 and -test2 images and raised Werkzeug to 3.1.9, so they have no known CVEs
* Tests: Raised the first `Celery: datagrok-celery-task` call to 15 min. On CI the cold start builds the worker image and overran the 300s budget, which timed out that case and took the other thirteen with it; the stand now allows 20 min for the container to reach STARTED
* GROK-20642: Tests: `Docker`'s `Proxy WebSocket` now waits for the container to answer before opening the socket — `run(id, true)` returns when the platform marks it started, which is earlier than the app inside binding its port, so the proxy failed with `Connection refused, errno = 111` on a loaded stand
* GROK-20642: Tests: Gave the per-language `Escaping` test a 180s budget (it makes one server round-trip per string against the 30s default) and raised the first test of each language category to 300s, since it pays the kernel cold start while the rest of the suite loads the same stand
* Tests: Fixed the container-start flakes — `Docker`'s `before()` no longer awaits a start over the framework's fixed 100s budget (which failed the whole category), and `Proxy WebSocket`, `Get response: On demand` and the first Celery call in each worker category now get budgets that cover a cold start instead of reporting EXECUTION TIMEOUT on one still in progress
* Tests: `Docker` no longer asks the server to stop a container in the `error` state — `DockerRouter.stop` answers 400 there, which failed the category's `before()` and took all four tests with it; the following `run` clears the error anyway. Stop/start failures now report the container name and status instead of the opaque response body (previously logged as just `null`).
* Tests: annotated API-only tests (scripts, celery, docker, files) with `node: true` — `grok test` now runs them headless in Node; the WebSocket proxy, project/table-view, client-cache, and Parquet-dataframe tests stay in the browser
* GROK-20452: Added `queue/container.json` (`on_demand: true`, mirrors the python celery config) — the auto-generated node-worker container now lazy-starts on first call, which the `Cold start` benchmark relies on (it stops the container and expects the platform to revive it)

* Tests: Added `Celery: node worker` suite — JS queue functions (`meta.queue` / `meta.server`) executed server-side in the celery Node worker: scalar/string/dataframe round-trips, error propagation, progress, cancellation, dapi token pass-through, and a custom `dockerfiles/node-worker` container
* Tests: Celery node worker — added `DataFrame binary fidelity` (`jsCvmDataframeTypes`): the d42 binary transfer preserves int/float/string/bool/datetime column types and column tags round-trip

* Tests: env scripts now declare `#meta.timeout: 600` (the 300s server exec default fired at ~318s under merged-stage load) and env-test client budgets sit above it at 660s — real hangs still surface, a busy stand doesn't flake
* GROK-20445: Env tests: dropped the obsolete `numpy < 2` assertion (base env now resolves numpy-2-native pyarrow); made the two DG-idiom nodejs scripts (Column list, Lines count) runtime-agnostic until the Node js-api runtime lands on master
* Scripts: Migrated nodejs test scripts to the js-api (`grok`/`DG` globals); dataframe-js/axios are no longer injected into nodejs scripts (breaking — legacy scripts must `require()` them explicitly or move to `DG.DataFrame`)

* Tests: fixed Docker tests — the container-name filter never matched. Platform registers package containers as `kebab(package.name)-<dockerfileFolder>` (`cvm-tests-cvmtests-docker-test1/2`); the test queried `cvmtests-Cvmtests-...`, so `before()` got `undefined` and all 5 Docker tests failed. Also added a clear not-found error instead of a cryptic undefined cascade.
* Tests: fixed `Column list` script tests — JS `column_list` input is a name array (`string[]`), so use `cols[0]` not `cols.toList()[0]`; Grok script now `DeleteColumns(df, Named([cols.first]))` — a runtime list value isn't coerced to a column filter (only parse-time list literals are), so the prior `DeleteColumns(df, [cols.first])` threw `Class 'List' has no instance method 'makePredicate'`. Wrapping in `Named(...)` builds the predicate explicitly.
* Docker: cvmtests-docker-test2 — raised Quart (>=0.20) and Werkzeug (>=3.1.6) floors to clear their CVEs (VEX)

## 1.5.1 (2026-07-08)

* Security: rebuilt `cvmtests-docker-test1` (`python:3.12-alpine`) and `cvmtests-docker-test2` (`python:3.11-alpine`) on current bases (+ `apk upgrade`, refreshed pip/setuptools/wheel) to clear base-OS CVEs (expat/krb5/openssl/musl) and stale Python tooling.
* Added datagrok-celery-task integration tests via the python/ celery worker

# 1.4.0 (28-07-2025)

* Dependency: datagarok-api >= 1.26.0*

# 1.2.0

* Test fixes
* Dependency: datagarok-api >= 1.24.0*

# 1.1.1

* Test fixes

# 1.1.0

* Version bump

# 1.0.10 (WIP)

* Skip some tests, dependencies bump

# 1.0.9

* Fixed scripting tests. Added test for int columns

## 1.0.6 (WIP)
