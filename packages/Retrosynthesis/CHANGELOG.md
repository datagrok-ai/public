# Retrosynthesis changelog

## v.next

* core#537: The Retrosynthesis panel calls Chem asynchronously, so it no longer fails with "Cannot execute Chem:isSmarts synchronously" when it updates before Chem has loaded
* Docker: moved the aizynthfinder image onto Wolfi with a copied venv (zero reported CVEs) and pinned pyarrow below 26, which refused to import with NumPy 1.x and kept the worker from starting

## 1.2.0 (2026-11-27)

* Docker: moved the aizynthfinder image to Python 3.11 for pillow 13 and filelock 4.2 (both dropped 3.10) and removed the runtime-unused pip, whose vendored setuptools was flagged

## 1.1.1 (2026-11-03)

* Docker: Cleared reported CVEs — added `apt upgrade` for base-image OS packages and upgraded pip/setuptools/wheel in the build stage
* Docker: rebuilt the aizynthfinder image with patched dependencies (pillow 12, protobuf 5.29, wheel/jaraco.context via setuptools); dropped the unused jupyter GUI and route-distances extras, which removes torch, pytorch-lightning, mathjax and underscore

## 1.1.0 (2026-05-18)

* Demo fix

## 1.0.6 (2026-03-16)

* Re-calculate on config change
* Use celery for aizynthfinder
* Requests cancellation, widget debounce
* GROK-18930: Retrosynthesis: Loader in the property panel intrudes into the Descriptors tab
* Image build fixes

## 1.0.5 (2025-05-29)

* Ability to add results to workspace
* Ability to use user specific configuration

## 1.0.4 (2025-04-07)

* Removed Retrosynthesis function from top menu
* Some styles fixes

## 1.0.3 (2025-04-03)

* Adjusted container resources

## 1.0.2 (2025-04-01)

* Use multiprocessing.Manager to terminate concurrent requests.

## 1.0.1 (2025-03-31)

* Add ability to terminate concurrent requests.

## 1.0.0 (2025-03-29)

Application which works backward from a target molecule (the desired final product) to identify simpler,
commercially available starting materials and the synthetic reactions needed to reach the target.
