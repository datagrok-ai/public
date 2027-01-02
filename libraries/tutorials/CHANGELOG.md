# tutorials changelog

## v.next

* core#3504: Tutorial: A text typed before its step started completes the step
* core#3504: Tutorial: A step that opens a view works with the view the learner opened, not an older one of the same type
* core#3504: Tutorial: CANCEL in a dialog no longer completes its "Click OK" step, nor leaves a step that fills the dialog waiting: the tutorial offers Restart
* core#3504: Tutorial: The card of a finished tutorial is marked done also when another card is clicked
* core#3504: Tutorial: A tutorial docked without the bar closes its panel
* core#3504: Tutorial: Starting a tutorial closes the running one, also when they are of different packages
* core#3504: Tutorial: Close, Start, Cancel and Complete work after a tutorial of another package
* core#3504: Tutorial: An error in `cleanup()` is logged and no longer fails a finished tutorial
* core#3504: Tutorial: A table or service list that fails to load is reported; a tutorial closed while loading leaves no table
* core#3504: Tutorial: A failed step shows its message and Restart in the steps pane, and the bar stays
* core#3504: Tutorial: Closing a tutorial no longer closes the user's own table that has the same name
* core#3504: Tutorial: Closing a completed tutorial midway no longer records it as not completed
* core#3504: Tutorial: The introduction is shown again after Restart
* core#3468: Badges: A badge earned in one browser tab is no longer erased by a badge earned in another
* core#2575: Tutorial: Closing a tutorial mid-step stops its body (steps throw `TutorialClosedError`) instead of running on with an undefined dialog or view

## 1.8.0 (2026-11-27)

* core#440: Tutorial: Fixed the progress ring running one step ahead
* Tutorial: The steps pane holds only the running tutorial; closing it returns to the Tutorials view instead of docking the track list

## 1.7.11 (2026-11-05)

* Dependencies: Pinned `uuid` to ^11.1.1 through `overrides`, so the `uuid` 8.3.2 that exceljs 4.4.0 brings is no longer resolved (GHSA-w5hq-g745-h8pq)
* [#4437](https://github.com/datagrok-ai/public/issues/4437): Tutorials: Show both Windows and Mac keyboard shortcuts in step instructions
* Tutorial: Column inputs are checked at once instead of after the first second (core#1146)
* Tutorial: A running tutorial shows its current step in a bar docked on top; `showAllSteps()` opens the full pane
* Tutorial: `cleanup()` removes what a tutorial created on the server; it runs when the tutorial finishes and when it is closed

## 1.7.10 (2026-10-19)

* Tutorial: `Tutorial.closeActive()` closes the tutorial in progress, so a tutorial the user leaves no longer keeps running in the background
* Package prerequisites check that the package is installed, so a tutorial reports a package the server only lists from its repository
* A tutorial finished while the panel is open marks its card done in `data-status` too, not only visually
* Tutorial: Step entries carry `role="checkbox"`, `aria-checked`, `aria-current="step"` and `data-step`, the progress bar `role="progressbar"` with `aria-valuenow`/`aria-valuemax`, and the `tutorial-step-completed` / `tutorial-completed` custom events fire, so tests read the tutorial's state instead of its CSS classes
* Tutorial: A step whose event stream fails (a control that never appeared) is no longer shown as done: it keeps `aria-checked="false"`, gets `aria-invalid`, and the tutorial stops at the failure card instead of congratulating
* Tutorial: Closing a tutorial on a step that waits for a promise no longer leaves the run pending, so restarting it from its card works; the step's view-change subscription is released as well
* `openDialog`, `openViewByType` and `contextMenuAction` accept a `HintTarget`, so their hints can follow a control that is rebuilt; `choiceInputAction` waits for its input and reports a missing one like its siblings
* GROK-20416: `Tutorial.action` accepts a `HintTarget` — an element or a function that resolves one — so a step can point at a control that is rebuilt while it is up
* Steps that could not find the control they drive no longer return silently, which skipped the step and shifted every step number after it: `textInpAction`, `buttonClickAction`, `dlgInputAction` and the column inputs now wait for the control and report which one was missing
* Tutorials: Fixed doubled steps when restarting a running tutorial
* Tutorials: Show a failure card instead of freezing when a tutorial crashes

## 1.7.9 (2026-09-11)

* Tutorial: A running tutorial keeps a shareable URL, so its link can be copied from the address bar and opened directly

## 1.7.7 (2026-05-16)

### Features

*  BaseViewApp: Option to not persist the last sketched molecule

## 1.7.5 (2026-03-06)

### Features

* Achievement badges support

### Bug Fixes

* Demo script: fixed multiple panels opening on restart and TypeError when current view is null (GROK-19821)
* Click tracking: fixed Unknown logs in some cases (GROK-18787)

### Improvements

* Decreased bundle size by removing unnecessary usages of test library

## 1.3.13 (2024-08-07)

### Features

* Demo app integration with Browse view

## 1.3.12 (2024-03-29)

### Features

* Additional parameter to get item from top menu

## 1.3.10 (2023-10-27)

### Bug Fixes

* Temporarily removed the manual mode for tutorials.

## 1.3.9 (2023-10-26)

### Features

* Added manual mode for tutorials.

### Bug Fixes

* Fixed tutorials closing.

## 1.3.8 (2023-10-24)

### Bug Fixes

* Added setter for the dataframe in the Tutorial class.

## 1.3.7 (2023-08-24)

### Bug Fixes

* Fixed indicator on current view change.

## 1.3.6 (2023-07-21)

### Bug Fixes

* Removed delay for manual scripts.
