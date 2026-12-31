# SPR — Registered Functions

Every function this package hooks into Datagrok at load time. Source of truth: `src/package.ts` (decorators) and `src/package.g.ts` (generated metadata). Nothing else is registered — `detectors.js` is an empty stub, and there are no scripts, queries, or connections.

| Function | Role | User trigger | Input | What it does |
|---|---|---|---|---|
| `SPR:checkIsBiacoreX100` | plain function | Not user-facing; the platform calls it as the `fileViewerCheck` for `previewBiacoreX100` before offering the viewer | `string` (file content) | Returns `true` if the first line matches the Biacore X100 CSV header signature |
| `SPR:checkIsBiacoreT200` | plain function | Not user-facing; the platform calls it as the `fileViewerCheck` for `previewBiacoreT200` and `importBiacoreT200` | `string` (file content) | Returns `true` if the first line matches the Biacore T200 TXT header signature |
| `SPR:previewBiacoreX100` | `fileViewer` (`csv`) | User opens or previews a `.csv` (Alt-O, file share browser) and it passes the X100 check | `DG.FileInfo` | Parses the X100 export, merges a sibling `*_layout.xlsx` if found, opens long-format table + sensorgram scatter plot + wide-format table |
| `SPR:previewBiacoreT200` | `fileViewer` (`txt`) | User opens or previews a `.txt` (Alt-O, file share browser) and it passes the T200 check | `DG.FileInfo` | Parses the T200 export (analyte + concentration are in the headers, no layout XLSX needed), opens long-format table + sensorgram + wide-format table |
| `SPR:previewBiacoreBlr` | `fileViewer` (`blr`) | User opens or previews a `.blr` (Alt-O, file share browser) | `DG.FileInfo` | Parses the Biacore T200 Control result file (an OLE2 compound file; analyte, concentration and the file's concentration unit are in it, so no layout XLSX), opens long-format table + sensorgram + wide-format table |
| `SPR:importBiacoreT200` | `fileHandler` (`txt`) | User drags and drops a `.txt` into Datagrok and it passes the T200 check | `string` (file content) | Same outcome as the T200 viewer — opens the three views — but driven from content alone since drag-and-drop provides no file path |

## Notes

- **X100 has no drag-and-drop handler by design.** Registering a CSV `fileHandler` would collide with the platform's built-in CSV importer. See `IMPORT-01` in `CLAUDE.md`.
- **The two check functions exist only to back the `fileViewerCheck` metadata** on the viewer/handler registrations — they are not meant to be called directly by users or other packages.
- **`.blr` has no check function.** The extension is Biacore's own and no other format uses it, so the viewer is registered on the extension alone; `isBlrBytes` guards the parse against a file that is not a compound file. It has no drag-and-drop handler either: a `fileHandler` is handed a string, and `.blr` is binary.
- **All six entries end up as the same three table views**: long-format DataFrame → docked sensorgram scatter plot (via `attachSensorgram`) → wide-format DataFrame. That flow is centralized in `openSensorgramViews` in `package.ts`.
