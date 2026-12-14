# Projects features — what is still missing

## Still open

- A My stuff bucket loads once per page (d4 `TreeViewGroup` fires `NODE_EXPANDING` only while it is not yet
  initialized), so a bucket expanded earlier does not list a dashboard saved since (BDD round 13 Dec 2026).
  `projects-dock-layout-app` and `-span` refresh the Browse tree before expanding Dashboards; once a re-expand
  lists new entities, drop `When user refreshes the browse tree` from both and claim the dashboard on the
  re-expanded bucket.
- core#546 — two projects or queries of one name in a namespace share an nqName (the `/p/` side is
  `projects-regressions-duplicate-name`); claim when fixed: ApiTests, the second save refused or renamed.
- core#607 — a deleted connection leaves its wrapper project and credentials row; claim when fixed: a datlas test.
- core#509 — a share right after `GET /projects/for_entity/<id>` made the wrapper project is refused at times;
  claim when fixed: a datlas privileges test repeating the pair.
- core#564 — after "Embed viewer" a reload signs in as Guest once the dialog's frame has loaded; needs a wait for
  the frame and a claim on the signed-in account.
- core#1162 — a View-and-use recipient's card menu offers Rename... when the permission check lands after
  `Menu.beforeShowTimeout` (d4 `menu.dart`); claim when fixed, as projects-move's recipient: the menu lists no Rename...

## Won't do

- Projects/uploading rows that repeat TestCase1's walk (link, Save with Data sync on and off, reopen) on another source
  of the tables (2026-12-13): which source a table comes from is not what the Save dialog decides, and how a reopened
  table comes back (rebuilt or snapshot) is ApiTests `Dapi: projects: data sync`. TestCase1 stays
  (`projects-uploading`, both rows). TestCase2 and 3 (PostgresAll twice; customers.csv with PostgresAll): a query
  result rebuilt by data sync is `projects-northwind-lifecycle-db-query`, Run from the tree's menu
  `queries/parameterized-queries`. TestCase4 and 5 (files copied into a space): the copy is `projects-lifecycle-spaces`
  (with the space file rebuilt by data sync) and `spaces/spaces-drag-and-drop`. TestCase7 (a published pivot): the
  pivot's chips and its Data sync are `projects-complex` Part 1 (its reopen claims the rebuild) and
  `projects-regressions-closed-source` (the snapshot). uploading-ui's Get Top 100 with Data sync off: a snapshot opens
  whatever the source (`projects-uploading`'s OFF row).
- The second account's open repeated once the grant it needs is proven (2026-12-13): `projects-move`'s open from the
  child space (the child's listing for the second account is that feature's last scenario, its open the shared
  space's scenario) and `projects-northwind-lifecycle-query`'s open after the rename and the SQL change (the owner's
  open claims both; that a rename keeps the grants is `projects-lifecycle-files`, until the datlas test of
  `API_TESTS_TO_WRITE.md`).
- Delete Project from the card in `projects-northwind-lifecycle-db-table` and `-db-query` (2026-12-13): the same
  dialog, server count and gallery as `projects-ui-smoke` "The project is deleted from its card" (exact counter "0").
- Two sessions both saving the original project: the last save wins, as `dashboard.md` ("Versioning") documents.
- A long project name: the only bound is the 255-character `friendly_name` column.
- The owner deleting a project a recipient has open: two sessions at once, which one page cannot hold.
- Special characters in a URL parameter value: by decision.
- Data sync when the source changes (query deleted or replaced, a column gone, file deleted): the Data loading error
  is `projects-lifecycle-script`; the rebuild on reopen and GROK-19725's warning are ApiTests `Dapi: projects: data sync`.
- A viewer split by a column the data-synced source lost: the viewer's generic missing-column message.
- Name rules of the Save and Rename dialogs (empty, blank, digits only, "/"): prop_gen 'FriendlyName test'; each
  dialog's invalid mark is claimed once (`projects-regressions-names`, `spaces-rename`).
- CANCEL on the Save, Rename and Delete Project dialogs: every dialog writes on OK only.
- The owner's Save dialog of a reopened project holds its name: the GROK-17700 and GROK-20006 scenarios save under it.
- A wrong-typed value in a dashboard address (?lim=abc): xamgle 'URL params bind list elements'.
- Open local file before a save: the no-creation-script switch rule is claimed on a JS-API table
  (`projects-regressions-names`); the upload is browse's subject.
- The Rename validator's message text: cosmetic; the invalid mark and the disabled OK are claimed.
- Save original project disabled for a recipient (a Dart radio option): the recipient's "Copy of <name>" shows the
  mode (`projects-move`).
