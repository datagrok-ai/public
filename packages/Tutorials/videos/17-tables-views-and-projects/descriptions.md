# Tables, views and projects

Playlist: **Tables, views and projects**

## Plan

Viewers asked for "more detailed video on topics that seem to be especially interesting to new users, like project -
table - view hierarchy: how a single table can have multiple views, and a project can contain multiple tables". What
the platform does today (core `commands/view/layout.dart` Clone View, `meta/table_meta.dart` and
`meta/view_meta.dart` the view tab's menu, `shell/close_guard.dart`, the sidebar's Dashboards panel in
`features/simple_mode.dart` and `browse_panel_tree.dart` `refreshLocalTree`, `meta/project_meta.dart`; help
`visualize/table-view-1.md#multiple-views`, `datagrok/concepts/project/dashboard.md#multiple-tables`):

- A **table** is the data. A **view** shows a table: its grid and the viewers (charts) you add. A table can have
  several views: **View > Layout > Clone View** opens a copy of the current view with the same viewers ("demog
  copy"), and the view tab's menu, **Table > Add View**, opens a new view with just the grid. The same menu's
  **View > Rename...** names a view.
- Views of one table share the rows: the selection, the filter and the current row belong to the table, so what
  you select or filter in one view shows in every other. The viewers and their arrangement belong to each view.
- A **dashboard** (a project) holds tables, each with its views. The sidebar's **Dashboards** panel lists what is
  open: the unsaved workspace as **New Dashboard**, or a saved dashboard by its name, then its tables, and under a
  table with several views, each view. A click goes to a table or a view.
- Closing a view's tab closes only that view while another view shows its table; closing a table's last view closes
  the table; a table's **Close** (its menu in the Dashboards panel, or the view tab's Table > Close) closes it with
  all its views. A dashboard's Close closes all its tables and views.
- **SAVE** saves every open table, with its views, as one dashboard: the Save project dialog lists the tables.
  Opened again from Browse > Dashboards, the dashboard brings back every table and every view.

Not repeated here: saving, finding and sharing one dashboard (Dashboards and sharing 01-04), side-by-side tables (Basics
06), linked tables (Work with data 04).

Clips, one idea each:

1. Open several views of one table (Clone View, a viewer added to the copy only, Add View, Rename).
2. Views of one table share their rows (a selection and a filter made in one view, seen in the other).
3. See and close your open tables and views (the Dashboards panel; close a view, a table, a table's last view).
4. Save several tables as one dashboard (the Save project dialog lists both tables; close it, reopen it from Browse >
   Dashboards: both tables and all three views come back).

Everything a clip saves is deleted at the end of its feature and swept at its start.

## 01 - Open several views of one table (1:15)

Title: One table, several views in Datagrok: Clone View and Add View

Description: A table can have more than one view, each with its own charts. View > Layout > Clone View opens a second
view of the same table with the same viewers; a histogram added to the copy stays there, and the first view keeps
only its scatter plot. Right-click a view's tab and pick Table > Add View for a new view with just the grid, and
View > Rename... to give it a name. Uses the demog demo dataset.

Feature: public/packages/Tutorials/bdd/features/howto/17-tables-views-and-projects/01-several-views-of-one-table.feature

## 02 - Views of one table share their rows (1:01)

Title: Views of one table share selection and filter in Datagrok

Description: Two views of the same table each have their own charts, but they show the same rows. Rows selected in
one view's grid are selected in the other view too, and a filter set in the other view's filter panel keeps only
those rows in the first view as well, as its status bar shows. Switch between views with the tabs at the top. Uses
the demog demo dataset.

Feature: public/packages/Tutorials/bdd/features/howto/17-tables-views-and-projects/02-views-share-their-rows.feature

## 03 - See and close your open tables and views (1:10)

Title: See and close your open tables and views in Datagrok

Description: The Dashboards panel on the left sidebar lists everything you have open: New Dashboard (your work, not
saved yet), its tables, and under a table with several views, each of its views. Click a view there to go to it.
Closing a view's tab leaves its table open while another view shows it; Close on a table in the panel closes it
with all its views; and closing a table's last view closes the table too. Uses the Northwind products and
order-details demo tables.

Feature: public/packages/Tutorials/bdd/features/howto/17-tables-views-and-projects/03-see-and-close-open-tables-and-views.feature

## 04 - Save several tables as one dashboard (1:42)

Title: Save several tables as one dashboard in Datagrok and reopen it

Description: A dashboard can hold more than one table, each with its own views. With two tables open, SAVE at the top
of the table view opens the Save project dialog, which lists both tables; give the dashboard one name. The Dashboards
panel on the left sidebar then shows it by name with its tables, and Close there closes all of them. Found again in
Browse > Dashboards, a double-click brings back both tables and all three views. Uses the Northwind products and
order-details demo tables.

Feature: public/packages/Tutorials/bdd/features/howto/17-tables-views-and-projects/04-save-several-tables-as-one-dashboard.feature
