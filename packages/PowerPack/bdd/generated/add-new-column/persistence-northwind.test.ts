/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/add-new-column/persistence-northwind.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
sub_features_covered: [powerpack.cp.add-new-column-persists, powerpack.int.add-new-column-datasync-roundtrip, GROK-17109]
--- */
import {test} from '@playwright/test';
import '../../bindings/add-new-column.js';
import '../../bindings/enrichment.js';
import '../../bindings/home.js';
import '../../bindings/identifiers.js';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, doubleClickOn, enterInto, isExpanded, pressKey, pressKeyIn, shouldBe, shouldBeSwitchedOn, shouldBecomeVisibleWithin, switchOn, typeInto} from '@datagrok-libraries/bdd/bindings/common/steps';
import {columnTag, everyValuePlus, hasColumn, valueInRow} from '@datagrok-libraries/bdd/bindings/platform/columns';
import {rowCount} from '@datagrok-libraries/bdd/bindings/platform/data';
import {browsePanelOpen, closeAllViews, noProjectOnServer, projectsOnServer, viewIsCurrent} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {noTableLeft} from '@datagrok-libraries/bdd/bindings/platform/workspace';
import {doubleClickArea, noBalloons, noErrors, pickFromAreaContextMenu, pickFromContextMenu} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("Calculated columns over a Northwind query result follow a rename and an edit, and survive a project round trip", () => {
  const session = feature(test, "features/add-new-column/persistence-northwind.feature", import.meta.url);
  test("Calculated columns over a Northwind query result follow a rename and an edit, and survive a project round trip", {tag: ["@journey", "@full-stand", "@realizes:powerpack.cp.add-new-column-persists", "@realizes:powerpack.int.add-new-column-datasync-roundtrip", "@realizes:GROK-17109"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 2, page);
    await session.step(27, "Given user is logged in", () => loggedIn(page));
    await session.step(29, "And no project named \"bdd-anc-top-{run}\" is on the server", () => noProjectOnServer(page, session.text("bdd-anc-top-{run}")));
    await session.step(30, "And no project named \"bdd-anc-all-{run}\" is on the server", () => noProjectOnServer(page, session.text("bdd-anc-all-{run}")));
    await session.step(31, "And the browse panel is open", () => browsePanelOpen(page));
    await session.step(32, "And Databases tree node inside browse tree is expanded", () => isExpanded(page, el("Databases tree node inside browse tree")));
    await session.step(33, "And Databases---Postgres tree node inside browse tree is expanded", () => isExpanded(page, el("Databases---Postgres tree node inside browse tree")));
    await session.step(34, "And Databases---Postgres---NorthwindTest tree node inside browse tree is expanded", () => isExpanded(page, el("Databases---Postgres---NorthwindTest tree node inside browse tree")));
    await session.step(35, "And Databases---Postgres---NorthwindTest---Schemas tree node inside browse tree is expanded", () => isExpanded(page, el("Databases---Postgres---NorthwindTest---Schemas tree node inside browse tree")));
    await session.step(36, "And Databases---Postgres---NorthwindTest---Schemas---public tree node inside browse tree is expanded", () => isExpanded(page, el("Databases---Postgres---NorthwindTest---Schemas---public tree node inside browse tree")));
    await run.scenario("Get All on products, two chained columns, a rename and an edit", async () => {
      await session.step(39, "When user picks \"Get All\" from the context menu of Databases---Postgres---NorthwindTest---Schemas---public---products tree node inside browse tree", () => pickFromContextMenu(page, "Get All", el("Databases---Postgres---NorthwindTest---Schemas---public---products tree node inside browse tree")));
      await session.step(40, "Then the \"products\" view should be current", () => viewIsCurrent(page, "products"));
      await session.step(41, "And the table should have 77 rows", () => rowCount(page, 77));
      await session.step(42, "When user clicks on \"Add New Column...\" icon", () => clickOn(page, el("\"Add New Column...\" icon")));
      await session.step(43, "And user types \"Price2\" into column name input", () => typeInto(page, "Price2", el("column name input")));
      await session.step(44, "And user types \"${unitprice} + 100\" into formula editor", () => typeInto(page, "${unitprice} + 100", el("formula editor")));
      await session.step(45, "And user clicks on OK button in \"Add New Column\" dialog", () => clickOn(page, el("OK button in \"Add New Column\" dialog")));
      await session.step(46, "Then \"Add New Column\" dialog should be hidden", () => shouldBe(page, el("\"Add New Column\" dialog"), "hidden"));
      await session.step(47, "When user clicks on \"Add New Column...\" icon", () => clickOn(page, el("\"Add New Column...\" icon")));
      await session.step(48, "And user types \"Price3\" into column name input", () => typeInto(page, "Price3", el("column name input")));
      await session.step(49, "And user types \"${Price2} + 100\" into formula editor", () => typeInto(page, "${Price2} + 100", el("formula editor")));
      await session.step(50, "And user clicks on OK button in \"Add New Column\" dialog", () => clickOn(page, el("OK button in \"Add New Column\" dialog")));
      await session.step(51, "Then \"Add New Column\" dialog should be hidden", () => shouldBe(page, el("\"Add New Column\" dialog"), "hidden"));
      await session.step(52, "And every value of \"Price2\" column should equal \"unitprice\" column plus 100", () => everyValuePlus(page, "Price2", "unitprice", 100));
      await session.step(53, "And every value of \"Price3\" column should equal \"Price2\" column plus 100", () => everyValuePlus(page, "Price3", "Price2", 100));
      await session.step(54, "When user picks \"Column Properties...\" from the context menu of the \"header unitprice\" area of grid", () => pickFromAreaContextMenu(page, "Column Properties...", "header unitprice", el("grid")));
      await session.step(55, "And user types \"BasePrice\" into \"New name:\" input in \"unitprice\" dialog", () => typeInto(page, "BasePrice", el("\"New name:\" input in \"unitprice\" dialog")));
      await session.step(56, "And user clicks on OK button in \"unitprice\" dialog", () => clickOn(page, el("OK button in \"unitprice\" dialog")));
      await session.step(57, "Then the table should have a column \"BasePrice\"", () => hasColumn(page, "BasePrice"));
      await session.step(58, "And \"Price2\" column should have tag \"formula\" equal to \"${BasePrice} + 100\"", () => columnTag(page, "Price2", "formula", "${BasePrice} + 100"));
      await session.step(59, "When user double-clicks on the \"cell 1 of BasePrice\" area of grid", () => doubleClickArea(page, "cell 1 of BasePrice", el("grid")));
      await session.step(60, "And user presses Control+A in cell editor", () => pressKeyIn(page, "Control+A", el("cell editor")));
      await session.step(61, "And user types \"500\" into cell editor", () => typeInto(page, "500", el("cell editor")));
      await session.step(62, "And user presses Enter", () => pressKey(page, "Enter"));
      await session.step(63, "Then the value of \"BasePrice\" column in row 1 should be \"500\"", () => valueInRow(page, "BasePrice", 1, "500"));
      await session.step(64, "And the value of \"Price3\" column in row 1 should be \"700\"", () => valueInRow(page, "Price3", 1, "700"));
      await session.step(65, "And every value of \"Price2\" column should equal \"BasePrice\" column plus 100", () => everyValuePlus(page, "Price2", "BasePrice", 100));
      await session.step(66, "And no error or warning balloon should have been shown", () => noBalloons(page));
      await session.step(67, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("Get All result saved with Data sync, closed and reopened from Dashboards", async () => {
      await session.step(70, "When user clicks on Save button in toolbar", () => clickOn(page, el("Save button in toolbar")));
      await session.step(71, "Then \"Save project\" dialog should be visible", () => shouldBe(page, el("\"Save project\" dialog"), "visible"));
      await session.step(72, "When user enters \"bdd-anc-all-{run}\" into Name text input in \"Save project\" dialog", () => enterInto(page, session.text("bdd-anc-all-{run}"), el("Name text input in \"Save project\" dialog")));
      await session.step(73, "And user switches on Data sync input in \"Save project\" dialog", () => switchOn(page, el("Data sync input in \"Save project\" dialog")));
      await session.step(74, "Then Data sync input in \"Save project\" dialog should be switched on", () => shouldBeSwitchedOn(page, el("Data sync input in \"Save project\" dialog")));
      await session.step(75, "When user clicks on OK button in \"Save project\" dialog", () => clickOn(page, el("OK button in \"Save project\" dialog")));
      await session.step(76, "Then \"Save project\" dialog should be hidden", () => shouldBe(page, el("\"Save project\" dialog"), "hidden"));
      await session.step(77, "And no error or warning balloon should have been shown", () => noBalloons(page));
      await session.step(78, "And 1 project named \"bdd-anc-all-{run}\" should be on the server", () => projectsOnServer(page, 1, session.text("bdd-anc-all-{run}")));
      await session.step(79, "When user presses Escape", () => pressKey(page, "Escape"));
      await session.step(80, "And user closes all views", () => closeAllViews(page));
      await session.step(81, "Then no table should be left in the workspace", () => noTableLeft(page));
      await session.step(82, "When user clicks on Dashboards tree node inside browse tree", () => clickOn(page, el("Dashboards tree node inside browse tree")));
      await session.step(83, "Then the \"Projects\" view should be current", () => viewIsCurrent(page, "Projects"));
      await session.step(84, "When user types \"bdd-anc-all-{run}\" into gallery search", () => typeInto(page, session.text("bdd-anc-all-{run}"), el("gallery search")));
      await session.step(85, "Then \"bdd-anc-all-{run}\" gallery card should become visible within 60 seconds", () => shouldBecomeVisibleWithin(page, el(session.text("\"bdd-anc-all-{run}\" gallery card")), 60));
      await session.step(86, "When user double-clicks on \"bdd-anc-all-{run}\" gallery card", () => doubleClickOn(page, el(session.text("\"bdd-anc-all-{run}\" gallery card"))));
      await session.step(87, "Then the \"products\" view should be current", () => viewIsCurrent(page, "products"));
      await session.step(88, "And the table should have 77 rows", () => rowCount(page, 77));
      await session.step(89, "And the table should have a column \"Price2\"", () => hasColumn(page, "Price2"));
      await session.step(90, "And the table should have a column \"Price3\"", () => hasColumn(page, "Price3"));
      await session.step(91, "And the table should have a column \"BasePrice\"", () => hasColumn(page, "BasePrice"));
      await session.step(92, "And no error or warning balloon should have been shown", () => noBalloons(page));
      await session.step(93, "And no errors should have been logged", () => noErrors(page));
      await session.step(94, "When user closes all views", () => closeAllViews(page));
    });
    run.finish();
  });
});
