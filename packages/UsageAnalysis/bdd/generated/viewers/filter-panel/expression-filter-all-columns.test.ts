/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/viewers/filter-panel/expression-filter-all-columns.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
sub_features_covered: [viewers.filters, GROK-20977]
--- */
import {test} from '@playwright/test';
import '../../../bindings/biostructure.js';
import '../../../bindings/connections.js';
import '../../../bindings/file-formats.js';
import '../../../bindings/flow.js';
import '../../../bindings/function-view.js';
import '../../../bindings/grid.js';
import '../../../bindings/queries.js';
import '../../../bindings/tile-viewer.js';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import '@datagrok-libraries/bdd/bindings/tiers/molecules/crux';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, selectIn, shouldBe, typeInto} from '@datagrok-libraries/bdd/bindings/common/steps';
import {columnType, valueInRow} from '@datagrok-libraries/bdd/bindings/platform/columns';
import {filterIsExactly, filterIsExactlyCategory, filterPasses, filterPassesAll, openEmptyFilterPanel} from '@datagrok-libraries/bdd/bindings/platform/data';
import {openTableOf} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {pickPanelMenu} from '@datagrok-libraries/bdd/bindings/tiers/viewers/filter-panel';
import {noErrors, readingReads} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("Expression filter over All Columns", () => {
  const session = feature(test, "features/viewers/filter-panel/expression-filter-all-columns.feature", import.meta.url);
  test("Expression filter over All Columns", {tag: ["@journey", "@viewers", "@realizes:viewers.filters", "@realizes:GROK-20977"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 2, page);
    await session.step(19, "Given user is logged in", () => loggedIn(page));
    await session.step(20, "And user opens a table \"expression-types\" with:", () => openTableOf(page, "expression-types", [["Name","Prediction","Score","Mass","Idea ID","Registered"],["Alpha","Medium","0.47","15.05460453","634783","2020-01-15"],["Beta","Low","0.5","2.274373293","634784","2021-06-30"],["Gamma","High","0.47","10.34033203","12","2022-03-01"],["Delta","Medium","0.83","12.90704918","7","2020-01-15"],["Epsilon","Low","1.25","1.877748251","634783","2023-11-20"]]), [["Name","Prediction","Score","Mass","Idea ID","Registered"],["Alpha","Medium","0.47","15.05460453","634783","2020-01-15"],["Beta","Low","0.5","2.274373293","634784","2021-06-30"],["Gamma","High","0.47","10.34033203","12","2022-03-01"],["Delta","Medium","0.83","12.90704918","7","2020-01-15"],["Epsilon","Low","1.25","1.877748251","634783","2023-11-20"]]);
    await session.step(27, "Then \"Prediction\" column should have type \"string\"", () => columnType(page, "Prediction", "string"));
    await session.step(28, "And \"Score\" column should have type \"double\"", () => columnType(page, "Score", "double"));
    await session.step(29, "And \"Mass\" column should have type \"double\"", () => columnType(page, "Mass", "double"));
    await session.step(30, "And \"Idea ID\" column should have type \"int\"", () => columnType(page, "Idea ID", "int"));
    await session.step(31, "And \"Registered\" column should have type \"datetime\"", () => columnType(page, "Registered", "datetime"));
    await session.step(32, "And the value of \"Score\" column in row 1 should be \"0.4699999988079071\"", () => valueInRow(page, "Score", 1, "0.4699999988079071"));
    await session.step(33, "And the value of \"Score\" column in row 2 should be \"0.5\"", () => valueInRow(page, "Score", 2, "0.5"));
    await session.step(34, "When user opens an empty filter panel", () => openEmptyFilterPanel(page));
    await session.step(35, "And user picks \"Add Filter | Expression\" from the filter panel menu", () => pickPanelMenu(page, "Add Filter | Expression"));
    await session.step(36, "Then \"Expression\" filter card should be visible", () => shouldBe(page, el("\"Expression\" filter card"), "visible"));
    await session.step(37, "And all rows should pass the filter", () => filterPassesAll(page));
    await run.scenario("All Columns with a text value keeps the rows of its category, and Remove All gives them back", async () => {
      await session.step(40, "When user selects \"All Columns\" in Column input in \"Expression\" filter card", () => selectIn(page, "All Columns", el("Column input in \"Expression\" filter card")));
      await session.step(41, "And user selects \"equals\" in Operation input in \"Expression\" filter card", () => selectIn(page, "equals", el("Operation input in \"Expression\" filter card")));
      await session.step(42, "And user types \"medium\" into Value input in \"Expression\" filter card", () => typeInto(page, "medium", el("Value input in \"Expression\" filter card")));
      await session.step(43, "And user clicks on \"Add filter\" button in \"Expression\" filter card", () => clickOn(page, el("\"Add filter\" button in \"Expression\" filter card")));
      await session.step(44, "Then the \"categories of Expression\" reading of filter panel should be \"*  equals medium\"", () => readingReads(page, "categories of Expression", el("filter panel"), "*  equals medium"));
      await session.step(45, "And 2 rows should pass the filter", () => filterPasses(page, 2));
      await session.step(46, "And the filter should pass exactly the rows where \"Prediction\" is \"Medium\"", () => filterIsExactlyCategory(page, "Prediction", "Medium"));
      await session.step(47, "When user picks \"Remove All\" from the filter panel menu", () => pickPanelMenu(page, "Remove All"));
      await session.step(48, "Then all rows should pass the filter", () => filterPassesAll(page));
      await session.step(49, "When user picks \"Add Filter | Expression\" from the filter panel menu", () => pickPanelMenu(page, "Add Filter | Expression"));
      await session.step(50, "Then \"Expression\" filter card should be visible", () => shouldBe(page, el("\"Expression\" filter card"), "visible"));
      await session.step(51, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("A short decimal with \"=\" on Score keeps the rows that show it (GROK-20977)", async () => {
      await session.step(54, "When user selects \"Score\" in Column input in \"Expression\" filter card", () => selectIn(page, "Score", el("Column input in \"Expression\" filter card")));
      await session.step(55, "And user selects \"=\" in Operation input in \"Expression\" filter card", () => selectIn(page, "=", el("Operation input in \"Expression\" filter card")));
      await session.step(56, "And user types \"0.47\" into Value input in \"Expression\" filter card", () => typeInto(page, "0.47", el("Value input in \"Expression\" filter card")));
      await session.step(57, "And user clicks on \"Add filter\" button in \"Expression\" filter card", () => clickOn(page, el("\"Add filter\" button in \"Expression\" filter card")));
      await session.step(58, "Then the \"categories of Expression\" reading of filter panel should be \"${Score} = 0.47\"", () => readingReads(page, "categories of Expression", el("filter panel"), "${Score} = 0.47"));
      await session.step(59, "And 2 rows should pass the filter", () => filterPasses(page, 2));
      await session.step(60, "And the filter should pass exactly the rows where \"Score\" is between 0.465 and 0.475", () => filterIsExactly(page, "Score", 0.465, 0.475));
      await session.step(61, "When user picks \"Remove All\" from the filter panel menu", () => pickPanelMenu(page, "Remove All"));
      await session.step(62, "Then all rows should pass the filter", () => filterPassesAll(page));
      await session.step(63, "And no errors should have been logged", () => noErrors(page));
    });
    run.finish();
  });
});
