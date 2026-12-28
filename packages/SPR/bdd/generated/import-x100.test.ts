/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/import-x100.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '../bindings/elements.js';
import '../bindings/import-elements.js';
import '../bindings/kinetics-elements.js';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {sensorgramColoring} from '../bindings/import-steps.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {doubleClickOn, isExpanded, shouldBe, shouldContainText} from '@datagrok-libraries/bdd/bindings/common/steps';
import {valueInRow} from '@datagrok-libraries/bdd/bindings/platform/columns';
import {rowCount} from '@datagrok-libraries/bdd/bindings/platform/data';
import {autostartsCompleted, browsePanelOpen, closeAllViews, switchView, viewIsCurrent} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {openTableViewsExactly} from '@datagrok-libraries/bdd/bindings/platform/workspace';
import {el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("Import a Biacore X100 export with its layout", () => {
  const session = feature(test, "features/import-x100.feature", import.meta.url);
  test("Import a Biacore X100 export with its layout", {tag: ["@journey"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 2, page);
    await run.scenario("The multi-cycle export picks up its layout and is fitted", async () => {
      await session.step(11, "Given user is logged in", () => loggedIn(page));
      await session.step(12, "And the package autostarts have completed", () => autostartsCompleted(page));
      await session.step(13, "And the browse panel is open", () => browsePanelOpen(page));
      await session.step(14, "And Files tree node inside browse tree is expanded", () => isExpanded(page, el("Files tree node inside browse tree")));
      await session.step(15, "And Files---App-Data tree node inside browse tree is expanded", () => isExpanded(page, el("Files---App-Data tree node inside browse tree")));
      await session.step(16, "And SPR app data folder is expanded", () => isExpanded(page, el("SPR app data folder")));
      await session.step(17, "And Files---App-Data---Spr---demo-data tree node inside browse tree is expanded", () => isExpanded(page, el("Files---App-Data---Spr---demo-data tree node inside browse tree")));
      await session.step(18, "And Files---App-Data---Spr---demo-data---biacore-x100 tree node inside browse tree is expanded", () => isExpanded(page, el("Files---App-Data---Spr---demo-data---biacore-x100 tree node inside browse tree")));
      await session.step(19, "When user double-clicks on Files---App-Data---Spr---demo-data---biacore-x100---FC2-1_MCK.csv tree node inside browse tree", () => doubleClickOn(page, el("Files---App-Data---Spr---demo-data---biacore-x100---FC2-1_MCK.csv tree node inside browse tree")));
      await session.step(20, "Then the \"FC2-1_MCK — Sensorgram\" view should be current", () => viewIsCurrent(page, "FC2-1_MCK — Sensorgram"));
      await session.step(21, "And layout ribbon should contain the text \"Layout: MCK_layout.xlsx — 3 analytes, 26/27 cycles\"", () => shouldContainText(page, el("layout ribbon"), "Layout: MCK_layout.xlsx — 3 analytes, 26/27 cycles"));
      await session.step(22, "And \"Change layout...\" button in layout ribbon should be visible", () => shouldBe(page, el("\"Change layout...\" button in layout ribbon"), "visible"));
      await session.step(23, "And kinetics state should contain the text \"3 of 3 analytes fitted\"", () => shouldContainText(page, el("kinetics state"), "3 of 3 analytes fitted"));
      await session.step(24, "And the open table views should be exactly \"FC2-1_MCK Sensorgram, FC2-1_MCK Wide, FC2-1_MCK Kinetics\"", () => openTableViewsExactly(page, "FC2-1_MCK Sensorgram, FC2-1_MCK Wide, FC2-1_MCK Kinetics"));
      await session.step(25, "When user switches to the \"FC2-1_MCK — Kinetics\" view", () => switchView(page, "FC2-1_MCK — Kinetics"));
      await session.step(26, "Then the table should have 3 rows", () => rowCount(page, 3));
      await session.step(27, "And the value of \"Analyte\" column in row 1 should be \"Apt-101\"", () => valueInRow(page, "Analyte", 1, "Apt-101"));
      await session.step(28, "And the value of \"Analyte\" column in row 2 should be \"Apt-101.2\"", () => valueInRow(page, "Analyte", 2, "Apt-101.2"));
      await session.step(29, "And the value of \"Analyte\" column in row 3 should be \"Ctrl-01\"", () => valueInRow(page, "Analyte", 3, "Ctrl-01"));
    });
    await run.scenario("The single-cycle export picks up its own layout, not the multi-cycle one beside it", async () => {
      await session.step(32, "When user closes all views", () => closeAllViews(page));
      await session.step(33, "And the browse panel is open", () => browsePanelOpen(page));
      await session.step(34, "And user double-clicks on Files---App-Data---Spr---demo-data---biacore-x100---FC2-1_SCK.csv tree node inside browse tree", () => doubleClickOn(page, el("Files---App-Data---Spr---demo-data---biacore-x100---FC2-1_SCK.csv tree node inside browse tree")));
      await session.step(35, "Then the \"FC2-1_SCK — Sensorgram\" view should be current", () => viewIsCurrent(page, "FC2-1_SCK — Sensorgram"));
      await session.step(36, "And layout ribbon should contain the text \"Layout: SCK_layout.xlsx — 3 analytes, 21/21 cycles\"", () => shouldContainText(page, el("layout ribbon"), "Layout: SCK_layout.xlsx — 3 analytes, 21/21 cycles"));
      await session.step(37, "And the sensorgram should be colored by \"Concentration\" on a linear scale", () => sensorgramColoring(page, "Concentration", "linear"));
      await session.step(38, "And kinetics state should contain the text \"3 of 3 analytes fitted\"", () => shouldContainText(page, el("kinetics state"), "3 of 3 analytes fitted"));
      await session.step(39, "And the open table views should be exactly \"FC2-1_SCK Sensorgram, FC2-1_SCK Wide, FC2-1_SCK Kinetics\"", () => openTableViewsExactly(page, "FC2-1_SCK Sensorgram, FC2-1_SCK Wide, FC2-1_SCK Kinetics"));
      await session.step(40, "When user switches to the \"FC2-1_SCK — Kinetics\" view", () => switchView(page, "FC2-1_SCK — Kinetics"));
      await session.step(41, "Then the table should have 3 rows", () => rowCount(page, 3));
      await session.step(42, "And the value of \"Analyte\" column in row 1 should be \"Apt-201\"", () => valueInRow(page, "Analyte", 1, "Apt-201"));
      await session.step(43, "And the value of \"Analyte\" column in row 2 should be \"Apt-202\"", () => valueInRow(page, "Analyte", 2, "Apt-202"));
      await session.step(44, "And the value of \"Analyte\" column in row 3 should be \"Ctrl-02\"", () => valueInRow(page, "Analyte", 3, "Ctrl-02"));
    });
    run.finish();
  });
});
