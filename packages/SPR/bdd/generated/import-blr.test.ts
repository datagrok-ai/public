/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/import-blr.feature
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
import {autostartsCompleted, browsePanelOpen, switchView, viewIsCurrent} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {openTableViewsExactly} from '@datagrok-libraries/bdd/bindings/platform/workspace';
import {el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("Import a Biacore T200 Control result file (.blr)", () => {
  const session = feature(test, "features/import-blr.feature", import.meta.url);
  test("Import a Biacore T200 Control result file (.blr)", {tag: ["@journey"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 1, page);
    await run.scenario("The demo run opens as a sensorgram and is fitted, with no layout", async () => {
      await session.step(10, "Given user is logged in", () => loggedIn(page));
      await session.step(11, "And the package autostarts have completed", () => autostartsCompleted(page));
      await session.step(12, "And the browse panel is open", () => browsePanelOpen(page));
      await session.step(13, "And Files tree node inside browse tree is expanded", () => isExpanded(page, el("Files tree node inside browse tree")));
      await session.step(14, "And Files---App-Data tree node inside browse tree is expanded", () => isExpanded(page, el("Files---App-Data tree node inside browse tree")));
      await session.step(15, "And SPR app data folder is expanded", () => isExpanded(page, el("SPR app data folder")));
      await session.step(16, "And Files---App-Data---Spr---demo-data tree node inside browse tree is expanded", () => isExpanded(page, el("Files---App-Data---Spr---demo-data tree node inside browse tree")));
      await session.step(17, "And Files---App-Data---Spr---demo-data---biacore-blr tree node inside browse tree is expanded", () => isExpanded(page, el("Files---App-Data---Spr---demo-data---biacore-blr tree node inside browse tree")));
      await session.step(18, "When user double-clicks on Files---App-Data---Spr---demo-data---biacore-blr---Streptavidin_Dsuprabodies.blr tree node inside browse tree", () => doubleClickOn(page, el("Files---App-Data---Spr---demo-data---biacore-blr---Streptavidin_Dsuprabodies.blr tree node inside browse tree")));
      await session.step(19, "Then the \"Streptavidin_Dsuprabodies — Sensorgram\" view should be current", () => viewIsCurrent(page, "Streptavidin_Dsuprabodies — Sensorgram"));
      await session.step(20, "And the sensorgram should be colored by \"Concentration\" on a linear scale", () => sensorgramColoring(page, "Concentration", "linear"));
      await session.step(21, "And layout ribbon should be absent", () => shouldBe(page, el("layout ribbon"), "absent"));
      await session.step(22, "And kinetics state should contain the text \"2 of 2 analytes fitted\"", () => shouldContainText(page, el("kinetics state"), "2 of 2 analytes fitted"));
      await session.step(23, "And the open table views should be exactly \"Streptavidin_Dsuprabodies Sensorgram, Streptavidin_Dsuprabodies Wide, Streptavidin_Dsuprabodies Kinetics\"", () => openTableViewsExactly(page, "Streptavidin_Dsuprabodies Sensorgram, Streptavidin_Dsuprabodies Wide, Streptavidin_Dsuprabodies Kinetics"));
      await session.step(24, "When user switches to the \"Streptavidin_Dsuprabodies — Kinetics\" view", () => switchView(page, "Streptavidin_Dsuprabodies — Kinetics"));
      await session.step(25, "Then the table should have 2 rows", () => rowCount(page, 2));
      await session.step(26, "And the value of \"Analyte\" column in row 1 should be \"Ala6 Hp\"", () => valueInRow(page, "Analyte", 1, "Ala6 Hp"));
      await session.step(27, "And the value of \"Analyte\" column in row 2 should be \"ST-HP\"", () => valueInRow(page, "Analyte", 2, "ST-HP"));
    });
    run.finish();
  });
});
