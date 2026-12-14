/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/viewers/toolbox.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {cardsShown, labelsStart, statusLine} from '../../bindings/datagrid.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn} from '@datagrok-libraries/bdd/bindings/common/steps';
import {selectFirstRows} from '@datagrok-libraries/bdd/bindings/platform/data';
import {openDataset, toolboxPaneShown} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {viewerCount} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {ds, el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("The Datagrid in the toolbox", () => {
  const session = feature(test, "features/viewers/toolbox.feature", import.meta.url);
  test("The Viewers pane adds a Datagrid viewer", async ({browser}) => {
    const page = await session.page(browser);
    await session.step(7, "Given user is logged in", () => loggedIn(page));
    await session.step(8, "And user opens cars dataset", () => openDataset(page, ds("cars")));
    await session.step(9, "And the toolbox pane is shown", () => toolboxPaneShown(page));
    await session.step(10, "And user selects the first 3 rows", () => selectFirstRows(page, 3));
    await session.step(11, "When user clicks on Datagrid icon in the toolbox", () => clickOn(page, el("Datagrid icon in the toolbox")));
    await session.step(12, "Then the open tableview should have 1 Datagrid viewer", () => viewerCount(page, 1, "Datagrid"));
    await session.step(13, "And Datagrid viewer should show the cards \"alfaromeo, audi, bmw\"", () => cardsShown(page, el("Datagrid viewer"), "alfaromeo, audi, bmw"));
    await session.step(14, "And the status line of Datagrid viewer should read \"3 cards\"", () => statusLine(page, el("Datagrid viewer"), "3 cards"));
    await session.step(15, "And the labels of Datagrid viewer should start with \"model\"", () => labelsStart(page, el("Datagrid viewer"), "model"));
  });
});
