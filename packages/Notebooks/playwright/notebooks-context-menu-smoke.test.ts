/* ---
sub_features_covered: [notebooks.menu.open, notebooks.meta.open, notebooks.menu.edit, notebooks.meta.edit, notebooks.menu.rename, notebooks.menu.save-as-json, notebooks.meta.save-as-json, notebooks.menu.share, notebooks.menu.delete, notebooks.meta.delete, notebooks.api.delete, notebooks.meta.render-icon, notebooks.meta.render-tooltip, notebooks.meta.render-details, notebooks.meta.bind, notebooks.meta.get-applicable-cases, notebooks.entity.get-applicable-cases]
--- */
// ui-smoke OWNER of the seven pcmd* notebook context-menu flows. Each flow is DOM-driven:
// right-click the seeded notebook card link -> click the context-menu item -> assert the
// platform-side result. The seven flows verify:
//   S1 (pcmdOpen)      Open -> the seed opens in HTML mode (its view shows the HTML iframe).
//   S2 (pcmdEdit)      Edit -> the seed opens in edit mode (its view shows the JupyterLab iframe;
//                      the iframe interior is manual_only per atlas and is not touched).
//   S5 (pcmdShare)     Share... -> dialog `Share <name>` opens; CANCEL closes it.
//                      Run before Rename/Delete so the title carries the seed name.
//   S6 (pcmdApplyTo)   right-click with demog open -> the menu has Apply-to > Table. Apply EXECUTION
//                      is atlas manual_only.
//   S4 (pcmdSaveAsJSON) Save As JSON -> download of <name>.json holding the notebook.
//   S3 (pcmdRename)    Rename... -> modal; clearing the input disables OK (notEmpty validator), typing
//                      re-enables it; OK renames server-side and the card label updates.
//   S7 (pcmdDelete)    Delete -> confirm YES -> notebook removed server-side (find(id) returns undefined).
//
// The notebook is SELF-SEEDED with a unique name via Open in Notebook on an open demog.csv (which
// links it to demog for Apply-to), and its card is addressed by data-link, so Rename + Delete never
// touch shared notebooks.
//
// Selector / behavioral notes:
//   - Right-click the notebook LINK (.d4-link-label), NOT the card wrapper: the wrapper opens the
//     generic grid menu; the entity menu opens only on the link.
//   - Rename modal input is Dart-bound: Playwright .fill() skips the Dart change listener so the
//     notEmpty validator never fires — clear via keyboard select-all+Delete and type the new name.
import * as fs from 'fs';
import {test, expect, Page} from '@playwright/test';
import {loginToDatagrok, specTestOptions, softStep, stepErrors} from '@datagrok-libraries/test/src/playwright/spec-login';

declare const grok: any;

test.use(specTestOptions);

async function openNotebooksBrowser(page: Page) {
  await page.evaluate(async () => {
    const f = (window as any).DG.Func.find({name: 'CmdBrowseNotebooks'})[0];
    await f.apply();
  });
  await page.waitForFunction(() => {
    try { return (window as any).grok.shell.v?.type === 'notebooks'; }
    catch (e) { return false; }
  }, null, {timeout: 45_000, polling: 250});
  await page.locator('.grok-gallery-search-bar input').waitFor({timeout: 30_000});
}

// The gallery shows one page of cards, so narrow it to the seed by name before looking for its card.
// Open/Edit leave a Notebook view current; demog must stay open for Apply-to, so the browser is
// reopened rather than everything closed.
async function showSeedCard(page: Page, id: string, name: string) {
  const onBrowser = await page.evaluate(() => (window as any).grok.shell.v?.type === 'notebooks');
  if (!onBrowser)
    await openNotebooksBrowser(page);
  await page.evaluate((n) => {
    const input = document.querySelector('.grok-gallery-search-bar input') as HTMLInputElement;
    input.focus();
    input.value = n;
    input.dispatchEvent(new Event('input', {bubbles: true}));
  }, name);
  await expect(page.locator(`.grok-gallery-grid .d4-link-label[data-link="/notebook/${id}"]`),
    `seeded notebook "${name}" in the browser`).toHaveText(name, {timeout: 30_000});
}

async function openCardContextMenu(page: Page, id: string, item: string) {
  await page.keyboard.press('Escape');
  await page.locator(`.grok-gallery-grid .d4-link-label[data-link="/notebook/${id}"]`).click({button: 'right'});
  await expect(page.locator(`[name="${item}"]`).first(), `${item} in the context menu`).toBeVisible();
}

function viewIframe(page: Page, id: string, selector: string, inShadow: boolean) {
  return page.waitForFunction((args) => {
    const v = (window as any).grok.shell.v;
    if (v?.type !== 'Notebook' || v.id !== args.id)
      return false;
    const host = args.inShadow ? v.root.querySelector('.grok-notebook-view-container')?.shadowRoot : v.root;
    return !!host?.querySelector(args.selector);
  }, {id, selector, inShadow}, {timeout: 120_000, polling: 250});
}

test('Notebooks — Context Menu Smoke (all 7 pcmd flows)', async ({page}) => {
  // 7 sequential context-menu flows; Open/Edit each wait on the Jupyter container.
  test.setTimeout(360_000);
  stepErrors.length = 0;

  const postedTables: {id: string, notebook?: string}[] = [];
  page.on('request', (r) => {
    if (r.method() === 'POST' && /\/api\/tables\?/.test(r.url())) {
      const body = JSON.parse(r.postData() ?? '{}');
      postedTables.push({id: body.id, notebook: body.metaParams?.notebook});
    }
  });

  await loginToDatagrok(page);
  await page.evaluate(() => {
    document.body.classList.add('selenium');
    grok.shell.windows.simpleMode = true;
    grok.shell.closeAll();
  });

  const seedName = `automator-ctxmenu-${Date.now()}`;
  const renamedName = `${seedName}-renamed`;
  let seededId = null as string | null;
  let uploadedTableId = null as string | null;

  try {
    await softStep('Setup: open demog.csv as the active table', async () => {
      const rows = await page.evaluate(async () => {
        const df = await grok.dapi.files.readCsv('System:DemoFiles/demog.csv');
        grok.shell.addTableView(df);
        return df.rowCount;
      });
      await page.locator('[name="viewer-Grid"]').waitFor({timeout: 60_000});
      expect(rows).toBe(5850);
    });

    await softStep('Setup: seed a server notebook linked to demog (via Open in Notebook)', async () => {
      const seed = await page.evaluate(async (name) => {
        const prevId = grok.shell.o?.id;
        await (window as any).DG.Func.find({name: 'CmdOpenInNotebook'})[0].apply();
        for (let i = 0; i < 80; i++) {
          const id = grok.shell.o?.id;
          if (id && id !== prevId) {
            const fresh: any = await grok.dapi.notebooks.find(id);
            fresh.friendlyName = name;
            await grok.dapi.notebooks.save(fresh);
            const source: string = fresh.notebook.cells[0].source.join('');
            return {id: fresh.id as string, tableId: source.match(/api\.tables\.download\('([^']+)'\)/)?.[1] ?? null};
          }
          await new Promise((r) => setTimeout(r, 250));
        }
        throw new Error('Open in Notebook did not make a new notebook current within 20 s');
      }, seedName);
      seededId = seed.id;
      uploadedTableId = seed.tableId;
      expect(uploadedTableId, 'the seeded notebook downloads the uploaded demog table').toBeTruthy();
      expect(await page.evaluate(async (id) => (await grok.dapi.notebooks.find(id)).friendlyName, seededId)).toBe(seedName);
      // The command opens the editor after saving; it must land before the browser opens or it takes the view.
      await page.waitForFunction((id) => grok.shell.v?.type === 'Notebook' && grok.shell.v?.id === id, seededId, {timeout: 60_000, polling: 250});
    });

    await softStep('Scenario 1 (pcmdOpen): right-click card -> Open -> the seed opens in HTML mode', async () => {
      await showSeedCard(page, seededId!, seedName);
      await openCardContextMenu(page, seededId!, 'div-Open');
      await page.locator('[name="div-Open"]').first().click();
      await viewIframe(page, seededId!, 'iframe.grok-notebook-view-iframe', true);
    });

    await softStep('Scenario 2 (pcmdEdit): right-click card -> Edit -> the seed opens in edit mode', async () => {
      await showSeedCard(page, seededId!, seedName);
      await openCardContextMenu(page, seededId!, 'div-Edit');
      await page.locator('[name="div-Edit"]').first().click();
      await viewIframe(page, seededId!, 'iframe.notebooks-edit-iframe', false);
    });

    // (ordered before Rename/Delete so the seed still carries its original name in the dialog title)
    await softStep('Scenario 5 (pcmdShare): right-click card -> Share... -> Share dialog opens, CANCEL closes it', async () => {
      await showSeedCard(page, seededId!, seedName);
      await openCardContextMenu(page, seededId!, 'div-Share...');
      await page.locator('[name="div-Share..."]').first().click();
      const dialog = page.locator('.d4-dialog', {has: page.locator('.d4-dialog-title', {hasText: new RegExp(`^Share ${seedName}$`)})});
      await dialog.locator('[name="button-CANCEL"]').click({timeout: 15_000});
      await expect(dialog).toHaveCount(0);
    });

    // NotebookMeta.bind adds the Apply-to group when the notebook applies to an open table; the seed is
    // linked to demog, which is still open. The leaf is named after the open table.
    await softStep('Scenario 6 (pcmdApplyTo): demog open -> Apply-to > Table in the seed menu', async () => {
      await showSeedCard(page, seededId!, seedName);
      await openCardContextMenu(page, seededId!, 'div-Open');
      await expect(page.locator('[name="div-Apply-to"]').first()).toBeVisible();
      await expect(page.locator('[name="div-Apply-to---Table"]').first()).toBeAttached();
      await page.keyboard.press('Escape');
    });

    await softStep('Scenario 4 (pcmdSaveAsJSON): right-click card -> Save As JSON -> <name>.json with the notebook', async () => {
      await showSeedCard(page, seededId!, seedName);
      await openCardContextMenu(page, seededId!, 'div-Save-As-JSON');
      const downloadPromise = page.waitForEvent('download', {timeout: 30_000});
      await page.locator('[name="div-Save-As-JSON"]').first().click();
      const download = await downloadPromise;
      // NotebookMeta.saveAsJson: friendly name, lower-cased, spaces to underscores.
      expect(download.suggestedFilename()).toBe(`${seedName.toLowerCase()}.json`);
      const json = JSON.parse(fs.readFileSync(await download.path(), 'utf8'));
      expect(json.id).toBe(seededId);
    });

    await softStep('Scenario 3 (pcmdRename): right-click card -> Rename... -> modal -> OK -> label updates', async () => {
      await showSeedCard(page, seededId!, seedName);
      await openCardContextMenu(page, seededId!, 'div-Rename...');
      await page.locator('[name="div-Rename..."]').first().click();

      const input = page.locator('.d4-dialog [name="input-New-name-"]').first();
      await input.waitFor({timeout: 30_000});
      await expect(page.locator('.d4-dialog .d4-dialog-title').filter({hasText: 'Rename Notebook'}).first()).toBeVisible();

      await input.click();
      await input.press('ControlOrMeta+a');
      await input.press('Delete');
      await expect(page.locator('[name="button-OK"]').first()).toHaveClass(/disabled/);

      await page.keyboard.type(renamedName);
      await expect(page.locator('[name="button-OK"]').first()).toHaveClass(/enabled/);
      await page.locator('[name="button-OK"]').first().click();

      await expect.poll(() => page.evaluate(async (id) => (await grok.dapi.notebooks.find(id)).friendlyName, seededId),
        {message: 'the notebook should be renamed server-side'}).toBe(renamedName);
      await showSeedCard(page, seededId!, renamedName);
    });

    await softStep('Scenario 7 (pcmdDelete): right-click card -> Delete -> YES -> removed from the server', async () => {
      await showSeedCard(page, seededId!, renamedName);
      await openCardContextMenu(page, seededId!, 'div-Delete');
      await page.locator('[name="div-Delete"]').first().click();

      const dialog = page.locator('.d4-dialog', {hasText: `Delete notebook "${renamedName}"?`});
      await dialog.locator('[name="button-YES"]').click({timeout: 15_000});
      await expect(dialog).toHaveCount(0);
      await expect.poll(() => page.evaluate(async (id) => (await grok.dapi.notebooks.find(id))?.id ?? null, seededId),
        {message: 'the notebook should be removed from the server'}).toBeNull();
    });
  }
  finally {
    // Notebook.template saves a placeholder TableInfo and uploads the open table; deleting the notebook keeps both.
    const placeholderIds = postedTables.filter((t) => seededId && t.notebook === seededId).map((t) => t.id);
    const left = await page.evaluate(async (args) => {
      const problems: string[] = [];
      for (const id of args.notebooks) {
        try {
          const nb = await grok.dapi.notebooks.find(id);
          if (nb)
            await grok.dapi.notebooks.delete(nb);
          if (await grok.dapi.notebooks.find(id))
            problems.push(`notebook ${id} still on the server`);
        }
        catch (e) { problems.push(`notebook ${id}: ${e}`); }
      }
      for (const id of args.tables) {
        try {
          const ti = await grok.dapi.tables.find(id);
          if (ti)
            await grok.dapi.tables.delete(ti);
          if (await grok.dapi.tables.find(id))
            problems.push(`table ${id} still on the server`);
        }
        catch (e) { problems.push(`table ${id}: ${e}`); }
      }
      grok.shell.closeAll();
      return problems;
    }, {notebooks: [seededId].filter((x): x is string => !!x),
      tables: [uploadedTableId, ...placeholderIds].filter((x): x is string => !!x)});
    expect(left, 'server leftovers after cleanup').toEqual([]);
  }

  if (stepErrors.length > 0) {
    const summary = stepErrors.map((e) => `  - ${e.step}: ${e.error}`).join('\n');
    throw new Error(`${stepErrors.length} step(s) failed:\n${summary}`);
  }
});
