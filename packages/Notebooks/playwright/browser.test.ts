/* ---
sub_features_covered: [notebooks.browser, notebooks.browser.render-card, notebooks.browser.commands, notebooks.browser.sortable-by, notebooks.menu.browse-notebooks, notebooks.menu.new-notebook, notebooks.menu.apply-notebook, notebooks.meta.render-accordion, notebooks.entity.get-applicable-cases]
--- */
// Integration regression across the Notebooks browser surface — navigate, filter, context-panel
// accordion (Sharing renders without an error), Apply-to applicability, back-nav, and New Notebook
// from the ribbon. The editor/JupyterLab surface (manual_only per atlas) is not driven here.
//
// The spec seeds its own demog-linked notebook (Open in Notebook) under a unique name and addresses
// its card by data-link, so notebooks other workers create or delete never change what it checks.
//
// Navigation: open the browser via the CmdBrowseNotebooks command function (the ML top-menu
// Browse-Notebooks leaf is not reliably revealable by hover automation, and the ML header is absent
// in the editor view, so it cannot back-navigate after S4/S6).
import {test, expect, Page} from '@playwright/test';
import {loginToDatagrok, specTestOptions, softStep, stepErrors} from '@datagrok-libraries/test/src/playwright/spec-login';

test.use(specTestOptions);

async function openNotebooksBrowser(page: Page) {
  await page.evaluate(async () => {
    const f = (window as any).DG.Func.find({name: 'CmdBrowseNotebooks'})[0];
    await f.apply();
  });
  await page.waitForFunction(() => {
    try { return (window as any).grok.shell.v?.type === 'notebooks'; }
    catch (e) { return false; }
  }, null, {timeout: 60_000, polling: 250});
  await page.locator('.grok-gallery-search-bar').waitFor({timeout: 30_000});
  await page.waitForFunction(() => document.querySelectorAll('.grok-gallery-grid .d4-link-label[data-link^="/notebook/"]').length > 0,
    null, {timeout: 60_000, polling: 250});
}

function galleryIds(page: Page): Promise<string[]> {
  return page.evaluate(() => Array.from(document.querySelectorAll('.grok-gallery-grid .d4-link-label[data-link^="/notebook/"]'))
    .map((l) => l.getAttribute('data-link')!.replace('/notebook/', '')));
}

// Every card shown before still on the server must be listed again; other workers add and delete
// notebooks in parallel, so a plain count against an earlier snapshot is not stable.
async function missingFromGallery(page: Page, expectedIds: string[]): Promise<string[]> {
  const shown = await galleryIds(page);
  return page.evaluate(async (args) => {
    const grok = (window as any).grok;
    const missing: string[] = [];
    for (const id of args.expectedIds) {
      if (!args.shown.includes(id) && await grok.dapi.notebooks.find(id))
        missing.push(id);
    }
    return missing;
  }, {expectedIds, shown});
}

// scenario: Notebook Browser — S1..S6 (navigate, filter, context panel, apply-to, back-nav, new)
test('Notebooks / Browser (Integration): navigate, filter, context panel, apply-to, back, new', async ({page}) => {
  test.setTimeout(240_000);
  stepErrors.length = 0;

  const seedName = `Demog-${Date.now()}`;
  let seededId = null as string | null;
  let uploadedTableId = null as string | null;
  let newNotebookId = null as string | null;
  let fullIds: string[] = [];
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
    (window as any).grok.shell.windows.simpleMode = true;
    (window as any).grok.shell.closeAll();
  });

  try {
    // ---- Setup: open demog.csv as the active table (Apply-to applicability prerequisite) ----
    await softStep('Setup: open demog.csv as the active table', async () => {
      const rows = await page.evaluate(async () => {
        const grok = (window as any).grok;
        const df = await grok.dapi.files.readCsv('System:DemoFiles/demog.csv');
        grok.shell.addTableView(df);
        return df.rowCount;
      });
      await page.locator('[name="viewer-Grid"]').waitFor({timeout: 60_000});
      expect(rows).toBe(5850);
    });

    await softStep('Setup: seed a demog-linked notebook via Open in Notebook', async () => {
      const seed = await page.evaluate(async (name) => {
        const grok = (window as any).grok;
        const prevId = grok.shell.o?.id;
        await (window as any).DG.Func.find({name: 'CmdOpenInNotebook'})[0].apply();
        for (let i = 0; i < 80; i++) {
          const id = grok.shell.o?.id;
          if (id && id !== prevId) {
            const fresh = await grok.dapi.notebooks.find(id);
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
      // The command opens the editor after saving; it must land before S1 or it takes the view from the browser.
      await page.waitForFunction((id) => (window as any).grok.shell.v?.type === 'Notebook' && (window as any).grok.shell.v?.id === id,
        seededId, {timeout: 60_000, polling: 250});
    });

    const seedCard = page.locator(`.grok-gallery-grid .d4-link-label[data-link="/notebook/${seededId}"]`);

    // ---- S1: Navigate to the Notebooks browser (Browse Notebooks command) ----
    await softStep('S1: open the Notebooks browser -> browser opens with the seeded card', async () => {
      await openNotebooksBrowser(page);
      expect(await page.evaluate(() => (window as any).grok.shell.v?.type)).toBe('notebooks');
      await expect(seedCard).toHaveText(seedName, {timeout: 30_000});
      fullIds = await galleryIds(page);
    });

    // ---- S2: Filter the notebook list, then restore ----
    // The realistic notebook-list filter is the gallery search field. An `input` event filters the
    // rendered gallery in place; pressing Enter navigates to /notebooks?q= and reloads it repeatedly.
    await softStep('S2: filter the gallery via search -> only the seed is listed -> clear restores the list', async () => {
      const search = page.locator('.grok-gallery-search-bar input[placeholder*="notebook"]').first();
      await search.waitFor({timeout: 15_000});
      await search.click();
      await page.evaluate((name) => {
        const input = document.querySelector('.grok-gallery-search-bar input') as HTMLInputElement;
        input.value = name;
        input.dispatchEvent(new Event('input', {bubbles: true}));
      }, seedName);
      await expect.poll(() => galleryIds(page), {timeout: 30_000}).toEqual([seededId]);

      await page.evaluate(() => {
        const input = document.querySelector('.grok-gallery-search-bar input') as HTMLInputElement;
        input.value = '';
        input.dispatchEvent(new Event('input', {bubbles: true}));
      });
      await expect.poll(() => missingFromGallery(page, fullIds), {timeout: 30_000}).toEqual([]);
    });

    // ---- S3: Context panel accordion; Sharing renders without an error ----
    await softStep('S3: select the seeded card -> its context panel shows Details, Actions, Sharing; Sharing renders', async () => {
      await seedCard.click();
      await page.waitForFunction((id) => (window as any).grok.shell.o?.id === id, seededId, {timeout: 15_000});
      for (const section of ['Details', 'Actions', 'Sharing'])
        await expect(page.locator(`.grok-prop-panel [name="div-section--${section}"]`).first(), `${section} pane`).toBeVisible();

      // Balloons from the seeding sit over the context panel and take the clicks.
      await expect(page.locator('.d4-balloon')).toHaveCount(0, {timeout: 30_000});
      await page.locator('.grok-prop-panel [name="div-section--Details"]').first().click();
      const details = page.locator('.grok-prop-panel .d4-accordion-pane', {has: page.locator('[name="div-section--Details"]')}).first();
      await expect(details).toContainText('Created', {timeout: 30_000});
      await expect(details).toContainText('Modified');

      const errors: string[] = [];
      const onConsole = (msg: import('@playwright/test').ConsoleMessage) => {
        if (msg.type() === 'error')
          errors.push(msg.text());
      };
      const onPageError = (err: Error) => errors.push(err.message);
      page.on('console', onConsole);
      page.on('pageerror', onPageError);
      await page.locator('.grok-prop-panel [name="div-section--Sharing"]').first().click();
      const sharing = page.locator('.grok-prop-panel .d4-accordion-pane', {has: page.locator('[name="div-section--Sharing"]')}).first();
      await expect(sharing).toContainText('You are the owner', {timeout: 30_000});
      page.off('console', onConsole);
      page.off('pageerror', onPageError);
      expect(errors, 'errors while the Sharing pane rendered').toEqual([]);
    });

    // ---- S4: notebook entity context menu with Apply-to for the open demog table ----
    // NotebookMeta.bind adds the Apply-to group when the notebook is applicable to an open table; the
    // seed is linked to demog, which is still open. Applying needs a Jupyter run and is not driven.
    await softStep('S4: right-click the seeded card -> entity menu with Apply-to > Table', async () => {
      await page.keyboard.press('Escape');
      await seedCard.click({button: 'right'});
      await expect(page.locator('[name="div-Open"]').first()).toBeVisible();
      await expect(page.locator('[name="div-Apply-to"]').first()).toBeVisible();
      await expect(page.locator('[name="div-Apply-to---Table"]').first()).toBeAttached();
      await page.keyboard.press('Escape');
    });

    // ---- S5: Back-navigate to the Notebooks browser, list restored ----
    await softStep('S5: back-navigate to the Notebooks browser -> unfiltered list restored', async () => {
      await openNotebooksBrowser(page);
      expect(await page.locator('.grok-gallery-search-bar input').first().inputValue()).toBe('');
      await expect.poll(() => missingFromGallery(page, fullIds), {timeout: 30_000}).toEqual([]);
    });

    // ---- S6: New Notebook from the browser ribbon ----
    await softStep('S6: click NEW NOTEBOOK in the ribbon -> a new notebook is created and opens', async () => {
      const btn = page.locator('[name="button-New-Notebook..."]').first();
      await btn.waitFor({timeout: 15_000});
      await btn.click();
      // The command saves the notebook before opening its view, which carries the notebook id.
      const res = await page.waitForFunction((seed) => {
        const v = (window as any).grok.shell.v;
        return v?.type === 'Notebook' && v.id && v.id !== seed ? v.id : false;
      }, seededId, {timeout: 90_000, polling: 250});
      newNotebookId = await res.jsonValue() as string;
      const found = await page.evaluate(async (id) => (await (window as any).grok.dapi.notebooks.find(id))?.id ?? null, newNotebookId);
      expect(found).toBe(newNotebookId);
    });
  }
  finally {
    // Notebook.template saves a placeholder TableInfo and uploads the open table; deleting the notebook keeps both.
    const placeholderIds = postedTables.filter((t) => seededId && t.notebook === seededId).map((t) => t.id);
    const left = await page.evaluate(async (args) => {
      const grok = (window as any).grok;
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
    }, {notebooks: [newNotebookId, seededId].filter((x): x is string => !!x),
      tables: [uploadedTableId, ...placeholderIds].filter((x): x is string => !!x)});
    expect(left, 'server leftovers after cleanup').toEqual([]);
  }

  if (stepErrors.length > 0)
    throw new Error('Step failures:\n' + stepErrors.map((e) => `- ${e.step}: ${e.error}`).join('\n'));
});
