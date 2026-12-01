/* ---
sub_features_covered: [notebooks.menu.open-in-notebook, notebooks.meta.open-tables-in-notebook, notebooks.entity.template, notebooks.api.save, notebooks.editor.html-mode, notebooks.editor.ribbon.html-mode, notebooks.entity.create, notebooks.editor.handle-path, notebooks.menu.delete, notebooks.meta.delete, notebooks.api.delete]
--- */
// Notebooks / Create — UI smoke covering Open in Notebook (Scenario 1), View as HTML
// (Scenario 2), and Delete via the Context Panel Actions (Scenario 3). Scenarios 4-5
// (Download formats, .ipynb drag-drop import) live in the create-ui.md manual companion.
import {test, expect} from '@playwright/test';
import {loginToDatagrok, specTestOptions, softStep, stepErrors} from '@datagrok-libraries/test/src/playwright/spec-login';

test.use(specTestOptions);

// scenario: Create Notebook — Scenarios 1 (Open demog table in Notebook) + 2 (View notebook as HTML)
test('Notebooks / Create (UI Smoke): open demog in Notebook -> view as HTML', async ({page}) => {
  test.setTimeout(240_000);
  stepErrors.length = 0;

  let notebookId = null as string | null;
  let dfId = null as string | null;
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
    // ---- Setup: open demog.csv as the active table ----
    // readCsv reaches the same TableView state the Open-in-Notebook command consumes (it reads grok.shell.t).
    await softStep('Setup: open demog.csv and make it the active table', async () => {
      const info = await page.evaluate(async () => {
        const grok = (window as any).grok;
        const df = await grok.dapi.files.readCsv('System:DemoFiles/demog.csv');
        grok.shell.addTableView(df);
        return {rows: df.rowCount, id: df.id};
      });
      await page.locator('[name="viewer-Grid"]').waitFor({timeout: 60_000});
      expect(info.rows).toBe(5850);
      dfId = info.id;
    });

    // ---- Scenario 1: ML | Notebooks | Open in Notebook (UI top-menu) ----
    await softStep('Scenario 1: ML | Notebooks | Open in Notebook -> notebook view opens + persists', async () => {
      // The Open-in-Notebook leaf stays zero-size until the Notebooks group is hovered.
      await page.locator('[name="div-ML"]').first().click({timeout: 10_000});
      const nbGroup = page.locator('[name="div-ML---Notebooks"]').first();
      await nbGroup.waitFor({state: 'attached', timeout: 8_000});
      await nbGroup.hover({timeout: 8_000});
      const leaf = page.locator('[name="div-ML---Notebooks---Open-in-Notebook"]').first();
      await leaf.waitFor({state: 'visible', timeout: 15_000});

      const errors: string[] = [];
      const onConsole = (msg: import('@playwright/test').ConsoleMessage) => {
        // Resource failures are reported by the response listener, which knows the URL.
        if (msg.type() === 'error' && !msg.text().startsWith('Failed to load resource'))
          errors.push(msg.text());
      };
      const onPageError = (err: Error) => errors.push(err.message);
      // The help pane asks for docs the local stand does not serve.
      const onResponse = (r: import('@playwright/test').Response) => {
        if (r.status() >= 400 && !new URL(r.url()).pathname.startsWith('/help/'))
          errors.push(`${r.status()} ${r.url()}`);
      };
      page.on('console', onConsole);
      page.on('pageerror', onPageError);
      page.on('response', onResponse);
      await leaf.click();

      const res = await page.waitForFunction(() => {
        const grok = (window as any).grok;
        const v = grok.shell.v; const o = grok.shell.o;
        return v?.type === 'Notebook' && o?.id && v.id === o.id ? o.id : false;
      }, null, {timeout: 90_000, polling: 250});
      notebookId = await res.jsonValue() as string;
      await page.locator('[name="button-HTML"]').first().waitFor({state: 'visible', timeout: 60_000});
      page.off('console', onConsole);
      page.off('pageerror', onPageError);
      page.off('response', onResponse);
      expect(errors, 'errors while Open in Notebook created and opened the notebook').toEqual([]);

      const stored = await page.evaluate(async (id) => {
        const nb = await (window as any).grok.dapi.notebooks.find(id);
        return nb ? {name: nb.name as string, source: (nb.notebook.cells[0].source as string[]).join('')} : null;
      }, notebookId);
      expect(stored, 'the notebook is on the server').not.toBeNull();
      await expect.poll(() => page.evaluate(() => (window as any).grok.shell.v?.name), {message: 'the view is named after the notebook'})
        .toBe(stored!.name);
      // Notebook.template writes one download line per open table, here the uploaded demog.
      const downloads = stored!.source.match(/api\.tables\.download\('[^']+'\)/g) ?? [];
      expect(downloads, 'tables the notebook downloads').toEqual([`api.tables.download('${dfId}')`]);
    });

    // ---- Scenario 2: View notebook as HTML (UI ribbon button) ----
    await softStep('Scenario 2: click HTML in the notebook ribbon -> the HTML view renders', async () => {
      const htmlBtn = page.locator('[name="button-HTML"]').first();
      await htmlBtn.waitFor({timeout: 60_000, state: 'visible'});
      await htmlBtn.click();
      // button-EDIT mounts only after the notebook is converted in the notebooks-jupyter-notebook
      // container, so a red here carries the container's status.
      const editShown = await page.locator('[name="button-EDIT"]').first()
        .waitFor({state: 'visible', timeout: 90_000}).then(() => true, () => false);
      if (!editShown) {
        const status = await page.evaluate(async () => {
          const c = await (window as any).grok.dapi.docker.dockerContainers.filter('Notebooks-jupyter-notebook').first();
          return c ? c.status : 'no container';
        });
        throw new Error(`button-EDIT did not appear 90 s after the HTML click; notebooks container status: ${status}`);
      }
      expect(await page.evaluate(() => (window as any).grok.shell.v?.id)).toBe(notebookId);
      await expect(page.locator('.grok-notebook-view-container')).toHaveCount(1);
      expect(await page.evaluate(() => !!document.querySelector('.grok-notebook-view-container')!.shadowRoot
        ?.querySelector('iframe.grok-notebook-view-iframe')), 'the HTML iframe').toBe(true);
      await expect(page.locator('.notebooks-error')).toHaveCount(0);
      await expect(page.locator('.d4-combo-popup .fa-arrow-to-bottom').first(), 'the Download icon').toBeVisible();
    });

    // ---- Scenario 3: Delete the created notebook via the Context Panel Actions > Delete (UI) ----
    // The just-created notebook is the current object, so its Context Panel Actions pane exposes Delete
    // without a gallery round-trip.
    await softStep('Scenario 3: delete the notebook via Context Panel Actions > Delete -> removed from server', async () => {
      await page.evaluate(() => { (window as any).grok.shell.windows.showContextPanel = true; });
      const section = page.locator('.grok-prop-panel [name="div-section--Actions"]').first();
      await section.waitFor({state: 'visible', timeout: 30_000});
      await expect(page.locator('.d4-balloon')).toHaveCount(0, {timeout: 30_000});
      await section.click();
      const pane = page.locator('.grok-prop-panel .d4-accordion-pane', {has: page.locator('[name="div-section--Actions"]')});
      await pane.locator('.d4-link-action', {hasText: /^Delete$/}).first().click({timeout: 30_000});

      const friendlyName = await page.evaluate(async (id) => (await (window as any).grok.dapi.notebooks.find(id)).friendlyName, notebookId);
      const dialog = page.locator('.d4-dialog', {hasText: `Delete notebook "${friendlyName}"?`});
      await dialog.locator('[name="button-YES"]').click({timeout: 15_000});
      await expect(dialog).toHaveCount(0);

      await expect.poll(() => page.evaluate(async (id) => (await (window as any).grok.dapi.notebooks.find(id))?.id ?? null, notebookId),
        {message: 'the deleted notebook should no longer resolve on the server'}).toBeNull();
    });
  }
  finally {
    // Notebook.template saves a placeholder TableInfo and uploads the open table; deleting the notebook keeps both.
    const placeholderIds = postedTables.filter((t) => notebookId && t.notebook === notebookId).map((t) => t.id);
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
    }, {notebooks: [notebookId].filter((x): x is string => !!x),
      tables: [notebookId ? dfId : null, ...placeholderIds].filter((x): x is string => !!x)});
    expect(left, 'server leftovers after cleanup').toEqual([]);
  }

  if (stepErrors.length > 0)
    throw new Error('Step failures:\n' + stepErrors.map((e) => `- ${e.step}: ${e.error}`).join('\n'));
});
