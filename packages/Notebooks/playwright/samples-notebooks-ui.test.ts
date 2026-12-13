/* ---
sub_features_covered: [notebooks.browser.open, notebooks.editor.html-mode, notebooks.editor.edit-mode, notebooks.security.token-scrub, notebooks.samples.open]
--- */
// Opens every notebook the Samples package ships the way a user does: Browse > Notebooks, a double
// click on its card. The HTML view must show the stored notebook cell for cell (the same text and
// code cells, and output under exactly the code cells that have stored output), no error and no
// session token; EDIT must load the same number of cells into the editor. Running the cells is
// samples-notebooks-run.test.ts; nothing here is saved.
import {test, expect, Page} from '@playwright/test';
import {loginToDatagrok, specTestOptions} from '@datagrok-libraries/test/src/playwright/spec-login';
import {SAMPLE_NOTEBOOKS, TOKEN_PATTERN} from './samples';

test.use(specTestOptions);

type Stored = {id: string, cells: number, code: number, text: number, outputs: string};

async function storedNotebook(page: Page, sample: {friendlyName: string, nqName: string}): Promise<Stored | string> {
  return page.evaluate(async ({friendlyName, nqName}) => {
    const grok = (window as any).grok;
    const found = (await grok.dapi.notebooks.filter(`friendlyName = "${friendlyName}"`).list())
      .filter((n: any) => n.nqName === nqName);
    if (found.length !== 1)
      return `expected one notebook ${nqName} on the server, found ${found.length}`;
    const cells: any[] = (await grok.dapi.notebooks.find(found[0].id)).notebook.cells ?? [];
    const code = cells.filter((c) => c.cell_type === 'code');
    return {id: found[0].id, cells: cells.length, code: code.length, text: cells.length - code.length,
      outputs: code.map((c) => (c.outputs ?? []).length > 0 ? '1' : '0').join('')};
  }, sample);
}

for (const sample of SAMPLE_NOTEBOOKS) {
  test(`Notebooks / Samples: ${sample.friendlyName} opens from Browse in HTML and edit modes`, async ({page}) => {
    // A cold container start takes up to a minute before the view can render.
    test.setTimeout(240_000);
    await loginToDatagrok(page);
    const stored = await storedNotebook(page, sample);
    if (typeof stored === 'string')
      throw new Error(stored);

    await page.evaluate(async () => {
      const grok = (window as any).grok;
      grok.shell.closeAll();
      await (window as any).DG.Func.find({name: 'CmdBrowseNotebooks'})[0].apply();
    });
    const card = page.locator(`.d4-link-label[data-link="/notebook/${stored.id}"]`);
    await expect(card, 'the sample card in Browse > Notebooks').toHaveText(sample.friendlyName, {timeout: 60_000});
    await card.dblclick();

    const html = await page.waitForFunction((id) => {
      const grok = (window as any).grok;
      if (document.querySelector('.notebooks-error'))
        return {error: document.querySelector('.notebooks-error')!.textContent};
      const iframe = document.querySelector('.grok-notebook-view-container')?.shadowRoot?.querySelector('iframe');
      const doc = iframe?.contentDocument;
      if (grok.shell.v?.type !== 'Notebook' || grok.shell.v.id !== id || !doc || doc.readyState !== 'complete' ||
          !doc.querySelector('.cell'))
        return null;
      return {
        cells: doc.querySelectorAll('.cell').length,
        code: doc.querySelectorAll('.code_cell').length,
        text: doc.querySelectorAll('.text_cell').length,
        outputs: [...doc.querySelectorAll('.code_cell')].map((c) => c.querySelector('.output_area') ? '1' : '0').join(''),
        errors: doc.querySelectorAll('.output_error').length,
        source: doc.documentElement.outerHTML,
      };
    }, stored.id, {timeout: 120_000, polling: 500}).then((h) => h.jsonValue() as Promise<any>);

    expect(html.error, `${sample.friendlyName}: the view reported an error`).toBeUndefined();
    expect({cells: html.cells, code: html.code, text: html.text, outputs: html.outputs},
      `${sample.friendlyName}: the HTML view against the stored notebook`).toEqual(
      {cells: stored.cells, code: stored.code, text: stored.text, outputs: stored.outputs});
    expect(html.errors, `${sample.friendlyName}: error outputs in the HTML view`).toBe(0);
    expect(TOKEN_PATTERN.test(html.source), `${sample.friendlyName}: the session token is in the HTML view`).toBe(false);

    await page.locator('button.notebooks-action-button', {hasText: 'EDIT'}).click();
    // The editor renders cells lazily, so only the cell count is complete.
    await expect.poll(() => page.evaluate(() => {
      const doc = (document.querySelector('.notebooks-edit-iframe') as HTMLIFrameElement | null)?.contentDocument;
      return doc?.querySelectorAll('.jp-Cell').length ?? 0;
    }), {message: `${sample.friendlyName}: cells in the editor`, timeout: 120_000}).toBe(stored.cells);

    await page.evaluate(() => (window as any).grok.shell.closeAll());
  });
}
