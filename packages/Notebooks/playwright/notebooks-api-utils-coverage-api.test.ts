/* ---
sub_features_covered: [notebooks.routes.count, notebooks.editor.utils, notebooks.editor.utils.get-auth-token, notebooks.meta.render-preview, notebooks.meta.get-view]
--- */
// Pure JS-API apitest for Notebooks utility/route coverage. Seeds a temporary
// server notebook via CmdNewNotebook, then exercises: the count route, the
// Notebooks package function registration, notebookView resolution, and delete.
// Scope-reduced: get-auth-token (per-page SESSION_TOKEN) and render-preview have no
// JS bridge, so they're asserted structurally here and covered server-side.
import {test, expect, Page} from '@playwright/test';
import {loginToDatagrok, specTestOptions, softStep, stepErrors} from '@datagrok-libraries/test/src/playwright/spec-login';

declare const grok: any;

test.use(specTestOptions);

// CmdNewNotebook makes the new notebook the current object of this page once it is saved.
function newNotebook(page: Page): Promise<string> {
  return page.evaluate(async () => {
    const grok = (window as any).grok;
    const prevId = grok.shell.o?.id;
    await (window as any).DG.Func.find({name: 'CmdNewNotebook'})[0].apply();
    for (let i = 0; i < 80; i++) {
      const id = grok.shell.o?.id;
      if (id && id !== prevId)
        return id as string;
      await new Promise((r) => setTimeout(r, 250));
    }
    throw new Error('CmdNewNotebook did not make a new notebook current within 20 s');
  });
}

test('Notebooks API Utilities and Route Coverage (apitest) — count route, editor utils, view-resolution helpers', async ({page}) => {
  test.setTimeout(300_000);
  stepErrors.length = 0;

  await loginToDatagrok(page);
  await page.evaluate(() => {
    document.body.classList.add('selenium');
    grok.shell.windows.simpleMode = true;
    grok.shell.closeAll();
  });

  const created: string[] = [];
  let savedId = null as string | null;

  try {
    await softStep('Setup: seed a temporary server notebook via CmdNewNotebook', async () => {
      savedId = await newNotebook(page);
      created.push(savedId);
      expect(await page.evaluate(async (id) => (await grok.dapi.notebooks.find(id))?.id ?? null, savedId)).toBe(savedId);
    });

    await softStep('S1: count() (routes.count / service.get-notebooks-count) counts a new notebook exactly once, and not after delete', async () => {
      const total = await page.evaluate(() => grok.dapi.notebooks.count());
      expect(Number.isInteger(total) && total >= 1, `count() is a positive integer (observed: ${total})`).toBe(true);

      const id = await newNotebook(page);
      created.push(id);
      const countById = (nbId: string) => page.evaluate((x) => grok.dapi.notebooks.filter(`id = "${x}"`).count(), nbId);
      expect(await countById(id), 'count() filtered by the new id').toBe(1);
      await page.evaluate(async (x) => grok.dapi.notebooks.delete(await grok.dapi.notebooks.find(x)), id);
      expect(await countById(id), 'count() filtered by the deleted id').toBe(0);
    });

    // getAuthToken is module-internal, not a registered function; this only checks the package
    // registers the functions the token plumbing lives in.
    await softStep('S2: registration sanity — Notebooks package and its initContainer / notebookView / convertNotebook functions', async () => {
      const out = await page.evaluate(() => {
        const funcs: any[] = (window as any).DG.Func.find({package: 'Notebooks'});
        return {packages: [...new Set(funcs.map((f) => f.package.name))], fns: funcs.map((f) => f.name as string)};
      });
      expect(out.packages, 'packages the Notebooks functions come from').toEqual(['Notebooks']);
      for (const f of ['initContainer', 'notebookView', 'convertNotebook'])
        expect(out.fns, `Notebooks:${f} is registered`).toContain(f);
    });

    await softStep('S3: notebookView resolves the Notebook view of the seeded notebook (meta.get-view / meta.render-preview)', async () => {
      await page.evaluate(async (id) => {
        (window as any).__nbView = await grok.functions.call('Notebooks:notebookView', {params: {id}, path: ''});
      }, savedId);
      await page.waitForFunction((id) => {
        const v = (window as any).__nbView;
        return v?.type === 'Notebook' && v.notebook?.id === id &&
          !!v.root.querySelector('.grok-notebook-view-container')?.shadowRoot?.querySelector('iframe.grok-notebook-view-iframe');
      }, savedId, {timeout: 120_000, polling: 250});
      expect(await page.evaluate(() => (window as any).__nbView.root.querySelector('.notebooks-error')?.textContent ?? null)).toBeNull();
      await page.evaluate(() => {
        (window as any).__nbView.close();
        delete (window as any).__nbView;
      });
    });

    await softStep('S4: delete the seeded notebook (routes.delete) and verify it is no longer retrievable', async () => {
      const after = await page.evaluate(async (id) => {
        await grok.dapi.notebooks.delete(await grok.dapi.notebooks.find(id));
        return (await grok.dapi.notebooks.find(id))?.id ?? null;
      }, savedId);
      expect(after, 'find(savedId) after delete').toBeNull();
    });
  }
  finally {
    const left = await page.evaluate(async (ids) => {
      const problems: string[] = [];
      for (const id of ids) {
        try {
          const nb = await grok.dapi.notebooks.find(id);
          if (nb)
            await grok.dapi.notebooks.delete(nb);
          if (await grok.dapi.notebooks.find(id))
            problems.push(`notebook ${id} still on the server`);
        }
        catch (e) { problems.push(`notebook ${id}: ${e}`); }
      }
      grok.shell.closeAll();
      return problems;
    }, created);
    expect(left, 'server leftovers after cleanup').toEqual([]);
  }

  if (stepErrors.length > 0) {
    const summary = stepErrors.map((e) => `  - ${e.step}: ${e.error}`).join('\n');
    throw new Error(`${stepErrors.length} step(s) failed:\n${summary}`);
  }
});
