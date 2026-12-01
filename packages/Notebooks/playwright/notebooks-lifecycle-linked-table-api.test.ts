/* ---
sub_features_covered: [notebooks.entity.link, notebooks.entity.is-applicable, notebooks.entity.get-applicable-cases, notebooks.entity.from-json, notebooks.entity.generate-file-name, notebooks.api.find, notebooks.api.list, notebooks.api.save, notebooks.api.filter, notebooks.repository.save, notebooks.repository.find, notebooks.repository.delete, notebooks.repository.delete-tables-relations, notebooks.repository.by-tag, notebooks.repository.audit-hooks, notebooks.routes.save, notebooks.routes.get, notebooks.routes.delete, notebooks.routes.list, notebooks.service.save-notebook, notebooks.service.get-notebook, notebooks.service.delete-notebook, notebooks.service.get-notebooks-filtered, notebooks.service.get-notebooks-count, notebooks.meta.open-tables-in-notebook, notebooks.meta.new-notebook]
--- */
// Pure JS-API apitest for the Notebooks CRUD lifecycle via grok.dapi.notebooks.
// Seeds a server notebook linked to an open demog table with CmdOpenInNotebook (no JS-API
// Notebook factory exists), then round-trips it: find (name + .ipynb body intact, the demog
// download line), list/count/order, rename via friendlyName + save, and delete (verifying removal
// and that a new notebook can still be created). All work is grok.dapi / DG.Func.apply() in
// page.evaluate — no DOM driving of the app.
// The notebook's linked TableInfo list (Notebook.tables) has no JS getter; the link is checked
// through the download line Notebook.template writes for each linked table.
import {test, expect} from '@playwright/test';
import {loginToDatagrok, specTestOptions, softStep, stepErrors} from '@datagrok-libraries/test/src/playwright/spec-login';

declare const grok: any;
declare const DG: any;

test.use(specTestOptions);

test('Notebooks Lifecycle (apitest) — linked-table source class CRUD round-trip via grok.dapi.notebooks', async ({page}) => {
  test.setTimeout(300_000);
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

  let seededId = null as string | null;
  let dfId = null as string | null;
  let recreatedId = null as string | null;
  const renameTarget = `automator-lifecycle-${Date.now()}`;

  try {
    await softStep('S1: Seed a demog-linked notebook via CmdOpenInNotebook (open-tables-in-notebook / api.save / service.save / repository.save)', async () => {
      const out = await page.evaluate(async () => {
        const df = await grok.dapi.files.readCsv('System:DemoFiles/demog.csv');
        grok.shell.addTableView(df);
        const prevId = grok.shell.o?.id;
        await (window as any).DG.Func.find({name: 'CmdOpenInNotebook'})[0].apply();
        for (let i = 0; i < 80; i++) {
          const id = grok.shell.o?.id;
          if (id && id !== prevId)
            return {id: id as string, dfId: df.id as string};
          await new Promise((r) => setTimeout(r, 250));
        }
        throw new Error('CmdOpenInNotebook did not make a new notebook current within 20 s');
      });
      seededId = out.id;
      dfId = out.dfId;
    });

    await softStep('S2: Round-trip find (api.find / routes.get / service.get-notebook / repository.find) — name, .ipynb body and demog link intact', async () => {
      const out = await page.evaluate(async (id) => {
        const ent: any = await grok.dapi.notebooks.find(id);
        return {
          id: ent?.id ?? null,
          friendlyName: ent?.friendlyName ?? null,
          cells: Array.isArray(ent?.notebook?.cells) ? ent.notebook.cells.length : -1,
          kernelspec: ent?.notebook?.metadata?.kernelspec?.name ?? null,
          source: ent ? (ent.notebook.cells[0].source as string[]).join('') : '',
        };
      }, seededId);
      expect(out.id, 'find(seedId) returns the persisted entity').toBe(seededId);
      expect(out.friendlyName, 'the notebook is named after the open table').toBe('Table');
      expect(out.cells, 'Notebook.template writes one code cell').toBe(1);
      expect(out.kernelspec).toBe('python3');
      expect(out.source.match(/api\.tables\.download\('[^']+'\)/g), 'tables the notebook downloads')
        .toEqual([`api.tables.download('${dfId}')`]);
    });

    await softStep('S3: List / count / order (api.list / routes.list / service.get-notebooks-filtered / service.get-notebooks-count)', async () => {
      const out = await page.evaluate(async (id) => {
        const top = await grok.dapi.notebooks.order('createdOn', true).list({pageSize: 10});
        const asc = await grok.dapi.notebooks.order('name').list({pageSize: 1});
        const desc = await grok.dapi.notebooks.order('name', true).list({pageSize: 1});
        return {
          seedInTop: top.some((n: any) => n.id === id),
          countById: await grok.dapi.notebooks.filter(`id = "${id}"`).count(),
          listById: (await grok.dapi.notebooks.filter(`id = "${id}"`).list()).map((n: any) => n.id),
          ascFirst: (asc[0]?.name ?? '') as string,
          descFirst: (desc[0]?.name ?? '') as string,
        };
      }, seededId);
      expect(out.seedInTop, 'the freshly-seeded notebook is in the newest-first top-10').toBe(true);
      expect(out.countById, 'count() filtered by the seed id').toBe(1);
      expect(out.listById, 'list() filtered by the seed id').toEqual([seededId]);
      expect(out.ascFirst.localeCompare(out.descFirst, undefined, {sensitivity: 'base'}),
        `the first name ascending (${out.ascFirst}) sorts before the first name descending (${out.descFirst})`).toBeLessThan(0);
    });

    await softStep('S4: Rename via friendlyName + save (rename_notebook — api.save / repository.save)', async () => {
      const value = await page.evaluate(async (args) => {
        const ent: any = await grok.dapi.notebooks.find(args.id);
        ent.friendlyName = args.name;
        await grok.dapi.notebooks.save(ent);
        return (await grok.dapi.notebooks.find(args.id)).friendlyName;
      }, {id: seededId, name: renameTarget});
      expect(value, 'friendlyName after save and find').toBe(renameTarget);
    });

    await softStep('S5: Delete (delete_notebook — api.delete / routes.delete / service.delete / repository.delete + delete-tables-relations) and verify removal', async () => {
      const after = await page.evaluate(async (id) => {
        await grok.dapi.notebooks.delete(await grok.dapi.notebooks.find(id));
        return (await grok.dapi.notebooks.find(id))?.id ?? null;
      }, seededId);
      expect(after, 'find(seedId) after delete').toBeNull();

      // repository.delete clears the notebooks_tables rows; a new notebook must still save.
      recreatedId = await page.evaluate(async () => {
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
      expect(await page.evaluate(async (id) => (await grok.dapi.notebooks.find(id))?.id ?? null, recreatedId),
        'a new notebook can be created after delete').toBe(recreatedId);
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
    }, {notebooks: [seededId, recreatedId].filter((x): x is string => !!x),
      tables: [seededId ? dfId : null, ...placeholderIds].filter((x): x is string => !!x)});
    expect(left, 'server leftovers after cleanup').toEqual([]);
  }

  if (stepErrors.length > 0) {
    const summary = stepErrors.map((e) => `  - ${e.step}: ${e.error}`).join('\n');
    throw new Error(`${stepErrors.length} step(s) failed:\n${summary}`);
  }
});
