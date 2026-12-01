/* ---
sub_features_covered: [samples.projects.open, projects.open, projects.tables, projects.layouts, projects.notebooks]
--- */
// Opens every project the Samples package ships and checks what the user gets: the tables with
// their row and column counts, the views and the viewers of each table view, with no error balloon
// and no error in the console. The project data is the package's S3 folder (projects/content.json),
// so the numbers below are the data's own (measured on release, 2026-12-01).
import {test, expect, Page} from '@playwright/test';
import {loginToDatagrok, specTestOptions} from '@datagrok-libraries/test/src/playwright/spec-login';

test.use(specTestOptions);

type Expected = {tables: string[], views: string[], viewers: string[]};

const PROJECTS: {[nqName: string]: Expected} = {
  'Samples:Zbb': {
    tables: ['99_p0_ph7:574356x2', '99_p1_ph6-8:72033x2', '99_p2_ph8-9.5:63683x2', '99_p3_4.5-6:48745x2'],
    views: ['TableView:99_p0_ph7', 'TableView:99_p1_ph6-8', 'TableView:99_p2_ph8-9.5', 'TableView:99_p3_4.5-6'],
    viewers: ['Grid', 'Grid', 'Grid', 'Grid'],
  },
  'Samples:Wells': {tables: ['Wells:3020x5'], views: ['TableView:Wells'], viewers: ['Grid']},
  'Samples:Pic50': {
    tables: ['Desc_canvas_aug30:1522x595', 'Crystal_desc_canvas_aug30:25x595'],
    views: ['TableView:Desc_canvas_aug30', 'TableView:Crystal_desc_canvas_aug30'],
    viewers: ['Grid', 'Grid'],
  },
  'Samples:ScottishHillsPyodide': {
    tables: ['scottish_hills:282x5'], views: ['TableView:scottish_hills'],
    viewers: ['Filters+Grid+Scripting Viewer+Scripting Viewer+Scripting Viewer'],
  },
  'Samples:Models': {
    tables: ['demog:5850x11', 'crime:630x24', 'winequality:6497x13', 'Lifeboats:18x9', 'voteincome:1500x8',
      'free1:450x12', 'solubility_train:1025x15', 'us_locations_with_sales:13509x12'],
    views: ['TableView:demog', 'TableView:crime', 'TableView:winequality', 'TableView:Lifeboats',
      'TableView:voteincome', 'TableView:free1', 'TableView:solubility_train', 'TableView:us_locations_with_sales'],
    viewers: ['Grid', 'Grid', 'Grid', 'Grid', 'Grid', 'Grid', 'Grid', 'Grid'],
  },
  'Samples:ItNetwork': {tables: ['corp_net:64x7'], views: ['TableView:corp_net'], viewers: ['Grid+Network diagram']},
  'Samples:Eeg': {tables: ['eeg:25422x22'], views: ['TableView:eeg'], viewers: ['Grid+Markup+Markup']},
  'Samples:Demog': {tables: ['demog:5850x11'], views: ['TableView:demog'], viewers: ['Grid']},
  'Samples:DemoNotebooks': {tables: ['wells:3020x5'], views: ['TableView:wells', 'Notebook:Notebook'], viewers: ['Grid']},
  'Samples:DemoDatagrokApi': {tables: [], views: [], viewers: []},
  'Samples:DemoCoffeeCompany': {
    tables: ['us_locations_with_sales:13509x12'], views: ['TableView:us_locations_with_sales'], viewers: ['Grid'],
  },
  'Samples:ChemicalSpaceUsingTSNE': {
    tables: ['sar_small:200x27'], views: ['TableView:sar_small', 'Notebook:Notebook'], viewers: ['Grid'],
  },
  'Samples:ChemicalPluginsDemo': {
    tables: ['99_p0_ph7:574356x2', 'smiles:1000x20'], views: ['TableView:99_p0_ph7', 'TableView:smiles'],
    viewers: ['Grid', 'Grid'],
  },
};

async function samplesProjects(page: Page): Promise<{id: string, nqName: string}[]> {
  return page.evaluate(async () => (await (window as any).grok.dapi.projects.list({pageSize: 2000}))
    .filter((p: any) => (p.nqName ?? '').startsWith('Samples:')).map((p: any) => ({id: p.id, nqName: p.nqName})));
}

test('Samples / Projects: the server holds each sample project once, and no other', async ({page}) => {
  await loginToDatagrok(page);
  const names = (await samplesProjects(page)).map((p) => p.nqName).sort();
  expect(names, 'Samples projects on the server').toEqual(Object.keys(PROJECTS).sort());
});

for (const [nqName, expected] of Object.entries(PROJECTS)) {
  test(`Samples / Projects: ${nqName} opens its tables, views and viewers`, async ({page}) => {
    // Zbb and ChemicalPluginsDemo load a table of 574356 rows.
    test.setTimeout(300_000);
    await loginToDatagrok(page);
    const consoleErrors: string[] = [];
    page.on('console', (m) => {
      // a failed request is logged by the browser too; the server answer is not this page's error
      if (m.type() === 'error' && !m.text().startsWith('Failed to load resource'))
        consoleErrors.push(m.text());
    });
    const ids = (await samplesProjects(page)).filter((p) => p.nqName === nqName).map((p) => p.id);
    expect(ids, `projects named ${nqName}`).toHaveLength(1);

    const opened = await page.evaluate(async (id) => {
      const grok = (window as any).grok;
      grok.shell.closeAll();
      const errorBalloons: string[] = (window as any).__errorBalloons = [];
      (window as any).__balloonObserver?.disconnect();
      const observer = (window as any).__balloonObserver = new MutationObserver(() => document
        .querySelectorAll('.grok-balloon.error, .d4-balloon.error').forEach((b) => errorBalloons.push((b.textContent ?? '').trim())));
      observer.observe(document.body, {childList: true, subtree: true});
      try {
        await (await grok.dapi.projects.find(id)).open();
        return {};
      }
      catch (e: any) {
        return {error: String(e?.message ?? e)};
      }
    }, ids[0]);
    expect(opened.error, `${nqName}: open`).toBeUndefined();

    const state = async () => page.evaluate(() => {
      const grok = (window as any).grok;
      const views = [...grok.shell.views].filter((v: any) => v.type !== 'datagrok');
      return {
        tables: grok.shell.tables.map((t: any) => `${t.name}:${t.rowCount}x${t.columns.length}`),
        views: views.map((v: any) => `${v.type}:${v.name}`),
        viewers: views.filter((v: any) => v.type === 'TableView')
          .map((v: any) => Array.from(v.viewers).map((x: any) => x.type).sort().join('+')),
      };
    });
    await expect.poll(state, {message: `${nqName}: what the project opened`, timeout: 120_000}).toEqual(expected);
    const errorBalloons = await page.evaluate(() => {
      (window as any).__balloonObserver.disconnect();
      return [...new Set((window as any).__errorBalloons as string[])];
    });
    expect(errorBalloons, `${nqName}: error balloons`).toEqual([]);
    expect(consoleErrors, `${nqName}: console errors`).toEqual([]);
    await page.evaluate(() => (window as any).grok.shell.closeAll());
  });
}
