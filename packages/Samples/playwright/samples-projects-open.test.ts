/* ---
sub_features_covered: [samples.projects.open, projects.open, projects.tables, projects.layouts, projects.notebooks]
--- */
// Opens every project the Samples package ships and checks what the user gets: the tables with
// their row and column counts, the views and the viewers of each table view, with no error balloon
// and no error in the console. The numbers below are the data's own (measured on release,
// 2026-12-01): update them here when the package's projects or the S3 data change.
import {test, expect, Page} from '@playwright/test';
import {loginToDatagrok, specTestOptions} from '@datagrok-libraries/test/src/playwright/spec-login';
import {armBalloonRecorder, expectNoBalloonSinceArmed} from '@datagrok-libraries/test/src/playwright/balloons';

test.use(specTestOptions);

type Expected = {tables: string[], views: string[], viewers: string[]};

// Their tables are only in the package's S3 folder (projects/content.json): a stand that has not loaded it
// lacks the project, opens it empty, or never finishes opening it.
const FROM_S3 = ['Samples:Zbb', 'Samples:Wells', 'Samples:Pic50', 'Samples:Models', 'Samples:ChemicalPluginsDemo'];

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
  'Samples:Demog': {tables: ['demog:5850x11'], views: ['TableView:demog'], viewers: ['Bar chart+Grid+Histogram+Line chart+Scatter plot']},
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
  return page.evaluate(async () => (await (window as any).grok.dapi.projects.filter('package.shortName = "Samples"').list({pageSize: 500}))
    .map((p: any) => ({id: p.id, nqName: p.nqName})));
}

test('Samples / Projects: the server holds each sample project once, and no other', async ({page}) => {
  await loginToDatagrok(page);
  const names = (await samplesProjects(page)).map((p) => p.nqName).sort();
  const expected = Object.keys(PROJECTS).filter((n) => !FROM_S3.includes(n) || names.includes(n)).sort();
  expect(names, 'Samples projects on the server').toEqual(expected);
});

for (const [nqName, expected] of Object.entries(PROJECTS)) {
  test(`Samples / Projects: ${nqName} opens its tables, views and viewers`, async ({page}) => {
    // Zbb and ChemicalPluginsDemo load a table of 574356 rows.
    test.setTimeout(300_000);
    await loginToDatagrok(page);
    const ids = (await samplesProjects(page)).filter((p) => p.nqName === nqName).map((p) => p.id);
    test.skip(ids.length === 0 && FROM_S3.includes(nqName), `${nqName} comes from the package's S3 folder, which this stand has not loaded`);
    expect(ids, `projects named ${nqName}`).toHaveLength(1);
    const consoleErrors: string[] = [];
    page.on('console', (m) => {
      // a failed request is logged by the browser too; the server answer is not this page's error
      if (m.type() === 'error' && !m.text().startsWith('Failed to load resource'))
        consoleErrors.push(m.text());
    });

    await page.evaluate(() => (window as any).grok.shell.closeAll());
    await armBalloonRecorder(page);
    const opened = await page.evaluate(async ({id, s3}) => {
      const grok = (window as any).grok;
      try {
        const open = (await grok.dapi.projects.find(id)).open().then(() => 'opened');
        const done = s3 ? await Promise.race([open, new Promise((r) => setTimeout(() => r('timeout'), 90_000))]) : await open;
        return {done, tables: grok.shell.tables.length};
      }
      catch (e: any) {
        return {error: String(e?.message ?? e)};
      }
    }, {id: ids[0], s3: FROM_S3.includes(nqName)});
    expect(opened.error, `${nqName}: open`).toBeUndefined();
    test.skip(FROM_S3.includes(nqName) && (opened.done === 'timeout' || opened.tables === 0),
      `${nqName} keeps its tables in the package's S3 folder, which this stand has not loaded (${opened.done}, ${opened.tables} tables)`);

    const state = async () => page.evaluate(() => {
      const grok = (window as any).grok;
      const views = [...grok.shell.views].filter((v: any) => v.type !== 'datagrok');
      // the order tables and views open in is not part of the project, and differs between stands
      return {
        tables: grok.shell.tables.map((t: any) => `${t.name}:${t.rowCount}x${t.columns.length}`).sort(),
        views: views.map((v: any) => `${v.type}:${v.name}`).sort(),
        viewers: views.filter((v: any) => v.type === 'TableView')
          .map((v: any) => Array.from(v.viewers).map((x: any) => x.type).sort().join('+')).sort(),
      };
    });
    const sorted = {tables: [...expected.tables].sort(), views: [...expected.views].sort(), viewers: [...expected.viewers].sort()};
    await expect.poll(state, {message: `${nqName}: what the project opened`, timeout: 120_000}).toEqual(sorted);
    await expectNoBalloonSinceArmed(page, `${nqName}: open`);
    expect(consoleErrors, `${nqName}: console errors`).toEqual([]);
    await page.evaluate(() => (window as any).grok.shell.closeAll());
  });
}
