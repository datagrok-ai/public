/* ---
sub_features_covered: [notebooks.api.convert, notebooks.container.start, notebooks.samples.execute, notebooks.security.token-scrub]
--- */
// Runs every notebook the Samples package ships, cell by cell, in the Notebooks Jupyter container
// (Notebooks:convertNotebook with execute = true, the call the notebook view makes), so a sample
// that no longer runs fails here instead of on a stand. The container's nbconvert stops at the
// first cell that raises, so a failing cell turns the call into an error: the spec then reports the
// cell and its error from the container log.
// The suite runs on one worker (playwright.config.ts): two notebooks at once in the one container
// have outlived the 60 s gateway timeout on release (HTTP 504).
// The executed page is also checked for error output a cell printed without raising, for a leaked
// session token, and for the cells that print: exactly the code cells that had output when the
// sample was saved, so a cell that silently stops printing fails too.
import {test, expect, Page} from '@playwright/test';
import {loginToDatagrok, specTestOptions} from '@datagrok-libraries/test/src/playwright/spec-login';
import {SAMPLE_NOTEBOOKS, TOKEN_PATTERN} from './samples';

test.use(specTestOptions);

// DatagrokAPI calls the server back from inside the container at the browser's API root; on a
// local stack that is localhost, which inside the container is the container itself.
const apiUnreachableFromContainer = /\/\/(localhost|127\.0\.0\.1)[:/]/.test(process.env.DATAGROK_URL ?? 'http://localhost:8888');

type Run = {error?: string, html?: string, savedOutputs?: string};

async function runNotebook(page: Page, sample: {friendlyName: string, nqName: string}): Promise<Run> {
  return page.evaluate(async ({friendlyName, nqName}) => {
    const grok = (window as any).grok;
    const found = (await grok.dapi.notebooks.filter(`friendlyName = "${friendlyName}"`).list())
      .filter((n: any) => n.nqName === nqName);
    if (found.length !== 1)
      return {error: `expected one notebook ${nqName} on the server, found ${found.length}`};
    const content = (await grok.dapi.notebooks.find(found[0].id)).notebook;
    const savedOutputs = (content.cells ?? []).filter((c: any) => c.cell_type === 'code')
      .map((c: any) => (c.outputs ?? []).length > 0 ? '1' : '0').join('');
    try {
      const blob = await grok.functions.call('Notebooks:convertNotebook',
        {notebook: JSON.stringify(content), format: 'html', execute: true});
      return {html: new TextDecoder('utf-8').decode(blob), savedOutputs};
    }
    catch (e: any) {
      // The thrown value is the response's status text, empty over HTTP/2: the cell is in the log.
      // A stand with several replicas logs from one of them, so the newest entry may be older.
      let cell = '';
      try {
        const container = await grok.dapi.docker.dockerContainers.filter('Notebooks-jupyter-notebook').first();
        const raw: string = (await grok.dapi.docker.dockerContainers.getContainerLogs(container.id, 3000)) ?? '';
        const log: string = raw.startsWith('"') ? JSON.parse(raw) : raw;
        const at = log.lastIndexOf('CellExecutionError');
        const loggedAt = at < 0 ? '' : log.slice(log.lastIndexOf('\n', at) + 1).split(' ')[0];
        cell = at < 0 ? 'no CellExecutionError in the container log' : `newest CellExecutionError in the container ` +
          `log (${loggedAt}): ${log.slice(at, at + 1500).replace(/^\S+Z /gm, '')}`
          .replace(/\x1b\[[0-9;]*m/g, '').replace(/eyJ[A-Za-z0-9_.-]+/g, '<token>');
      }
      catch (logError: any) {
        cell = `container log not readable: ${logError?.message ?? logError}`;
      }
      return {error: `${e?.message ?? e} | ${cell}`, savedOutputs};
    }
  }, sample);
}

// DatagrokAPI uploads the table customersInFrance and makes the dashboard Customers from it, shared
// with All users. Deletes what the session's user made since `since`, and reads the server back.
async function deleteDatagrokApiOutputs(page: Page, since: number): Promise<string[]> {
  return page.evaluate(async (since) => {
    const grok = (window as any).grok;
    const me = grok.shell.user.id;
    const left: string[] = [];
    // The upload also makes a project customersInFrance around the table; a name already taken gets a
    // suffix: Customers_2.
    for (const [source, names] of [[grok.dapi.projects, ['Customers', 'customersInFrance']], [grok.dapi.tables, ['customersInFrance']]] as const) {
      const named = new RegExp(`^(${names.join('|')})(_\\d+)?$`);
      const filter = `(${names.map((n) => `friendlyName like "${n}%"`).join(' or ')}) ` +
        `and author.id = "${me}" and createdOn > "${new Date(since - 60_000).toISOString()}"`;
      const made = async () => (await source.filter(filter).include('author').list())
        .filter((e: any) => (named.test(e.name) || named.test(e.friendlyName ?? '')) && e.author?.id === me &&
          new Date(e.createdOn).getTime() >= since - 60_000);
      for (const e of await made())
        await source.delete(e);
      for (const e of await made())
        left.push(`${e.name} ${e.id}`);
    }
    return left;
  }, since);
}

test('Notebooks / Samples: the server holds exactly the sample notebooks this spec runs', async ({page}) => {
  await loginToDatagrok(page);
  const nqNames: string[] = await page.evaluate(async (samples) => {
    const filter = ['package.shortName = "Samples"', ...samples.map((s) => `friendlyName = "${s.friendlyName}"`)].join(' or ');
    const all = await (window as any).grok.dapi.notebooks.filter(filter).list();
    return all.filter((n: any) => n.nqName.startsWith('Samples:') || samples.some((s) => s.name === n.name))
      .map((n: any) => n.nqName).sort();
  }, SAMPLE_NOTEBOOKS);
  expect(nqNames, 'a new or removed sample notebook needs a line in SAMPLE_NOTEBOOKS').toEqual(SAMPLE_NOTEBOOKS.map((s) => s.nqName).sort());
});

for (const sample of SAMPLE_NOTEBOOKS) {
  test(`Notebooks / Samples: ${sample.name} runs every cell without an error`, async ({page}) => {
    test.skip(sample.name === 'DatagrokAPI' && apiUnreachableFromContainer,
      'its cells call the server at a localhost API root, which the container cannot reach');
    // A cold container start takes up to a minute before the first cell runs.
    test.setTimeout(300_000);
    await loginToDatagrok(page);

    const started = Date.now();
    let run: Run;
    try {
      run = await runNotebook(page, sample);
    }
    finally {
      if (sample.name === 'DatagrokAPI')
        expect.soft(await deleteDatagrokApiOutputs(page, started), 'DatagrokAPI outputs left on the server').toEqual([]);
    }
    expect(run.error, `${sample.name}: a cell raised or the container did not answer`).toBeUndefined();

    const report = await page.evaluate((html) => {
      const doc = new DOMParser().parseFromString(html, 'text/html');
      return {
        printed: [...doc.querySelectorAll('.code_cell')].map((c) => c.querySelector('.output_area') ? '1' : '0').join(''),
        errors: doc.querySelectorAll('.output_error').length,
        stderr: [...doc.querySelectorAll('.output_stderr')]
          .map((e) => (e.textContent ?? '').trim()).filter((t) => /error|exception|traceback/i.test(t)),
        traceback: /Traceback \(most recent call last\)/.test(html),
      };
    }, run.html!);

    expect(report.traceback, `${sample.name}: a traceback was printed`).toBe(false);
    expect(report.errors, `${sample.name}: error outputs`).toBe(0);
    expect(report.stderr, `${sample.name}: a cell printed an error to stderr`).toEqual([]);
    expect(TOKEN_PATTERN.test(run.html!), `${sample.name}: the session token is in the executed page`).toBe(false);
    expect(report.printed, `${sample.name}: the code cells that print (1) and do not (0), saved vs executed`)
      .toBe(run.savedOutputs);
  });
}
