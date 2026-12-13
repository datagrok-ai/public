import {Page} from '@playwright/test';

// The command saves the notebook and makes it the current object of the page.
export async function newNotebook(page: Page, command: 'CmdNewNotebook' | 'CmdOpenInNotebook' = 'CmdNewNotebook'): Promise<string> {
  const prevId = await page.evaluate(() => (window as any).grok.shell.o?.id ?? null);
  await page.evaluate((name) => (window as any).DG.Func.find({name})[0].apply(), command);
  const id = await page.waitForFunction((prev) => {
    const id = (window as any).grok.shell.o?.id;
    return id && id !== prev ? id : false;
  }, prevId, {timeout: 20_000, polling: 250});
  return await id.jsonValue() as string;
}

// Open in Notebook on the open table; returns the notebook and the uploaded table its cell downloads.
export async function seedLinkedNotebook(page: Page, friendlyName?: string): Promise<{id: string, tableId: string | null}> {
  const id = await newNotebook(page, 'CmdOpenInNotebook');
  // The command opens the editor after saving; it must land before the spec opens another view.
  await page.waitForFunction((id) => (window as any).grok.shell.v?.type === 'Notebook' && (window as any).grok.shell.v?.id === id,
    id, {timeout: 60_000, polling: 250});
  const tableId = await page.evaluate(async (args) => {
    const grok = (window as any).grok;
    const nb = await grok.dapi.notebooks.find(args.id);
    if (args.friendlyName) {
      nb.friendlyName = args.friendlyName;
      await grok.dapi.notebooks.save(nb);
    }
    const source: string = nb.notebook.cells[0].source.join('');
    return source.match(/api\.tables\.download\('([^']+)'\)/)?.[1] ?? null;
  }, {id, friendlyName});
  return {id, tableId};
}

// Notebook.template saves a placeholder TableInfo per open table; deleting the notebook keeps it.
export function trackPlaceholderTables(page: Page): (notebookId: string | null) => string[] {
  const posted: {id: string, notebook?: string}[] = [];
  page.on('request', (r) => {
    if (r.method() === 'POST' && /\/api\/tables\?/.test(r.url())) {
      const body = JSON.parse(r.postData() ?? '{}');
      posted.push({id: body.id, notebook: body.metaParams?.notebook});
    }
  });
  return (notebookId) => notebookId ? posted.filter((t) => t.notebook === notebookId).map((t) => t.id) : [];
}

// Deletes the notebooks and tables, reads the server back and returns what is still there.
export function deleteNotebooksAndTables(page: Page, notebooks: (string | null)[], tables: (string | null)[] = []): Promise<string[]> {
  return page.evaluate(async (args) => {
    const grok = (window as any).grok;
    const problems: string[] = [];
    for (const [kind, source, ids] of [['notebook', grok.dapi.notebooks, args.notebooks], ['table', grok.dapi.tables, args.tables]]) {
      for (const id of ids) {
        try {
          const e = await source.find(id);
          if (e)
            await source.delete(e);
          if (await source.find(id))
            problems.push(`${kind} ${id} still on the server`);
        }
        catch (e) { problems.push(`${kind} ${id}: ${e}`); }
      }
    }
    grok.shell.closeAll();
    return problems;
  }, {notebooks: notebooks.filter((x): x is string => !!x), tables: tables.filter((x): x is string => !!x)});
}
