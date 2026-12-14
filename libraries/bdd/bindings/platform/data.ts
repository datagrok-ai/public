import {Locator, Page} from '@playwright/test';
import {expect, pollMs} from '../../src/runtime/patience.js';
import {Given, Then, When} from '../../src/registry.js';
import {el} from '../../src/runtime/args.js';
import {openColumnSelector, pickInColumnGrid, selectNative, withKeys} from '../../src/runtime/gestures.js';
import * as guide from '../../src/runtime/guide.js';
import {atFeatureEnd} from '../../src/runtime/harness.js';
import {baselineAll, centerOf, changeAll, evaluate, hitArea, RowFacts, RowTest, settleAll}
  from '../../src/runtime/viewers.js';

declare const grok: any;
declare const DG: any;

const list = (s: string): string[] => s.split(/\s*,\s*/).filter((x) => x.length > 0);
const facts = (page: Page, column: string, test: RowTest): Promise<RowFacts> =>
  evaluate(page, ([c, t]) => (window as any).__bdd.rowFacts(c, t), [column, test] as [string, RowTest]);
const selectedCount = (page: Page): Promise<number> => page.evaluate(() => grok.shell.t.selection.trueCount as number);
const filteredCount = (page: Page): Promise<number> => page.evaluate(() => grok.shell.t.filter.trueCount as number);

/** A change to the table every viewer answers: baselines first, the change, then every viewer
 * has drawn it — one round trip. */
const changeTable = (page: Page, body: (arg: any) => void, arg: unknown): Promise<void> => changeAll(page, body, arg);

/** The selection or the filter becomes exactly the rows a test names. A value the column does
 * not hold (a typo) fails in the page with the values it does hold; an empty result is legal. */
const setRows = (page: Page, what: 'selection' | 'filter', column: string, test: RowTest, negate = false): Promise<void> =>
  changeTable(page, ([w, c, t, n]) => { (window as any).__bdd.setRows(w, c, t, n); },
    [what, column, test, negate] as [typeof what, string, RowTest, boolean]);

// --- selection ---------------------------------------------------------------------------------------

export const clearSelection = When('user clears the row selection', (page: Page) =>
  changeTable(page, () => { grok.shell.t.selection.setAll(false); }, null), {tier: 'api'});

export const selectWhereIs = When('user selects rows where {string} is {string}', (page: Page, column: string, value: string) =>
  setRows(page, 'selection', column, {eq: value}), {tier: 'api', description: 'the table\'s selection bitset — every row of the category and nothing else; the UI path is a click on the category in a viewer'});

export const selectWhereOneOf = When('user selects rows where {string} is one of {string}', (page: Page, column: string, values: string) =>
  setRows(page, 'selection', column, {in: list(values)}), {tier: 'api', description: 'comma-separated categories'});

export const selectWhereBetween = When('user selects rows where {string} is between {float} and {float}', (page: Page, column: string, min: number, max: number) =>
  setRows(page, 'selection', column, {between: [min, max]}),
{tier: 'api', description: 'a numeric range, both ends included — the selection becomes exactly those rows; a range no row matches fails'});

export const selectFirstRows = When('user selects the first {int} rows', (page: Page, count: number) =>
  changeTable(page, (n: number) => { grok.shell.t.selection.init((i: number) => i < n); }, count),
{tier: 'api', description: 'the first N rows in table order become the selection, nothing else'});

export const selectAllRows = When('user selects all rows', (page: Page) =>
  page.evaluate(() => { grok.shell.t.selection.setAll(true); }),
{tier: 'api', description: 'the whole table selected — "all rows should be selected" had no counterpart to reach it'});

export const selectNoRows = When('user selects no rows', (page: Page) =>
  page.evaluate(() => { grok.shell.t.selection.setAll(false); }), {tier: 'api', description: 'the selection cleared'});

/** The way a person selects a run of rows in the grid: a click on the first row's header (that row alone, made
 * current), a Shift+click on the last one's (every row from the current one to it). A guide films two presses,
 * each a stop of its own. */
export const selectRowsByHeaders = When('user selects rows {int} to {int} by their row headers', async (page: Page, from: number, to: number) => {
  const grid = el('grid');
  const first = await hitArea(page, grid, `row header ${from}`, true);
  await guide.hopAt(page, first);
  await page.mouse.click(centerOf(first).x, centerOf(first).y);
  const last = await hitArea(page, grid, `row header ${to}`, true);
  await guide.hopAt(page, last);
  await withKeys(page, ['Shift'], () => page.mouse.click(centerOf(last).x, centerOf(last).y));
  await settleAll(page);
}, {tier: 'ui', description: 'rows counted from 1 as the table counts them (the grid\'s "row header N" areas, both ' +
  'on screen): a click on the first row\'s header, a Shift+click on the last one\'s'});

export const noneSelected = Then('no rows should be selected', (page: Page) =>
  expect.poll(() => selectedCount(page), {message: 'rows selected'}).toBe(0));

export const someSelected = Then('some rows should be selected', (page: Page) =>
  expect.poll(() => selectedCount(page), {message: 'no row is selected'}).toBeGreaterThan(0));

export const selectedRowCount = Then('{int} row(s) should be selected', (page: Page, count: number) =>
  expect.poll(() => selectedCount(page), {message: 'rows selected'}).toBe(count), {description: 'exactly that many, whichever rows'});

export const allRowsSelected = Then('all rows should be selected', (page: Page) =>
  expect.poll(() => page.evaluate(() => grok.shell.t.selection.trueCount === grok.shell.t.rowCount), {message: 'every row is selected'}).toBe(true));

export const allOfSelected = Then('all rows where {string} is {string} should be selected', async (page: Page, column: string, value: string) => {
  await expect.poll(async () => {
    const m = await facts(page, column, {eq: value});
    return `${m.selected} of ${m.matching}`;
  }, {message: `rows where ${column} is ${value} selected`}).toMatch(/^(\d+) of \1$/);
}, {description: 'every row of the category, whatever else is selected'});

/** Every row the test names and nothing else. */
async function expectOnlySelected(page: Page, column: string, test: RowTest, what: string): Promise<void> {
  await expect.poll(async () => {
    const m = await facts(page, column, test);
    return m.wrongSelection === 0 ? 'exactly' : `${m.selected} of ${m.matching}, ${m.selectedTotal} in all`;
  }, {message: `rows where ${column} ${what} selected`}).toBe('exactly');
}

export const onlyOfSelected = Then('only rows where {string} is {string} should be selected', (page: Page, column: string, value: string) =>
  expectOnlySelected(page, column, {eq: value}, `is ${value}`), {description: 'every row of the category and nothing else'});

export const onlyOfAnySelected = Then('only rows where {string} is one of {string} should be selected', (page: Page, column: string, values: string) =>
  expectOnlySelected(page, column, {in: list(values)}, `is one of ${values}`),
{description: 'every row of these categories (comma-separated) and nothing else — a union built with Control clicks'});

export const onlyBetweenSelected = Then('only rows where {string} is between {float} and {float} should be selected', (page: Page, column: string, min: number, max: number) =>
  expectOnlySelected(page, column, {between: [min, max]}, `is between ${min} and ${max}`),
{description: 'every row of the numeric range (both ends included) and nothing else — what a click on an annotation region selects'});

export const onlyStartingWithSelected = Then('only rows where {string} starts with {string} should be selected', (page: Page, column: string, prefix: string) =>
  expectOnlySelected(page, column, {startsWith: prefix}, `starts with "${prefix}"`), {description: 'every row whose value starts with the text is selected and no other'});

export const noneOfSelected = Then('no rows where {string} is {string} should be selected', async (page: Page, column: string, value: string) => {
  await expect.poll(async () => (await facts(page, column, {eq: value})).selected, {message: `rows where ${column} is ${value} selected`}).toBe(0);
});

export const someOfSelected = Then('some rows where {string} is {string} should be selected', async (page: Page, column: string, value: string) => {
  await expect.poll(async () => (await facts(page, column, {eq: value})).selected, {message: `rows where ${column} is ${value} selected`}).toBeGreaterThan(0);
});

export const rowsRangeSelected = Then('rows {int} to {int} should be selected', async (page: Page, from: number, to: number) => {
  await expect.poll(() => page.evaluate(([a, b]) => {
    const df = grok.shell.t;
    let inRange = 0;
    for (let i = a - 1; i < b && i < df.rowCount; i++)
      if (df.selection.get(i))
        inRange++;
    return `${inRange} of ${b - a + 1} in the range, ${df.selection.trueCount} in all`;
  }, [from, to] as [number, number]), {message: `rows ${from} to ${to} selected`}).toBe(`${to - from + 1} of ${to - from + 1} in the range, ${to - from + 1} in all`);
}, {description: 'rows counted from 1 as the grid shows them, every row of the range and nothing else'});

export const rowsRangeAllSelected = Then('rows {int} to {int} should all be selected', async (page: Page, from: number, to: number) => {
  await expect.poll(() => page.evaluate(([a, b]) => {
    const df = grok.shell.t;
    let inRange = 0;
    for (let i = a - 1; i < b && i < df.rowCount; i++)
      if (df.selection.get(i))
        inRange++;
    return `${inRange} of ${b - a + 1} in the range`;
  }, [from, to] as [number, number]), {message: `rows ${from} to ${to} selected`}).toBe(`${to - from + 1} of ${to - from + 1} in the range`);
}, {description: 'every row of the range is selected, whatever else is — pair it with the total count when a selection spans several ranges'});

export const selectedPassFilter = Then('every selected row should pass the filter', async (page: Page) => {
  const off = await page.evaluate(() => {
    const df = grok.shell.t;
    let wrong = 0;
    for (const i of df.selection.getSelectedIndexes() as Iterable<number>) {
      if (!df.filter.get(i))
        wrong++;
    }
    return wrong;
  });
  expect(off, 'selected rows the filter drops').toBe(0);
});

export const selectedPassingCount = Then('{int} selected row(s) should pass the filter', async (page: Page, count: number) => {
  await expect.poll(() => page.evaluate(() => {
    const df = grok.shell.t;
    return df.selection.clone().and(df.filter).trueCount;
  }), {message: 'rows both selected and passing the filter'}).toBe(count);
}, {description: 'what the status bar\'s "filtered and selected" counts: a selection the filter partly hides'});

/** The names of the selected grid columns of the current table view, in grid order. */
const selectedColumns = (page: Page): Promise<string[]> => page.evaluate(() => {
  const cols = grok.shell.tv.grid.columns;
  const out: string[] = [];
  for (let i = 0; i < cols.length; i++) {
    const c = cols.byIndex(i);
    if (c?.selected && c.name)
      out.push(String(c.name));
  }
  return out;
});

export const columnsSelected = Then('columns {string} should be selected', async (page: Page, names: string) => {
  await expect.poll(async () => (await selectedColumns(page)).slice().sort(), {message: 'the selected grid columns'})
    .toEqual(list(names).slice().sort());
}, {description: 'exactly these grid columns are selected (comma-separated, in any order — a selection is a set) — a Shift or Control click on a header'});

export const noColumnsSelected = Then('no columns should be selected', async (page: Page) => {
  await expect.poll(() => selectedColumns(page), {message: 'the selected grid columns'}).toEqual([]);
});

// --- the current row and column -------------------------------------------------------------------------

export const hasCurrentRow = Then('the table should have a current row', (page: Page) =>
  expect.poll(() => page.evaluate(() => grok.shell.t.currentRowIdx as number), {message: 'the current row index'}).toBeGreaterThanOrEqual(0));

export const currentRowValue = Then('{string} of the current row should be {string}', async (page: Page, column: string, value: string) => {
  await expect.poll(() => evaluate(page, (c) => {
    const df = (window as any).__bdd.table();
    const col = (window as any).__bdd.col(c);
    return df.currentRowIdx < 0 ? '(no current row)' : String(col.get(df.currentRowIdx) ?? '');
  }, column), {message: `"${column}" of the current row`}).toBe(value);
}, {description: 'the column\'s value in the current row, as text'});

export const currentColumnIs = Then('the current column should be {string}', (page: Page, name: string) =>
  expect.poll(() => page.evaluate(() => String(grok.shell.t.currentCol?.name ?? '')), {message: 'the current column'}).toBe(name),
{description: 'the table\'s current column by name ("" when none)'});

// --- filter ------------------------------------------------------------------------------------------

export const filterBetween = When('user filters rows where {string} is between {float} and {float}', (page: Page, column: string, lo: number, hi: number) =>
  setRows(page, 'filter', column, {between: [lo, hi]}),
{tier: 'api', description: 'the table\'s filter bitset, as a filter viewer would set it; a range no row falls in empties the table on purpose'});

export const filterNotNull = When('user filters rows where {string} is not null', (page: Page, column: string) =>
  setRows(page, 'filter', column, {notNull: true}), {tier: 'api', description: 'the table\'s filter bitset, as a filter viewer would set it'});

export const filterTo = When('user filters rows where {string} is {string}', (page: Page, column: string, value: string) =>
  setRows(page, 'filter', column, {eq: value}), {tier: 'api', description: 'keeps the category\'s rows only — the table\'s filter bitset'});

export const filterToAnyOf = When('user filters rows where {string} is one of {string}', (page: Page, column: string, values: string) =>
  setRows(page, 'filter', column, {in: list(values)}), {tier: 'api', description: 'keeps the rows of these categories (comma-separated) and no other'});

export const filterOut = When('user filters out rows where {string} is {string}', (page: Page, column: string, value: string) =>
  setRows(page, 'filter', column, {eq: value}, true), {tier: 'api', description: 'the table\'s filter bitset'});

export const resetFilter = When('user resets the filter', (page: Page) =>
  changeTable(page, () => { grok.shell.t.filter.setAll(true); }, null), {tier: 'api'});

export const filterPasses = Then('{int} row(s) should pass the filter', (page: Page, count: number) =>
  expect.poll(() => filteredCount(page), {message: 'rows passing the filter'}).toBe(count));

export const filterPassesFewer = Then('fewer than {int} rows should pass the filter', (page: Page, count: number) =>
  expect.poll(() => filteredCount(page), {message: 'rows passing the filter'}).toBeLessThan(count));

export const filterPassesAll = Then('all rows should pass the filter', (page: Page) =>
  expect.poll(() => page.evaluate(() => grok.shell.t.filter.trueCount === grok.shell.t.rowCount), {message: 'every row passes the filter'}).toBe(true));

/* The filter count of the current table kept for a claim in another view or after a change, where
   the count itself depends on data a filter computed (a scaffold tree, a molecule). Forgotten when the
   feature ends: the page, and this map with it, outlives the feature. */
const rememberedPassing = new WeakMap<Page, number>();

function passingRemembered(page: Page): number {
  const count = rememberedPassing.get(page);
  if (count === undefined)
    throw new Error('no filter count was remembered — "user remembers how many rows pass the filter" comes first');
  return count;
}

export const rememberPassing = When('user remembers how many rows pass the filter', async (page: Page) => {
  await settleAll(page);
  if (!rememberedPassing.has(page))
    atFeatureEnd(page, async () => { rememberedPassing.delete(page); });
  rememberedPassing.set(page, await filteredCount(page));
}, {tier: 'api', description: 'the filter count of the current table, for a claim in another view or after a change'});

export const passingAsRemembered = Then('as many rows as remembered should pass the filter', async (page: Page) => {
  const want = passingRemembered(page);
  await expect.poll(() => filteredCount(page), {message: `rows passing the filter (remembered: ${want})`}).toBe(want);
}, {description: 'the filter count equals the remembered one'});

export const passingFewer = Then('fewer rows than remembered should pass the filter', async (page: Page) => {
  const want = passingRemembered(page);
  await expect.poll(() => filteredCount(page), {message: `rows passing the filter (remembered: ${want})`}).toBeLessThan(want);
}, {description: 'the filter count is below the remembered one'});

export const passingMore = Then('more rows than remembered should pass the filter', async (page: Page) => {
  const want = passingRemembered(page);
  await expect.poll(() => filteredCount(page), {message: `rows passing the filter (remembered: ${want})`}).toBeGreaterThan(want);
}, {description: 'the filter count is above the remembered one'});

/** The table filter bit by bit: the rows the test names pass, no other row does. */
async function expectFilterExactly(page: Page, column: string, test: RowTest, what: string): Promise<void> {
  await expect.poll(async () => {
    const m = await facts(page, column, test);
    return m.wrongFilter === 0 ? 'exactly' : `${m.wrongFilter} rows off`;
  }, {message: `the filter against rows where ${column} ${what}`}).toBe('exactly');
}

export const filterIsExactly = Then('the filter should pass exactly the rows where {string} is between {float} and {float}',
  (page: Page, column: string, lo: number, hi: number) => expectFilterExactly(page, column, {between: [lo, hi]}, `is in [${lo}, ${hi}]`),
  {description: 'the table filter bit by bit — a viewer\'s own filter must leave it alone'});

export const filterIsExactlyCategory = Then('the filter should pass exactly the rows where {string} is {string}', (page: Page, column: string, value: string) =>
  expectFilterExactly(page, column, {eq: value}, `is ${value}`), {description: 'the table filter bit by bit: the category\'s rows pass, no other row does'});

export const filterIsExactlyAnyOf = Then('the filter should pass exactly the rows where {string} is one of {string}', (page: Page, column: string, values: string) =>
  expectFilterExactly(page, column, {in: list(values)}, `is one of ${values}`), {description: 'the table filter bit by bit: the rows of the listed values pass, no other row does; a value the column lacks fails'});

export const filterIsExactlyContains = Then('the filter should pass exactly the rows where {string} contains {string}', (page: Page, column: string, text: string) =>
  expectFilterExactly(page, column, {contains: text}, `contains "${text}"`), {description: 'every row whose value contains the text passes and no other; a text no row contains fails'});

export const noneOfFiltered = Then('no rows where {string} is {string} should pass the filter', async (page: Page, column: string, value: string) => {
  await expect.poll(async () => (await facts(page, column, {eq: value})).passing, {message: `rows where ${column} is ${value} passing the filter`}).toBe(0);
}, {description: 'the category is filtered out — what the filter actually keeps, not what a card says it keeps'});

export const allOfFiltered = Then('all rows where {string} is {string} should pass the filter', async (page: Page, column: string, value: string) => {
  await expect.poll(async () => {
    const m = await facts(page, column, {eq: value});
    return m.passing === m.matching ? 'all' : `${m.passing} of ${m.matching}`;
  }, {message: `rows where ${column} is ${value} passing the filter`}).toBe('all');
});

// --- rows --------------------------------------------------------------------------------------------

export const deleteSelected = When('user deletes the selected rows', (page: Page) =>
  changeTable(page, () => {
    const df = grok.shell.t;
    const set = new Set<number>(Array.from(df.selection.getSelectedIndexes() as Iterable<number>));
    df.rows.removeWhereIdx((i: number) => set.has(i));
  }, null), {tier: 'api', description: 'df.rows.removeWhereIdx — the UI path is the grid\'s Delete Rows command'});

/* The claim is about the table a step before it opened, and a view that is still opening has none:
   a read that threw ended the poll, so the step failed on the gap rather than waiting it out. */
export const rowCount = Then('the table should have {int} row(s)', (page: Page, count: number) =>
  expect.poll(() => page.evaluate(() => grok.shell.t ? grok.shell.t.rowCount as number : 'no table is open'),
    {message: 'rows in the table', timeout: pollMs(30000)}).toBe(count),
{description: 'polled: a query view opens its table before the rows arrive'});

/** The one claim about a value the column may no longer hold (the rows were deleted), so it
 * counts on its own rather than through `rowFacts`, which refuses an unknown value. */
export const noRowsWhere = Then('the table should have no rows where {string} is {string}', async (page: Page, column: string, value: string) => {
  await expect.poll(() => evaluate(page, ([c, v]) => {
    const col = (window as any).__bdd.col(c);
    let n = 0;
    for (let i = 0; i < col.length; i++)
      if (String(col.get(i) ?? '') === v)
        n++;
    return n;
  }, [column, value] as [string, string]), {message: `rows where ${column} is ${value}`}).toBe(0);
});

// --- table tags --------------------------------------------------------------------------------------

export const tableTagIsFile = Then('the table should have tag {string} equal to the text of {string} file', async (page: Page, tag: string, path: string) => {
  const [actual, file] = await page.evaluate(async ([t, p]) => [grok.shell.t.getTag(t) as string | null, await grok.dapi.files.readAsText(p) as string], [tag, path]);
  expect(file.length, `the length of ${path}`).toBeGreaterThan(0);
  expect(actual, `tag "${tag}" of the table against ${path}`).toBe(file);
}, {tier: 'api', description: 'byte for byte, line breaks included — what a file handler put on the table it opened'});

export const tableTagContains = Then('the {string} tag of the table should contain {string}', async (page: Page, tag: string, text: string) => {
  await expect.poll(() => page.evaluate((t) => String(grok.shell.t?.getTag(t) ?? ''), tag),
    {message: `the "${tag}" tag of the current table`}).toContain(text);
}, {description: 'the tag of the table in front — a dataframe formula line is kept in ".formula-lines"'});

export const columnIsCurrentObject = Given('the {string} column is the current object', async (page: Page, column: string) => {
  await page.evaluate((c) => {
    const col = grok.shell.t.col(c);
    if (!col)
      throw new Error(`no "${c}" column in ${grok.shell.t.name}`);
    // forced: the shell drops a set that lands within two seconds of a context-panel edit, or on a value of the same kind
    grok.shell.setCurrentObject(col, true, true);
  }, column);
  await expect.poll(() => page.evaluate(() => String((grok.shell.o as any)?.name ?? '')),
    {message: 'the current object the context panel renders'}).toBe(column);
}, {tier: 'api', description: 'what a click on the column header does, for a feature whose subject is what the context panel then shows'});

export const cellIsCurrentObject = Given('the {string} cell of row {int} is the current object', async (page: Page, column: string, row: number) => {
  const table: string = await page.evaluate(([c, r]) => {
    const col = grok.shell.t.col(c as string);
    if (!col)
      throw new Error(`no "${c}" column in ${grok.shell.t.name}`);
    grok.shell.t.currentCell = grok.shell.t.cell(Number(r) - 1, c as string);
    // not frozen: a click does not freeze the current object, and a frozen one drops the next gesture's change for 1 s
    grok.shell.setCurrentObject(DG.SemanticValue.fromTableCell(grok.shell.t.currentCell), false, true);
    return grok.shell.t.name;
  }, [column, row] as [string, number]);
  await expect.poll(() => page.evaluate(() => {
    const cell = (grok.shell.o as any)?.cell;
    return cell ? `${cell.dataFrame?.name}: ${cell.column?.name} ${cell.rowIndex + 1}` : String(grok.shell.o);
  }), {message: 'the cell the current object is'}).toBe(`${table}: ${column} ${row}`);
}, {tier: 'api', description: 'what a click on the cell does, for a feature whose subject is the panes the context panel then shows'});

// --- columns -----------------------------------------------------------------------------------------

export const setCell = When('user sets {string} column in row {int} to {string}', (page: Page, column: string, row: number, value: string) =>
  changeTable(page, ([c, r, v]) => {
    const b = (window as any).__bdd;
    const df = b.table();
    const col = b.col(c);
    const i = r - 1;
    if (i < 0 || i >= df.rowCount)
      throw new Error(`row ${r} is outside ${df.name} (${df.rowCount} rows)`);
    if (v === '')
      col.set(i, null);
    else if (col.type === 'double' || col.type === 'int' || col.type === 'float' || col.type === 'bigint')
      col.set(i, v === 'NaN' ? Number.NaN : v === 'Infinity' ? Number.POSITIVE_INFINITY : v === '-Infinity' ? Number.NEGATIVE_INFINITY : Number(v));
    else
      col.set(i, v);
  }, [column, row, value] as [string, number, string]),
{tier: 'api', description: 'one cell, 1-based row; on a numeric column "NaN", "Infinity" and "-Infinity" write those values and "" writes a blank — what a viewer must survive'});

export const addCalculated = When('user adds a calculated column {string} with formula {string}', async (page: Page, name: string, formula: string) => {
  await page.evaluate(async ([n, f]) => { await grok.shell.t.columns.addNewCalculated(n, f); }, [name, formula] as [string, string]);
  await expect.poll(() => page.evaluate((n) => grok.shell.t.columns.names().includes(n), name), {message: `"${name}" in the table's columns`}).toBe(true);
}, {tier: 'api', description: 'a formula in the platform\'s syntax: ${HEIGHT} * 2'});

const writeTableTag = (page: Page, tag: string, value: string): Promise<void> =>
  changeTable(page, ([t, x]: [string, string]) => { grok.shell.t.setTag(t, x); }, [tag, value]);

export const setTableTag = When('user sets the {string} tag of the table to {string}', (page: Page, tag: string, value: string) =>
  writeTableTag(page, tag, value),
{tier: 'api', description: 'a table tag through the JS API ("" empties it) — ".annotation-regions" holds the dataframe\'s annotation regions, which every viewer of the table reads on the change'});

export const setTableTagText = When('user sets the {string} tag of the table to:', (page: Page, tag: string, value: string) =>
  writeTableTag(page, tag, value),
{tier: 'api', description: 'the same with the value as a doc string — JSON without escaped quotes'});

export const removeColumn = When('user removes {string} column', (page: Page, name: string) =>
  evaluate(page, (n) => { const b = (window as any).__bdd; b.col(n); b.table().columns.remove(n); }, name), {tier: 'api'});

export const renameColumn = When('user renames {string} column to {string}', async (page: Page, from: string, to: string) => {
  await evaluate(page, ([a, b]) => { (window as any).__bdd.col(a).name = b; }, [from, to] as [string, string]);
  await expect.poll(() => page.evaluate((n) => grok.shell.t.columns.names().includes(n), to), {message: `"${to}" in the table's columns`}).toBe(true);
}, {tier: 'api', description: 'the column\'s name through the API — the UI path is the header\'s Column Properties dialog'});

// --- column colors -------------------------------------------------------------------------------------

/** `#rrggbb` → the ARGB int the color API takes. */
function argb(hex: string): number {
  const m = /^#?([0-9a-f]{6})$/i.exec(hex);
  if (!m)
    throw new Error(`"${hex}" is not a #rrggbb color`);
  return (0xFF000000 | parseInt(m[1], 16)) >>> 0;
}

function color(page: Page, column: string, apply: string, arg: unknown): Promise<void> {
  return changeTable(page, ([c, how, a]) => {
    const b = (window as any).__bdd;
    const col = b.col(c);
    const colors = col.meta.colors;
    // a null argument switches the type on and names no colors, so the stored ones stay
    if (how === 'linear')
      colors.setLinear(a == null ? null : (a as any).scheme, a == null ? null : (a as any).range);
    else if (how === 'conditional')
      colors.setConditional(a as any);
    else if (how === 'categorical')
      colors.setCategorical(a as any);
    else if (how === 'linked') {
      b.col(a as string);
      col.setTag('.color-coding-type', 'Linked');
      col.setTag('.%color-coding-linked-column-name', a as string);
    }
    else
      colors.setDisabled();
  }, [column, apply, arg] as [string, string, unknown]);
}

export const colorLinear = When('user colors {string} column linearly from {string} to {string}', (page: Page, column: string, from: string, to: string) =>
  color(page, column, 'linear', {scheme: [argb(from), argb(to)]}),
{tier: 'api', description: 'the column\'s color coding, as the grid\'s Color Coding menu sets it; #rrggbb colors'});

export const colorLinearOver = When('user colors {string} column linearly from {string} to {string} over {float} to {float}',
  (page: Page, column: string, from: string, to: string, min: number, max: number) =>
    color(page, column, 'linear', {scheme: [argb(from), argb(to)], range: {min, max}}), {tier: 'api'});

export const colorConditional = When('user colors {string} column conditionally:', (page: Page, column: string, table: string[][]) =>
  color(page, column, 'conditional', Object.fromEntries(table)), {tier: 'api', description: '| range | color | rows: 50-90 | #00ff00'});

export const colorCategorical = When('user colors {string} column categorically:', (page: Page, column: string, table: string[][]) =>
  color(page, column, 'categorical', Object.fromEntries(table)), {tier: 'api', description: '| category | color | rows'});

export const colorOff = When('user removes the coloring of {string} column', (page: Page, column: string) => color(page, column, 'off', null), {tier: 'api'});

export const colorAgain = When('user colors {string} column {word} again', (page: Page, column: string, how: string) => {
  const apply = {linearly: 'linear', conditionally: 'conditional', categorically: 'categorical'}[how];
  if (!apply)
    throw new Error(`a column is colored linearly, conditionally or categorically again — not "${how}"`);
  return color(page, column, apply, null);
}, {tier: 'api', description: 'switches the type back on without naming colors, so what the column already stored has to survive'});

export const colorLinked = When('user colors {string} column linked to {string} column', (page: Page, column: string, source: string) =>
  color(page, column, 'linked', source), {tier: 'api', description: 'the column takes the source column\'s colors, as the Color Coding menu\'s Linked type does'});

/** Whether the grid column paints its text, set or read; a column the grid does not show fails. */
const textColorCoding = (page: Page, column: string, set?: boolean): Promise<boolean> => page.evaluate(([c, s]) => {
  const gc = grok.shell.tv?.grid?.col(c);
  if (!gc)
    throw new Error(`no "${c}" column in the grid`);
  if (s !== null)
    gc.isTextColorCoded = s;
  return gc.isTextColorCoded === true;
}, [column, set ?? null] as [string, boolean | null]);

export const colorLinkedText = When('user colors the text of {string} column linked to {string} column', async (page: Page, column: string, source: string) => {
  await color(page, column, 'linked', source);
  await textColorCoding(page, column, true);
}, {tier: 'api', description: 'the Linked type with "Apply to: Text" — the grid column paints the letters, not the cell'});

export const colorPickUp = When('user applies the coloring of {string} column to {string} column', (page: Page, from: string, to: string) =>
  changeTable(page, ([a, b]) => {
    const bdd = (window as any).__bdd;
    const src = bdd.col(a);
    const dst = bdd.col(b);
    // Pick Up / Apply copies every color-coding tag the source carries, and nothing else
    for (const tag of Array.from(src.tags.keys()).filter((k: any) => String(k).includes('color-coding')))
      dst.setTag(tag as string, src.getTag(tag as string));
  }, [from, to] as [string, string]),
{tier: 'api', description: 'the grid header menu\'s Color Coding > Pick Up / Apply pair — every color-coding tag of the source lands on the target'});

export const colorInverted = When('user inverts the color scheme of {string} column', (page: Page, column: string) =>
  changeTable(page, (c) => {
    const col = (window as any).__bdd.col(c);
    const scheme = col.getTag('.color-coding-linear');
    if (!scheme)
      throw new Error(`"${c}" has no linear color scheme to invert`);
    col.setTag('.color-coding-linear', JSON.stringify((JSON.parse(scheme) as unknown[]).reverse()));
  }, column), {tier: 'api', description: 'the arrows icon next to the scheme — the stops in the opposite order'});

/** The column's color-coding type tag: '' when none. */
const colorCodingType = (page: Page, column: string): Promise<string> => evaluate(page, (c) => {
  const type = (window as any).__bdd.col(c).getTag('.color-coding-type');
  return type == null || type === 'Off' ? '' : String(type);
}, column);

const CODING = {linearly: 'Linear', conditionally: 'Conditional', categorically: 'Categorical', linked: 'Linked'};

export const noColorCoding = Then('{string} column should have no color coding', async (page: Page, column: string) => {
  await expect.poll(() => colorCodingType(page, column), {message: `the color coding of "${column}"`}).toBe('');
}, {description: 'the column\'s color-coding tag is unset or Off'});

export const colorCodedCategorically = Then('{string} column should be color-coded categorically', async (page: Page, column: string) => {
  await expect.poll(() => colorCodingType(page, column), {message: `the color coding of "${column}"`}).toBe('Categorical');
});

export const colorCodedAs = Then('{string} column should be color-coded {word}', async (page: Page, column: string, how: string) => {
  const want = CODING[how as keyof typeof CODING];
  if (!want)
    throw new Error(`a column is color-coded ${Object.keys(CODING).join(', ')} — not "${how}"`);
  await expect.poll(() => colorCodingType(page, column), {message: `the color coding of "${column}"`}).toBe(want);
}, {description: 'linearly, conditionally, categorically or linked — the column\'s color-coding type tag'});

export const colorLinkedTo = Then('the coloring of {string} column should be linked to {string} column', async (page: Page, column: string, source: string) => {
  await expect.poll(() => evaluate(page, (c) => {
    const col = (window as any).__bdd.col(c);
    return `${col.getTag('.color-coding-type') ?? 'Off'}/${col.getTag('.%color-coding-linked-column-name') ?? ''}`;
  }, column), {message: `the coloring of "${column}"`}).toBe(`Linked/${source}`);
}, {description: 'the type and the source column a Linked coloring names'});

export const textColorCoded = Then('the text of {string} column should be color-coded', async (page: Page, column: string) => {
  await expect.poll(() => textColorCoding(page, column), {message: `"${column}" paints its text`}).toBe(true);
}, {description: 'the grid column applies its coloring to the letters, not the cell background'});

export const textNotColorCoded = Then('the text of {string} column should not be color-coded', async (page: Page, column: string) => {
  await expect.poll(() => textColorCoding(page, column), {message: `"${column}" paints the cell background`}).toBe(false);
}, {description: 'the grid column applies its coloring to the cell background, not the letters'});

export const colorSchemeIs = Then('the color scheme of {string} column should be {string}', async (page: Page, column: string, colors: string) => {
  const want = list(colors).map((c) => c.replace(/^#/, '').toUpperCase());
  await expect.poll(() => evaluate(page, (c) => {
    const tag = (window as any).__bdd.col(c).getTag('.color-coding-linear');
    if (!tag)
      return ['(no linear scheme)'];
    // the tag keeps ARGB ints from the API and #rrggbb strings from the picker
    return (JSON.parse(tag) as unknown[]).map((v) => typeof v === 'number'
      ? (v >>> 0).toString(16).toUpperCase().padStart(8, '0').slice(2) : String(v).replace(/^#/, '').toUpperCase());
  }, column), {message: `the linear color scheme of "${column}"`}).toEqual(want);
}, {description: 'the stops of a linear scheme in order, comma-separated #rrggbb — an inverted scheme reads back reversed'});

export const categoricalColorIs = Then('the categorical color of {string} in {string} column should be {string}', async (page: Page, category: string, column: string, color: string) => {
  const want = '#' + color.replace(/^#/, '').toUpperCase();
  await expect.poll(() => evaluate(page, ([c, cat]) => {
    const tag = (window as any).__bdd.col(c).getTag('.color-coding-categorical');
    const map: Record<string, unknown> = tag ? JSON.parse(tag) : {};
    const v = map[cat];
    if (v === undefined)
      return `(no color for ${cat}; colored: ${Object.keys(map).join(', ') || 'nothing'})`;
    // the tag keeps what was written: an ARGB int from the API, a #rrggbb string from the picker
    const n = typeof v === 'number' ? v : parseInt(String(v).replace(/^#/, ''), 16);
    return '#' + (n >>> 0 & 0xFFFFFF).toString(16).padStart(6, '0').toUpperCase();
  }, [column, category] as [string, string]), {message: `the categorical color of ${category} in "${column}"`}).toBe(want);
}, {description: 'the column\'s categorical color-coding map (what a legend picker writes), as #rrggbb'});

export const categoryMarkerIs = Then('the marker of {string} in {string} column should be {string}', async (page: Page, category: string, column: string, marker: string) => {
  await expect.poll(() => evaluate(page, ([c, cat]) => {
    const tag = (window as any).__bdd.col(c).getTag('.marker-coding');
    const map: Record<string, string> = tag ? JSON.parse(tag) : {};
    return map[cat] ?? `(no marker for ${cat}; marked: ${Object.keys(map).join(', ') || 'nothing'})`;
  }, [column, category] as [string, string]), {message: `the marker of ${category} in "${column}"`}).toBe(marker);
}, {description: 'the column\'s marker coding (what the legend\'s marker picker writes), by marker type ("star")'});

// --- other tables ------------------------------------------------------------------------------------

const tableInfo = (page: Page, name: string): Promise<{columns: string[]; rows: number}> => evaluate(page, (n) => {
  const t = (window as any).__bdd.tableNamed(n);
  return {columns: t.columns.names() as string[], rows: t.rowCount as number};
}, name);

export const tableOpen = Then('table {string} should be open', async (page: Page, name: string) => {
  await expect.poll(() => page.evaluate((n) => (grok.shell.tables as any[]).some((x) => x.name === n) ? 'open' :
    `not open; open: ${(grok.shell.tables as any[]).map((x) => x.name).join(' | ')}`, name), {message: `table "${name}"`}).toBe('open');
}, {description: 'in grok.shell.tables, by its exact name'});

export const tableColumns = Then('table {string} should have columns {string}', async (page: Page, name: string, columns: string) => {
  await expect.poll(async () => (await tableInfo(page, name).catch((e) => ({columns: [String(e?.message ?? e)], rows: -1}))).columns,
    {message: `columns of "${name}"`}).toEqual(list(columns));
}, {description: 'exactly these, in this order (comma-separated)'});

/* Polled, the table found by name each time: a query view opens its table before the rows arrive,
   and a project opens its tables one by one. */
export const tableRows = Then('table {string} should have {int} row(s)', async (page: Page, name: string, count: number) => {
  await expect.poll(() => page.evaluate((n) => {
    const t = (grok.shell.tables as any[]).find((x) => x.name === n);
    return t ? t.rowCount as number : `not open; open: ${(grok.shell.tables as any[]).map((x) => x.name).join(' | ') || 'none'}`;
  }, name), {message: `rows of table "${name}"`, timeout: pollMs(30000)}).toBe(count);
}, {description: 'polled until the open table of that name holds exactly that many rows'});

const missingCount = (page: Page, name: string, column: string): Promise<number> => evaluate(page, ([n, c]) => {
  const b = (window as any).__bdd;
  const t = b.tableNamed(n);
  const col = b.col(c, t);
  let missing = 0;
  for (let i = 0; i < t.rowCount; i++) {
    if (col.isNone(i))
      missing++;
  }
  return missing;
}, [name, column] as [string, string]);

export const tableColumnComplete = Then('table {string} should have no missing values in {string} column', async (page: Page, name: string, column: string) => {
  expect(await missingCount(page, name, column), `missing values in "${column}" of "${name}"`).toBe(0);
}, {description: 'a computed column is filled in, not blank — a result table whose fit failed has the right shape and no numbers'});

export const tableColumnIncomplete = Then('table {string} should have missing values in {string} column', async (page: Page, name: string, column: string) => {
  expect(await missingCount(page, name, column), `missing values in "${column}" of "${name}"`).toBeGreaterThan(0);
}, {description: 'at least one blank — the precondition of a scenario about empty categories'});

export const tableFilterCount = Then('{int} rows of table {string} should pass the filter', (page: Page, count: number, name: string) =>
  expect.poll(() => evaluate(page, (n) => (window as any).__bdd.tableNamed(n).filter.trueCount as number, name), {message: `rows of "${name}" passing its filter`}).toBe(count),
{description: 'another open table\'s filter, without switching to its view — what a link between tables carries'});

// --- the filter panel -------------------------------------------------------------------------------

/** The filters of the current view's filter panel, by column name. */
const filterColumns = (page: Page): Promise<string[]> => page.evaluate(() => {
  // getFiltersGroup creates one when the view has none, which would make "0 filters" resurrect a panel
  const panel: any = Array.from(grok.shell.tv?.viewers ?? []).find((v: any) => String(v.type) === 'Filters');
  // the look lists every card by its column; a card added from the panel's menu has a JS wrapper
  // with no columnName, so the wrappers alone read it as ""
  return panel ? ((panel.getOptions().look.filters ?? []) as any[]).map((f) => String(f.column ?? f.columnName ?? '')) : [];
});

export const filterPanelCount = Then('the filter panel should have {int} filter(s)', async (page: Page, count: number) => {
  await expect.poll(() => filterColumns(page), {message: 'filters of the filter panel'}).toHaveLength(count);
}, {description: 'the filters the current view\'s filter panel holds (none is created for the check)'});

export const filterPanelHas = Then('the filter panel should have a filter on {string} column', async (page: Page, column: string) => {
  await expect.poll(() => filterColumns(page), {message: 'filters of the filter panel'}).toContain(column);
});

/** The current view's filter group, creating the panel with or without its default cards. */
async function filterGroup(page: Page, defaults: boolean): Promise<void> {
  await page.evaluate((d) => { grok.shell.tv.getFiltersGroup({createDefaultFilters: d}); }, defaults);
  await page.locator('[name="viewer-Filters"]').filter({visible: true}).first().waitFor();
  await settleAll(page);
}

export const openFilterPanel = When('user opens the filter panel', (page: Page) => filterGroup(page, true),
  {tier: 'api', description: 'the view\'s Filters viewer with a default card per column, as the ribbon\'s filter icon opens it; done when every viewer has drawn'});

export const openEmptyFilterPanel = When('user opens an empty filter panel', (page: Page) => filterGroup(page, false),
  {tier: 'api', description: 'the Filters viewer with no cards — the entry point for scenarios that add every card themselves'});

/** A card criterion through the group's own API — the state a category click or a range drag
 * would leave; the gesture itself is the filter panel features' subject. */
function filterState(page: Page, state: Record<string, unknown>): Promise<void> {
  return changeTable(page, (s: Record<string, unknown>) => {
    if (s.column !== undefined)
      (window as any).__bdd.col(String(s.column));
    grok.shell.tv.getFiltersGroup({createDefaultFilters: false}).updateOrAdd(s, true);
  }, state);
}

export const addCategoricalFilter = When('user adds a categorical filter on {string} keeping {string}', (page: Page, column: string, values: string) =>
  filterState(page, {type: 'categorical', column, selected: list(values)}),
{tier: 'api', description: 'a categorical card with these categories (comma-separated) checked and the rest unchecked, as the category clicks leave it; updates the card when it exists'});

export const addRangeFilter = When('user adds a range filter on {string} from {float} to {float}', (page: Page, column: string, min: number, max: number) =>
  filterState(page, {type: 'histogram', column, min, max}), {tier: 'api', description: 'a histogram card narrowed to the range, as the handles leave it'});

export const configureHierarchical = When('user configures the hierarchical filter with columns {string}', (page: Page, columns: string) =>
  filterState(page, {type: 'hierarchical', colNames: list(columns), allEnabled: true}),
{tier: 'api', description: 'the hierarchical card\'s levels in this order (comma-separated), every node checked'});

// --- a table held in a cell -------------------------------------------------------------------

/** The table a dataframe-valued column of the current table holds in its current row — the
 * platform's own nesting (a fit's "RMSE by iterations", a sparkline's data): its row count, and
 * the numbers of one of its columns in row order when one is named. */
function nestedTable(page: Page, inside: string, column?: string): Promise<{rows: number; values: number[]}> {
  return page.evaluate(([n, c]) => {
    const df = grok.shell.t;
    const holder = df.col(n);
    if (!holder)
      throw new Error(`no "${n}" column in ${df.name}; it has: ${df.columns.names().join(', ')}`);
    const nested = holder.get(Math.max(df.currentRowIdx, 0));
    if (!nested || !nested.columns)
      throw new Error(`"${n}" of ${df.name} holds no table`);
    const values: number[] = [];
    if (c !== null) {
      const col = nested.col(c);
      if (!col)
        throw new Error(`no "${c}" column in the "${n}" table; it has: ${nested.columns.names().join(', ')}`);
      for (let i = 0; i < nested.rowCount; i++) {
        const v = col.get(i);
        if (typeof v === 'number' && isFinite(v))
          values.push(v);
      }
    }
    return {rows: nested.rowCount as number, values};
  }, [inside, column ?? null] as [string, string | null]);
}

export const nestedSeriesDescends = Then('the {string} column of the {string} table should never increase',
  async (page: Page, column: string, inside: string) => {
    const {values} = await nestedTable(page, inside, column);
    const up: string[] = [];
    for (let i = 1; i < values.length; i++) {
      if (values[i] > values[i - 1] + 1e-12)
        up.push(`${i}: ${values[i - 1]} -> ${values[i]}`);
    }
    expect(values.length, `numbers in the "${column}" column of the "${inside}" table`).toBeGreaterThan(1);
    expect(up, `steps of "${column}" in "${inside}" that go up`).toEqual([]);
    expect(values[values.length - 1], `the last value of "${column}" against its first`).toBeLessThan(values[0]);
  }, {tier: 'api', description: 'a monotone series in a table held by a dataframe-valued column of the current row: every step down or flat, the end below the start'});

export const nestedTableRows = Then('the {string} table should have at least {int} row(s)',
  async (page: Page, inside: string, count: number) => {
    expect((await nestedTable(page, inside)).rows, `rows of the table in "${inside}"`).toBeGreaterThanOrEqual(count);
  }, {tier: 'api', description: 'a dataframe-valued column of the current row'});

// --- another open table, changed from the view that is shown ------------------------------------

type NamedChange = {op: 'select', column: string, values: string[]} | {op: 'unselect'} | {op: 'current', row: number} |
  {op: 'range', column: string, min: number, max: number};

/** A change to an open table that is not the current view's — the one a viewer rebound to it
 * draws — made without switching views; every viewer of every view is then waited on. */
function changeNamedTable(page: Page, name: string, change: NamedChange): Promise<void> {
  return changeAll(page, ([n, ch]) => {
    const b = (window as any).__bdd;
    const t = b.tableNamed(n);
    if (ch.op === 'select') {
      const c = b.col(ch.column, t);
      const have = new Set<string>();
      for (let i = 0; i < c.length; i++)
        have.add(String(c.get(i) ?? ''));
      const missing = ch.values.filter((v: string) => !have.has(v));
      if (missing.length > 0)
        throw new Error(`${ch.column} of ${t.name} has no value ${missing.join(', ')}; it has: ${[...have].slice(0, 20).join(', ')}`);
      t.selection.init((i: number) => ch.values.includes(String(c.get(i) ?? '')));
    }
    else if (ch.op === 'unselect')
      t.selection.setAll(false);
    else if (ch.op === 'current') {
      if (ch.row < 1 || ch.row > t.rowCount)
        throw new Error(`row ${ch.row} is outside the ${t.rowCount} rows of ${t.name}`);
      t.currentRowIdx = ch.row - 1;
    }
    else {
      b.col(ch.column, t);
      const view = (Array.from(grok.shell.tableViews ?? []) as any[]).find((v) => v.dataFrame === t);
      if (!view)
        throw new Error(`${t.name} has no table view to hold a filter panel`);
      view.getFiltersGroup({createDefaultFilters: false}).updateOrAdd({type: 'histogram', column: ch.column, min: ch.min, max: ch.max}, true);
    }
  }, [name, change] as [string, NamedChange]);
}

export const selectInTableOneOf = When('user selects rows of table {string} where {string} is one of {string}',
  (page: Page, name: string, column: string, values: string) => changeNamedTable(page, name, {op: 'select', column, values: list(values)}),
  {tier: 'api', description: 'the selection of that open table, set from the view that is shown; comma-separated categories'});

export const clearSelectionInTable = When('user clears the row selection of table {string}', (page: Page, name: string) =>
  changeNamedTable(page, name, {op: 'unselect'}), {tier: 'api'});

export const makeRowCurrentInTable = When('user makes row {int} of table {string} current', (page: Page, row: number, name: string) =>
  changeNamedTable(page, name, {op: 'current', row}), {tier: 'api', description: 'rows count from 1'});

export const addRangeFilterInTable = When('user adds a range filter on {string} of table {string} from {float} to {float}',
  (page: Page, column: string, name: string, min: number, max: number) => changeNamedTable(page, name, {op: 'range', column, min, max}),
  {tier: 'api', description: 'a histogram card in the filter panel of that table\'s own view, narrowed to the range, set from the view that is shown'});

export const selectedInTable = Then('{int} row(s) of table {string} should be selected', (page: Page, count: number, name: string) =>
  expect.poll(() => evaluate(page, (n) => (window as any).__bdd.tableNamed(n).selection.trueCount as number, name),
    {message: `rows of "${name}" selected`}).toBe(count));

export const currentRowOfTableValue = Then('{string} of the current row of table {string} should be {string}',
  (page: Page, column: string, name: string, value: string) => expect.poll(() => evaluate(page, ([n, c]) => {
    const b = (window as any).__bdd;
    const t = b.tableNamed(n);
    return t.currentRowIdx < 0 ? '(no current row)' : String(b.col(c, t).get(t.currentRowIdx) ?? '');
  }, [name, column] as [string, string]), {message: `"${column}" of the current row of "${name}"`}).toBe(value));

export const colorLinearThrough = When('user colors {string} column linearly through {string}', (page: Page, column: string, stops: string) =>
  color(page, column, 'linear', {scheme: list(stops).map(argb)}),
{tier: 'api', description: 'a linear scheme of any number of stops, comma-separated #rrggbb colors from the low end to the high one'});

export const mouseOverRowIs = Then('the mouse-over row of the table should be {int}', (page: Page, row: number) =>
  expect.poll(() => page.evaluate(() => grok.shell.t.mouseOverRowIdx + 1 as number), {message: 'the mouse-over row of the table (from 1, 0 for none)'}).toBe(row),
{description: 'the row the pointer is over in some viewer, counted from 1; 0 when no row is hovered'});

// --- linked tables -------------------------------------------------------------------------------------

const linkDialog = (page: Page): Locator => page.locator('[name="dialog-Link-Tables"]').filter({visible: true}).last();

/** A pair of key columns of Data > Link Tables: row N holds the column of the left table and the column
 * of the right one, each a Dart column selector. */
export const setLinkKeyPair = When('user sets key columns {int} of the Link Tables dialog to {string} and {string}',
  async (page: Page, row: number, left: string, right: string) => {
    for (const [side, column] of [[0, left], [1, right]] as [number, string][]) {
      const selector = linkDialog(page).locator(`[name="div-selectKeyCol${side}Row${row}"] .d4-column-selector`).first();
      await expect(selector, `key column ${side === 0 ? 'left' : 'right'} of row ${row} in the Link Tables dialog`).toBeVisible({timeout: pollMs(5000)});
      await openColumnSelector(page, selector);
      await pickInColumnGrid(page, column, `key column row ${row}`, selector);
      await expect(selector.locator('.d4-column-selector-column')).toHaveText(column, {timeout: pollMs(5000)});
    }
  }, {tier: 'ui', description: 'picks the left and the right column of the key row N (1-based; "Add" makes a row) through their column pickers and reads each back'});

/** The two table choices of a link: the left one is labelled "Tables", the right one has no label. */
export const setLinkTables = When('user sets the tables of the Link Tables dialog to {string} and {string}',
  async (page: Page, left: string, right: string) => {
    for (const [side, table] of [['Left', left], ['Right', right]]) {
      const select = linkDialog(page).locator(`select[name="input-selectTable${side}"]`).first();
      await selectNative(page, select, table);
      await expect(select, `the ${side.toLowerCase()} table of the Link Tables dialog`).toHaveValue(table, {timeout: pollMs(5000)});
    }
  }, {tier: 'ui', description: 'chooses the left and the right table of the link being made and reads both back'});

/** The rows of a table whose key tuple is the key tuple of some selected row of another table — what a
 * link keyed that way should leave there — against a bitset of the first table. */
async function linkedRowsCheck(page: Page, table: string, bitset: 'filter' | 'selection', source: string, keys: string, sourceKeys: string): Promise<string> {
  return page.evaluate(([t, b, st, k, sk]) => {
    const tables = grok.shell.tables as any[];
    const df = tables.find((x) => x.name === t);
    const src = tables.find((x) => x.name === st);
    if (!df || !src)
      return `no table "${df ? st : t}" is open`;
    const cols = (d: any, names: string): any[] => names.split(/\s*,\s*/).map((n) => {
      const c = d.col(n);
      if (!c)
        throw new Error(`"${d.name}" has no "${n}" column`);
      return c;
    });
    const kc = cols(df, k);
    const skc = cols(src, sk);
    const tuples = new Set<string>();
    for (let i = 0; i < src.rowCount; i++)
      if (src.selection.get(i))
        tuples.add(JSON.stringify(skc.map((c) => c.get(i))));
    const bits = df[b];
    let expected = 0;
    let wrong = 0;
    for (let i = 0; i < df.rowCount; i++) {
      const hit = tuples.has(JSON.stringify(kc.map((c) => c.get(i))));
      if (hit)
        expected++;
      if (hit !== bits.get(i))
        wrong++;
    }
    return wrong === 0 ? `${expected}` : `${bits.trueCount} rows, ${expected} match the ${tuples.size} selected keys of "${st}", ${wrong} rows differ`;
  }, [table, bitset, source, keys, sourceKeys] as [string, 'filter' | 'selection', string, string, string]);
}

async function expectLinked(page: Page, table: string, bitset: 'filter' | 'selection', source: string, keys: string, sourceKeys: string): Promise<void> {
  let got = '';
  await expect.poll(async () => /^\d+$/.test(got = await linkedRowsCheck(page, table, bitset, source, keys, sourceKeys)) && got !== '0',
    {message: `the ${bitset} of "${table}" against the selection of "${source}"`}).toBe(true).catch(() => {
    throw new Error(`the ${bitset} of "${table}": ${got === '0' ? 'no row matches the selection, which proves nothing' : got}`);
  });
}

export const filterMatchesLinkedSelection = Then('the rows of table {string} that pass the filter should be exactly those matching the rows selected in table {string} on {string} = {string}',
  (page: Page, table: string, source: string, keys: string, sourceKeys: string) => expectLinked(page, table, 'filter', source, keys, sourceKeys),
  {description: 'row by row: a row passes exactly when its key columns (comma-separated) hold the keys of some row selected in the other table; at least one row must match'});

export const selectionMatchesLinkedSelection = Then('the rows selected in table {string} should be exactly those matching the rows selected in table {string} on {string} = {string}',
  (page: Page, table: string, source: string, keys: string, sourceKeys: string) => expectLinked(page, table, 'selection', source, keys, sourceKeys),
  {description: 'row by row: a row is selected exactly when its key columns hold the keys of some row selected in the other table; at least one row must match'});
