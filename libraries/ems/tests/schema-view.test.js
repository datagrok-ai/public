import {test} from 'node:test';
import assert from 'node:assert/strict';
import {register} from 'node:module';
import {fire, flush, resetDom} from '@datagrok-libraries/u2/tests/dom-shim.js';
import {Scope} from '@datagrok-libraries/u2';
import {layoutSchema} from '../src/core/schema-layout.js';
import {schemaTables, shownColumns} from '../src/core/schema-model.js';

register('@datagrok-libraries/u2/tests/dg-stub.mjs', import.meta.url);
const {domains} = await import('../src/dg/facade.js');
const {ViewHost} = await import('@datagrok-libraries/u2/dg');
const {SchemaColumnRef} = await import('../src/dg/schema-view.js');
const grok = await import('datagrok-api/grok');
const DG = await import('datagrok-api/dg');

const TABLES = {
  plate: {securityMode: 'row', businessKey: ['barcode'], description: 'A plate',
    columns: {barcode: {type: 'string', required: true}, parent: {type: 'ref', ref: 'plate'}}},
  run: {securityMode: 'master', delegate: 'plate_id',
    columns: {plate_id: {type: 'ref', ref: 'plate', onDelete: 'cascade'}, rows: {type: 'int', min: 0, immutable: true}}},
  result: {securityMode: 'master', delegate: 'run_id', businessKey: ['run_id', 'name'],
    columns: {run_id: {type: 'ref', ref: 'run'}, name: {type: 'string', choices: ['a', 'b']},
      owner: {type: 'ref', ref: 'Core.users'}}},
  note: {columns: {text: {type: 'string'}}},
};

const byName = (items) => Object.fromEntries(items.map((x) => [x.name, x]));

test('access and rules read as sentences, a delegated access as the table it is given on', () => {
  const t = byName(schemaTables(TABLES));
  assert.equal(t.plate.access.label, 'Each plate can be shared');
  assert.equal(t.result.access.label, 'Same access as plate');
  assert.match(t.result.access.text, /belong to, through run\. Access is given there/);
  assert.equal(schemaTables({orders: {securityMode: 'row', columns: {}}})[0].access.label, 'Each order can be shared');
  assert.equal(t.note.access.label, 'One access for all rows');
  assert.equal(byName(schemaTables(TABLES, 'core')).plate.access.label, 'Managed by the platform');
  assert.deepEqual(byName(t.run.columns).rows.rules, ['Can be empty', '0 or more', 'Can\'t be changed once set']);
  assert.deepEqual(byName(t.run.columns).plate_id.rules, ['Can be empty', 'Deleted with its plate']);
  assert.deepEqual(byName(t.result.columns).name.rules, ['Can be empty', 'One of: a, b',
    'No two rows have the same run_id and name']);
});

test('a long table shows every reference, in the declared order', () => {
  const columns = [...Array(20).keys()].map((i) => ({name: `c${i}`, ref: i % 2 ? 'x' : undefined, required: i === 0}));
  assert.deepEqual(shownColumns(columns).map((c) => c.name), columns.filter((c) => c.ref).map((c) => c.name));
});

/** The straight pieces of a path as [x1, y1, x2, y2]. */
function pieces(path) {
  let [x, y] = [0, 0];
  return [...path.matchAll(/([MHVh])(-?[\d.]+)(?: (-?[\d.]+))?/g)].flatMap(([, op, a, b]) => {
    const from = [x, y];
    x = op === 'M' || op === 'H' ? Number(a) : op === 'h' ? x + Number(a) : x;
    y = op === 'M' ? Number(b) : op === 'V' ? Number(a) : y;
    return op === 'M' ? [] : [[Math.min(from[0], x), Math.min(from[1], y), Math.max(from[0], x), Math.max(from[1], y)]];
  });
}

test('boxes never overlap and lines never cross a box, with circles, self-references and long lines', () => {
  const tables = [...Array(40).keys()].map((i) => ({name: `t${i}`, height: 60 + i * 7 % 90,
    refs: i % 9 === 0 ? [] : [i, i * 7 % 40, i * 13 % 40, (i + 1) % 40].map((to, k) => ({to: `t${to}`, y: 30 + k * 5}))}));
  const {boxes, edges, width, height} = layoutSchema(tables, {boxWidth: 200, targetY: 12});
  const rects = tables.map((t) => ({...t, ...boxes.get(t.name)}));
  for (const a of rects) {
    assert.ok(a.x >= 0 && a.y >= 0 && a.x + 200 <= width && a.y + a.height <= height, `${a.name} is on the canvas`);
    for (const b of rects.filter((r) => r !== a))
      assert.ok(a.x + 200 <= b.x || b.x + 200 <= a.x || a.y + a.height <= b.y || b.y + b.height <= a.y, `${a.name} ${b.name}`);
    for (const {path, from, to} of edges) {
      for (const [x1, y1, x2, y2] of pieces(path))
        assert.ok(x2 <= a.x || x1 >= a.x + 200 || y2 <= a.y || y1 >= a.y + a.height, `${from} → ${to} crosses ${a.name}`);
    }
  }
});

test('the schema page: a column and a reference select in the context panel, the search works in both views', async () => {
  const live = Scope.liveCount;
  const entity = new DG.DomainSchema('demo', {managedBy: 'package',
    tables: Object.keys(TABLES).map((name) => new DG.DomainTable(name, {id: name}))});
  const source = {include: () => source, filter: () => source, list: async () => [entity]};
  grok.dapi.domains = {schemas: source, schema: () => ({manifest: async () => ({tables: TABLES})})};
  grok.shell.o = null;
  const view = await domains.route('/domains/demo');
  document.body.append(view.root);
  const all = (selector) => [...view.root.querySelectorAll(selector)];
  const name = (text) => all('.u2-schema-name').find((el) => el.textContent === text);
  assert.equal(grok.shell.o, null, 'opening the page selects nothing');
  assert.equal(all('.u2-schema-box').length, 4);

  fire(name('rows'), 'click', {bubbles: true});
  assert.ok(grok.shell.o instanceof SchemaColumnRef);
  assert.deepEqual(all('.u2-schema-current').map((el) => el.textContent), ['rows']);
  fire(all('.u2-schema-row .u2-link').find((el) => el.textContent === 'run'), 'click', {bubbles: true});
  assert.equal(grok.shell.o.id, 'run', 'a reference selects its table');
  assert.equal(all('.u2-schema-box-current').length, 1);

  const [[toList, toDiagram], [search, found]] = view.ribbonPanels;
  assert.deepEqual([toList.hidden, toDiagram.hidden], [false, true], 'one icon: the view it switches to');
  const input = search.querySelector('input');
  input.value = 'RUN';
  fire(input, 'input', {bubbles: true});
  await flush();
  assert.equal(found.textContent, '2 matches');
  assert.deepEqual(all('.u2-schema-match').map((el) => el.textContent), ['run', 'run_id']);
  toList.click();
  assert.deepEqual(all('tbody .u2-table-row').map((el) => el.dataset.u2Item), ['run', 'result']);
  assert.equal(all('.u2-schema-row-current').length, 1, 'the selection stays');
  ViewHost.of(view).dispose();
  resetDom();
  await flush();
  assert.equal(Scope.liveCount, live, 'live scopes back to baseline');
});
