/* VirtualGrid: the test DOM lays nothing out, so each test gives the root a viewport
   (clientWidth → columns, clientHeight → rows) and fires `scroll` to re-render. */

import {test} from './owned-test.js';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {fire, flush, resetDom} from './dom-shim.js';
import {layout} from './layout.mjs';
import {Scope, computed, signal, span} from '../src/index.js';
import {VirtualGrid} from '../src/components/collections/grid.js';

function grid(name, body) {
  test(name, async () => {
    const live = Scope.liveCount;
    try {
      await body();
    } finally {
      resetDom();
      await flush();
    }
    assert.equal(Scope.liveCount, live, 'live scopes back to baseline');
  });
}

const NUMBERS = Array.from({length: 1000}, (_, i) => i);

/** 10 columns × 5 rows of 20px cells; the grid is told its size the way a layout would. */
function make(options = {}, width = 200, height = 100) {
  const g = new VirtualGrid({cellWidth: 20, cellHeight: 20, render: (n) => {
    const s = document.createElement('span');
    s.textContent = String(n);
    return s;
  }, ...options});
  document.body.append(g.root);
  layout(g.root, {clientWidth: width, clientHeight: height});
  fire(g.root, 'scroll');
  return g;
}

function cells(g) {
  return [...g.root.querySelectorAll('.u2-grid-cell')];
}

function rendered(g) {
  return cells(g).map((c) => Number(c.dataset.index)).sort((a, b) => a - b);
}

grid('columns follow the width; the visible window plus overscan is what gets rendered', () => {
  const g = make();
  g.setItems(NUMBERS);
  fire(g.root, 'scroll');
  assert.equal(g.columns.value, 10);
  assert.equal(g.root.getAttribute('role'), 'listbox');
  // 5 visible rows + 2 overscan rows below (none above at the top), 10 per row
  assert.equal(g.renderedCount, 70);
  assert.deepEqual(rendered(g).slice(0, 3), [0, 1, 2]);
  const last = cells(g).find((c) => c.dataset.index === '69');
  assert.equal(last.style.left, '90%');
  assert.equal(last.style.width, '10%', 'cells share the row: no dead strip on the right');
  assert.equal(last.style.top, '120px');
  assert.equal(g.root.querySelector('.u2-grid-content').style.height, '2000px');
  g.dispose();
});

grid('scrolling moves the window and recycles cells through the pool', () => {
  const g = make();
  g.setItems(NUMBERS);
  fire(g.root, 'scroll');
  g.root.scrollTop = 400;                       // row 20
  fire(g.root, 'scroll');
  const shown = rendered(g);
  assert.equal(shown[0], 180, 'two overscan rows above row 20');
  assert.equal(shown[shown.length - 1], 269, 'two overscan rows below the viewport');
  assert.equal(g.renderedCount, 90);
  assert.equal(cells(g).find((c) => c.dataset.index === '200').textContent, '200');
  g.dispose();
});

grid('a narrower width re-flows the same items into more rows', () => {
  const g = make();
  g.setItems(NUMBERS);
  layout(g.root, {clientWidth: 100});
  fire(g.root, 'scroll');
  assert.equal(g.columns.value, 5);
  assert.equal(g.root.querySelector('.u2-grid-content').style.height, '4000px');
  assert.equal(cells(g).find((c) => c.dataset.index === '7').style.left, '40%');
  assert.equal(cells(g).find((c) => c.dataset.index === '7').style.width, '20%');
  g.dispose();
});

grid('keys move by cell, row and page, clamp at both ends, and Enter activates', () => {
  const picked = [];
  const g = make({onActivate: (n, i) => picked.push([n, i])});
  g.setItems(NUMBERS);
  fire(g.root, 'scroll');
  const key = (k) => fire(g.root, 'keydown', {key: k});
  key('ArrowRight');
  assert.equal(g.selectedIndex.value, 0);
  key('ArrowRight');
  assert.equal(g.selectedIndex.value, 1);
  key('ArrowDown');
  assert.equal(g.selectedIndex.value, 11);
  key('ArrowUp');
  assert.equal(g.selectedIndex.value, 1);
  key('PageDown');
  assert.equal(g.selectedIndex.value, 41, 'a page is visible rows - 1, in cells');
  key('End');
  assert.equal(g.selectedIndex.value, 999);
  key('ArrowRight');
  assert.equal(g.selectedIndex.value, 999, 'clamped');
  assert.equal(g.root.scrollTop > 0, true, 'the selection scrolled into view');
  assert.equal(g.root.getAttribute('aria-activedescendant'), cells(g).find((c) => c.dataset.index === '999').id);
  key('Home');
  assert.equal(g.selectedIndex.value, 0);
  key('Enter');
  key(' ');
  assert.deepEqual(picked, [[0, 0], [0, 0]]);
  g.dispose();
});

grid('a click selects and activates the cell; the selection class follows the lead', () => {
  const picked = [];
  const g = make({onActivate: (n) => picked.push(n)});
  g.setItems(NUMBERS);
  fire(g.root, 'scroll');
  const cell = cells(g).find((c) => c.dataset.index === '23');
  fire(cell.firstChild, 'click');
  assert.deepEqual(picked, [23]);
  assert.equal(g.selectedIndex.value, 23);
  assert.equal(cell.classList.contains('u2-grid-cell-selected'), true);
  assert.equal(cell.getAttribute('aria-selected'), 'true');
  g.selectedIndex.value = 24;
  assert.equal(cell.classList.contains('u2-grid-cell-selected'), false);
  g.dispose();
});

grid('a signal source keeps the grid live, and keyOf keeps the selection on the item', () => {
  const items = signal(['a', 'b', 'c', 'd']);
  const g = make({keyOf: (s) => s});
  g.setItems(items);
  fire(g.root, 'scroll');
  assert.equal(g.renderedCount, 4);
  g.selectedIndex.value = 2;
  items.value = ['x', 'c', 'y'];
  assert.equal(g.renderedCount, 3);
  assert.equal(g.selectedIndex.value, 1, 'c moved to index 1');
  items.value = ['x', 'y'];
  assert.equal(g.selectedIndex.value, -1, 'c is gone');
  g.dispose();
});

grid('an empty grid renders nothing and ignores keys', () => {
  const g = make();
  fire(g.root, 'keydown', {key: 'ArrowRight'});
  assert.equal(g.renderedCount, 0);
  assert.equal(g.selectedIndex.value, -1);
  g.dispose();
});

grid('a grid with no size yet renders nothing; its first measure lays out the real columns', () => {
  const g = new VirtualGrid({cellWidth: 20, cellHeight: 20, render: (n) => {
    const s = document.createElement('span');
    s.textContent = String(n);
    return s;
  }});
  g.setItems(NUMBERS);
  assert.equal(g.renderedCount, 0, 'no single-column cells to re-flow and hand to other items later');
  document.body.append(g.root);
  layout(g.root, {clientWidth: 200, clientHeight: 100});
  const observer = ResizeObserver.instances.find((o) => o.targets.includes(g.root));
  observer.callback([]);
  assert.equal(g.columns.value, 10);
  assert.equal(g.renderedCount, 70);
  assert.equal(cells(g).find((c) => c.dataset.index === '1').style.left, '10%');
  g.dispose();
});

grid('a taller grid renders the rows that came into view', () => {
  const g = make();
  g.setItems(NUMBERS);
  assert.equal(g.renderedCount, 70);
  layout(g.root, {clientHeight: 200});
  ResizeObserver.instances.find((o) => o.targets.includes(g.root)).callback([]);
  assert.equal(g.renderedCount, 120, '10 visible rows + 2 overscan, 10 per row');
  g.dispose();
});

const headers = (g) => [...g.root.querySelectorAll('.u2-grid-row-header')];
// a row header sits in its row's slot, which is what is placed
const rowsOf = (els) => els.map((el) => parseInt(el.parentElement.style.top) / 20).sort((a, b) => a - b);
const from = (start, end) => Array.from({length: end - start}, (_, i) => start + i);

grid('a row header starts every rendered row, in a scope that ends when its row leaves the window', () => {
  const tick = signal(0);
  const g = make({rowHeader: {width: 40, render: (row) => span(computed(() => `row ${row} · ${tick.value}`))}});
  g.setItems(NUMBERS);
  assert.equal(g.columns.value, 8, '(200 - 40) / 20');
  assert.equal(g.renderedCount, 56, '5 visible rows + 2 overscan, 8 per row');
  assert.deepEqual(rowsOf(headers(g)), from(0, 7));
  const first = headers(g).find((h) => h.parentElement.style.top === '0px');
  assert.deepEqual([first.textContent, first.style.width, first.style.height, first.getAttribute('aria-hidden')],
    ['row 0 · 0', '40px', '20px', 'true']);
  tick.value = 1;
  assert.equal(first.textContent, 'row 0 · 1', 'the render binds in the header\'s scope');
  assert.equal(g.cellAt(1).style.left, 'calc(40px + (100% - 40px) * 1 / 8)', 'stretched over the row less the header');
  assert.equal(g.cellAt(1).style.width, 'calc((100% - 40px) / 8)');

  const live = Scope.liveCount;
  g.root.scrollTop = 400;                       // row 20
  fire(g.root, 'scroll');
  assert.deepEqual(rowsOf(headers(g)), from(18, 27));
  assert.equal(first.isConnected, false);
  assert.equal(Scope.liveCount, live + 2, 'the 7 rows that left ended their scopes; the 9 in view hold theirs');
  g.setItems(NUMBERS.slice(0, 12));
  assert.deepEqual(headers(g), [], 'no row in the window: no header');
  g.root.scrollTop = 0;
  fire(g.root, 'scroll');
  assert.deepEqual(rowsOf(headers(g)), [0, 1], 'one header per row the items fill, the last one partly');
  assert.equal(Scope.liveCount, live - 5);

  layout(g.root, {clientWidth: 50});
  fire(g.root, 'scroll');
  assert.equal(g.columns.value, 1, 'one column, however narrow');
  g.dispose();
});

grid('stretch: false keeps every cell cellWidth wide, left-aligned after the row header', () => {
  const g = make({stretch: false, rowHeader: {width: 30, render: (row) => span(`r${row}`)}}, 205);
  g.setItems(NUMBERS);
  assert.equal(g.columns.value, 8, '(205 - 30) / 20, the 15px left over stays empty');
  const cell = g.cellAt(9);
  assert.deepEqual([cell.style.left, cell.style.width, cell.style.top, cell.style.height],
    ['50px', '20px', '20px', '20px'], 'row 1, column 1');
  assert.equal(g.cellAt(7).style.left, '170px');
  g.dispose();

  const plain = make({stretch: false}, 205);
  plain.setItems(NUMBERS);
  assert.equal(plain.columns.value, 10);
  assert.deepEqual([plain.cellAt(3).style.left, plain.cellAt(3).style.width], ['60px', '20px']);
  plain.dispose();
});

grid('selectable: false is a list of items: no selection, clicks inert, the keys the browser\'s to scroll with', () => {
  const picked = [];
  const g = make({selectable: false, onActivate: (n) => picked.push(n)});
  g.setItems(NUMBERS);
  assert.equal(g.root.getAttribute('role'), 'list');
  assert.equal(g.getState().kind, 'item-grid', 'a kind of its own: list and list items, no select gesture');
  const cell = g.cellAt(23);
  assert.equal(cell.getAttribute('role'), 'listitem');
  fire(cell.firstChild, 'click');
  for (const key of ['ArrowRight', 'ArrowDown', 'PageDown', 'End', 'Enter', ' '])
    assert.equal(fire(g.root, 'keydown', {key, cancelable: true}), true, `${key} is not prevented`);
  assert.deepEqual(picked, []);
  assert.equal(g.selectedIndex.value, -1);
  g.selectedIndex.value = 23;
  assert.equal(cell.hasAttribute('aria-selected'), false, 'nothing painted, even for a write from code');
  assert.equal(cell.classList.contains('u2-grid-cell-selected'), false);
  assert.equal(g.root.hasAttribute('aria-activedescendant'), false);
  assert.equal(g.getItems().list[23].selected, undefined);
  assert.equal(g.getState().selection, undefined);
  g.dispose();
});

/** Unstretched 20px cells beside a 40px row header, scrolled halfway into row 20 (items 160–167);
 * `calls` counts the renders. */
function scrolledWithHeader() {
  const calls = {cells: 0, headers: 0};
  const g = make({stretch: false, render: (n) => {
    calls.cells++;
    return span(String(n));
  }, rowHeader: {width: 40, render: (row) => {
    calls.headers++;
    return span(`r${row}`);
  }}});
  g.setItems(NUMBERS);
  g.root.scrollTop = 410;
  fire(g.root, 'scroll');
  calls.cells = calls.headers = 0;
  return {g, calls};
}

grid('setLayout with new cell sizes keeps the top row on top and the cells that stay; refresh renders them again', () => {
  const {g, calls} = scrolledWithHeader();
  const kept = g.cellAt(160);
  g.setLayout({cellWidth: 32, cellHeight: 30});
  assert.equal(g.columns.value, 5);
  assert.equal(g.root.scrollTop, 975, 'item 160\'s row (32 now) on top, halfway into it');
  assert.equal(g.root.querySelector('.u2-grid-content').style.height, '6000px');
  assert.deepEqual(rendered(g), from(150, 190));
  assert.equal(g.cellAt(160), kept, 'the same element');
  assert.equal(calls.cells, 0, 'the old window held every cell of the new one: none rendered');
  assert.deepEqual([kept.style.left, kept.style.top, kept.style.width, kept.style.height],
    ['40px', '960px', '32px', '30px']);
  const header = headers(g).find((h) => h.textContent === 'r32');
  assert.deepEqual([header.parentElement.style.top, header.parentElement.style.height, header.style.height],
    ['960px', '30px', '30px']);
  assert.equal(headers(g).length, 8, 'rows 30 to 37');

  g.setLayout({cellWidth: 32, cellHeight: 30, rowHeaderWidth: 40});
  assert.equal(g.root.scrollTop, 975, 'the same sizes change nothing');
  calls.cells = calls.headers = 0;
  g.refresh();
  assert.deepEqual(calls, {cells: 40, headers: 8});
  g.dispose();
});

grid('setLayout with a new row header width re-flows the columns in place, keeping the top row and what stays', () => {
  const {g, calls} = scrolledWithHeader();
  const kept = g.cellAt(160);
  const keptHeader = headers(g).find((h) => h.textContent === 'r22');
  g.setLayout({rowHeaderWidth: 60});
  assert.equal(g.columns.value, 7, '(200 - 60) / 20');
  assert.equal(g.root.scrollTop, 450, 'item 160\'s row (22 now) on top, halfway into it');
  assert.equal(g.root.querySelector('.u2-grid-content').style.height, '2860px');
  assert.deepEqual(rendered(g), from(140, 203));
  assert.equal(g.cellAt(160), kept);
  assert.deepEqual([kept.style.left, kept.style.top], ['180px', '440px'], 'row 22, column 6');
  assert.equal(calls.cells, 4, 'only items 140–143 are new to the window');
  assert.deepEqual(rowsOf(headers(g)), from(20, 29));
  assert.equal(headers(g).find((h) => h.textContent === 'r22'), keptHeader, 'a row still in the window keeps its header');
  assert.deepEqual([keptHeader.style.width, keptHeader.parentElement.style.top], ['60px', '440px']);
  assert.equal(calls.headers, 2, 'rows 27 and 28 are new');
  g.dispose();

  const plain = make();
  plain.setItems(NUMBERS);
  plain.setLayout({rowHeaderWidth: 50});
  assert.equal(plain.columns.value, 10, 'no row header, no width for one');
  plain.dispose();
});

grid('scrollToIndex scrolls the least that shows the row, counting the columns beside the row header', () => {
  const g = make({stretch: false, rowHeader: {width: 40, render: (row) => span(`r${row}`)}});
  g.setItems(NUMBERS);
  g.scrollToIndex(80);                          // 8 to a row: row 10, 200–220px
  assert.equal(g.root.scrollTop, 120, 'its bottom at the viewport\'s');
  assert.deepEqual([g.cellAt(80).style.top, g.cellAt(80).style.left], ['200px', '40px']);
  g.scrollToIndex(87);
  assert.equal(g.root.scrollTop, 120, 'the same row: no scroll');
  g.scrollToIndex(8);
  assert.equal(g.root.scrollTop, 20, 'its top at the viewport\'s');
  g.dispose();
});

grid('stretch: false scrolls sideways only below the row header and one cell, the row header pinned over the cells', () => {
  const g = make({stretch: false, rowHeader: {width: 40, render: (row) => span(`r${row}`)}}, 50);
  g.setItems(NUMBERS);
  const content = g.root.querySelector('.u2-grid-content');
  assert.equal(g.root.classList.contains('u2-grid-fixed'), true);
  assert.equal(g.columns.value, 1, '50px holds the 40px row header and no whole cell: one column, reached sideways');
  assert.equal(content.style.minWidth, '60px', 'as far as the row header and one cell, never further');
  const slots = [...content.querySelectorAll('.u2-grid-row-slot')];
  assert.equal(slots.length, headers(g).length, 'a slot per rendered row, none for the rest of the content');
  assert.ok(headers(g).length > 0 && headers(g).every((h) => h.parentElement.className === 'u2-grid-row-slot' &&
    h.parentElement.getAttribute('aria-hidden') === 'true' && h.style.width === '40px'), 'each row header in its own slot');
  assert.equal(slots[1].style.height, '20px', 'a slot is a row high: the browser pins only the rows on screen');
  g.setLayout({cellWidth: 32, rowHeaderWidth: 60});
  assert.deepEqual([content.style.minWidth, headers(g)[0].style.width], ['92px', '60px']);
  g.dispose();

  const stretched = make({rowHeader: {width: 40, render: (row) => span(`r${row}`)}}, 50);
  stretched.setItems(NUMBERS);
  assert.equal(stretched.root.classList.contains('u2-grid-fixed'), false, 'a stretched grid never scrolls sideways');
  assert.equal(stretched.root.querySelector('.u2-grid-content').style.minWidth, '');
  stretched.dispose();

  const sheet = readFileSync(new URL('../css/grid.css', import.meta.url), 'utf8');
  assert.match(sheet, /\.u2-grid \{[^}]*overflow-x: hidden;/);
  assert.match(sheet, /\.u2-grid-fixed \{\s*overflow-x: auto;/);
  assert.match(sheet, /\.u2-grid-fixed > \.u2-grid-content \{\s*overflow-x: clip;/,
    'a cell still placed for the old column count adds no scroll width: no scrollbar for the re-flow to take away');
  assert.match(sheet, /\.u2-grid-row-slot \{\s*position: absolute;\s*left: 0;\s*right: 0;[^}]*pointer-events: none;/,
    'as wide as the content, so its row header can be pinned anywhere along it; clicks go through to the cells');
  assert.match(sheet, /\.u2-grid-row-header \{\s*position: sticky;\s*left: 0;\s*z-index: 1;[^}]*background: var\(--u2-grid-bg, var\(--dg-bg\)\);\s*pointer-events: auto;/);
  assert.doesNotMatch(sheet, /u2-grid-row-headers/, 'no column as tall as the content');
});

grid('rowHeader.minWidth: the row header gives way to one cell in CSS, down to its floor, before the grid scrolls', () => {
  const g = make({stretch: false, rowHeader: {width: 260, minWidth: 80, render: (row) => span(`r${row}`)}}, 200);
  g.setItems(NUMBERS);
  const content = g.root.querySelector('.u2-grid-content');
  const clamp = 'var(--u2-grid-row-header)';
  assert.equal(g.columns.value, 1, '200px: the row header takes 180, one 20px cell beside it');
  assert.equal(content.style.getPropertyValue('--u2-grid-row-header'), 'clamp(80px, 100% - 20px, 260px)',
    'resolved by the layout itself, against the content\'s width');
  assert.equal(headers(g)[0].style.width, clamp, 'its 100% the slot\'s, as wide as the content');
  assert.equal(g.cellAt(0).style.left, `calc(${clamp} + 0px)`);
  assert.equal(content.style.minWidth, '100px', 'the floor and one cell: a min-width no resize leaves a frame behind');
  layout(g.root, {clientWidth: 400});
  fire(g.root, 'scroll');
  assert.equal(g.columns.value, 7, '400px: the row header at its full 260, seven cells');
  assert.equal(g.cellAt(3).style.left, `calc(${clamp} + 60px)`);
  layout(g.root, {clientWidth: 90});
  fire(g.root, 'scroll');
  assert.equal(g.columns.value, 1, '90px: the row header at its floor, the cell reached sideways');
  g.setLayout({rowHeaderWidth: 60});
  assert.equal(headers(g)[0].style.width, '60px', 'a width under the floor gives nothing: plain pixels');
  assert.equal(content.style.minWidth, '80px');
  assert.equal(content.style.getPropertyValue('--u2-grid-row-header'), '');
  g.dispose();
  const sheet = readFileSync(new URL('../css/grid.css', import.meta.url), 'utf8');
  assert.match(sheet, /\.u2-grid-fixed \{\s*overflow-x: auto;\s*scrollbar-gutter: stable;/,
    'a vertical scrollbar coming or going leaves the width, and so the columns, as they were');
});
