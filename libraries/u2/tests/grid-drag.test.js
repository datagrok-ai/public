// VirtualGrid `reorder`: the slot under the pointer (halves, row ends, the row header, past the last item, the
// hysteresis around an item's middle), the lines a slot shows, no-op drops, the order a drop makes, the auto-scroll
// step; and the gesture on a laid-out grid: a click is no drag, a drag past 5px drops at the line, several items move
// in their order, Escape, a release outside the grid, a refused slot, a move with no button held and a disposed grid
// all end it with nothing left behind.
import {test} from './owned-test.js';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {fire, flush, resetDom} from './dom-shim.js';
import {layout} from './layout.mjs';
import {Scope} from '../src/index.js';
import {VirtualGrid} from '../src/components/collections/grid.js';
import {GridDrag, CAPTION_OFFSET, DRAG_THRESHOLD, ESCAPE_GRACE, SLOT_HYSTERESIS, SCROLL_MAX_STEP} from
  '../src/components/collections/grid-drag.js';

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

// 8 columns of 20px cells beside a 40px row header, 4 rows of 2 items: 10 items
const G = {count: 10, cols: 4, header: 40, cellWidth: 20, cellHeight: 20};

test('the slot under the pointer: the left half of an item is before it, the right half after it', () => {
  assert.equal(GridDrag.slotAt(G, 40 + 20 + 5, 30, null), 5, 'item 5\'s left half');
  assert.equal(GridDrag.slotAt(G, 40 + 20 + 15, 30, null), 6, 'its right half');
  assert.equal(GridDrag.slotAt(G, 40 + 40 + 5, 30, null), 6, 'the next item\'s left half: the same slot, no gap between');
  assert.equal(GridDrag.slotAt(G, 10, 30, null), 4, 'over the row header: the row\'s start');
  assert.equal(GridDrag.slotAt(G, 40 + 4 * 20 + 5, 30, null), 8, 'past the row\'s last item: after it');
  assert.equal(GridDrag.slotAt(G, 40 + 3 * 20 + 5, 50, null), 10, 'the empty end of the last row: after the last');
  assert.equal(GridDrag.slotAt(G, 60, 500, null), 10, 'below the rows: after the last');
  assert.equal(GridDrag.slotAt(G, 45, -30, null), 0, 'above the content: the first row');
  assert.equal(GridDrag.slotAt({...G, count: 0}, 45, 5, null), 0, 'no items: the one slot there is');
});

test('a hand\'s tremor at an item\'s middle keeps the slot: the line flips only past the hysteresis', () => {
  const middle = 40 + 20 + 10;
  assert.equal(SLOT_HYSTERESIS, 6);
  assert.equal(GridDrag.slotAt(G, middle + 3, 30, 5), 5, 'just right of the middle, the slot before holds');
  assert.equal(GridDrag.slotAt(G, middle - 3, 30, 6), 6, 'just left of it, the slot after holds');
  assert.equal(GridDrag.slotAt(G, middle + 7, 30, 5), 6, 'past the band it moves');
  assert.equal(GridDrag.slotAt(G, middle - 7, 30, 6), 5);
  assert.equal(GridDrag.slotAt(G, middle + 3, 30, 2), 6, 'a slot from another item does not hold here');
});

test('a slot at a row\'s start shows at the end of the row above too; the last slot once, after the last item', () => {
  assert.deepEqual(GridDrag.linesFor(G, 4), [{row: 0, col: 4}, {row: 1, col: 0}]);
  assert.deepEqual(GridDrag.linesFor(G, 5), [{row: 1, col: 1}]);
  assert.deepEqual(GridDrag.linesFor(G, 0), [{row: 0, col: 0}]);
  assert.deepEqual(GridDrag.linesFor(G, 10), [{row: 2, col: 2}]);
  assert.deepEqual(GridDrag.linesFor({...G, count: 8}, 8), [{row: 1, col: 4}], 'a full last row: its end only');
});

test('a drop into the slot the items fill changes nothing; anywhere else it does', () => {
  assert.equal(GridDrag.isNoop([3], 3), true);
  assert.equal(GridDrag.isNoop([3], 4), true);
  assert.equal(GridDrag.isNoop([3], 2), false);
  assert.equal(GridDrag.isNoop([3], 5), false);
  assert.deepEqual([3, 4, 5, 6, 7].map((b) => GridDrag.isNoop([3, 4, 5], b)), [true, true, true, true, false]);
  assert.equal(GridDrag.isNoop([2, 5], 3), false, 'apart, they close up wherever they go');
  assert.equal(GridDrag.isNoop([2, 5], 2), false);
});

test('moveItems: the items leave their places and land, in their order, before the item named', () => {
  const items = [...'abcdefghij'];
  assert.deepEqual(VirtualGrid.moveItems(items, [1, 3], 6).join(''), 'acefbdghij', 'before g');
  assert.deepEqual(VirtualGrid.moveItems(items, [8, 2], 0).join(''), 'ciabdefghj',
    'to the front, in their order whatever order they came in');
  assert.deepEqual(VirtualGrid.moveItems(items, [0], 10).join(''), 'bcdefghija', 'after the last');
  assert.deepEqual(VirtualGrid.moveItems(items, [4, 5], 5).join(''), 'abcdefghij', 'their own slot');
});

test('the caption keeps one place below right of the pointer, inside the window: it moves with the hand, never jumps',
  () => {
    const size = {width: 120, height: 34};
    const view = {width: 1000, height: 800};
    assert.deepEqual(CAPTION_OFFSET, {x: 16, y: 16});
    assert.deepEqual(GridDrag.captionAt({x: 400, y: 150}, size, view), {left: 416, top: 166},
      'past the cursor\'s arrow, below right');
    assert.deepEqual(GridDrag.captionAt({x: 990, y: 790}, size, view), {left: 880, top: 766},
      'at the window\'s corner: inside it');
    assert.deepEqual(GridDrag.captionAt({x: -30, y: -30}, size, view), {left: 0, top: 0}, 'past the window\'s start');
    // a pointer crossing the window a pixel at a time, as a slow hand over a row of cards: the caption never moves
    // more than the pointer did
    const jumps = [];
    for (const y of [0, 150, 760, 799]) {
      let before = GridDrag.captionAt({x: 0, y}, size, view);
      for (let x = 1; x <= view.width; x++) {
        const at = GridDrag.captionAt({x, y}, size, view);
        if (Math.abs(at.left - before.left) > 1 || at.top !== before.top)
          jumps.push({x, y, before, at});
        before = at;
      }
    }
    assert.deepEqual(jumps.slice(0, 3), []);
  });

test('the auto-scroll step grows toward the edge and past it, none outside the band', () => {
  assert.equal(GridDrag.scrollStep(48), 0);
  assert.equal(GridDrag.scrollStep(100), 0);
  assert.equal(GridDrag.scrollStep(24), SCROLL_MAX_STEP / 2);
  assert.equal(GridDrag.scrollStep(0), SCROLL_MAX_STEP);
  assert.equal(GridDrag.scrollStep(-40), SCROLL_MAX_STEP, 'past the edge: the fastest');
  const steps = [40, 30, 20, 10, 2].map((d) => GridDrag.scrollStep(d));
  assert.deepEqual(steps, [...steps].sort((a, b) => a - b), 'closer, faster');
  assert.equal(GridDrag.scrollStep(10, 25), Math.ceil(SCROLL_MAX_STEP * 15 / 25), 'a short grid: a narrower band');
});

// a laid-out grid: 200 × 100 at the page's origin, 8 columns of 20px beside a 40px row header, 100 items
function make(reorder, options = {}) {
  const drops = [];
  const g = new VirtualGrid({cellWidth: 20, cellHeight: 20, stretch: false, selectable: false,
    rowHeader: {width: 40, render: (row) => {
      const s = document.createElement('span');
      s.textContent = `r${row}`;
      return s;
    }},
    render: (n) => {
      const s = document.createElement('span');
      s.textContent = `card ${n}`;
      return s;
    },
    labelOf: (n) => `card ${n}`,
    reorder: {onDrop: (indexes, before) => drops.push([indexes, before]), ...reorder}, ...options});
  document.body.append(g.root);
  layout(g.root, {clientWidth: 200, clientHeight: 100, rect: new DOMRect(0, 0, 200, 100)});
  const content = g.root.querySelector('.u2-grid-content');
  content.getBoundingClientRect = () => new DOMRect(0, -g.root.scrollTop, 200, 2000);
  g.setItems(Array.from({length: 100}, (_, i) => i));
  fire(g.root, 'scroll');
  return {g, drops};
}

const at = (index) => ({x: 40 + (index % 8) * 20 + 10, y: Math.floor(index / 8) * 20 + 10});
const press = (g, index, p = at(index)) => fire(g.cellAt(index).firstChild, 'pointerdown',
  {button: 0, buttons: 1, pointerId: 1, clientX: p.x, clientY: p.y});
const move = (x, y, buttons = 1) => fire(document, 'pointermove', {buttons, pointerId: 1, clientX: x, clientY: y});
const release = (x, y) => fire(document, 'pointerup', {buttons: 0, pointerId: 1, clientX: x, clientY: y});
const preview = () => document.querySelector('.u2-grid-drag-preview');
// where the lines are, as their slots lie among the cells; the lines themselves are on the page, over the caption
const lines = (g) => [...g.root.querySelectorAll('.u2-grid-drop-slot')].map((l) => [l.style.left, l.style.top]);
const shownLines = () => [...document.querySelectorAll('.u2-grid-drop-line')];
const dimmed = (g) => [...g.root.querySelectorAll('.u2-grid-cell-dragged')].map((c) => Number(c.dataset.index))
  .sort((a, b) => a - b);

grid('a press moved no more than 5px is a click, not a drag: no caption, no line, no drop', async () => {
  const {g, drops} = make();
  const p = at(2);
  press(g, 2, p);
  move(p.x + 3, p.y + 3);
  move(p.x + DRAG_THRESHOLD, p.y);
  assert.equal(preview(), null);
  assert.deepEqual(lines(g), []);
  release(p.x + DRAG_THRESHOLD, p.y);
  assert.deepEqual(drops, []);
  let clicked = 0;
  g.cellAt(2).addEventListener('click', () => clicked++);
  fire(g.cellAt(2), 'click');
  assert.equal(clicked, 1, 'the click goes through');
  g.dispose();
});

grid('a drag past 5px: the caption follows the pointer, the line marks the slot, the drop hands it to the host', async () => {
  const {g, drops} = make();
  const p = at(2);
  press(g, 2, p);
  move(p.x + 6, p.y);
  assert.notEqual(preview(), null, 'past the platform\'s 5px');
  assert.equal(preview().textContent, 'card 2', 'the item\'s label, no count for one');
  assert.deepEqual(dimmed(g), [2], 'the item stays in place, dimmed');
  assert.equal(g.root.classList.contains('u2-grid-dragging'), true);
  move(40 + 5 * 20 + 15, 10);
  const caption = [preview().style.left, preview().style.top];
  move(40 + 5 * 20 + 14, 12);
  assert.notDeepEqual([preview().style.left, preview().style.top], caption, 'it follows the pointer');
  assert.deepEqual(lines(g), [['160px', '0px']], 'after item 5: the boundary before item 6');
  assert.equal(g.cellAt(2).style.left, '80px', 'nothing moves while dragging');
  release(40 + 5 * 20 + 15, 10);
  assert.deepEqual(drops, [[[2], 6]]);
  assert.equal(preview(), null, 'the caption gone');
  assert.deepEqual(lines(g), []);
  assert.deepEqual(shownLines(), []);
  assert.deepEqual(dimmed(g), []);
  assert.equal(g.root.classList.contains('u2-grid-dragging'), false);
  let clicked = 0;
  g.root.addEventListener('click', () => clicked++);
  fire(g.root, 'click');
  assert.equal(clicked, 0, 'the click the release makes is no click');
  await flush();
  fire(g.root, 'click');
  assert.equal(clicked, 1, 'the next one is');
  g.dispose();
});

grid('the caption over the line; the line at its slot\'s place on the page, cut to the grid\'s visible box', async () => {
  const {g} = make();
  press(g, 2);
  move(40 + 5 * 20 + 15, 10);
  const [line] = shownLines();
  assert.equal(g.root.contains(line), false, 'on the page, not among the cells');
  assert.ok(Number(line.style.zIndex) < Number(preview().style.zIndex), 'a layer below the caption\'s');
  const slot = g.root.querySelector('.u2-grid-drop-slot');
  // the grid's visible box is 0..100 high: a row scrolled half out shows its visible half, one out of view none
  slot.getBoundingClientRect = () => new DOMRect(160, -10, 2, 20);
  move(40 + 5 * 20 + 14, 10);
  assert.deepEqual([line.style.left, line.style.top, line.style.height, line.hidden], ['160px', '0px', '10px', false]);
  slot.getBoundingClientRect = () => new DOMRect(160, 120, 2, 20);
  move(40 + 5 * 20 + 15, 10);
  assert.equal(line.hidden, true);
  release(40 + 5 * 20 + 15, 10);
  g.dispose();
});

grid('on the last item of a row the slot after it shows there and at the next row\'s start', async () => {
  const {g, drops} = make();
  press(g, 0);
  move(40 + 7 * 20 + 15, 10);
  assert.deepEqual(lines(g), [['200px', '0px'], ['40px', '20px']]);
  move(15, 30);
  assert.deepEqual(lines(g), [['200px', '0px'], ['40px', '20px']], 'over row 1\'s header: the same slot, the same lines');
  release(15, 30);
  assert.deepEqual(drops, [[[0], 8]]);
  g.dispose();
});

grid('several items move in their order to the line; the caption counts them', async () => {
  const picked = new Set([9, 1, 5]);
  const {g, drops} = make({itemsToMove: (i) => picked.has(i) ? [...picked] : [i]});
  press(g, 5);
  move(at(5).x - 20, at(5).y);
  assert.equal(preview().querySelector('.u2-grid-drag-count').textContent, '3');
  assert.equal(preview().querySelector('.u2-grid-drag-label').textContent, 'card 5', 'the pressed one\'s label');
  assert.deepEqual(dimmed(g), [1, 5, 9]);
  move(at(0).x - 5, at(0).y);
  release(at(0).x - 5, at(0).y);
  assert.deepEqual(drops, [[[1, 5, 9], 0]]);
  assert.deepEqual(VirtualGrid.moveItems([...Array(12).keys()], ...drops[0]).slice(0, 5), [1, 5, 9, 0, 2]);
  press(g, 7);
  move(at(7).x + 8, at(7).y);
  assert.equal(preview().querySelector('.u2-grid-drag-count'), null, 'an item not picked goes alone');
  release(at(7).x + 8, at(7).y);
  g.dispose();
});

grid('Escape cancels: nothing dropped, nothing left; the dialog around the grid does not hear it', async () => {
  const {g, drops} = make();
  let heard = 0;
  document.addEventListener('keydown', () => heard++);
  press(g, 3);
  move(at(6).x, at(6).y);
  fire(g.root, 'keydown', {key: 'Escape'});
  assert.equal(heard, 0, 'stopped before the document');
  assert.equal(preview(), null);
  assert.deepEqual(lines(g), []);
  assert.deepEqual(dimmed(g), []);
  move(at(7).x, at(7).y);
  release(at(7).x, at(7).y);
  assert.deepEqual(drops, []);
  let clicked = 0;
  g.root.addEventListener('click', () => clicked++);
  fire(g.root, 'click');
  assert.equal(clicked, 0, 'the release after Escape clicks nothing either');
  await flush();
  fire(document, 'keydown', {key: 'Escape'});
  assert.equal(heard, 0, 'Escape pressed again to be sure: still the drag\'s');
  fire(document, 'keydown', {key: 'Escape'});
  assert.equal(heard, 1, 'a third is the page\'s');
  g.dispose();
});

grid('after a drop, the first Escape within the grace is the drag\'s; past it, Escape is the page\'s', async () => {
  const {g, drops} = make();
  let heard = 0;
  document.addEventListener('keydown', () => heard++);
  press(g, 3);
  move(at(6).x, at(6).y);
  release(at(6).x, at(6).y);
  assert.equal(drops.length, 1);
  // a menu opened since listens on the window too, in the capture phase: it still hears the Escape that closes it
  let menu = 0;
  const closeMenu = () => menu++;
  window.addEventListener('keydown', closeMenu, {capture: true});
  fire(document, 'keydown', {key: 'Escape'});
  window.removeEventListener('keydown', closeMenu, {capture: true});
  assert.equal(heard, 0, 'just after the drop');
  assert.equal(menu, 1, 'the window\'s other capture listeners hear it');
  press(g, 3);
  move(at(6).x, at(6).y);
  release(at(6).x, at(6).y);
  await new Promise((resolve) => setTimeout(resolve, ESCAPE_GRACE + 20));
  fire(document, 'keydown', {key: 'Escape'});
  assert.equal(heard, 1, 'past the grace');
  g.dispose();
});

grid('a release outside the grid, a refused slot, a drop into its own slot and a move with no button held drop nothing',
  async () => {
    const {g, drops} = make({canDrop: (indexes, before) => before !== 0});
    press(g, 3);
    move(at(5).x, at(5).y);
    move(300, 50);
    assert.deepEqual(lines(g), [], 'outside: no line');
    release(300, 50);
    press(g, 3);
    move(at(0).x - 5, at(0).y);
    assert.deepEqual(lines(g), [], 'a refused slot: no line');
    release(at(0).x - 5, at(0).y);
    press(g, 3);
    move(at(3).x + 8, at(3).y);
    assert.deepEqual(lines(g), [['120px', '0px']], 'its own slot still shows');
    release(at(3).x + 8, at(3).y);
    press(g, 3);
    move(at(6).x, at(6).y);
    move(at(6).x + 2, at(6).y, 0);
    assert.equal(preview(), null, 'let go where nothing heard it');
    release(at(6).x, at(6).y);
    assert.deepEqual(drops, []);
    g.dispose();
  });

grid('near the bottom edge the grid scrolls every frame, faster closer, and the line follows the content', async () => {
  const {g, drops} = make();
  press(g, 1);
  move(at(1).x, 95);
  const first = g.root.scrollTop;
  await flush();
  assert.ok(g.root.scrollTop > first, 'it scrolled');
  const step = g.root.scrollTop - first;
  assert.equal(GridDrag.scrollStep(5, 25), 20, '5px from the edge of a 100px grid: its band is 25px');
  assert.ok(step >= 20 && step % 20 === 0, `whole frames of 20px (${step})`);
  const line = lines(g)[0];
  assert.equal(parseInt(line[1]) % 20, 0);
  assert.ok(parseInt(line[1]) >= 80, 'the slot under the pointer, deeper in the content now');
  move(at(1).x, 50);
  const still = g.root.scrollTop;
  await flush();
  assert.equal(g.root.scrollTop, still, 'out of the band: it stops');
  release(at(1).x, 50);
  assert.equal(drops.length, 1);
  g.dispose();
});

grid('a grid disposed mid-drag takes its caption, its lines and its listeners along', async () => {
  const {g, drops} = make();
  press(g, 2);
  move(at(4).x, at(4).y);
  g.dispose();
  assert.equal(preview(), null);
  release(at(4).x, at(4).y);
  assert.deepEqual(drops, []);
});

grid('new items mid-drag cancel it: its indexes would name other items', async () => {
  const {g, drops} = make();
  press(g, 2);
  move(at(4).x, at(4).y);
  g.setItems(Array.from({length: 50}, (_, i) => i + 1000));
  assert.equal(preview(), null);
  release(at(4).x, at(4).y);
  assert.deepEqual(drops, []);
  g.dispose();
});

test('the skin: dimmed items, an accent line on the page, its slot unseen among the cells, the platform\'s caption', () => {
  const sheet = readFileSync(new URL('../css/grid.css', import.meta.url), 'utf8');
  assert.match(sheet, /\.u2-grid-cell-dragged \{\s*opacity: 0\.4;/);
  assert.match(sheet, /\.u2-grid-drop-slot \{[^}]*position: absolute;[^}]*margin-left: -1px;[^}]*visibility: hidden;/);
  assert.match(sheet, /\.u2-grid-drop-line \{[^}]*position: fixed;[^}]*width: 2px;[^}]*background: var\(--dg-accent\);/);
  // a picked item's accent border on the boundary: the line keeps a halo of the background and a ring at its top
  assert.match(sheet, /\.u2-grid-drop-line \{[^}]*box-shadow: 0 0 0 1px var\(--dg-bg\);/);
  // the ring and the halo inside the line's height, which is cut to the grid's box: nothing over what lies above it
  assert.match(sheet, /\.u2-grid-drop-line \{[^}]*clip-path: inset\(0 -4px\);/);
  assert.match(sheet, /\.u2-grid-drop-line::before \{[^}]*top: 0;[^}]*left: -3px;/);
  assert.match(sheet, /\.u2-grid-drop-line::before \{[^}]*width: 8px;[^}]*height: 8px;[^}]*border: 2px solid var\(--dg-accent\);[^}]*border-radius: 50%;[^}]*background: var\(--dg-bg\);/);
  assert.match(sheet, /\.u2-grid-drag-preview \{[^}]*position: fixed;[^}]*border: var\(--dg-border-width\) solid var\(--dg-grey-5\);\s*box-shadow: 2px 2px 2px var\(--dg-grey-2\);/,
    'd4.css .d4-column-drag-host');
});
