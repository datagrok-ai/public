import {test} from 'node:test';
import assert from 'node:assert/strict';
import {fire, flush} from './dom-shim.js';
import {layout} from './layout.mjs';
import {Menu, Tooltip, div} from '../src/index.js';
import {u2test, mount} from '../src/testing/index.js';

const TIP = {width: 120, height: 20};

// the test DOM lays nothing out: the viewport, the anchor and the tooltip are given their sizes
function laidOut(body) {
  return u2test(async () => {
    const html = document.documentElement;
    layout(html, {clientWidth: 1024, clientHeight: 768});
    layout(Tooltip.root, {offsetWidth: TIP.width, offsetHeight: TIP.height});
    try {
      await body();
    }
    finally {
      Tooltip.hide();
      delete html.clientWidth;
      delete html.clientHeight;
      delete Tooltip.root.offsetWidth;
      delete Tooltip.root.offsetHeight;
    }
  });
}

/** Where the tooltip lands for an anchor at `rect`, shown with `placement`. */
async function placed(rect, placement) {
  const anchor = mount(() => div([], 'anchor'));
  layout(anchor, {rect});
  Tooltip.show('Kinase inhibition, % at 10 µM', anchor, placement === undefined ? undefined : {placement});
  await flush();
  const at = {x: parseFloat(Tooltip.root.style.left), y: parseFloat(Tooltip.root.style.top)};
  Tooltip.hide();
  anchor.remove();
  return at;
}

// an anchor in the middle of the viewport: 100×20 at (400, 300)
const MIDDLE = new DOMRect(400, 300, 100, 20);

test('Tooltip: below by default, the start edges lined up, as before', laidOut(async () => {
  assert.deepEqual(await placed(MIDDLE), {x: 400, y: 332});
  assert.deepEqual(await placed(MIDDLE, 'bottom'), {x: 400, y: 332});
}));

test('Tooltip: top lines up the start edges above; left and right sit beside, the middles lined up',
  laidOut(async () => {
    assert.deepEqual(await placed(MIDDLE, 'top'), {x: 400, y: 268});
    assert.deepEqual(await placed(MIDDLE, 'left'), {x: 268, y: 300});
    assert.deepEqual(await placed(MIDDLE, 'right'), {x: 512, y: 300});
  }));

test('Tooltip: with no room on its side it opens on the opposite one, at each edge of the viewport',
  laidOut(async () => {
    assert.deepEqual(await placed(new DOMRect(400, 740, 100, 20)), {x: 400, y: 708}, 'the default flips up at the bottom');
    assert.deepEqual(await placed(new DOMRect(400, 2, 100, 20), 'top'), {x: 400, y: 34});
    assert.deepEqual(await placed(new DOMRect(2, 300, 100, 20), 'left'), {x: 114, y: 300});
    assert.deepEqual(await placed(new DOMRect(900, 300, 100, 20), 'right'), {x: 768, y: 300});
  }));

test('Tooltip: auto takes the side with the most room, kept inside the viewport', laidOut(async () => {
  assert.deepEqual(await placed(MIDDLE, 'auto'), {x: 390, y: 332}, 'more room below than above or beside');
  assert.deepEqual(await placed(new DOMRect(0, 300, 100, 20), 'auto'), {x: 112, y: 300}, 'the right of a left column');
  assert.deepEqual(await placed(new DOMRect(0, 0, 100, 20), 'auto'), {x: 112, y: 4}, 'shifted off the top edge');
}));

test('Tooltip.bind: the placement holds for every show of the element bound; without one, below',
  laidOut(async () => {
    const delay = Tooltip.delay;
    Tooltip.delay = 0;
    try {
      const label = mount(() => div(['NIBR logD (pH 7.4, shake flask)'], 'label'));
      const plain = mount(() => div(['TPSA'], 'label'));
      layout(label, {rect: MIDDLE});
      layout(plain, {rect: new DOMRect(400, 400, 100, 20)});
      Tooltip.bind(label, 'NIBR logD (pH 7.4, shake flask)', {placement: 'right'});
      Tooltip.bind(plain, 'TPSA');
      fire(label, 'pointerenter');
      await flush();
      assert.deepEqual([Tooltip.root.style.left, Tooltip.root.style.top], ['512px', '300px']);
      fire(label, 'pointerleave');
      fire(plain, 'pointerenter');
      await flush();
      assert.deepEqual([Tooltip.root.style.left, Tooltip.root.style.top], ['400px', '432px'], 'below, as before');
      fire(plain, 'pointerleave');
      assert.equal(Tooltip.isVisible, false);
    }
    finally {
      Tooltip.delay = delay;
    }
  }));

test('Tooltip: a menu item off says why beside the item, above the open menu', laidOut(async () => {
  const delay = Tooltip.delay;
  Tooltip.delay = 0;
  const menu = new Menu().item('Move up', () => {}, {disabled: 'Click a card to pick it first'});
  try {
    menu.show({x: 200, y: 100});
    const item = document.querySelector('[data-u2-item="Move up"]');
    layout(item, {rect: new DOMRect(200, 100, 150, 24)});
    fire(item, 'pointerenter');
    await flush();
    assert.equal(Tooltip.root.textContent, 'Click a card to pick it first');
    assert.equal(parseFloat(Tooltip.root.style.left) >= 350, true,
      `beside the item, not over the items below it (left ${Tooltip.root.style.left})`);
    let layer = item;
    while (layer !== null && layer.style.zIndex === '')
      layer = layer.parentElement;
    assert.notEqual(layer, null, 'the menu sits in a layer');
    assert.equal(Number(Tooltip.root.style.zIndex) > Number(layer.style.zIndex), true,
      `the tooltip (${Tooltip.root.style.zIndex}) is above the menu (${layer.style.zIndex})`);
  }
  finally {
    menu.close();
    Tooltip.delay = delay;
  }
}));

test('Tooltip: one shown right after another is measured at its own width, not the room left where the first was',
  laidOut(async () => {
    const tip = Tooltip.root;
    // as a browser lays a fixed box out: its text's width, at most the room right of its left edge
    Object.defineProperty(tip, 'offsetWidth', {configurable: true,
      get: () => Math.min(tip.textContent.length * 6, 1024 - (parseFloat(tip.style.left) || 0))});
    const near = mount(() => div([], 'near the edge'));
    const far = mount(() => div([], 'further in'));
    layout(near, {rect: new DOMRect(800, 100, 100, 20)});
    layout(far, {rect: new DOMRect(700, 200, 100, 20)});
    try {
      Tooltip.show('Nothing to reset', near, {placement: 'right'});
      await flush();
      assert.equal(Tooltip.root.style.left, '912px');
      const long = 'Pick up a configuration from a viewer first';
      Tooltip.show(long, far, {placement: 'right'});
      await flush();
      assert.equal(Tooltip.root.style.left, `${700 - 12 - long.length * 6}px`, 'too wide for the right: on the left');
    }
    finally {
      delete tip.offsetWidth;
      near.remove();
      far.remove();
    }
  }));
