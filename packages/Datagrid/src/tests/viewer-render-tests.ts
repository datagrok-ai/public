import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import {after, category, expect, expectArray, waitUntil} from '@datagrok-libraries/test/src/test';
import {Scope} from '@datagrok-libraries/u2';
import {byName} from '@datagrok-libraries/u2/testing';
import {MODES} from '../model';
import {DataGridViewer} from '../viewer/data-grid-viewer';
import {scaffoldColumn} from '../cards/structure';
import {LINES, addCards, cardElements, click, gridOf, openCompounds, openMenu, openSpgi, rendered, select, shownMenus,
  test, tooltipOf} from './viewer-utils';

function overlap(a: DOMRect, b: DOMRect): boolean {
  return a.left < b.right && b.left < a.right && a.top < b.bottom && b.top < a.bottom;
}

function labelsOf(viewer: DataGridViewer, row = 0): HTMLElement[] {
  return [...viewer.root.querySelectorAll('.datagrid-labels')[row].querySelectorAll<HTMLElement>('.datagrid-label')];
}

/** WCAG contrast of two `rgb(r, g, b)` colours. */
function contrast(a: string, b: string): number {
  const luminance = (rgb: string) => {
    const [r, g, b] = rgb.match(/\d+/g)!.slice(0, 3).map((c) => {
      const s = Number(c) / 255;
      return s <= 0.03928 ? s / 12.92 : Math.pow((s + 0.055) / 1.055, 2.4);
    });
    return 0.2126 * r + 0.7152 * g + 0.0722 * b;
  };
  const [light, dark] = [luminance(a), luminance(b)].sort((x, y) => y - x);
  return (light + 0.05) / (dark + 0.05);
}

category('Viewer: rendering', () => {
  after(async () => grok.shell.closeAll());

  test('a cut label shows its full text beside it, over no other label', async () => {
    const tv = await openSpgi();
    select(tv.dataFrame, [0, 1]);
    const long = 'CYP 3A Induction (PXR Reporter Gene Assay) % max Unit';
    const viewer = await addCards(tv, ['Average Mass', long, 'Series'], {labelColumnWidth: 120});
    await rendered(viewer, 2);
    const labels = labelsOf(viewer);
    const cut = labels[2];
    const tip = await tooltipOf(cut, (tooltip) => ({text: tooltip.textContent, box: tooltip.getBoundingClientRect()}));
    expect(tip.text, long);
    for (const label of [...viewer.root.querySelectorAll<HTMLElement>('.datagrid-label')].filter((l) => l !== cut))
      expect(overlap(tip.box, label.getBoundingClientRect()), false, `the tooltip covers "${label.textContent}"`);
    expect(tip.box.left >= cut.getBoundingClientRect().right, true, 'to the right of the label');
    tv.close();
  });

  test('the status line sits above the cards, covers no label or card, counts them, names the order and cuts a ' +
    'long name', async () => {
    const long = 'Result of a long assay '.repeat(20).trim();
    const df = DG.DataFrame.fromColumns([DG.Column.fromStrings('Id', ['X', 'Y']),
      DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, long, [1, 3]), DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'B', [2, 4])]);
    const tv = grok.shell.addTableView(df);
    select(df, [0, 1]);
    const viewer = await addCards(tv, [long, 'B'], {labelColumnWidth: 120, cardWidth: 100});
    await rendered(viewer, 2);
    const status = viewer.root.querySelector<HTMLElement>('.datagrid-status')!;
    const order = status.querySelector<HTMLElement>('.datagrid-order')!;
    expect(status.textContent, '2 cards', 'in table order, the count alone');
    expect(order.hidden, true);
    const before = gridOf(viewer).root.getBoundingClientRect().top;
    viewer.cards!.sortByLine(viewer.settings!.lines[0]);
    expect(order.hidden, false);
    expect(gridOf(viewer).root.getBoundingClientRect().top, before, 'the cards stay where they are');
    const box = status.getBoundingClientRect();
    const content = [...viewer.root.querySelectorAll('.datagrid-label, .datagrid-card')];
    for (const el of content)
      expect(overlap(box, el.getBoundingClientRect()), false, `the status line covers "${el.textContent}"`);
    expect(box.width <= viewer.root.getBoundingClientRect().width + 1, true);
    const reset = byName(status, 'Reset order').getBoundingClientRect();
    expect(reset.top >= box.top && reset.bottom <= box.bottom, true,
      `the ✕ (${reset.top}–${reset.bottom}) runs out of the status line (${box.top}–${box.bottom})`);
    const count = status.querySelector<HTMLElement>('.datagrid-count')!;
    const labelText = viewer.root.querySelector('.datagrid-label-text')!.getBoundingClientRect().left;
    expect(count.getBoundingClientRect().left, labelText, 'the count starts where the labels\' text does');
    const caption = status.querySelector<HTMLElement>('.datagrid-order-caption')!;
    expect(caption.scrollWidth > caption.clientWidth, true, 'a long name is cut');
    expect(await tooltipOf(caption, (tooltip) => tooltip.textContent), `Sorted by ${long}`);
    viewer.cards!.resetOrder();
    expect(order.hidden, true);
    expect(gridOf(viewer).root.getBoundingClientRect().top, before);
    select(df, []);
    await rendered(viewer, 0);
    expect(status.checkVisibility(), false, 'over a message the status line goes: the message says it all');
    select(df, [0]);
    await rendered(viewer, 1);
    expect(status.textContent, '1 card');
    expect(gridOf(viewer).root.getBoundingClientRect().top, before);
    tv.close();
  });

  test('renaming the header column renames the header label on every row at once', async () => {
    const tv = await openSpgi();
    tv.dataFrame.selection.init((i) => i < 30);
    const viewer = await addCards(tv, LINES);
    await rendered(viewer, 30);
    const headerLabels = () => [...viewer.root.querySelectorAll('.datagrid-header-label')].map((l) => l.textContent);
    expect(headerLabels().length > 2, true);
    tv.dataFrame.col('Id')!.name = 'Compound Id';
    await waitUntil(() => headerLabels().every((label) => label === 'Compound Id'),
      `header labels: ${headerLabels().join(', ')}`, 3000);
    tv.close();
  });

  test('the menu closes when the user scrolls the cards (wheel, scrollbar, keys), not when the viewer does (the ' +
    'layout, auto scroll)', async () => {
    const tv = await openSpgi();
    const df = tv.dataFrame;
    df.selection.init((i) => i < 200);
    const viewer = await addCards(tv, LINES, {autoScrollToCurrentRow: true});
    await rendered(viewer, 200);
    const grid = gridOf(viewer);
    const frame = () => new Promise((resolve) => requestAnimationFrame(resolve));
    // a scroll event comes a frame after its scroll
    const scrolled = async (scroll: () => void) => {
      const top = grid.root.scrollTop;
      scroll();
      await waitUntil(() => grid.root.scrollTop !== top, 'nothing scrolled', 3000);
      await frame();
      await frame();
    };
    await scrolled(() => grid.root.scrollTop = 600);
    await openMenu(viewer);
    expect(shownMenus().length, 1);
    // fewer cards per row: the grid keeps the first row in view, a scroll of its own
    await scrolled(() => viewer.setOptions({cardWidth: 80}));
    expect(shownMenus().length, 1, 'a scroll the layout makes leaves the menu open');
    await scrolled(() => df.currentRowIdx = 190);
    expect(shownMenus().length, 1, 'auto scroll leaves the menu open');
    // as a drag of the scrollbar or a key scrolls
    await scrolled(() => grid.root.scrollTop -= 300);
    await waitUntil(() => shownMenus().length === 0, 'the menu stayed open under the user\'s scroll', 3000);
    await openMenu(viewer);
    grid.root.dispatchEvent(new WheelEvent('wheel', {bubbles: true, cancelable: true, deltaY: 200}));
    await waitUntil(() => shownMenus().length === 0, 'the menu stayed open under the user\'s wheel', 3000);
    tv.close();
  });

  test('render signals: pending while structures are drawn, onRendered once they are, a status, cards by ID',
    async () => {
      const tv = await openSpgi();
      const df = tv.dataFrame;
      const viewer = await addCards(tv, LINES);
      let renders = 0;
      const listening = Scope.root('test');
      listening.subscribe(viewer.onRendered, () => renders++);
      select(df, [0, 1, 2]);
      expect(viewer.isRenderPending, true, 'the structures are on their way');
      await waitUntil(() => !viewer.isRenderPending, 'the structures were never drawn', 10000);
      expect(renders > 0, true, 'onRendered fired');
      expect(cardElements(viewer).every((card) => card.querySelector('canvas')!.width > 0), true);
      listening.dispose();
      expect(JSON.stringify(viewer.getWidgetStatus().values),
        JSON.stringify({cards: 3, marked: 0, order: '', message: ''}));
      const ids = [0, 1, 2].map((row) => df.get('Id', row));
      const grid = gridOf(viewer);
      expectArray(grid.getItems().list.map((item) => item.key), ids);
      const card = await grid.revealItem(ids[2]);
      expect(card?.querySelector('.datagrid-header')?.textContent, ids[2]);
      tv.close();
    });

  test('marks fill under the text, which keeps its contrast; the current row\'s ring shows on a marked card',
    async () => {
      const tv = await openSpgi();
      const df = tv.dataFrame;
      df.filter.init((i) => i < 4);
      select(df, [1]);
      const viewer = await addCards(tv, LINES, {mode: MODES.select, autoScrollToCurrentRow: true});
      await rendered(viewer, 4);
      const [plain, selected] = cardElements(viewer);
      const text = getComputedStyle(selected.querySelector('.datagrid-line')!).color;
      const fill = getComputedStyle(selected).backgroundColor;
      expect(getComputedStyle(selected, '::after').backgroundColor, 'rgba(0, 0, 0, 0)', 'nothing over the text');
      expect(contrast(text, fill) >= 4.5, true, `text ${text} on ${fill}: ${contrast(text, fill).toFixed(2)}`);
      expect(getComputedStyle(selected, '::after').borderTopColor !== getComputedStyle(plain, '::after').borderTopColor,
        true, 'a selected card has its border');
      df.currentRowIdx = 1;
      const ring = getComputedStyle(selected, '::after');
      expect(`${ring.outlineStyle} ${ring.outlineWidth} ${ring.outlineOffset}`, 'solid 1px -4px');
      expect(ring.outlineColor !== ring.borderTopColor, true, 'the ring is not the mark\'s colour');
      viewer.setOptions({mode: MODES.cherryPick});
      select(df, [0, 1, 2]);
      await rendered(viewer, 3);
      click(cardElements(viewer)[1]);
      const picked = getComputedStyle(cardElements(viewer)[1], '::after');
      expect(`${picked.borderTopWidth} ${picked.outlineStyle} ${picked.outlineOffset}`, '2px solid -4px');
      tv.close();
    });

  test('a change re-draws only the cards it touches', async () => {
    const tv = await openSpgi();
    const df = tv.dataFrame;
    select(df, [0, 1, 2]);
    const viewer = await addCards(tv, LINES);
    await rendered(viewer, 3);
    const cards = () => cardElements(viewer);
    const before = cards();
    const kept = () => cards().map((card, i) => card === before[i]);
    df.set('Chemist', 1, 'Someone else');
    df.set('Series', 10, 'Elsewhere');
    df.col('Chemist')!.meta.colors.setCategorical({});
    expectArray(kept(), [true, true, true]);
    df.set('Series', 1, 'Changed series');
    expectArray(kept(), [true, false, true]);
    expect(cards()[1].textContent!.includes('Changed series'), true);
    const now = cards();
    df.col('Series')!.meta.colors.setCategorical({'Changed series': DG.Color.blue});
    expectArray(cards().map((card, i) => card === now[i]), [false, false, false]);
    tv.close();
  });

  test('the structures align on the scaffold column their column names, as the grid does: Chem\'s Rendering tag, ' +
    'else the one before it; setting it draws the cards again', async () => {
    const tv = await openCompounds();
    const df = tv.dataFrame;
    const structures = df.col('Structure')!;
    expect(scaffoldColumn(structures), null, 'the file names none');
    select(df, [0, 1]);
    const viewer = await addCards(tv, ['Series']);
    await rendered(viewer, 2);
    const before = cardElements(viewer)[0];
    structures.setTag('scaffold-col', 'Primary Scaffold');
    expect(scaffoldColumn(structures)?.name, 'Primary Scaffold');
    await waitUntil(() => cardElements(viewer)[0] !== before, 'the cards were not drawn again', 3000);
    structures.setTag('%scaffold-col', 'Series');
    expect(scaffoldColumn(structures)?.name, 'Series', 'the Rendering panel\'s tag comes first');
    tv.close();
  });

  test('a molecule tooltip draws a small molecule large enough to read, in a square box', async () => {
    const tv = await openCompounds();
    const df = tv.dataFrame;
    select(df, [0]);
    const viewer = await addCards(tv, ['Primary Scaffold']);
    await rendered(viewer, 1);
    const value = cardElements(viewer)[0].querySelector('.datagrid-value')!;
    const {width, box} = await tooltipOf(value, async (tooltip) => {
      const canvas = tooltip.querySelector('canvas')!;
      await waitUntil(() => drawnWidth(canvas) > 0, 'nothing drawn', 5000);
      return {width: drawnWidth(canvas) / canvas.width, box: tooltip.getBoundingClientRect()};
    });
    expect(width >= 0.6, true, `the scaffold fills ${(width * 100).toFixed(0)}% of the tooltip's width`);
    expect(Math.abs(box.width - box.height) <= 0.5, true, `the tooltip is ${box.width} × ${box.height}`);
    tv.close();
  });

  test('the package\'s stylesheet styles only its own classes', async () => {
    const tv = await openSpgi();
    await addCards(tv);
    const own = (rule: CSSRule) => rule instanceof CSSStyleRule && rule.selectorText.includes('.datagrid-');
    // the package and, under test, the test bundle each install the sheet
    const sheets = [...document.styleSheets].filter((sheet) => [...sheet.cssRules].some(own));
    expect(sheets.length > 0, true, 'no sheet holds .datagrid- rules');
    for (const sheet of sheets) {
      const rules = [...sheet.cssRules];
      expect(rules.length > 20, true, `${rules.length} rules`);
      // a container query (the card header's) holds rules of its own
      for (const rule of rules.flatMap((rule) => rule instanceof CSSContainerRule ? [...rule.cssRules] : [rule])) {
        expect(rule instanceof CSSStyleRule, true, `${rule.cssText.slice(0, 60)} is no plain style rule`);
        for (const selector of (rule as CSSStyleRule).selectorText.split(','))
          expect(selector.trim().startsWith('.datagrid'), true, `"${selector.trim()}" styles more than the viewer`);
      }
    }
    tv.close();
  });
});

/** The width the drawing's ink spans on `canvas`, in its own pixels. */
function drawnWidth(canvas: HTMLCanvasElement): number {
  const {data, width, height} = canvas.getContext('2d')!.getImageData(0, 0, canvas.width, canvas.height);
  let [left, right] = [width, -1];
  for (let y = 0; y < height; y++) {
    for (let x = 0; x < width; x++) {
      if (data[(y * width + x) * 4 + 3] > 0) {
        left = Math.min(left, x);
        right = Math.max(right, x);
      }
    }
  }
  return right < left ? 0 : right - left + 1;
}
