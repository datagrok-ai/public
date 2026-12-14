import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import {after, category, expect, expectArray, waitUntil} from '@datagrok-libraries/test/src/test';
import {Scope} from '@datagrok-libraries/u2';
import {MODES} from '../model';
import {LINE_HEIGHT, STRUCTURE_HEIGHT, structureFor} from '../viewer/card-view';
import {LINES, VIEWER_TYPE, addCards, cardElements, click, gridOf, messageOf, openCompounds, openMenu, openSpgi,
  rendered, select, shown, shownIds, shownMenus, test, tooltipOf, viewerOf} from './viewer-utils';

const DAY = 24 * 60 * 60 * 1000;

category('Viewer', () => {
  after(async () => grok.shell.closeAll());

  test('Cherry pick: the cards are the selected rows that pass the filter, in table order', async () => {
    const tv = await openSpgi();
    const df = tv.dataFrame;
    df.filter.init((i) => i < 20);
    const viewer = await addCards(tv, LINES);
    const follower = await addCards(tv, LINES, {mode: MODES.select});
    select(df, [9, 3, 6, 0]);
    df.filter.set(6, false);
    await rendered(viewer, 3);
    expectArray(viewer.cards!.cards.peek(), [0, 3, 9]);
    expectArray(shownIds(viewer), [0, 3, 9].map((row) => df.col('Id')!.getString(row)));
    tv.grid.sort(['Id'], [false]);
    // a Select viewer follows the grid's sort: once it has, the sort has reached the viewers
    await waitUntil(() => follower.cards!.cards.peek()[0] === 19, 'the sort reached no viewer', 3000);
    expectArray(viewer.cards!.cards.peek(), [0, 3, 9]);
    tv.close();
  });

  test('Select: the filtered rows in the order of the viewer\'s own grid, following its sorts', async () => {
    const tv = await openSpgi();
    const df = tv.dataFrame;
    df.filter.init((i) => i < 20);
    const viewer = await addCards(tv, LINES, {mode: MODES.select});
    await rendered(viewer, 20);
    expectArray(viewer.cards!.cards.peek(), Array.from({length: 20}, (_, i) => i));
    const other = grok.shell.addTableView(DG.DataFrame.fromCsv('Id\nB\nA'));
    other.grid.sort(['Id'], [true]);
    tv.grid.sort(['Id'], [false]);
    await waitUntil(() => viewer.cards!.cards.peek()[0] === 19, 'the cards did not follow the own grid\'s sort', 3000);
    expectArray(viewer.cards!.cards.peek(), Array.from({length: 20}, (_, i) => 19 - i));
    other.close();
    tv.close();
  });

  test('100,000 cards show, one more shows a message; the custom order and the picks wait through it', async () => {
    const df = grok.data.demo.demog(100_001);
    const tv = grok.shell.addTableView(df);
    const viewer = await addCards(tv, ['age']);
    df.selection.init((i) => i < 100_000);
    await rendered(viewer, 100_000);
    expect(messageOf(viewer), '');
    viewer.cards!.click(99_999, 'only');
    viewer.cards!.move('top');
    expect(viewer.cards!.cards.peek()[0], 99_999);
    df.selection.set(100_000, true);
    await waitUntil(() => messageOf(viewer) !== '', 'no message past 100,000 cards', 3000);
    expect(messageOf(viewer), 'Select at most 100,000 rows to show them here.The Datagrid shows up to 100,000 cards.');
    expect(viewer.cards!.cards.peek().length, 0);
    df.selection.set(100_000, false);
    await rendered(viewer, 100_000);
    expect(viewer.cards!.cards.peek()[0], 99_999, 'the custom order is back');
    expect(viewer.cards!.marked.peek().has(99_999), true, 'the pick is back');
    viewer.setOptions({mode: MODES.select});
    await waitUntil(() => messageOf(viewer).startsWith('Filter the table to at most 100,000 rows'),
      'no Select message past 100,000 filtered rows', 3000);
    tv.close();
  });

  test('more rows of cards than the browser can scroll at this width show a message, until the viewer is wider',
    async () => {
      const df = grok.data.demo.demog(20_000);
      const tv = grok.shell.addTableView(df);
      df.selection.setAll(true);
      const host = document.createElement('div');
      host.style.cssText = 'position: fixed; left: 0; top: 0; width: 453px; height: 600px; z-index: 10000; ' +
        'display: flex; flex-direction: column; background: white;';
      document.body.append(host);
      // one card a row, about 2050 px high: 20,000 rows of them pass any browser's tallest box (17.9 to 33.5 M px)
      const viewer = await viewerOf(DG.Viewer.fromType(VIEWER_TYPE, df, {valueFont: '400px Roboto',
        columns: JSON.stringify(['age', 'sex', 'race', 'weight'].map((c) => ({columns: [c]})))}));
      host.append(viewer.root);
      try {
        await waitUntil(() => messageOf(viewer).startsWith('Widen'), 'the rows of cards out of reach show', 5000);
        expect(messageOf(viewer), 'Widen the viewer, or select fewer rows, to show them here.' +
          'At this width the rows of cards would be taller than the browser can scroll.');
        // six a row: 3,334 rows of cards, some 7 M px
        host.style.width = '1253px';
        await rendered(viewer, 20_000);
        expect(messageOf(viewer), '');
      } finally {
        viewer.detach();
        host.remove();
        tv.close();
      }
    });

  test('empty states: nothing selected, nothing passing the filter', async () => {
    const tv = await openSpgi();
    const viewer = await addCards(tv, LINES);
    expect(messageOf(viewer), 'Select rows to show them here.');
    viewer.setOptions({mode: MODES.select});
    tv.dataFrame.filter.setAll(false);
    await waitUntil(() => messageOf(viewer) === 'No rows pass the filter.', 'no Select empty state', 3000);
    tv.close();
  });

  test('no lines: structure and header only; no molecule column: cards without the structure box', async () => {
    const tv = await openSpgi();
    select(tv.dataFrame, [0, 1]);
    const bare = await addCards(tv, []);
    await rendered(bare, 2);
    expect(cardElements(bare)[0].querySelectorAll('.datagrid-line').length, 0);
    expect(cardElements(bare)[0].querySelectorAll('.datagrid-structure canvas').length, 1);
    expect(gridOf(bare).cellAt(0)!.offsetHeight, STRUCTURE_HEIGHT + LINE_HEIGHT);
    const plain = grok.shell.addTableView(DG.DataFrame.fromCsv('Id,Value\nA,1\nB,2'));
    select(plain.dataFrame, [0, 1]);
    const noStructure = await addCards(plain, ['Value']);
    await rendered(noStructure, 2);
    expect(cardElements(noStructure)[0].querySelector('.datagrid-structure'), null);
    expect(gridOf(noStructure).cellAt(0)!.offsetHeight, 3 * LINE_HEIGHT, 'a gap, the header line and the line');
    expectArray(shownIds(noStructure), ['A', 'B']);
    plain.close();
    tv.close();
  });

  test('without a molecule column a line\'s height of space parts the rows of cards, beside the labels too',
    async () => {
      const plain = grok.shell.addTableView(DG.DataFrame.fromCsv('Id,Value,Other\nA,1,x\nB,2,y\nC,3,z'));
      select(plain.dataFrame, [0, 1, 2]);
      const viewer = await addCards(plain, ['Value', 'Other']);
      await rendered(viewer, 3);
      const cell = gridOf(viewer).cellAt(0)!;
      const card = cardElements(viewer)[0];
      const top = (el: Element) => Math.round(el.getBoundingClientRect().top);
      expect(cell.offsetHeight, 4 * LINE_HEIGHT, 'a gap, the header line and two lines');
      expect(top(card.querySelector('.datagrid-header')!) - top(cell), LINE_HEIGHT, 'the header line under the gap');
      const labels = [...viewer.root.querySelector('.datagrid-labels')!.querySelectorAll('.datagrid-label')];
      expectArray(labels.map(top), [...card.querySelectorAll('.datagrid-header, .datagrid-line')].map(top));
      plain.close();
    });

  test('the ID is centred over the values, the copy icon taking no room from it; on the narrowest cards (40 px) ' +
    'in a 30 px font, too narrow for a letter and "…", it shows "…" alone and the ID on hover', async () => {
    const tv = await openSpgi();
    select(tv.dataFrame, [0, 1]);
    const viewer = await addCards(tv, ['CAST Idea ID']);
    await rendered(viewer, 2);
    const centre = (el: Element) => {
      const box = el.getBoundingClientRect();
      return box.left + box.width / 2;
    };
    const card = cardElements(viewer)[0];
    const [id, value] = [card.querySelector('.datagrid-header-value')!, card.querySelector('.datagrid-value')!];
    expect(Math.abs(centre(id) - centre(value)) <= 1, true, `the ID at ${centre(id)}, the value at ${centre(value)}`);
    expect(getComputedStyle(id, '::after').content, 'none', 'an ID with room shows its letters');
    viewer.setOptions({cardWidth: 20, headerFont: 'bold 30px Roboto'});
    await waitUntil(() => cardElements(viewer)[0]?.offsetWidth === 40, 'the cards are not 40 px wide', 3000);
    const cut = cardElements(viewer)[0].querySelector<HTMLElement>('.datagrid-header-value')!;
    expect(cut.clientWidth > 0 && cut.scrollWidth > cut.clientWidth, true, `the ID ${cut.clientWidth} px wide`);
    // the browser's own ellipsis keeps the first letter and clips the "…" after it ("C.")
    expect(getComputedStyle(cut).color, 'rgba(0, 0, 0, 0)', 'the letters are hidden');
    expect(getComputedStyle(cut, '::after').content, '"…"');
    expect(await tooltipOf(cut, (tip) => tip.textContent), tv.dataFrame.get('Id', 0));
    tv.close();
  });

  test('without Chem a structure box says so, in grey, where the molecule would be', async () => {
    const tv = await openSpgi();
    select(tv.dataFrame, [0]);
    const call = grok.functions.call;
    grok.functions.call = (name: string, params?: object) => /^Chem:/i.test(name) ?
      Promise.reject(new Error('no Chem here')) : call.call(grok.functions, name, params);
    try {
      const viewer = await addCards(tv, LINES);
      await waitUntil(() => !viewer.isRenderPending && cardElements(viewer).length === 1, 'not drawn', 5000);
      const canvas = cardElements(viewer)[0].querySelector('canvas')!;
      const {data} = canvas.getContext('2d')!.getImageData(0, 0, canvas.width, canvas.height);
      const inked = [...Array(data.length / 4).keys()].filter((i) => data[i * 4 + 3] > 200);
      expect(inked.length > 0, true, 'the box is blank');
      const probe = document.body.appendChild(document.createElement('span'));
      probe.style.color = 'var(--text-color-light)';
      const light = getComputedStyle(probe).color.match(/\d+/g)!.slice(0, 3).map(Number);
      probe.remove();
      const off = inked.filter((i) => light.some((c, k) => Math.abs(data[i * 4 + k] - c) > 3)).length;
      expect(off, 0, `the note in the light text colour rgb(${light}): ${off} of ${inked.length} pixels are not`);
    } finally {
      grok.functions.call = call;
    }
    tv.close();
  });

  test('cards per row follow the width: 453 → 1, 853 → 3, 1253 → 6, 202 → 1 (labels narrowed, the card ' +
    'reached sideways, the labels pinned); 120 / 100 → 3',
  async () => {
    const tv = await openSpgi();
    select(tv.dataFrame, Array.from({length: 40}, (_, i) => i));
    const host = document.createElement('div');
    host.style.cssText = 'position: fixed; left: 0; top: 0; width: 453px; height: 600px; z-index: 10000; ' +
        'display: flex; flex-direction: column; background: white;';
    document.body.append(host);
    const viewer = await viewerOf(DG.Viewer.fromType(VIEWER_TYPE, tv.dataFrame,
      {columns: JSON.stringify(LINES.map((c) => ({columns: [c]})))}));
    host.append(viewer.root);
    try {
      await rendered(viewer, 40);
      const grid = gridOf(viewer);
      const resize = (width: number) => host.style.width = `${width}px`;
      const labelsEnd = () => Math.round(grid.cellAt(0)!.getBoundingClientRect().left -
          grid.root.getBoundingClientRect().left);
        // 202 px holds no 260 px label column and a card: the labels give way, down to 80 px
      for (const [width, columns, labels] of [[453, 1, 260], [853, 3, 260], [1253, 6, 260], [202, 1, 80]]) {
        resize(width);
        await waitUntil(() => grid.columns.peek() === columns && labelsEnd() === labels,
          `${width}px: ${grid.columns.peek()} cards per row after ${labelsEnd()} px of labels`, 3000);
        expect(Math.round(grid.cellAt(0)!.getBoundingClientRect().width), 160);
      }
      // 80 px of labels and a 160 px card in 202 px: the rest is reached by scrolling sideways, the labels pinned
      expect(grid.root.scrollWidth > grid.root.clientWidth, true, 'nothing to scroll to');
      const labelsAt = () => Math.round(host.querySelector('.datagrid-labels')!.getBoundingClientRect().left -
          grid.root.getBoundingClientRect().left);
      grid.root.scrollLeft = 30;
      expect(grid.root.scrollLeft, 30, 'the cards do not scroll sideways');
      expect(labelsAt(), 0, 'the labels scrolled away');
      grid.root.scrollLeft = 0;
      viewer.setOptions({labelColumnWidth: 120, cardWidth: 100});
      resize(453);
      await waitUntil(() => grid.columns.peek() === 3, `label 120, card 100: ${grid.columns.peek()} per row`, 3000);
      const headers = host.querySelectorAll('.datagrid-labels');
      expect(headers.length > 1, true, 'the label column repeats on every row');
    } finally {
      viewer.detach();
      host.remove();
      tv.close();
    }
  });

  test('card text: header value, getString values (format tags), empties, joined lines with "-" parts', async () => {
    const tv = await openSpgi();
    const df = tv.dataFrame;
    select(df, [0, 3]);
    const viewer = await addCards(tv, undefined, {columns: JSON.stringify([{columns: ['Average Mass']},
      {columns: ['TPSA', 'Competition assay']}, {columns: ['Competition assay Date']}])});
    await rendered(viewer, 2);
    const lines = (card: HTMLElement) => [...card.querySelectorAll('.datagrid-line')].map((l) => l.textContent);
    const [first, second] = cardElements(viewer);
    expect(first.querySelector('.datagrid-header')!.textContent, df.col('Id')!.getString(0));
    expectArray(lines(first), [df.col('Average Mass')!.getString(0), `${df.col('TPSA')!.getString(0)}/-`, '']);
    expectArray(lines(second), [df.col('Average Mass')!.getString(3),
      `${df.col('TPSA')!.getString(3)}/${df.col('Competition assay')!.getString(3)}`,
      df.col('Competition assay Date')!.getString(3)]);
    df.col('Average Mass')!.meta.format = '0.00';
    await waitUntil(() => lines(cardElements(viewer)[0])[0] === df.col('Average Mass')!.getString(0),
      'a format change did not reach the card', 3000);
    expect(lines(cardElements(viewer)[0])[0], '234.30');
    const labels = [...viewer.root.querySelector('.datagrid-labels')!.querySelectorAll('.datagrid-label')]
      .map((l) => l.textContent);
    expectArray(labels, ['Id', 'Average Mass', 'TPSA / Competition assay', 'Competition assay Date']);
    tv.close();
  });

  test('heights: the structure box, the header line and each line; nothing runs past the card', async () => {
    const tv = await openSpgi();
    select(tv.dataFrame, [0, 1]);
    const viewer = await addCards(tv, LINES);
    await rendered(viewer, 2);
    const card = cardElements(viewer)[0];
    expect(gridOf(viewer).cellAt(0)!.offsetHeight, STRUCTURE_HEIGHT + LINE_HEIGHT * (LINES.length + 1));
    expect(card.scrollHeight <= card.clientHeight, true, `${card.scrollHeight} px in ${card.clientHeight}`);
    expect((card.querySelector('.datagrid-structure') as HTMLElement).offsetHeight, STRUCTURE_HEIGHT);
    for (const line of card.querySelectorAll<HTMLElement>('.datagrid-header, .datagrid-line'))
      expect(line.offsetHeight, LINE_HEIGHT);
    const labels = viewer.root.querySelector('.datagrid-labels')!;
    expect((labels.querySelector('.datagrid-structure-gap') as HTMLElement).offsetHeight, STRUCTURE_HEIGHT);
    const lineTops = [...card.querySelectorAll('.datagrid-line')].map((l) => l.getBoundingClientRect().top);
    const labelTops = [...labels.querySelectorAll('.datagrid-label')].slice(1)
      .map((l) => l.getBoundingClientRect().top);
    expectArray(labelTops.map(Math.round), lineTops.map(Math.round));
    tv.close();
  });

  test('fonts: the header, label and value fonts style their texts', async () => {
    const tv = await openSpgi();
    select(tv.dataFrame, [0]);
    const viewer = await addCards(tv, LINES,
      {headerFont: 'italic 14px Roboto', labelFont: '10px Roboto', valueFont: 'bold italic 16px Roboto'});
    await rendered(viewer, 1);
    const style = (el: Element) => {
      const s = getComputedStyle(el);
      return `${s.fontStyle} ${s.fontWeight} ${s.fontSize}`;
    };
    const card = cardElements(viewer)[0];
    const labels = viewer.root.querySelector('.datagrid-labels')!;
    expect(style(card.querySelector('.datagrid-header-value')!), 'italic 400 14px');
    expect(style(labels.querySelector('.datagrid-label')!), 'normal 400 10px', 'the header label is a label');
    expect(style(card.querySelector('.datagrid-line')!), 'italic 700 16px');
    viewer.setOptions({valueFont: '12px Roboto'});
    expect(style(card.querySelector('.datagrid-line')!), 'normal 400 12px', 'applied in place');
    tv.close();
  });

  test('large fonts make the lines taller: every text inside its line, the labels beside their lines, the card ' +
    'as high as its lines', async () => {
    const tv = await openSpgi();
    select(tv.dataFrame, [0, 1]);
    // lines with a value on row 0
    const valued = ['CAST Idea ID', 'Average Mass', 'TPSA', 'Series'];
    const viewer = await addCards(tv, valued,
      {headerFont: '36px Roboto', labelFont: '30px Roboto', valueFont: 'bold 40px Roboto'});
    await rendered(viewer, 2);
    const card = cardElements(viewer)[0];
    const labels = viewer.root.querySelector('.datagrid-labels')!;
    const inside = (text: Element, line: Element) => {
      const [t, l] = [text.getBoundingClientRect(), line.getBoundingClientRect()];
      return t.top >= l.top - 0.5 && t.bottom <= l.bottom + 0.5 && t.height > 0;
    };
    const lines = [...card.querySelectorAll('.datagrid-header, .datagrid-line')];
    for (const line of lines) {
      const text = line.querySelector('.datagrid-header-value, .datagrid-value')!;
      expect(inside(text, line), true, `"${text.textContent}" runs out of its line`);
    }
    const rows = [...labels.querySelectorAll('.datagrid-label')];
    for (const label of rows)
      expect(inside(label.querySelector('.datagrid-label-text')!, label), true, `the label ${label.textContent}`);
    expectArray(rows.map((l) => Math.round(l.getBoundingClientRect().top)),
      lines.map((l) => Math.round(l.getBoundingClientRect().top)));
    const height = lines.reduce((sum, line) => sum + (line as HTMLElement).offsetHeight, STRUCTURE_HEIGHT);
    expect(gridOf(viewer).cellAt(0)!.offsetHeight, height, 'the card as high as its lines');
    expect(card.scrollHeight <= card.clientHeight, true, 'nothing runs past the card');
    viewer.setOptions({headerFont: '12px Roboto', labelFont: '12px Roboto', valueFont: '12px Roboto'});
    const usual = STRUCTURE_HEIGHT + LINE_HEIGHT * (valued.length + 1);
    await waitUntil(() => gridOf(viewer).cellAt(0)?.offsetHeight === usual, 'not back to the usual heights', 3000);
    tv.close();
  });

  test('colour coding colours the value text: linear, categorical, conditional; a light colour darkened to read',
    async () => {
      const tv = await openSpgi();
      const df = tv.dataFrame;
      select(df, [0, 9]);
      const viewer = await addCards(tv, ['Average Mass', 'Series', 'TPSA', 'CAST Idea ID']);
      await rendered(viewer, 2);
      const darkBlue = DG.Color.fromHtml('#00008b');
      df.col('Average Mass')!.meta.colors.setLinear([darkBlue, darkBlue]);
      df.col('Series')!.meta.colors.setCategorical({Pyrrolidines: '#0000ff', Triazoles: '#ffff80'});
      df.col('TPSA')!.meta.colors.setConditional({'< 50': '#ffa500', '>= 50': '#8b0000'});
      const colorsOf = (card: HTMLElement) =>
        [...card.querySelectorAll<HTMLElement>('.datagrid-value')].map((value) => value.style.color);
      await waitUntil(() => colorsOf(cardElements(viewer)[1])[1] !== '', 'colour coding did not reach the cards', 3000);
      // row 0: Pyrrolidines, TPSA 45.5; row 9: Triazoles, TPSA 63.0. Readable colours stay as coded; light yellow
      // and orange are darkened, hue kept, to 4.5:1 on white
      expectArray(colorsOf(cardElements(viewer)[0]), ['rgb(0, 0, 139)', 'rgb(0, 0, 255)', 'rgb(149, 96, 0)', '']);
      expectArray(colorsOf(cardElements(viewer)[1]), ['rgb(0, 0, 139)', 'rgb(120, 120, 58)', 'rgb(139, 0, 0)', '']);
      tv.close();
    });

  test('the copy icon copies without picking; an empty header shows "-" with a tooltip', async () => {
    const tv = await openSpgi();
    const df = tv.dataFrame;
    df.set('Id', 1, '');
    select(df, [0, 1]);
    const viewer = await addCards(tv, LINES);
    await rendered(viewer, 2);
    const [first, second] = cardElements(viewer);
    const copy = first.querySelector('.datagrid-copy') as HTMLElement;
    expect(copy.getAttribute('aria-label'), 'Copy content');
    click(copy);
    expectArray([...viewer.cards!.marked.peek()], []);
    expect(second.querySelector('.datagrid-header')!.textContent, '-');
    expect(second.querySelector('.datagrid-copy'), null);
    expect(await tooltipOf(second.querySelector('.datagrid-header')!, (tip) => tip.textContent), 'No data available');
    tv.close();
  });

  test('a cut ID shows its full text on hover, as a cut label does, and ends before the copy icon there; one that ' +
    'fits keeps its place', async () => {
    const tv = await openSpgi();
    const df = tv.dataFrame;
    const long = `CAST-${'1234567890'.repeat(6)}`;
    df.set('Id', 0, long);
    select(df, [0, 1]);
    const viewer = await addCards(tv, LINES);
    await rendered(viewer, 2);
    const [id, fits] = cardElements(viewer).map((card) => card.querySelector<HTMLElement>('.datagrid-header-value')!);
    expect(id.scrollWidth > id.clientWidth, true, 'the ID is cut');
    expect(await tooltipOf(id, (tip) => tip.textContent), long);
    // the CSS takes the cut ID's end clear of the icon's patch while the line is hovered
    for (const value of [id, fits])
      value.parentElement!.dispatchEvent(new PointerEvent('pointerenter'));
    expect(id.classList.contains('datagrid-header-cut'), true, 'the cut ID is not marked');
    expect(fits.classList.contains('datagrid-header-cut'), false, 'an ID that fits is marked');
    tv.close();
  });

  test('tooltips, at the value hovered: a cut value in full (one shown whole has none), a molecule drawn, a curve ' +
    'image, a note with its id when the image does not load, a fresh value\'s dot', async () => {
    const tv = await openCompounds();
    const df = tv.dataFrame;
    df.col('IC50 [nM]')!.setTag('measurement', 'ic50');
    const dates = df.col('IC50 Date')!;
    dates.setTag('measurement', 'ic50');
    dates.set(0, Date.now() - 2 * DAY);
    df.col('IC50 Curve ID')!.semType = 'curve-id';
    const long = 'A series whose name runs far past the width of a card';
    df.set('Series', 0, long);
    select(df, [0]);
    // an image that never loads, at once: no picture behind the data, no host to wait for
    const viewer = await addCards(tv, ['IC50 [nM]', 'Structure', 'IC50 Curve ID', 'Series'], {freshnessTag:
      'measurement', curveSemType: 'curve-id', curveImageUrl: 'data:image/png;base64,{id}'});
    await rendered(viewer, 1);
    const lines = [...cardElements(viewer)[0].querySelectorAll('.datagrid-line')] as HTMLElement[];
    const valueOf = (line: HTMLElement) => line.querySelector<HTMLElement>('.datagrid-value')!;
    const series = valueOf(lines[3]);
    const tip = await tooltipOf(series, async (tooltip) => {
      await waitUntil(() => Math.abs(tooltip.getBoundingClientRect().left - series.getBoundingClientRect().left) <= 2,
        'the tooltip is not at the value', 3000);
      return {text: tooltip.textContent, top: tooltip.getBoundingClientRect().top};
    });
    expect(tip.text, long);
    expect(tip.top >= series.getBoundingClientRect().bottom, true, 'under the value');
    // right after one tooltip another shows at once (u2's warm switch): none shows for a value shown whole
    valueOf(lines[0]).dispatchEvent(new PointerEvent('pointerenter'));
    expect(shown('tooltip').length, 0, 'a value shown whole has no tooltip');
    valueOf(lines[0]).dispatchEvent(new PointerEvent('pointerleave'));
    expect(await tooltipOf(valueOf(lines[1]), (tooltip) => tooltip.querySelector('canvas') !== null), true,
      'a molecule is drawn');
    const curve = df.col('IC50 Curve ID')!.getString(0);
    const curveTip = await tooltipOf(valueOf(lines[2]), async (tooltip) => {
      const image = tooltip.querySelector('img');
      const first = image === null ? null :
        `${image.src === `data:image/png;base64,${curve}`} ${image.width} × ${image.height}`;
      await waitUntil(() => tooltip.querySelector('img') === null, 'a broken image stays', 10000);
      return {first, text: tooltip.textContent};
    });
    expect(curveTip.first ?? 'true 100 × 100', 'true 100 × 100', 'the curve image of the id, 100 × 100');
    expect(curveTip.text, `Curve image unavailable for ${curve}`, 'an image that does not load: said so, with its id');
    const dot = lines[0].querySelector('.datagrid-fresh');
    expect(dot !== null, true, 'a value dated 2 days ago has a dot');
    expect(await tooltipOf(dot!, (tooltip) => tooltip.textContent), 'IC50 Date: 2 days ago');
    expect(lines[3].querySelector('.datagrid-fresh'), null, 'an undated value has none');
    tv.close();
  });

  test('a scaffold lays out the structures of its series alike: its atoms at the same places', async () => {
    const tv = await openCompounds();
    const df = tv.dataFrame;
    const rdkit = await grok.functions.call('Chem:getRdKitModule');
    const series = df.col('Series')!;
    const rows = Array.from({length: df.rowCount}, (_, i) => i)
      .filter((i) => series.get(i) === 'Triazoles' && !df.col('Structure')!.isNone(i)).slice(0, 3);
    const scaffold = df.get('Primary Scaffold', rows[0]) as string;
    const core = rdkit.get_qmol(scaffold.replace(/\(?\[\*:\d+]\)?/g, ''));
    // the core's atoms' 2D places in a molecule as drawn (a SMILES gets the engine's own layout)
    const placesIn = (molecule: string) => {
      const mol = rdkit.get_mol(molecule);
      if (!mol.has_coords())
        mol.set_new_coords(true);
      const atoms: number[] = JSON.parse(mol.get_substruct_match(core)).atoms;
      const coords: number[][] = JSON.parse(mol.get_json()).molecules[0].conformers[0].coords;
      mol.delete();
      return atoms.map((atom) => coords[atom]);
    };
    const apart = (a: number[][], b: number[][]) =>
      Math.max(...a.map(([x, y], i) => Math.hypot(x - b[i][0], y - b[i][1])));
    const drawn = (row: number) => structureFor(df.get('Structure', row), df.get('Primary Scaffold', row));
    try {
      const first = placesIn(await drawn(rows[0]));
      expect(first.length, 5, 'the triazole core is found');
      for (const row of rows.slice(1)) {
        const distance = apart(placesIn(await drawn(row)), first);
        expect(distance < 0.1, true, `${df.get('Id', row)}: a core atom is ${distance.toFixed(2)} Å off`);
      }
      const unaligned = Math.max(...rows.slice(1).map((row) => apart(placesIn(df.get('Structure', row)), first)));
      expect(unaligned > 0.5, true, `laid out on its own the core moves (${unaligned.toFixed(2)}): the check checks`);
    } finally {
      core.delete();
    }
    tv.close();
  });

  test('closing the viewer leaves no live scope, tooltip, menu or dialog, and the table\'s events reach nothing',
    async () => {
      const tv = await openSpgi();
      const df = tv.dataFrame;
      const before = Scope.liveCount;
      select(df, [0, 1, 2]);
      const viewer = await addCards(tv, LINES);
      await rendered(viewer, 3);
      click(cardElements(viewer)[0]);
      cardElements(viewer)[0].querySelector('.datagrid-copy')!.dispatchEvent(new PointerEvent('pointerenter'));
      await waitUntil(() => shown('tooltip').length > 0, 'no tooltip to leave behind', 3000);
      await openMenu(viewer);
      const cards = cardElements(viewer);
      viewer.close();
      await waitUntil(() => Scope.liveCount <= before, `live scopes: ${Scope.liveCount}, were ${before}`, 3000);
      expect(shown('tooltip').length, 0, 'a tooltip was left');
      expect(shownMenus().length + shown('dialog').length, 0, 'a menu or a dialog was left');
      // what the table does next reaches no closed card: nothing logged (the test fails on it), nothing drawn
      select(df, [4, 5]);
      df.set('Series', 0, 'after close');
      df.currentRowIdx = 4;
      df.rows.insertAt(0);
      df.col('Series')!.meta.colors.setCategorical({});
      expect(cards.every((card) => !card.isConnected && card.textContent!.includes('Pyrrolidines')), true,
        'the closed cards were not drawn again');
      tv.close();
    });
});
