import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import JSZip from 'jszip';
import {category, expect, expectArray, expectFloat, test} from '@datagrok-libraries/test/src/test';
import {DEFAULT_FONT, Line, MODES, Settings} from '../model';
import {buildPptx} from '../export/pptx';
import {drawStructure, keptOnSuccess, NO_CHEM_WARNING, SCAFFOLD_COLUMN_TAGS, structureMolblock}
  from '../cards/structure';
import {readableOnWhite} from '../cards/values';

const EMU_PER_INCH = 914400;
const MARGIN = 0.6665;
const STRUCTURE_HEIGHT = 1.444083;
const REPORT_URL = 'https://reports.example.com/compound/';
const SCAFFOLD = 'c1ccccc1[*:1]';
const SMILES = ['c1ccccc1CCO', 'c1ccccc1N', 'c1ccccc1C(=O)O', '', 'c1ccccc1OC'];

const emu = (inches: number) => Math.round(inches * EMU_PER_INCH);
const tags = (node: Document | Element, name: string) => Array.from(node.getElementsByTagName(name));

/** Compounds CPD-1..CPD-n: structures (one empty) on one scaffold, a linearly coloured IC50, a categorically coloured
 * Series, a Solubility with gaps, a multi-line Note and a Hidden column. */
function compounds(n: number): DG.DataFrame {
  const rows = Array.from({length: n}, (_, i) => i);
  const df = DG.DataFrame.fromColumns([
    DG.Column.fromList(DG.COLUMN_TYPE.STRING, 'Id', rows.map((i) => `CPD-${i + 1}`)),
    DG.Column.fromList(DG.COLUMN_TYPE.STRING, 'Structure', rows.map((i) => SMILES[i % SMILES.length])),
    DG.Column.fromList(DG.COLUMN_TYPE.STRING, 'Scaffold', rows.map(() => SCAFFOLD)),
    DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'IC50', rows.map((i) => 0.5 + i * 1.25)),
    DG.Column.fromList(DG.COLUMN_TYPE.STRING, 'Series', rows.map((i) => ['A', 'B', 'C'][i % 3])),
    DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'Solubility', rows.map((i) => i % 2 ? null : 10 + i)),
    DG.Column.fromList(DG.COLUMN_TYPE.STRING, 'Note', rows.map((i) => `n${i}\nmore`)),
    DG.Column.fromList(DG.COLUMN_TYPE.STRING, 'Hidden', rows.map(() => 'secret')),
  ]);
  df.col('Structure')!.semType = DG.SEMTYPE.MOLECULE;
  df.col('Structure')!.setTag(SCAFFOLD_COLUMN_TAGS[0], 'Scaffold');
  df.col('IC50')!.meta.colors.setLinear();
  df.col('Series')!.meta.colors.setCategorical(
    {A: DG.Color.fromHtml('#1f77b4'), B: DG.Color.fromHtml('#d62728'), C: DG.Color.fromHtml('#2ca02c')});
  return df;
}

function line(df: DG.DataFrame, names: string[], label?: string, exported = true): Line {
  return {columns: names.map((name) => df.col(name)!), label: label ?? names.join(' / '), export: exported};
}

function settingsOf(df: DG.DataFrame, settings: Partial<Settings> = {}): Settings {
  return {
    structureColumn: df.col('Structure'), headerColumn: df.col('Id'),
    lines: [line(df, ['IC50']), line(df, ['Series']), line(df, ['IC50', 'Solubility']), line(df, ['Note']),
      line(df, ['Hidden'], 'Hidden', false)],
    mode: MODES.cherryPick, autoScroll: false, labelColumnWidth: 260, cardWidth: 160,
    headerFont: DEFAULT_FONT, labelFont: DEFAULT_FONT, valueFont: DEFAULT_FONT, exportInBlackAndWhite: false,
    columnGroupTag: '', freshnessTag: '', curveSemType: '', curveImageUrl: '', structureLink: `${REPORT_URL}{id}`,
    ...settings,
  };
}

const allRows = (df: DG.DataFrame) => Array.from({length: df.rowCount}, (_, i) => i);

interface Picture {
  altText: string;
  url: string | null;
  media: string;
  frame: Frame;
}

interface Frame {x: number, y: number, w: number, h: number}

interface Deck {
  zip: JSZip;
  xml: string[];
  slides: Document[];
  rels: Document[];
}

async function readDeck(blob: Blob): Promise<Deck> {
  const zip = await JSZip.loadAsync(blob);
  const count = zip.file(/^ppt\/slides\/slide\d+\.xml$/).length;
  const deck: Deck = {zip, xml: [], slides: [], rels: []};
  for (let i = 1; i <= count; i++) {
    const xml = await zip.file(`ppt/slides/slide${i}.xml`)!.async('string');
    deck.xml.push(xml);
    deck.slides.push(new DOMParser().parseFromString(xml, 'application/xml'));
    deck.rels.push(new DOMParser().parseFromString(
      await zip.file(`ppt/slides/_rels/slide${i}.xml.rels`)!.async('string'), 'application/xml'));
  }
  return deck;
}

const build = async (df: DG.DataFrame, rows: number[], settings: Settings) =>
  readDeck(await buildPptx(df, rows, settings));

function frameOf(element: Element): Frame {
  const offset = tags(element, 'a:off')[0];
  const extent = tags(element, 'a:ext')[0];
  return {x: Number(offset.getAttribute('x')), y: Number(offset.getAttribute('y')),
    w: Number(extent.getAttribute('cx')), h: Number(extent.getAttribute('cy'))};
}

/** A slide's tables, the label table first, each as its frame and its cells. */
function tablesOf(slide: Document): {frame: Frame, cells: Element[]}[] {
  return tags(slide, 'p:graphicFrame').map((frame) => ({frame: frameOf(frame), cells: tags(frame, 'a:tc')}));
}

const textOf = (cell: Element) => tags(cell, 'a:t').map((t) => t.textContent).join('');
const runColors = (cell: Element) => tags(cell, 'a:rPr').map((r) => tags(r, 'a:srgbClr')[0]?.getAttribute('val'));
const fillOf = (cell: Element) => Array.from(tags(cell, 'a:tcPr')[0].children)
  .find((c) => c.tagName === 'a:solidFill')?.firstElementChild?.getAttribute('val') ?? null;
const underlined = (cell: Element) => tags(cell, 'a:lnB')[0]?.getAttribute('w') === '12700';

function picturesOf(deck: Deck, slide: number): Picture[] {
  const target = (id: string | null) =>
    tags(deck.rels[slide], 'Relationship').find((r) => r.getAttribute('Id') === id)?.getAttribute('Target') ?? null;
  return tags(deck.slides[slide], 'p:pic').map((pic) => ({
    altText: tags(pic, 'p:cNvPr')[0].getAttribute('descr')!,
    url: target(tags(pic, 'a:hlinkClick')[0]?.getAttribute('r:id') ?? null),
    media: target(tags(pic, 'a:blip')[0].getAttribute('r:embed'))!.replace('../', 'ppt/'),
    frame: frameOf(pic),
  }));
}

async function pixelsOf(deck: Deck, media: string): Promise<ImageData> {
  const bitmap = await createImageBitmap(await deck.zip.file(media)!.async('blob'));
  const canvas = new OffscreenCanvas(bitmap.width, bitmap.height);
  const g = canvas.getContext('2d')!;
  g.drawImage(bitmap, 0, 0);
  return g.getImageData(0, 0, bitmap.width, bitmap.height);
}

/** Whether a picture has drawn pixels, and whether any of them is coloured (not a grey). */
function inksOf(image: ImageData): {drawn: boolean, coloured: boolean} {
  let drawn = false;
  let coloured = false;
  for (let i = 0; i < image.data.length; i += 4) {
    const [r, g, b, a] = image.data.slice(i, i + 4);
    drawn ||= a > 0;
    coloured ||= a > 0 && (Math.abs(r - g) > 8 || Math.abs(g - b) > 8);
  }
  return {drawn, coloured};
}

/** How dark a picture reads at `width` × `height` pixels on white: the mean darkness, 0 (white) to 1 (black). */
function inkOf(picture: CanvasImageSource, width: number, height: number): number {
  const canvas = new OffscreenCanvas(width, height);
  const g = canvas.getContext('2d')!;
  g.fillStyle = '#fff';
  g.fillRect(0, 0, width, height);
  g.imageSmoothingQuality = 'high';
  g.drawImage(picture, 0, 0, width, height);
  const data = g.getImageData(0, 0, width, height).data;
  let ink = 0;
  for (let i = 0; i < data.length; i += 4)
    ink += 1 - (0.299 * data[i] + 0.587 * data[i + 1] + 0.114 * data[i + 2]) / 255;
  return ink / (width * height);
}

/** Runs `action` as on a server without Chem, where every Chem function call fails: its result and the warnings shown
 * meanwhile. */
async function withoutChem<T>(action: () => Promise<T>): Promise<{result: T, warnings: string[]}> {
  const call = grok.functions.call;
  const warning = grok.shell.warning;
  const warnings: string[] = [];
  grok.functions.call = (name: string, params?: object) => /^Chem:/i.test(name) ?
    Promise.reject(new Error(`${name} is not found`)) : call.call(grok.functions, name, params);
  grok.shell.warning = (text: string | HTMLElement) => {
    warnings.push(String(text));
  };
  try {
    return {result: await action(), warnings};
  } finally {
    grok.functions.call = call;
    grok.shell.warning = warning;
  }
}

/** Atom coordinates of a V2000 molblock. */
function coordinatesOf(molblock: string): [number, number][] {
  const lines = molblock.split('\n');
  const atoms = Number(lines[3].slice(0, 3));
  return lines.slice(4, 4 + atoms).map((l) => [Number(l.slice(0, 10)), Number(l.slice(10, 20))]);
}

category('PowerPoint export', () => {
  test('every card, five per slide at the default widths: 1, 4, 5, 6 cards', async () => {
    const df = compounds(6);
    for (const [cards, slides] of [[1, 1], [4, 1], [5, 1], [6, 2]]) {
      const deck = await build(df, allRows(df).slice(0, cards), settingsOf(df, {structureColumn: null}));
      expect(deck.slides.length, slides, `${cards} cards`);
      expectArray(deck.slides.map((s) => tablesOf(s).length - 1), cards <= 5 ? [cards] : [5, cards - 5]);
    }
  });

  test('every card, no cap: 250, 251 and 1000 cards', async () => {
    const df = compounds(1000);
    for (const [cards, slides] of [[250, 50], [251, 51], [1000, 200]]) {
      const deck = await build(df, allRows(df).slice(0, cards), settingsOf(df, {structureColumn: null, lines: []}));
      expect(deck.slides.length, slides, `${cards} cards`);
      const headers = deck.slides.flatMap((s) => tablesOf(s).slice(1).map((t) => textOf(t.cells[0])));
      expectArray(headers, allRows(df).slice(0, cards).map((i) => `CPD-${i + 1}`));
    }
  }, {timeout: 120000});

  test('every card gets its picture: 251 cards', async () => {
    const df = compounds(251);
    const deck = await build(df, allRows(df), settingsOf(df));
    expect(deck.slides.length, 51);
    const urls = deck.slides.flatMap((_, slide) => picturesOf(deck, slide).map((p) => p.url));
    expectArray(urls, allRows(df).filter((i) => SMILES[i % SMILES.length]).map((i) => `${REPORT_URL}CPD-${i + 1}`));
  }, {timeout: 120000});

  test('cards per slide and table geometry from the exact widths, small ones too', async () => {
    const df = compounds(900);
    for (const [label, card, perSlide] of [[260, 160, 5], [400, 100, 7], [260, 48, 18], [260, 47, 18],
      [260, 40, 22], [260, 10, 89], [260, 1, 892], [500, 500, 1], [1, 500, 2]]) {
      const settings = settingsOf(df, {structureColumn: null, lines: [], labelColumnWidth: label, cardWidth: card});
      const deck = await build(df, allRows(df).slice(0, perSlide + 1), settings);
      const tables = tablesOf(deck.slides[0]);
      expectArray([deck.slides.length, tables.length - 1, tablesOf(deck.slides[1]).length - 1], [2, perSlide, 1]);
      expect(tables[0].frame.x, emu(MARGIN));
      expect(tables[0].frame.w, emu(label / 96), `label column ${label} px`);
      const last = tables[perSlide].frame;
      expect(last.x, emu(MARGIN + label / 96 + card / 96 * (perSlide - 1)), `card ${card} px`);
      expect(last.w, emu(card / 96));
      expect(last.y, emu(MARGIN), 'no structures: the tables at the top');
    }
  }, {timeout: 120000});

  test('label table and card tables: labels, header values, values in the given order', async () => {
    const df = compounds(5);
    const deck = await build(df, [3, 0, 2], settingsOf(df, {structureColumn: null}));
    const [labels, ...cards] = tablesOf(deck.slides[0]);
    expectArray(labels.cells.map(textOf), ['Id', 'IC50', 'Series', 'IC50 / Solubility', 'Note']);
    expect(cards.length, 3);
    for (const [card, row] of [3, 0, 2].entries()) {
      const ic50 = df.col('IC50')!.getString(row);
      const solubility = df.col('Solubility')!.getString(row) || '-';
      expectArray(cards[card].cells.map(textOf),
        [`CPD-${row + 1}`, ic50, df.col('Series')!.getString(row), `${ic50} / ${solubility}`, `n${row}, more`]);
    }
    expect(deck.xml[0].includes('secret'), false, 'lines with export: false are left out');

    const presentation = await deck.zip.file('ppt/presentation.xml')!.async('string');
    expect(presentation.includes('<p:sldSz cx="12192000" cy="6858000"/>'), true, 'wide slides, 13.33 x 7.5 in');
    const runs = (cell: Element) => tags(cell, 'a:rPr').map((r) =>
      `${r.getAttribute('sz')} ${r.getAttribute('b')} ${tags(r, 'a:latin')[0].getAttribute('typeface')}`);
    const aligns = (cell: Element) => tags(cell, 'a:pPr').map((p) => p.getAttribute('algn'));
    expectArray(labels.cells.flatMap(runs), ['1200 1 Arial', ...Array(4).fill('1050 1 Arial')]);
    expectArray(labels.cells.flatMap(aligns), Array(5).fill('l'));
    expectArray(cards[0].cells.flatMap(runs), ['1200 1 Arial', ...Array(6).fill('1050 1 Arial')]);
    expectArray(cards[0].cells.flatMap(aligns), Array(7).fill('ctr'));
  });

  test('every row on a slide is one height, the labels and the cards alike; a text too long for its cell is cut ' +
    'with "…", as on screen', async () => {
    const df = compounds(3);
    df.set('Series', 1, 'A series name far too long to be read on one line of a card');
    const settings = settingsOf(df, {structureColumn: null});
    settings.lines[0] = line(df, ['IC50'], 'A label far too long for the label column of the deck to hold');
    const deck = await build(df, [0, 1, 2], settings);
    const heights = tags(deck.slides[0], 'a:tr').map((row) => row.getAttribute('h'));
    expect(new Set(heights).size, 1, `row heights ${[...new Set(heights)].join(', ')}`);
    expect(Number(heights[0]) > 0, true, 'rows of no height grow with their text');
    const [labels, , second] = tablesOf(deck.slides[0]);
    for (const text of [textOf(labels.cells[1]), textOf(second.cells[2])])
      expect(text.endsWith('…') && text.length > 5, true, `"${text}" is not cut`);
    expect(textOf(second.cells[1]), df.col('IC50')!.getString(1), 'what fits stays whole');
  });

  test('an empty ID is "-", as the card shows it', async () => {
    const df = compounds(2);
    df.set('Id', 1, '');
    const deck = await build(df, [0, 1], settingsOf(df, {structureColumn: null}));
    const [, first, second] = tablesOf(deck.slides[0]);
    expect(textOf(first.cells[0]), 'CPD-1');
    expect(textOf(second.cells[0]), '-');
  });

  test('colours: colour coding, grey by default, zebra fills, header underline', async () => {
    const df = compounds(5);
    const deck = await build(df, [0, 1], settingsOf(df, {structureColumn: null}));
    const [labels, ...cards] = tablesOf(deck.slides[0]);
    const html = (column: string, row: number) =>
      DG.Color.toHtml(readableOnWhite(df.col(column)!.meta.colors.getColor(row) & 0xFFFFFF)).slice(1).toUpperCase();
    expectArray(labels.cells.map(fillOf), ['FFFFFF', 'FFFFFF', 'F0F0F0', 'FFFFFF', 'F0F0F0']);
    expectArray(labels.cells.map(underlined), [true, false, false, false, false]);
    expectArray(labels.cells.flatMap(runColors), ['666666', '666666', '666666', '666666', '666666']);
    for (const [card, row] of [0, 1].entries()) {
      const [header, ic50, series, joined, note] = cards[card].cells;
      expectArray([header, ic50, series, joined, note].map(underlined), [true, false, false, false, false]);
      expectArray([ic50, series, joined, note].map(fillOf), ['FFFFFF', 'F0F0F0', 'FFFFFF', 'F0F0F0']);
      expectArray(runColors(header), ['666666']);
      expectArray(runColors(ic50), [html('IC50', row)]);
      expect(html('Series', row) !== '606060', true);
      expectArray(runColors(series), [html('Series', row)]);
      expect(runColors(note).join(), '606060', 'no colour coding: grey');
      expect(runColors(joined).join(), [html('IC50', row), '666666', row % 2 ? '666666' : '606060'].join(),
        'each part its colour, the separator and a missing part ("-") grey');
    }
  });

  test('black and white: every text and the structures black', async () => {
    const df = compounds(3);
    const colour = await build(df, [0], settingsOf(df));
    const bw = await build(df, [0], settingsOf(df, {exportInBlackAndWhite: true}));
    const colours = tablesOf(bw.slides[0]).flatMap((t) => t.cells.flatMap(runColors));
    expect(colours.length > 10, true);
    expect(colours.every((c) => c === '000000'), true, `all black, got ${[...new Set(colours)]}`);
    expectArray(tablesOf(bw.slides[0])[0].cells.map(fillOf), ['FFFFFF', 'FFFFFF', 'F0F0F0', 'FFFFFF', 'F0F0F0']);
    const colourInk = inksOf(await pixelsOf(colour, picturesOf(colour, 0)[0].media));
    const bwInk = inksOf(await pixelsOf(bw, picturesOf(bw, 0)[0].media));
    expect(colourInk.drawn && colourInk.coloured, true, 'the colour picture has coloured atoms');
    expect(bwInk.drawn && !bwInk.coloured, true, 'the black and white picture has none');
  });

  test('structures: a picture above each card, linked by the structure link, its molblock the alt text', async () => {
    const df = compounds(5);
    const rows = [0, 3, 4];
    const deck = await build(df, rows, settingsOf(df));
    const pictures = picturesOf(deck, 0);
    expect(pictures.length, 2, 'CPD-4 has no structure, so no picture');
    const cardWidth = 160 / 96;
    for (const [picture, card] of [[pictures[0], 0], [pictures[1], 2]] as [Picture, number][]) {
      const row = rows[card];
      expect(picture.url, `${REPORT_URL}CPD-${row + 1}`);
      expect(picture.altText, await structureMolblock(SMILES[row], SCAFFOLD));
      expectArray([picture.frame.x, picture.frame.y, picture.frame.w, picture.frame.h],
        [emu(MARGIN + 260 / 96 + card * cardWidth), emu(MARGIN), emu(cardWidth), emu(STRUCTURE_HEIGHT)]);
      const image = await pixelsOf(deck, picture.media);
      expect(`${image.width}x${image.height}`, '480x416', '288 pixels per inch');
    }
    expect(pictures[0].altText.includes('\n') && pictures[0].altText.includes('M  END'), true);
    expect(deck.xml[0].includes('&#10;'), true, 'the molblock\'s line breaks kept as character references');
    expect(tablesOf(deck.slides[0])[1].frame.y, emu(MARGIN + STRUCTURE_HEIGHT - 0.1), 'tables below the pictures');
    const unlinked = await build(df, rows, settingsOf(df, {structureLink: ''}));
    // no structure link: no links
    expectArray(picturesOf(unlinked, 0).map((picture) => picture.url), [null, null]);
  });

  test('a 1 px card still gets its picture', async () => {
    const df = compounds(2);
    const deck = await build(df, [0, 1], settingsOf(df, {cardWidth: 1}));
    const pictures = picturesOf(deck, 0);
    expect(pictures.length, 2);
    expect(pictures[1].frame.w, emu(1 / 96));
    const width = (await pixelsOf(deck, pictures[1].media)).width;
    expect(width >= 1 && width <= 4, true, `3 pixels (1/96 in at 288 per inch), got ${width}`);
  });

  test('structures are laid out on the row\'s scaffold', async () => {
    const first = coordinatesOf((await structureMolblock('c1ccccc1CCO', SCAFFOLD))!);
    const second = coordinatesOf((await structureMolblock('c1ccccc1C(=O)N', SCAFFOLD))!);
    for (let atom = 0; atom < 7; atom++) {
      expectFloat(first[atom][0], second[atom][0], 0.05, `scaffold atom ${atom} x`);
      expectFloat(first[atom][1], second[atom][1], 0.05, `scaffold atom ${atom} y`);
    }
    expect(coordinatesOf((await structureMolblock('CCO', SCAFFOLD))!).length, 3, 'no match: laid out on its own');
    expect(coordinatesOf((await structureMolblock('CCO', 'not a scaffold'))!).length, 3);
    expect(await structureMolblock('not a molecule', null), null);
  });

  test('pictures read as dark at their size on the slide as on screen', async () => {
    // on screen a 160 px card's picture is 160 x 139 px (96 per inch); both are measured as PowerPoint shows a slide
    // fitted to a 1600 px window: 120 px per inch
    const molecules = ['C=CCN1CCC(C)(NC(=O)c2ccoc2)C1', 'CC(=O)NC1(C)CCN(c2ncncc2Cl)C1',
      'CC(C)c1nnc(N2CCOCC2)n1CC(=O)NCC(F)(F)F'];
    const df = DG.DataFrame.fromColumns([DG.Column.fromList(DG.COLUMN_TYPE.STRING, 'Id', ['A', 'B', 'C']),
      DG.Column.fromList(DG.COLUMN_TYPE.STRING, 'Structure', molecules)]);
    df.col('Structure')!.semType = DG.SEMTYPE.MOLECULE;
    const deck = await build(df, [0, 1, 2], settingsOf(df, {lines: []}));
    const [width, height] = [Math.round(160 / 96 * 120), Math.round(STRUCTURE_HEIGHT * 120)];
    const screen = document.createElement('canvas');
    for (const picture of picturesOf(deck, 0)) {
      const ink = inkOf(await createImageBitmap(await deck.zip.file(picture.media)!.async('blob')), width, height);
      await drawStructure(screen, picture.altText, 160, Math.round(STRUCTURE_HEIGHT * 96), false);
      const reference = inkOf(screen, width, height);
      expect(ink >= 0.85 * reference && ink <= 1.4 * reference, true,
        `ink ${ink.toFixed(4)} against the screen's ${reference.toFixed(4)}`);
    }
  });

  test('without Chem: structure boxes that say so, a deck without pictures, one warning a session', async () => {
    const df = compounds(3);
    const canvas = document.createElement('canvas');
    const {result, warnings} = await withoutChem(async () => ({
      drawn: [await drawStructure(canvas, 'CCO', 120, 90, false), await drawStructure(canvas, 'CCN', 120, 90, false)],
      deck: await build(df, [0, 1, 2], settingsOf(df)),
    }));
    expectArray(result.drawn, [false, false]);
    expect(`${canvas.width}x${canvas.height}`, '120x90', 'the box keeps its size');
    expect(canvas.getContext('2d')!.getImageData(0, 0, 120, 90).data.some((x) => x !== 0), true,
      'and holds its note ("Needs the Chem package")');
    expect(result.deck.slides.length, 1);
    expect(tablesOf(result.deck.slides[0]).length, 4, 'the label table and three cards');
    expect(picturesOf(result.deck, 0).length, 0);
    expectArray(warnings, [NO_CHEM_WARNING]);
    expect(await drawStructure(canvas, 'CCO', 120, 90, false), true, 'with Chem back, structures are drawn again');
  });

  test('Chem\'s module is kept once loaded, a failure never', async () => {
    let calls = 0;
    const load = keptOnSuccess(async () => {
      calls++;
      if (calls === 1)
        throw new Error('no Chem yet');
      return calls;
    });
    expect(await load().catch(() => 'failed'), 'failed');
    expectArray(await Promise.all([load(), load()]), [2, 2]);
    expect(await load(), 2);
    expect(calls, 2);
  });
});
