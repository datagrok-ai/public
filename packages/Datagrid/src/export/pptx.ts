import * as DG from 'datagrok-api/dg';
import type PptxGenJS from 'pptxgenjs';
import {Line, Settings} from '../model';
import {valueColor, valueText} from '../cards/values';
import {drawStructure, scaffoldColumn, structureMolblock} from '../cards/structure';

const PPTX_FILE_NAME = 'Datagrid.pptx';
const PPTX_TYPE = 'application/vnd.openxmlformats-officedocument.presentationml.presentation';

// The deck's layout, in inches on a 13.33 × 7.5 in slide; widths are screen pixels at 96 per inch.
const PX_PER_INCH = 96;
const MARGIN = 0.6665;
const CONTENT_WIDTH = 12;
const STRUCTURE_HEIGHT = 1.444083;
/** The tables start this far above the pictures' bottom edge. */
const TABLE_OVERLAP = 0.1;
/** The pictures' resolution: three times the screen's, with bonds drawn three times as wide, so they read as on screen
 * at their size on the slide. */
const PICTURE_PX_PER_INCH = 288;

const FONT = 'Arial';
const HEADER_SIZE = 12;
const VALUE_SIZE = 10.5;
/** Every row's height, the labels' and the cards' alike: a line on screen. A text never wraps (it is cut to its cell,
 * as on screen), so the rows of the label table and of the card tables stay side by side. */
const ROW_HEIGHT = 24 / PX_PER_INCH;
/** A cell's padding left and right, the screen's (px). Set, not zero: some viewers (Quick Look) put their own default
 * insets in place of a zero margin. */
const CELL_PADDING = 4;
/** How much wider a deck's viewer may set a text than the browser measures it (Quick Look: a few per cent). */
const TEXT_SPREAD = 1.06;
const TEXT_COLOR = '666666';
const VALUE_COLOR = '606060';
const BLACK = '000000';
const ZEBRA = ['FFFFFF', 'F0F0F0'];
const SEPARATOR = ' / ';
const EMPTY_PART = '-';

/** Saves the cards of `rows` (table row indices, in card order) as `Datagrid.pptx`, built by {@link buildPptx}.
 * `signal` aborted (the viewer closed) stops it at the next card, and nothing is downloaded. */
export async function exportToPowerPoint(table: DG.DataFrame, rows: readonly number[], settings: Settings,
  signal?: AbortSignal): Promise<void> {
  const progress = DG.TaskBarProgressIndicator.create('Exporting to PowerPoint...');
  try {
    const deck = await buildPptx(table, rows, settings, signal);
    if (!signal?.aborted)
      download(PPTX_FILE_NAME, deck);
  } catch (e) {
    if (!signal?.aborted)
      throw e;
  } finally {
    progress.close();
  }
}

/** Hands `file` to the browser to save as `name`, and lets go of it once the browser has taken it: the click starts
 * the download from the URL in this task. (`DG.Utils.download` never revokes its URL, which keeps every file it
 * saved for the page's life.) */
function download(name: string, file: Blob): void {
  const url = URL.createObjectURL(file);
  const link = document.createElement('a');
  link.href = url;
  link.download = name;
  link.click();
  setTimeout(() => URL.revokeObjectURL(url));
}

/** How many cards a slide holds: as many as fit beside the labels, at least one. */
export function cardsPerSlide(settings: Settings): number {
  return Math.max(1, Math.floor((CONTENT_WIDTH * PX_PER_INCH - settings.labelColumnWidth) / settings.cardWidth));
}

/** A PowerPoint deck (wide slides) of the cards of `rows` (table row indices, in card order), as many per slide as fit
 * side by side: on each slide a table of the line labels, then per card its structure picture (linked to the structure
 * link of its ID, its molblock the alt text) above a table of its header value and line values, coloured by the
 * columns' colour coding, or all black in black and white. Lines with `export: false` are left out. */
export async function buildPptx(table: DG.DataFrame, rows: readonly number[], settings: Settings,
  signal?: AbortSignal): Promise<Blob> {
  const {default: PptxGen} = await import('pptxgenjs');
  const pptx = new PptxGen();
  pptx.layout = 'LAYOUT_WIDE';
  const lines = settings.lines.filter((line) => line.export);
  const bw = settings.exportInBlackAndWhite;
  const labelWidth = settings.labelColumnWidth / PX_PER_INCH;
  const cardWidth = settings.cardWidth / PX_PER_INCH;
  const perSlide = cardsPerSlide(settings);
  const structures = settings.structureColumn;
  const scaffolds = structures === null ? null : scaffoldColumn(structures);
  // without Chem the deck is made without pictures, the user told by the first one that could not be drawn
  let pictures = structures !== null;
  const tableOptions: PptxGenJS.TableProps = {
    y: structures === null ? MARGIN : MARGIN + STRUCTURE_HEIGHT - TABLE_OVERLAP, rowH: ROW_HEIGHT, valign: 'middle',
    margin: [0, CELL_PADDING / PX_PER_INCH, 0, CELL_PADDING / PX_PER_INCH],
    bold: true, align: 'center', fontFace: FONT, fontSize: VALUE_SIZE, color: bw ? BLACK : TEXT_COLOR,
  };
  const canvas = document.createElement('canvas');
  const measure = document.createElement('canvas').getContext('2d')!;
  const room = (width: number) => (width - 2 * CELL_PADDING) / TEXT_SPREAD;
  const labelFit: Fit = (texts, size) => fitted(measure, texts, room(settings.labelColumnWidth), size);
  const cardFit: Fit = (texts, size) => fitted(measure, texts, room(settings.cardWidth), size);

  for (let first = 0; first < rows.length; first += perSlide) {
    signal?.throwIfAborted();
    const slide = pptx.addSlide();
    const cards = rows.slice(first, first + perSlide);
    const x = (card: number) => MARGIN + labelWidth + cardWidth * card;
    if (structures !== null) {
      for (const [card, row] of cards.entries()) {
        signal?.throwIfAborted();
        const molecule = structures.getString(row);
        if (!pictures || !molecule)
          continue;
        const molblock = await structureMolblock(molecule, scaffolds?.getString(row) || null);
        pictures = await drawStructure(canvas, molblock ?? molecule, Math.round(cardWidth * PICTURE_PX_PER_INCH),
          Math.round(STRUCTURE_HEIGHT * PICTURE_PX_PER_INCH), bw, false, PICTURE_PX_PER_INCH / PX_PER_INCH);
        if (!pictures)
          continue;
        const id = settings.headerColumn === null ? '' : valueText(settings.headerColumn, row);
        slide.addImage({
          data: canvas.toDataURL('image/png').replace(/^data:/, ''),
          x: x(card), y: MARGIN, w: cardWidth, h: STRUCTURE_HEIGHT,
          altText: molblock ?? molecule,
          hyperlink: id && settings.structureLink ?
            {url: settings.structureLink.replaceAll('{id}', encodeURIComponent(id))} : undefined,
        });
      }
    }
    slide.addTable(labelRows(settings.headerColumn, lines, bw, labelFit), {...tableOptions, x: MARGIN, w: labelWidth});
    for (const [card, row] of cards.entries()) {
      slide.addTable(cardRows(row, settings.headerColumn, lines, bw, cardFit),
        {...tableOptions, x: x(card), w: cardWidth});
    }
  }
  signal?.throwIfAborted();
  return withMultilineAltText(await pptx.write({outputType: 'arraybuffer'}) as ArrayBuffer);
}

/** The texts of one cell, cut to its width at `size` points (the value size by default): see {@link fitted}. */
type Fit = (texts: string[], size?: number) => string[];

/** The label table: the header line's label, then the line labels, zebra-striped like the cards' values. */
function labelRows(headerColumn: DG.Column | null, lines: Line[], bw: boolean, fit: Fit): PptxGenJS.TableRow[] {
  const label = (text: string, options: PptxGenJS.TableCellProps): PptxGenJS.TableRow =>
    [{text, options: {align: 'left', color: bw ? BLACK : TEXT_COLOR, ...options}}];
  return [
    label(fit([headerColumn?.name ?? ''], HEADER_SIZE)[0],
      {fontSize: HEADER_SIZE, border: underline(), fill: {color: ZEBRA[0]}}),
    ...lines.map((line, i) => label(fit([line.label])[0], {fill: {color: ZEBRA[i % 2]}})),
  ];
}

/** A card's table: its header value, underlined, then its line values. */
function cardRows(row: number, headerColumn: DG.Column | null, lines: Line[], bw: boolean, fit: Fit):
  PptxGenJS.TableRow[] {
  const colorOf = (column: DG.Column) => bw ? BLACK : valueColor(column, row)?.slice(1) ?? VALUE_COLOR;
  const separatorColor = bw ? BLACK : TEXT_COLOR;
  // an empty ID reads "-", as on the card
  const header = (headerColumn === null ? '' : valueText(headerColumn, row)) || EMPTY_PART;
  return [
    [{text: fit([header], HEADER_SIZE)[0], options: {fontSize: HEADER_SIZE, border: underline()}}],
    ...lines.map((line, i): PptxGenJS.TableRow => {
      const fill = {color: ZEBRA[i % 2]};
      if (line.columns.length === 1) {
        return [{text: fit([valueText(line.columns[0], row)])[0],
          options: {color: colorOf(line.columns[0]), fill}}];
      }
      const runs = line.columns.flatMap((column, j) => {
        const text = valueText(column, row);
        const part = text.trim() ? {text, color: colorOf(column)} : {text: EMPTY_PART, color: separatorColor};
        return j === 0 ? [part] : [{text: SEPARATOR, color: separatorColor}, part];
      });
      const texts = fit(runs.map((run) => run.text));
      return [{text: texts.map((text, j): PptxGenJS.TableCell => ({text, options: {color: runs[j].color}})),
        options: {fill}}];
    }),
  ];
}

/** `texts`, one cell's runs, cut with "…" where they would run past `width` pixels at `size` points in the deck's
 * bold font, as a line is cut on screen; the runs after the cut are left out. */
function fitted(measure: CanvasRenderingContext2D, texts: string[], width: number, size = VALUE_SIZE): string[] {
  measure.font = `bold ${size}pt ${FONT}`;
  const kept: string[] = [];
  let room = width;
  for (const text of texts) {
    const used = measure.measureText(text).width;
    if (used <= room) {
      kept.push(text);
      room -= used;
      continue;
    }
    let cut = '';
    for (const char of text) {
      if (measure.measureText(`${cut}${char}…`).width > room)
        break;
      cut += char;
    }
    kept.push(`${cut}…`);
    break;
  }
  return kept;
}

/** A 1 pt black bottom border; new on each call, as pptxgenjs rewrites the borders it is given. */
function underline(): [PptxGenJS.BorderProps, PptxGenJS.BorderProps, PptxGenJS.BorderProps, PptxGenJS.BorderProps] {
  return [{type: 'none'}, {type: 'none'}, {type: 'solid', pt: 1, color: BLACK}, {type: 'none'}];
}

/** pptxgenjs writes the line breaks of an alt text as they are into the `descr` attribute, where XML readers turn them
 * into spaces: a molblock would lose its lines. They are written as character references instead. */
async function withMultilineAltText(deck: ArrayBuffer): Promise<Blob> {
  const {default: JSZip} = await import('jszip');
  const zip = await JSZip.loadAsync(deck);
  for (const slide of zip.file(/^ppt\/slides\/slide\d+\.xml$/)) {
    const xml = await slide.async('string');
    zip.file(slide.name, xml.replace(/descr="[^"]*"/g,
      (attribute) => attribute.replace(/\r/g, '&#13;').replace(/\n/g, '&#10;')));
  }
  return zip.generateAsync({type: 'blob', mimeType: PPTX_TYPE, compression: 'DEFLATE'});
}
