import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';

import {readLayoutXlsx, mergeLayoutMetadata} from './parsers/layout-reader';
import {reapplySensorgramColors} from './sensorgram-viewer';
import {onConcentrationsChanged} from './kinetics/attach-kinetics';
import {
  COLUMN_NAMES,
  COL_TAG_NAMES,
  DF_TAG_NAMES,
  SPR_COL_ROLES,
  SPR_FORMATS,
} from './parsers/constants';

/** Marker attribute used to locate SPR ribbon panels for in-place refresh. */
const RIBBON_ATTR = 'data-spr-layout-ribbon';

/** Marks an X100 long DF (and its paired wide DF) so post-import surfaces can find context.
 *  Writes:
 *    - long DF tags: `spr.format`, `spr.cycleNumbers`
 *    - `spr.importId` on both DFs, which pairs them
 *    - long DF columns: `spr.role = sensorgram-meta` on Time/Response/Cycle/Concentration/Analyte
 *
 *  Layout-file provenance is intentionally written by `mergeLayoutMetadata` only -- this helper
 *  doesn't pre-seed it, so an untagged long DF reads as "no layout attached" rather than empty-string. */
export function markX100SensorgramDf(
  longDf: DG.DataFrame,
  wideDf: DG.DataFrame,
  cycleNumbers: number[],
): void {
  longDf.tags[DF_TAG_NAMES.FORMAT] = SPR_FORMATS.X100;
  longDf.tags[DF_TAG_NAMES.IMPORT_ID] = wideDf.tags[DF_TAG_NAMES.IMPORT_ID] = DG.Utils.uuid4();
  longDf.tags[DF_TAG_NAMES.CYCLE_NUMBERS] = JSON.stringify(cycleNumbers);

  for (const name of Object.values(COLUMN_NAMES)) {
    const c = longDf.col(name);
    if (c) c.setTag(COL_TAG_NAMES.SPR_ROLE, SPR_COL_ROLES.SENSORGRAM_META);
  }
}

/** Snapshot used to render the ribbon banner and the context-panel widget. */
export interface LayoutSummary {
  layoutFileName: string;
  analyteCount: number;
  populatedCycleCount: number;
  totalCycleCount: number;
}

/** Derives a fresh summary from current DF state. */
export function getLayoutSummary(longDf: DG.DataFrame): LayoutSummary {
  const layoutFileName = longDf.tags[DF_TAG_NAMES.LAYOUT_FILE_NAME] ?? '';

  let totalCycleCount = 0;
  const cycleNumbersTag = longDf.tags[DF_TAG_NAMES.CYCLE_NUMBERS];
  if (cycleNumbersTag) {
    try {
      const arr = JSON.parse(cycleNumbersTag);
      if (Array.isArray(arr)) totalCycleCount = arr.length;
    } catch {
      // Malformed tag is non-fatal -- fall through with totalCycleCount = 0.
    }
  }

  // Compute analyte and cycle counts by walking the column rather than reading `.categories`:
  // `DG.Column.categories` is derived lazily and isn't recomputed after raw `col.set(r, ...)`
  // writes -- which is exactly how `mergeLayoutMetadata` populates these columns.
  const analyteCol = longDf.col(COLUMN_NAMES.ANALYTE);
  const cycleCol = longDf.col(COLUMN_NAMES.CYCLE);
  const concCol = longDf.col(COLUMN_NAMES.CONCENTRATION);

  const analytes = new Set<string>();
  const populatedCycles = new Set<number>();
  if (analyteCol && cycleCol && concCol) {
    for (let r = 0; r < longDf.rowCount; r++) {
      if (!analyteCol.isNone(r)) {
        const v = analyteCol.get(r);
        if (typeof v === 'string' && v !== '') analytes.add(v);
      }
      if (!concCol.isNone(r)) populatedCycles.add(cycleCol.get(r));
    }
  }
  const analyteCount = analytes.size;
  const populatedCycleCount = populatedCycles.size;

  return {layoutFileName, analyteCount, populatedCycleCount, totalCycleCount};
}

/** Predicate consumed by `condition` metadata to gate the context-panel widget visibility. */
export function isSprSensorgramColumn(col: DG.Column): boolean {
  return col?.getTag?.(COL_TAG_NAMES.SPR_ROLE) === SPR_COL_ROLES.SENSORGRAM_META;
}

/** Reads a local OS file via a hidden <input type="file">, resolved as bytes + filename.
 *  Used for the prompt-on-missing dialog so the layout flow works even when the CSV came from
 *  Alt-O on a local file (where there's no `fullPath` to discover siblings against). */
function pickLocalXlsx(): Promise<{bytes: Uint8Array; fileName: string} | null> {
  return new Promise((resolve) => {
    const input = document.createElement('input');
    input.type = 'file';
    input.accept = '.xlsx,application/vnd.openxmlformats-officedocument.spreadsheetml.sheet';
    input.style.display = 'none';
    document.body.appendChild(input);

    let settled = false;
    const cleanup = () => {
      if (input.parentNode) input.parentNode.removeChild(input);
    };

    input.addEventListener('change', async () => {
      if (settled) return;
      settled = true;
      const file = input.files?.[0];
      cleanup();
      if (!file) {
        resolve(null);
        return;
      }
      const buf = await file.arrayBuffer();
      resolve({bytes: new Uint8Array(buf), fileName: file.name});
    });
    // 'cancel' is supported in modern browsers; older ones fall back to never resolving,
    // which is fine -- the dialog can be re-opened.
    input.addEventListener('cancel', () => {
      if (settled) return;
      settled = true;
      cleanup();
      resolve(null);
    });

    input.click();
  });
}

/** Core apply path: parse XLSX bytes, merge into the long+wide DFs, refresh any open SPR ribbons.
 *  Reused by import-time auto-discovery, the prompt-on-missing dialog, and the context-panel action. */
export async function applyLayoutToDataFrame(
  longDf: DG.DataFrame,
  xlsxBytes: Uint8Array,
  layoutFileName: string,
): Promise<void> {
  const importId = longDf.tags[DF_TAG_NAMES.IMPORT_ID];
  const wideDf = importId ?
    grok.shell.tables.find((t) => t.id !== longDf.id && t.tags[DF_TAG_NAMES.IMPORT_ID] === importId) :
    null;
  if (!wideDf)
    throw new Error(`the wide table of "${longDf.name}" is not open. Open the file again to attach a layout.`);

  const cycleTag = longDf.tags[DF_TAG_NAMES.CYCLE_NUMBERS] ?? '';
  let cycleNumbers: number[];
  try {
    const parsed = JSON.parse(cycleTag);
    if (!Array.isArray(parsed)) throw new Error('not an array');
    cycleNumbers = parsed;
  } catch (e) {
    throw new Error(`SPR: cycleNumbers tag missing or malformed on long DF (${e instanceof Error ? e.message : e}).`);
  }

  const metadata = await readLayoutXlsx(xlsxBytes);
  mergeLayoutMetadata(longDf, wideDf, metadata, cycleNumbers, layoutFileName);
  reapplySensorgramColors(longDf);
  refreshLayoutRibbons(longDf);
  onConcentrationsChanged(longDf);
}

/** Opens the "Attach Layout" dialog and applies the result. Idempotent + cancel-safe. */
export async function openAttachLayoutDialog(longDf: DG.DataFrame): Promise<void> {
  const picked = await pickLocalXlsx();
  if (!picked) return;
  try {
    await applyLayoutToDataFrame(longDf, picked.bytes, picked.fileName);
    grok.shell.info(`SPR: Layout "${picked.fileName}" applied.`);
  } catch (e) {
    const msg = e instanceof Error ? e.message : String(e);
    console.error('SPR: Failed to apply layout:', e);
    grok.shell.error(`SPR: Failed to apply layout: ${msg}`);
  }
}

/** Builds the ribbon panel DOM: status text + "Attach layout..." button. */
function buildRibbonPanel(longDf: DG.DataFrame): HTMLElement {
  const panel = ui.divH([], {style: {alignItems: 'center', gap: '8px'}});
  panel.setAttribute(RIBBON_ATTR, 'true');
  (panel as any)._sprLongDf = longDf;
  paintRibbonPanel(panel, longDf);
  return panel;
}

/** (Re)renders the contents of a ribbon panel from current DF state. */
function paintRibbonPanel(panel: HTMLElement, longDf: DG.DataFrame): void {
  panel.innerHTML = '';
  const summary = getLayoutSummary(longDf);
  const analytes = `${summary.analyteCount} analyte${summary.analyteCount === 1 ? '' : 's'}`;
  const cycles = `${summary.populatedCycleCount}/${summary.totalCycleCount} cycles`;
  const label = summary.layoutFileName ?
    `Layout: ${summary.layoutFileName} — ${analytes}, ${cycles}` :
    'No layout attached — Concentration and Analyte will stay empty';

  const color = summary.layoutFileName ? 'var(--grey-6)' : 'var(--orange-2)';
  const status = ui.divText(label, {style: {color}});
  const button = ui.button(summary.layoutFileName ? 'Change layout...' : 'Attach layout...',
    () => openAttachLayoutDialog(longDf));
  panel.appendChild(status);
  panel.appendChild(button);
}

/** Finds all open ribbon panels bound to this long DF and repaints them. */
export function refreshLayoutRibbons(longDf: DG.DataFrame): void {
  const nodes = document.querySelectorAll<HTMLElement>(`[${RIBBON_ATTR}]`);
  nodes.forEach((node) => {
    if ((node as any)._sprLongDf === longDf)
      paintRibbonPanel(node, longDf);
  });
}

/** Appends the SPR layout ribbon to a TableView's ribbon stack (without clearing existing rows). */
export function addLayoutRibbon(tv: DG.TableView): void {
  const existing = tv.getRibbonPanels();
  tv.setRibbonPanels([...existing, [buildRibbonPanel(tv.dataFrame)]], true);
}

/** Builds the widget shown in the column context panel ("Actions" / info accordion). */
export function buildContextPanelWidget(col: DG.Column): DG.Widget {
  const longDf = col.dataFrame;
  const root = ui.divV([], {style: {gap: '6px'}});
  root.setAttribute(RIBBON_ATTR, 'true');
  (root as any)._sprLongDf = longDf;
  paintRibbonPanel(root, longDf);
  return DG.Widget.fromRoot(root);
}
