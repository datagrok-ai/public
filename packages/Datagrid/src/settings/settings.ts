import * as DG from 'datagrok-api/dg';
import {ColumnLine, DEFAULT_CARD_WIDTH, DEFAULT_FONT, DEFAULT_LABEL_COLUMN_WIDTH, MAX_WIDTH, MIN_WIDTH, MODES,
  PACKAGE_SETTINGS, PackageSettings, Settings} from '../model';
import {parseLines, resolveLines} from './column-lines';
import {defaultHeaderColumn, defaultLines, defaultStructureColumn} from './defaults';

const MIN_FONT_SIZE = 6;

/** The viewer's property values by their `PROPS` names, as a layout may hold them. */
export interface PropValues extends PackageSettings {
  structureColumnName: string | null;
  headerColumnName: string | null;
  /** The `ColumnLine` list as JSON; empty while the table's defaults apply. */
  columns: string;
  mode: string;
  autoScrollToCurrentRow: boolean;
  labelColumnWidth: number;
  cardWidth: number;
  headerFont: string;
  labelFont: string;
  valueFont: string;
  exportInBlackAndWhite: boolean;
}

/** Everything a render needs: missing or invalid values replaced by the defaults, the package settings where the
 * viewer leaves its own empty, columns resolved in `df`. */
export function readSettings(props: Partial<PropValues>, df: DG.DataFrame, packaged: PackageSettings): Settings {
  const own = effectiveSettings(props, packaged);
  const structure = props.structureColumnName ? df.col(props.structureColumnName) : null;
  return {
    structureColumn: structure?.semType === DG.SEMTYPE.MOLECULE ? structure : defaultStructureColumn(df),
    headerColumn: headerOf(props, df),
    lines: resolveLines(parseLines(props.columns) ?? tableDefaults(props, df, packaged), df),
    mode: props.mode === MODES.select ? MODES.select : MODES.cherryPick,
    autoScroll: props.autoScrollToCurrentRow === true,
    labelColumnWidth: toWidth(props.labelColumnWidth, DEFAULT_LABEL_COLUMN_WIDTH),
    cardWidth: toWidth(props.cardWidth, DEFAULT_CARD_WIDTH),
    headerFont: toFont(props.headerFont),
    labelFont: toFont(props.labelFont),
    valueFont: toFont(props.valueFont),
    exportInBlackAndWhite: props.exportInBlackAndWhite === true,
    columnGroupTag: own.columnGroupTag,
    freshnessTag: own.freshnessTag,
    curveSemType: own.curveSemType,
    curveImageUrl: own.curveImageUrl,
    structureLink: own.structureLink,
  };
}

/** The lines the cards show while the viewer's `columns` is empty: the table's default columns. */
export function tableDefaults(props: Partial<PropValues>, df: DG.DataFrame, packaged: PackageSettings): ColumnLine[] {
  return defaultLines(df, effectiveSettings(props, packaged).defaultColumns, headerOf(props, df));
}

function headerOf(props: Partial<PropValues>, df: DG.DataFrame): DG.Column | null {
  return (props.headerColumnName ? df.col(props.headerColumnName) : null) ?? defaultHeaderColumn(df);
}

/** The package settings as a viewer sees them: its own value where it has one, else the package's. */
export function effectiveSettings(props: Partial<PropValues>, packaged: PackageSettings): PackageSettings {
  return Object.fromEntries(PACKAGE_SETTINGS.map((name) =>
    [name, (typeof props[name] === 'string' ? props[name]!.trim() : '') || packaged[name]])) as PackageSettings;
}

/** A width in whole pixels, its fraction dropped, from 40 to 500; `fallback` for anything that is not at least one
 * pixel ('', 0, 0.5, 'abc'). */
export function toWidth(value: unknown, fallback: number): number {
  const width = typeof value === 'number' || typeof value === 'string' ? Number.parseInt(String(value), 10) : NaN;
  return width > 0 ? Math.min(MAX_WIDTH, Math.max(MIN_WIDTH, width)) : fallback;
}

/** `font` when the browser reads it as a CSS font shorthand of at least 6 px, else the default font: the lines are
 * as high as their fonts, and a smaller one leaves them unreadable. */
export function toFont(font: unknown): string {
  return typeof font === 'string' && fontSize(font) >= MIN_FONT_SIZE ? font : DEFAULT_FONT;
}

/** A CSS font shorthand's size in px, whatever its unit (pt, em, rem, %, a keyword such as `large`): em and % of the
 * page's own size, which the cards inherit; 0 when the browser reads no font in it. */
export function fontSize(font: string): number {
  const probe = document.createElement('span');
  probe.style.font = font;
  if (probe.style.font === '')
    return 0;
  if (probe.style.fontSize.endsWith('px'))
    return Number.parseFloat(probe.style.fontSize);
  document.body.append(probe);
  const size = Number.parseFloat(getComputedStyle(probe).fontSize);
  probe.remove();
  return size;
}
