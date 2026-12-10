import * as DG from 'datagrok-api/dg';

/** The package settings (package.json `properties`), each also a viewer property: a viewer's own value wins, an
 * empty one means the package's. */
export const PACKAGE_SETTINGS = ['defaultColumns', 'columnGroupTag', 'freshnessTag', 'curveSemType', 'curveImageUrl',
  'structureLink'] as const;
export type PackageSettings = Record<typeof PACKAGE_SETTINGS[number], string>;

/** The viewer's properties, by the names layouts store and the property grid shows. */
export const PROPS = {
  structureColumnName: 'structureColumnName',
  headerColumnName: 'headerColumnName',
  columns: 'columns',
  mode: 'mode',
  autoScrollToCurrentRow: 'autoScrollToCurrentRow',
  labelColumnWidth: 'labelColumnWidth',
  cardWidth: 'cardWidth',
  headerFont: 'headerFont',
  labelFont: 'labelFont',
  valueFont: 'valueFont',
  exportInBlackAndWhite: 'exportInBlackAndWhite',
  defaultColumns: 'defaultColumns',
  columnGroupTag: 'columnGroupTag',
  freshnessTag: 'freshnessTag',
  curveSemType: 'curveSemType',
  curveImageUrl: 'curveImageUrl',
  structureLink: 'structureLink',
} as const;

export const MODES = {cherryPick: 'Cherry pick', select: 'Select'} as const;
export type Mode = typeof MODES[keyof typeof MODES];

export const DEFAULT_FONT = 'bold 12px Roboto';
export const DEFAULT_LABEL_COLUMN_WIDTH = 260;
export const DEFAULT_CARD_WIDTH = 160;
/** The narrowest card and label column: narrower, a typo would leave slivers with nothing readable. */
export const MIN_WIDTH = 40;
export const MAX_WIDTH = 500;
/** The most cards a viewer shows; past it, a message asks for fewer rows. */
export const CARD_LIMIT = 100_000;

/** The table's columns: while a column is being renamed, the platform's list holds a null in its place. */
export function columnsOf(df: DG.DataFrame): DG.Column[] {
  return df.columns.toList().filter((column) => column !== null);
}

/** A line of a card as stored in the `columns` property: one column, or several shown side by side ("A / B"). */
export interface ColumnLine {
  columns: string[];
  /** Set when the user renamed the line; otherwise the label is the column names joined with " / ". */
  label?: string;
  /** False leaves the line out of the PowerPoint export. */
  export?: boolean;
}

/** A line resolved against the table: missing columns gone, the label decided. */
export interface Line {
  columns: DG.Column[];
  label: string;
  export: boolean;
}

/** Everything a render needs, read from the properties (and the package settings they leave empty) and resolved
 * against the table. */
export interface Settings {
  structureColumn: DG.Column | null;
  headerColumn: DG.Column | null;
  lines: Line[];
  mode: Mode;
  autoScroll: boolean;
  labelColumnWidth: number;
  cardWidth: number;
  headerFont: string;
  labelFont: string;
  valueFont: string;
  exportInBlackAndWhite: boolean;
  /** The column tag whose values group the columns in the pickers; '' for no groups. */
  columnGroupTag: string;
  /** The column tag a value column shares with the date column of its values; '' for no freshness dots. */
  freshnessTag: string;
  /** The semantic type of the columns holding curve ids; '' for none. */
  curveSemType: string;
  /** A curve id's image URL, `{id}` standing for the id; '' for no images. */
  curveImageUrl: string;
  /** The PowerPoint structure picture's link, `{id}` standing for the card's ID; '' for no link. */
  structureLink: string;
}
