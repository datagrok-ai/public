/** Long-format DataFrame column names. */
export const COLUMN_NAMES = {
  TIME: 'Time',
  RESPONSE: 'Response',
  CYCLE: 'Cycle',
  CONCENTRATION: 'Concentration',
  ANALYTE: 'Analyte',
} as const;

/** Tag names set on long-DF / wide-DF columns. */
export const TAG_NAMES = {
  CONCENTRATION: 'concentration',
  ANALYTE: 'analyte',
  FLOW_CELL: 'flowCell',
} as const;

/** Tags written on the long-DF so post-import code (ribbon, attach action, context panel) can rediscover state. */
export const DF_TAG_NAMES = {
  /** SPR format identifier; set to `SPR_FORMATS.X100` when the long DF needs/uses a layout XLSX. */
  FORMAT: 'spr.format',
  /** Id shared by the long and the wide DataFrame of one import. Not a name: the shell renames the tables of a
   *  file opened twice, and the user can rename any. */
  IMPORT_ID: 'spr.importId',
  /** JSON-encoded cycle numbers in emission order. Replays `cycleNumbers` for `mergeLayoutMetadata`. */
  CYCLE_NUMBERS: 'spr.cycleNumbers',
  /** Filename of the most recently merged layout XLSX, or `''` when none. */
  LAYOUT_FILE_NAME: 'spr.layoutFileName',
  /** Units of the long DF's Concentration column (`M` after an X100 layout merge; a T200 header's unit). */
  CONCENTRATION_UNITS: 'spr.concentrationUnits',
  /** JSON `{cycle: [molar concentration of each injection]}` of a single-cycle kinetics run's layout. */
  INJECTION_STEPS: 'spr.injectionSteps',
  /** JSON `{start, end, dataEnd}` (seconds) the file itself states, as a `.blr`'s event log does.
   *  The kinetics takes it instead of reading the injection off the cycles. */
  INJECTION_WINDOW: 'spr.injectionWindow',
} as const;

/** Tags written on long-DF columns to surface SPR-scoped context-panel widgets via `condition`. */
export const COL_TAG_NAMES = {
  /** Marks Time/Response/Cycle/Concentration/Analyte as SPR sensorgram columns. */
  SPR_ROLE: 'spr.role',
} as const;

export const SPR_FORMATS = {
  X100: 'x100',
} as const;

export const SPR_COL_ROLES = {
  SENSORGRAM_META: 'sensorgram-meta',
} as const;
