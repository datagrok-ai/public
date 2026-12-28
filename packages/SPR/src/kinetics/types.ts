/** One cycle of a sensorgram long DF: time-sorted samples plus the cycle's layout metadata. */
export interface CycleSeries {
  cycle: number;
  analyte: string;
  /** In the long DF's concentration units (`ConcentrationUnits`); NaN when no layout gave one. A
   * single-cycle kinetics cycle's highest injection. */
  concentration: number;
  /** Single-cycle kinetics: the concentration of each of the cycle's injections, in order. */
  steps?: number[];
  t: Float64Array;
  y: Float64Array;
}

/** Where the analyte injection starts and ends, shared by all cycles of a multi-cycle run (seconds). */
export interface InjectionWindow {
  start: number | null;
  end: number | null;
  /** The last time a cycle is fitted to: the regeneration that follows is cut off, and so is a
   * dissociation past the point its bound analyte has gone (`decayedEnd`). */
  dataEnd: number | null;
  /** Single-cycle kinetics: each injection of the cycle, in order (`start` is the first one's start
   * and `end` the last one's end); absent or null for one injection per cycle. */
  injections?: Injection[] | null;
  /** How the window was found: the file's own event log (`event-log`, a `.blr`), an export aligned at
   * the injection start, the injection read off unaligned cycles (`cycle-contrast`), a single-cycle
   * run's injections read off the flow spikes all cycles share (`flow-spikes`), the user, or not found. */
  source: 'event-log' | 'aligned-export' | 'cycle-contrast' | 'flow-spikes' | 'user' | 'none';
}

export interface Injection {
  start: number;
  end: number;
}

/** Kinetic models of `binding.fit_kinetics` (pyKinGenie's). */
export const KINETIC_MODELS = {
  'one_to_one': '1:1 Langmuir',
  'one_to_one_mtl': '1:1 with mass transport',
  'one_to_one_if': 'Induced fit',
  'two_to_one': 'Bivalent analyte',
  'heterogeneous_ligand': 'Heterogeneous ligand',
} as const;
export type KineticModel = keyof typeof KINETIC_MODELS;

export const FIT_REGIONS = {
  'association_dissociation': 'Association and dissociation',
  'association': 'Association only',
  'dissociation': 'Dissociation only',
} as const;
export type FitRegion = keyof typeof FIT_REGIONS;

/** What a kinetics fit runs with; stored on the long DF so a re-fit repeats it. */
export interface KineticsOptions {
  model: KineticModel;
  region: FitRegion;
  /** One Rmax per analyte instead of one per cycle. */
  sharedRmax: boolean;
  /** Asymmetric 95 % confidence intervals of KD and kd. */
  ci95: boolean;
  window: InjectionWindow;
  /** Cycles left out of the fit by the user. */
  excludedCycles: number[];
  /** Double referencing: each cycle minus a buffer blank of its analyte. */
  subtractBlanks: boolean;
}

export const DEFAULT_KINETICS_OPTIONS: Omit<KineticsOptions, 'window'> = {
  model: 'one_to_one',
  region: 'association_dissociation',
  sharedRmax: false,
  ci95: true,
  excludedCycles: [],
  subtractBlanks: true,
};

/** Why a cycle is or is not in the fit. */
export type CycleStatus = 'fitted' | 'blank' | 'no_concentration' | 'excluded' | 'no_data' | 'no_response' |
  'no_steps';

export const CYCLE_STATUS_TEXT: Record<CycleStatus, string> = {
  fitted: 'fitted',
  blank: 'blank (zero concentration)',
  no_concentration: 'no concentration (attach a layout)',
  excluded: 'excluded',
  no_data: 'no data in the injection window',
  no_steps: 'its layout row does not list a concentration per injection',
  no_response: 'no response above the baseline after the injection',
};

/** Overall state of an analyte's fit. */
export type FitStatus = 'ok' | 'qc_warning' | 'koff_unidentifiable' | 'kon_unidentifiable' | 'no_binding' | 'poor_fit' |
  'failed';
