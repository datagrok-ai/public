import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import {TextInput, ChoiceInput, DateTimeInput, Form, computed} from '@datagrok-libraries/u2';
import {ColumnsInput, columnsInput} from '@datagrok-libraries/u2/dg';

import {SEMTYPE} from '../utils/proteomics-types';
import {RunMeta, setRunMeta, getRunMeta} from './spc';
import {ORGANISM_LIST, detectOrganismCode, organismDisplayForCode,
  organismCodeForDisplay} from '../utils/organisms';
import {showU2Dialog} from '../utils/u2-dialog';
import {sampleCondition} from '../parsers/spectronaut-parser';

/** Describes which intensity columns belong to each experimental group. */
export interface GroupAssignment {
  group1: {name: string; columns: string[]};
  group2: {name: string; columns: string[]};
}

/** Store group assignments as a DataFrame tag. */
export function setGroups(df: DG.DataFrame, groups: GroupAssignment): void {
  df.setTag('proteomics.groups', JSON.stringify(groups));
}

/** Retrieve group assignments from DataFrame tag. Returns null if not set. */
export function getGroups(df: DG.DataFrame): GroupAssignment | null {
  const raw = df.getTag('proteomics.groups');
  if (!raw) return null;
  try {
    return JSON.parse(raw) as GroupAssignment;
  } catch {
    return null;
  }
}

/** Store the experiment's organism as a g:Profiler code (e.g. `rnorvegicus`) on
 * the DataFrame. Single source of truth shared by enrichment and the subcellular-
 * location fetch — set once (enrichment dialog OK), read by both. */
export function setOrganism(df: DG.DataFrame, code: string): void {
  df.setTag('proteomics.organism', code);
}

/** Retrieve the experiment's organism code, or undefined if never chosen. The
 * subcellular-location gene fallback narrows by this; undefined = unfiltered
 * (safe — same behavior as before an organism was ever selected). */
export function getOrganism(df: DG.DataFrame): string | undefined {
  return df.getTag('proteomics.organism') || undefined;
}

/** Seed values for the Annotate Experiment dialog. */
export interface AnnotationSeed {
  group1Name: string;
  group1Cols: DG.Column[];
  group2Name: string;
  group2Cols: DG.Column[];
  /** Phase 16 D-01: persisted operator value, else parser-side seed, else undefined. */
  instrumentId?: string;
  /** Phase 16 D-01: ISO-8601 (date-only acceptable per RESEARCH gotcha #1). */
  acquisitionDatetime?: string;
}

/**
 * Seeds Annotate Experiment dialog inputs from existing `proteomics.groups` if present,
 * else returns the legacy Control/Treatment defaults. Stale column refs (no longer in the
 * DataFrame or in the `available` list) are silently dropped — protects parser-populated
 * assignments (e.g. Spectronaut DMD/WT) from being blanked when the user OKs the dialog
 * without re-selecting columns.
 */
export function seedAnnotationDialogInputs(df: DG.DataFrame, available: string[]): AnnotationSeed {
  const runMetaSeed = readRunMetaSeed(df);
  const existing = getGroups(df);
  if (!existing) {
    return {
      group1Name: 'Control', group1Cols: [],
      group2Name: 'Treatment', group2Cols: [],
      instrumentId: runMetaSeed?.instrument_id,
      acquisitionDatetime: runMetaSeed?.acquisition_datetime,
    };
  }
  const availableSet = new Set(available);
  const resolve = (names: string[]): DG.Column[] => names
    .filter((n) => availableSet.has(n))
    .map((n) => df.col(n))
    .filter((c): c is DG.Column => c !== null);
  return {
    group1Name: existing.group1.name || 'Control',
    group1Cols: resolve(existing.group1.columns),
    group2Name: existing.group2.name || 'Treatment',
    group2Cols: resolve(existing.group2.columns),
    instrumentId: runMetaSeed?.instrument_id,
    acquisitionDatetime: runMetaSeed?.acquisition_datetime,
  };
}

/** A Spectronaut Report's conditions in column order, each with its `log2(...)` sample columns
 *  (the pivot names samples `{R.Condition}_{R.Replicate}`). Empty for every other source. */
export function reportConditions(df: DG.DataFrame, log2Cols: string[]): Map<string, string[]> {
  const conditions = new Map<string, string[]>();
  if (df.getTag('proteomics.source') !== 'spectronaut')
    return conditions;
  for (const name of log2Cols) {
    const condition = sampleCondition(name.slice('log2('.length, -1));
    conditions.set(condition, [...conditions.get(condition) ?? [], name]);
  }
  return conditions;
}

/** Reads the Phase 16 run-identity seed in priority order:
 *  1. Persisted `proteomics.spc_run_meta` (operator value from a prior dialog OK)
 *  2. Parser-side `proteomics.spc_run_meta_seed` (set by the Spectronaut PG parser)
 *  3. undefined (operator types both fields manually)
 */
function readRunMetaSeed(df: DG.DataFrame): RunMeta | undefined {
  const persisted = getRunMeta(df);
  if (persisted) return persisted;
  const raw = df.getTag('proteomics.spc_run_meta_seed');
  if (!raw) return undefined;
  try {
    return JSON.parse(raw) as RunMeta;
  } catch {
    return undefined;
  }
}

/** Shows a dialog for assigning intensity columns to two experimental groups. */
export function showAnnotationDialog(df: DG.DataFrame): void {
  const intensityColNames = df.columns.toList()
    .filter((c) => c.semType === SEMTYPE.INTENSITY && c.name.startsWith('log2('))
    .map((c) => c.name);

  const seed = seedAnnotationDialogInputs(df, intensityColNames);

  const intensityOnly = (c: DG.Column) => intensityColNames.includes(c.name);
  // A Report with many conditions: pick each group by condition instead of finding its runs by hand.
  const conditions = reportConditions(df, intensityColNames);
  const conditionOf = (cols: string[]): string | null => [...conditions].find(([, c]) =>
    c.length === cols.length && c.every((name) => cols.includes(name)))?.[0] ?? null;
  showU2Dialog('Annotate Experiment', 'annotateExperiment', () => {
    const conditionInput = (label: string, name: TextInput, cols: ColumnsInput) =>
      new ChoiceInput({
        label, items: [...conditions.keys()], value: conditionOf(cols.peek()), nullable: true,
        tooltipText: 'Fills the group with the runs of this condition (R.Condition)',
        onInput: (condition) => {
          if (condition === null)
            return;
          name.value = condition;
          cols.value = conditions.get(condition)!;
        },
      });

    const group1Name = new TextInput({label: 'Group 1 Name', value: seed.group1Name});
    const group1Cols = columnsInput('Group 1', df, {filter: intensityOnly, value: seed.group1Cols.map((c) => c.name),
      onInput: (cols) => {if (group1Condition) group1Condition.value = conditionOf(cols);}});
    const group2Name = new TextInput({label: 'Group 2 Name', value: seed.group2Name});
    const group2Cols = columnsInput('Group 2', df, {filter: intensityOnly, value: seed.group2Cols.map((c) => c.name),
      onInput: (cols) => {if (group2Condition) group2Condition.value = conditionOf(cols);}});
    const group1Condition = conditions.size > 0 ? conditionInput('Group 1 Condition', group1Name, group1Cols) : null;
    const group2Condition = conditions.size > 0 ? conditionInput('Group 2 Condition', group2Name, group2Cols) : null;
    // Phase 16 D-01: two new optional run-identity inputs. Tooltips come VERBATIM from UI-SPEC.
    const instrumentInput = new TextInput({
      label: 'Instrument',
      value: seed.instrumentId ?? '',
      tooltipText: 'Free-text identifier for the instrument that ran this analysis (e.g. QExactive-01). ' +
        'Used to group runs in the SPC dashboard.',
    });
    const seededDate = seed.acquisitionDatetime ? new Date(seed.acquisitionDatetime) : null;
    const datetimeInput = new DateTimeInput({
      label: 'Acquisition datetime',
      value: seededDate && !isNaN(seededDate.getTime()) ? seededDate : null,
      tooltipText: 'When the samples were acquired on the instrument. ' +
        'Used to order runs on the SPC trend chart — not the file-import time.',
    });
    // Organism: persisted choice, else auto-detected from the data's organism
    // column, else human. Sets proteomics.organism early so enrichment and the
    // subcellular-location fetch narrow to the right species (not always human).
    const organismInput = new ChoiceInput({
      label: 'Organism',
      value: organismDisplayForCode(getOrganism(df) ?? detectOrganismCode(df)) ?? 'Homo sapiens (Human)',
      items: ORGANISM_LIST.map((o) => o.display),
      nullable: false,
      tooltipText: 'Species for enrichment (g:Profiler) and UniProt subcellular-location ' +
        'lookup. Auto-detected from the data when available.',
    });

    const form = new Form();
    if (group1Condition)
      form.add(group1Condition);
    form.add(group1Name).add(group1Cols);
    if (group2Condition)
      form.add(group2Condition);
    form.add(group2Name).add(group2Cols)
      .add(organismInput).add(instrumentInput).add(datetimeInput);

    const problem = computed(() => group1Cols.value.length === 0 || group2Cols.value.length === 0 ?
      'Select at least one column per group' : null);
    return {form, onOK: () => {
      const g1 = group1Cols.peek();
      const g2 = group2Cols.peek();
      const instrumentValue = instrumentInput.peek().trim();
      const isoDatetime = datetimeInput.peek()?.toISOString() ?? '';
      applyAnnotation(df, {
        group1: {name: group1Name.peek(), columns: [...g1]},
        group2: {name: group2Name.peek(), columns: [...g2]},
        organism: organismCodeForDisplay(organismInput.peek() ?? undefined),
        runMeta: (instrumentValue.length > 0 || isoDatetime.length > 0) ?
          {instrument_id: instrumentValue, acquisition_datetime: isoDatetime} :
          undefined,
      });
      grok.shell.info(`Groups assigned: ${g1.length} + ${g2.length} samples`);
      return true;
    }, problem};
  });
}

/** Programmatic Annotate Experiment OK-path. Used by Plan 16-01's
 *  `SPC:annotation_dialog_persists_run_meta` test and by the dialog above to
 *  share the persist-on-OK flow. setGroups + setRunMeta in lockstep so the
 *  test never has to instantiate a real dialog. */
export function applyAnnotation(
  df: DG.DataFrame,
  payload: {
    group1: GroupAssignment['group1'];
    group2: GroupAssignment['group2'];
    organism?: string;
    runMeta?: RunMeta;
  },
): void {
  setGroups(df, {group1: payload.group1, group2: payload.group2});
  if (payload.organism) setOrganism(df, payload.organism);
  if (payload.runMeta) setRunMeta(df, payload.runMeta);
}
