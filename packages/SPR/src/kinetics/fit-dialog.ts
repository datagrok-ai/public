import {
  BoolInput, ChoiceInput, Dialog, Form, MultiChoiceInput, NumberInput, TextInput, computed,
} from '@datagrok-libraries/u2';

import {formatInjections, parseInjections, windowProblem} from './injection-window';
import {
  CycleSeries, FIT_REGIONS, FitRegion, InjectionWindow, KINETIC_MODELS, KineticModel, KineticsOptions,
} from './types';

const items = (o: Record<string, string>) => Object.entries(o).map(([value, label]) => ({value, label}));

/**
 * The Fit Kinetics dialog: model, fitted phases, Rmax sharing, the injection window and the
 * cycles left out. `onOK` gets the options; the dialog stays open while they cannot be fitted
 * and says why above the buttons.
 */
export function showFitDialog(
  cycles: CycleSeries[], current: KineticsOptions, onOK: (options: KineticsOptions) => void,
): Dialog {
  // every control built here goes with the dialog
  const dialog = new Dialog('Fit Kinetics', {name: 'fitKinetics'});
  return dialog.build(() => fillFitDialog(dialog, cycles, current, onOK)).show();
}

function fillFitDialog(
  dialog: Dialog, cycles: CycleSeries[], current: KineticsOptions, onOK: (options: KineticsOptions) => void,
): Dialog {
  const model = new ChoiceInput({label: 'Model', name: 'model', items: items(KINETIC_MODELS), value: current.model,
    tooltipText: 'The binding model fitted to all cycles of an analyte at once (pyKinGenie, on Crux)'});
  const region = new ChoiceInput({label: 'Fit', name: 'region', items: items(FIT_REGIONS), value: current.region,
    tooltipText: 'The phases of each cycle the fit uses'});
  // a single-cycle run's injections share one surface: one Rmax per analyte, never one per injection
  const steps = Math.max(0, ...cycles.map((c) => c.steps?.length ?? 0));
  const single = steps > 1;
  const sharedRmax = new BoolInput({label: 'Shared Rmax', name: 'sharedRmax', value: single || current.sharedRmax,
    disabled: single ? 'A single-cycle run fits one Rmax per analyte' : null,
    tooltipText: 'One Rmax for all cycles of an analyte, instead of one per cycle'});
  const ci95 = new BoolInput({label: '95% intervals', name: 'ci95', value: current.ci95,
    tooltipText: 'Asymmetric 95% confidence intervals of KD and kd (1:1 models, both phases)'});
  const subtractBlanks = new BoolInput({label: 'Subtract blanks', name: 'subtractBlanks',
    value: current.subtractBlanks, tooltipText: 'Double referencing: each cycle minus a buffer blank ' +
      '(zero concentration) of its analyte, the nearest one run before it'});
  const w = current.window;
  const start = new NumberInput({label: 'Injection start', name: 'injectionStart', value: w.start ?? undefined,
    nullable: true, postfix: 's', tooltipText: 'When the analyte injection starts, in the cycles\' time'});
  const end = new NumberInput({label: 'Injection end', name: 'injectionEnd', value: w.end ?? undefined,
    nullable: true, postfix: 's', tooltipText: 'When buffer replaces the analyte and dissociation starts'});
  const injections = new TextInput({label: 'Injections', name: 'injections',
    value: formatInjections(w.injections ?? []),
    tooltipText: `Start and end of each of the ${steps} injections, in the cycles' time: 395-582, 760-941, ...`});
  const dataEnd = new NumberInput({label: 'Data end', name: 'dataEnd', value: w.dataEnd ?? undefined,
    nullable: true, postfix: 's', tooltipText: 'Samples after this time (the regeneration) are not fitted; ' +
      'empty: to the end of each cycle'});
  const cycleItems = cycles.map((c) => String(c.cycle));
  const included = new MultiChoiceInput({label: 'Cycles', name: 'cycles', items: cycleItems,
    value: cycleItems.filter((c) => !current.excludedCycles.includes(Number(c))),
    showSummaryCheckbox: true,
    tooltipText: 'Cycles in the fit; blanks and cycles without a concentration stay out regardless'});

  const window = computed<InjectionWindow>(() => {
    const dataEndValue = dataEnd.value ?? null;
    if (!single)
      return {start: start.value ?? null, end: end.value ?? null, dataEnd: dataEndValue, source: 'user'};
    const list = parseInjections(injections.value);
    return {start: list?.[0]?.start ?? null, end: list?.[list.length - 1]?.end ?? null, dataEnd: dataEndValue,
      injections: list, source: 'user'};
  });
  const problem = computed(() => {
    const w = window.value;
    if (single && w.injections?.length !== steps)
      return `List the ${steps} injections as start-end pairs, one per concentration in the layout`;
    return windowProblem(w) ?? (included.value.length === 0 ? 'Choose at least one cycle' : null);
  });

  const form = new Form().add(model).add(region).add(sharedRmax).add(ci95).add(subtractBlanks);
  if (single)
    form.add(injections);
  else
    form.add(start).add(end);
  form.add(dataEnd).add(included);
  dialog.add(form);
  // shown in the footer and on OK itself, so a screen reader is told too
  dialog.okDisabled(problem, {footer: true});
  return dialog.onCancel(() => {}).onOK(() => {
    const keep = new Set(included.peek().map(Number));
    const w = window.peek();
    onOK({
      model: (model.peek() ?? 'one_to_one') as KineticModel,
      region: (region.peek() ?? 'association_dissociation') as FitRegion,
      sharedRmax: sharedRmax.peek(),
      ci95: ci95.peek(),
      subtractBlanks: subtractBlanks.peek(),
      window: {...w, source: sameWindow(w, current.window) ? current.window.source : 'user'},
      excludedCycles: cycles.map((c) => c.cycle).filter((c) => !keep.has(c)),
    });
  });
}

function sameWindow(a: InjectionWindow, b: InjectionWindow): boolean {
  return a.start === b.start && a.end === b.end && a.dataEnd === b.dataEnd &&
    formatInjections(a.injections ?? []) === formatInjections(b.injections ?? []);
}
