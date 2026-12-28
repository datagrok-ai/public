import * as DG from 'datagrok-api/dg';

import {callBinding} from '../crux/binding-service';
import {buildFitInput} from './fit-input';
import {KineticsResult, readKineticsResult} from './kinetics-result';
import {concentrationUnits, cyclesFromLongDf} from './long-df';
import {KineticsOptions} from './types';

export interface KineticsRun {
  result: KineticsResult;
  units: string;
  /** Wall time of the two Crux calls, ms. */
  ms: number;
}

/**
 * Fits a sensorgram long DF with Crux (`binding.fit_kinetics` for the parameters and their
 * intervals, `binding.fit_kinetics_curves` for the overlay), in the binding worker. Aborting `signal`
 * cancels it.
 */
export async function runKinetics(longDf: DG.DataFrame, options: KineticsOptions,
  signal?: AbortSignal): Promise<KineticsRun> {
  const units = concentrationUnits(longDf);
  const input = buildFitInput(cyclesFromLongDf(longDf), options.window, options.excludedCycles, units,
    options.subtractBlanks);
  if (!input.plans.some((p) => p.status === 'fitted'))
    throw new Error(noFittableCycles(input.plans.map((p) => p.status)));

  const params = {
    model: options.model,
    region: options.region,
    // pyKinGenie's unshared Rmax is one per injection in a single-cycle run
    shared_smax: options.sharedRmax || !!options.window.injections,
  };
  const t0 = performance.now();
  const fit = await callBinding('binding.fit_kinetics', input.table, {...params, ci95: options.ci95}, signal);
  const curves = await callBinding('binding.fit_kinetics_curves', input.table, {...params, ci95: false}, signal);
  const ms = performance.now() - t0;
  const result = readKineticsResult(fit, curves, input.plans, options.window, options.model, input.concentrationScale);
  return {result, units, ms};
}

function noFittableCycles(statuses: string[]): string {
  if (statuses.every((s) => s === 'no_concentration'))
    return 'No cycle has a concentration: attach a layout first';
  if (statuses.every((s) => s === 'no_data' || s === 'no_response' || s === 'no_concentration' || s === 'blank'))
    return 'No cycle has data in the injection window: check the injection start and end';
  return 'No cycle can be fitted';
}
