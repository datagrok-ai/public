// Journeys: what one kind of user does in a session, a YAML file each in perf/journeys.
import {readdirSync, readFileSync} from 'fs';
import {basename, join} from 'path';
import {load} from 'js-yaml';
import type {Operation} from './operations';

export interface Step {
  /** The operation; with [oneOf], the first of them. */
  op: string;
  /** Instead of one operation, one of these each session, by weight: how a tab opens, say. */
  oneOf?: {op: string; weight: number}[];
  /** Times in a row. */
  repeat: number;
  /** The chance the step happens in a session, from 0 to 1. */
  chance: number;
  /** Seconds before the step, on average; the journey's when not given. */
  think?: number;
}

export interface Journey {
  name: string;
  description: string;
  /** How often a session is this journey, relative to the other journeys' weights. Each session picks again, so a
   * long journey holds more of the users at a time than its weight says. */
  weight: number;
  /** Seconds between steps, on average. */
  think: number;
  steps: Step[];
  file: string;
}

export function loadJourneys(dir: string, names: string, ops: Operation[]): Journey[] {
  const files = readdirSync(dir).filter((f) => f.endsWith('.yaml')).sort();
  const all = files.map((f) => parse(join(dir, f), ops));
  if (names === 'all')
    return all;
  return names.split(',').map((n) => all.find((j) => j.name === n.trim()) ??
    fail(`no journey ${n} in ${dir}; there are ${all.map((j) => j.name).join(', ')}`));
}

function parse(file: string, ops: Operation[]): Journey {
  const y = load(readFileSync(file, 'utf8')) as any;
  const name = basename(file, '.yaml');
  const where = `journey ${name} (${file})`;
  if (!Array.isArray(y?.steps) || !y.steps.length)
    fail(`${where} has no steps`);
  const known = (op: string): string => ops.some((o) => o.name === op) ? op : fail(`${where}: no operation ${op}; grok-core perf catalog lists them`);
  const steps: Step[] = y.steps.map((s: any) => {
    const step = typeof s === 'string' ? {op: s} : s;
    const oneOf = Array.isArray(step.oneOf) ? step.oneOf.map((o: any) => typeof o === 'string' ? {op: known(o), weight: 1} :
      {op: known(o.op), weight: o.weight ?? 1}) : undefined;
    if (oneOf && !oneOf.length)
      fail(`${where}: oneOf is empty`);
    return {op: oneOf ? oneOf[0].op : known(step.op), ...(oneOf ? {oneOf} : {}), repeat: step.repeat ?? 1, chance: step.chance ?? 1, think: step.think};
  });
  return {name, description: y.description ?? '', weight: y.weight ?? 1, think: y.think ?? 5, steps, file};
}

function fail(message: string): never {
  throw new Error(message);
}

/** Every operation a step may run. */
export const stepOps = (step: Step): string[] => step.oneOf ? step.oneOf.map((o) => o.op) : [step.op];

/** The operation a step runs this time: with oneOf, one by weight. */
export function stepOp(step: Step, random: () => number): string {
  if (!step.oneOf)
    return step.op;
  let r = random() * step.oneOf.reduce((sum, o) => sum + o.weight, 0);
  for (const o of step.oneOf)
    if ((r -= o.weight) < 0)
      return o.op;
  return step.oneOf[step.oneOf.length - 1].op;
}

/** A journey, with the chance of its weight. */
export function pick(journeys: Journey[], random: () => number): Journey {
  const total = journeys.reduce((sum, j) => sum + j.weight, 0);
  let r = random() * total;
  for (const j of journeys)
    if ((r -= j.weight) < 0)
      return j;
  return journeys[journeys.length - 1];
}

/** Exponential, so pauses vary as people's do, with [seconds] on average; capped at 4 times that. */
export function thinkMs(seconds: number, random: () => number): number {
  return Math.min(4 * seconds, -Math.log(1 - random()) * seconds) * 1000;
}
