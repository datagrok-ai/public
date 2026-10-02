import * as grok from 'datagrok-api/grok';
import {withTimeout} from './async';

/** How long any R script call waits before the caller's client-side fallback
 * takes over. An R environment that cannot be built (e.g. the micromamba solve
 * is OOM-killed) leaves the call pending forever rather than throwing. */
export const R_TIMEOUT_MS = 120_000;

/** Calls a package R script, rejecting if it has not answered within `timeoutMs`.
 * Every R invocation goes through here so none of them can hang a dialog. */
export function callRScript<T>(
  name: string, params: {[key: string]: any}, timeoutMs: number = R_TIMEOUT_MS,
): Promise<T> {
  return withTimeout(grok.functions.call(name, params), timeoutMs,
    `${name} did not respond within ${Math.round(timeoutMs / 1000)} s`);
}
