import * as grok from 'datagrok-api/grok';

/** How long an R script may take before the caller falls back to its client-side method. */
export const R_CALL_TIMEOUT_MS = 3 * 60 * 1000;

/** An R script that didn't answer in time: the server isn't dispatching R, so other R calls will hang too. */
export class RScriptTimeoutError extends Error {}

/** Calls a server-side R script, rejecting if it hasn't returned within `timeoutMs`.
 * A server that can't dispatch R (no message queue, no scripting service) may never answer,
 * so every R call needs a bound to reach its fallback. The server-side run isn't cancelled. */
export async function callRScript<T>(name: string, params: {[key: string]: any},
  timeoutMs: number = R_CALL_TIMEOUT_MS): Promise<T> {
  let timer: ReturnType<typeof setTimeout> | undefined;
  const timeout = new Promise<never>((_, reject) => {
    const seconds = Math.round(timeoutMs / 1000);
    timer = setTimeout(() => reject(new RScriptTimeoutError(`${name} did not respond within ${seconds} s`)), timeoutMs);
  });
  try {
    return await Promise.race([grok.functions.call(name, params) as Promise<T>, timeout]);
  } finally {
    clearTimeout(timer);
  }
}
