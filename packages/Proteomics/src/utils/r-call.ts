import * as grok from 'datagrok-api/grok';

/** How long an R script may take before the caller falls back to its client-side method. */
export const R_CALL_TIMEOUT_MS = 3 * 60 * 1000;

/** Calls a server-side R script, rejecting if it hasn't returned within `timeoutMs`.
 * A server that can't dispatch R (no message queue, no scripting service) may never answer,
 * so every R call needs a bound to reach its fallback. The server-side run isn't cancelled. */
export async function callRScript<T>(name: string, params: {[key: string]: any},
  timeoutMs: number = R_CALL_TIMEOUT_MS): Promise<T> {
  let timer: ReturnType<typeof setTimeout> | undefined;
  const timeout = new Promise<never>((_, reject) => {
    const seconds = Math.round(timeoutMs / 1000);
    timer = setTimeout(() => reject(new Error(`${name} did not respond within ${seconds} s`)), timeoutMs);
  });
  try {
    return await Promise.race([grok.functions.call(name, params) as Promise<T>, timeout]);
  } finally {
    clearTimeout(timer);
  }
}
