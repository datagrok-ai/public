/** Windows resets the GPU when one submission runs longer than 2 s (DXGI_ERROR_DEVICE_HUNG), and the browser's
 * WebGPU then stays lost until it restarts. A long computation therefore goes to the GPU in submissions sized by
 * their measured time, aiming at this, half the 200 ms each may take, so that one judged too big stays under it. */
export const TARGET_SUBMIT_MS = 100;

/** The work of the next submission, from the work and time of the last one, which did `doneWork` of the planned
 * `work`: down in proportion when it ran over the target, up in proportion when a whole one ran under (at most
 * double, in case time grows faster than work). The shorter last piece of a range says little of the speed, so
 * under the target it changes nothing. */
export function nextSubmitWork(work: number, doneWork: number, ms: number, whole: boolean,
  targetMs: number = TARGET_SUBMIT_MS): number {
  if (ms > targetMs)
    return Math.max(1, Math.floor(doneWork * targetMs / ms));
  if (!whole)
    return work;
  return Math.max(work, Math.min(2 * work, Math.floor(doneWork * targetMs / Math.max(ms, 0.001))));
}
