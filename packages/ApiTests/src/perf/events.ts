// The events a run writes, one JSON line each, and the seeded random numbers every part shares.
import {createWriteStream, WriteStream} from 'fs';

let out: WriteStream | null = null;

export function openEvents(file: string): void {
  out = createWriteStream(file, {flags: 'a'});
}

export function closeEvents(): Promise<void> {
  return new Promise((resolve) => out ? out.end(() => resolve()) : resolve());
}

export function emit(event: object): void {
  const line = JSON.stringify({time: Date.now(), ...event}) + '\n';
  if (out)
    out.write(line);
  else
    process.stdout.write(line);
}

/** mulberry32: small, fast, and the same everywhere for the same seed. */
export function seeded(seed: number): () => number {
  let a = seed >>> 0;
  return () => {
    a = (a + 0x6D2B79F5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}
