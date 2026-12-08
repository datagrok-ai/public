import * as DG from 'datagrok-api/dg';
import type {TrainingRequest, TrainingResult} from './train-model';

/** Why a key's value is or is not kept: `kept`; `large` (over the limit of one entry) and `released` (to stay within
 * the limits) are not. */
export type KeptStatus = 'kept' | 'large' | 'released';

export interface KeptLimits {
  /** The bytes all kept values may take together. */
  budgetBytes: number;
  /** The bytes one value may take. */
  maxEntryBytes: number;
  /** The values kept at most. */
  maxCount: number;
}

/** The owner of keys: a value is never released while one of its keys is protected. */
export interface KeptOwner<K> {
  isProtected(key: K): boolean;
}

const MIB = 2 ** 20;
const MAX_KEPT = 20;
const MIB_PER_GIB = 32;
const MIN_BUDGET = 128 * MIB;
const MAX_BUDGET = 512 * MIB;
const DEFAULT_BUDGET = 256 * MIB;

interface Entry<K, V> {
  value: V;
  bytes: number;
  costMs: number;
  priority: number;
  owner: KeptOwner<K>;
}

/** Values kept under keys within a byte budget and a count cap; past the limits the unprotected value cheapest to make
 * again goes first (GreedyDual: a value's priority is the inflation at its last use plus its cost; releasing a value
 * raises the inflation to its priority). */
export class KeptModels<K extends object, V extends object> {
  private readonly entries = new Map<K, Entry<K, V>>();
  private readonly statuses = new Map<K, {status: KeptStatus; owner: KeptOwner<K>}>();
  private inflation = 0;
  private bytes = 0;

  constructor(public limits: KeptLimits) {}

  get totalBytes(): number {
    return this.bytes;
  }

  /** Keeps [value] under [key] unless it is large; may release other values, or [value] itself, to stay within the
   * limits. Returns [key]'s status. */
  keep(key: K, value: V, {bytes, costMs}: {bytes: number; costMs: number}, owner: KeptOwner<K>): KeptStatus {
    this.forget(key);
    if (bytes > this.limits.maxEntryBytes) {
      this.statuses.set(key, {status: 'large', owner});
      return 'large';
    }
    this.entries.set(key, {value, bytes, costMs, priority: this.inflation + costMs, owner});
    this.bytes += bytes;
    this.evict();
    return this.entries.has(key) ? 'kept' : 'released';
  }

  /** The value kept under [key]; a hit makes it as recent as a new one. */
  get(key: K): V | undefined {
    const entry = this.entries.get(key);
    if (entry !== undefined)
      entry.priority = this.inflation + entry.costMs;
    return entry?.value;
  }

  /** [key]'s status; undefined for a key never offered or released by its owner. */
  status(key: K): KeptStatus | undefined {
    return this.entries.has(key) ? 'kept' : this.statuses.get(key)?.status;
  }

  /** Forgets [keys] and their values. */
  release(...keys: K[]): void {
    for (const key of keys)
      this.forget(key);
  }

  /** Forgets every key of [owner]. */
  releaseOwner(owner: KeptOwner<K>): void {
    this.release(...[...this.statuses, ...this.entries].filter(([, s]) => s.owner === owner).map(([key]) => key));
  }

  /** Releases every value no owner protects: the browser ran low on memory. Returns how many values went. */
  releaseUnprotected(): number {
    const victims = [...this.entries].filter(([key, entry]) => !entry.owner.isProtected(key));
    for (const [key, entry] of victims)
      this.drop(key, entry);
    return victims.length;
  }

  /** While over the limits, releases the unprotected value of the lowest priority, the oldest of equal ones. */
  private evict(): void {
    const {budgetBytes, maxCount} = this.limits;
    while (this.bytes > budgetBytes || this.entries.size > maxCount) {
      let victim: [K, Entry<K, V>] | undefined;
      for (const [key, entry] of this.entries) {
        if ((victim === undefined || entry.priority < victim[1].priority) && !entry.owner.isProtected(key))
          victim = [key, entry];
      }
      if (victim === undefined)
        return;
      this.inflation = victim[1].priority;
      this.drop(...victim);
    }
  }

  private drop(key: K, entry: Entry<K, V>): void {
    this.entries.delete(key);
    this.bytes -= entry.bytes;
    this.statuses.set(key, {status: 'released', owner: entry.owner});
  }

  /** Removes [key], its value and its status. */
  private forget(key: K): void {
    this.statuses.delete(key);
    const entry = this.entries.get(key);
    if (entry === undefined)
      return;
    this.entries.delete(key);
    this.bytes -= entry.bytes;
  }
}

/** The limits for a device of [deviceMemoryGiB] (as the browser reports it): 32 MiB per GiB within 128-512 MiB, 256 MiB
 * when unknown; one value at most half of it, 20 values. */
export function keptLimits(deviceMemoryGiB?: number): KeptLimits {
  const budgetBytes = deviceMemoryGiB === undefined ? DEFAULT_BUDGET :
    Math.min(MAX_BUDGET, Math.max(MIN_BUDGET, deviceMemoryGiB * MIB_PER_GIB * MIB));
  return {budgetBytes, maxEntryBytes: budgetBytes / 2, maxCount: MAX_KEPT};
}

/** The bytes a kept training holds: the model file, each column of [result] and [request] once, but the columns of
 * [table] (the user's own, shared), and the kept rows' bits. */
export function trainingBytes(result: TrainingResult, request: TrainingRequest, table: DG.DataFrame): number {
  const {outOfFold, test, probabilities} = result;
  const {prepared, holdOut} = request;
  const all = [result.prediction, result.actual, outOfFold.prediction,
    ...(outOfFold.probabilities?.columns ?? []), ...(probabilities?.columns ?? []),
    ...(test === undefined ? [] : [test.actual, test.prediction, ...(test.probabilities?.columns ?? [])]),
    ...request.features, request.target, ...prepared.columns, prepared.target,
    ...(holdOut === undefined ? [] : [...holdOut.columns, holdOut.target])];
  // By the Dart column: a JS wrapper is not guaranteed to be the same object.
  const columns = new Map<unknown, DG.Column>(all.map((c) => [c.dart, c]));
  for (const column of table.columns.toList())
    columns.delete(column.dart);
  let bytes = result.blob.byteLength + (request.keptRows?.length ?? 0) / 8;
  for (const column of columns.values())
    bytes += columnBytes(column);
  return bytes;
}

function columnBytes(column: DG.Column): number {
  // Bigint columns have no raw buffer.
  if (column.type === DG.COLUMN_TYPE.BIG_INT)
    return 0;
  const data = column.getRawData().byteLength;
  return column.type === DG.COLUMN_TYPE.STRING ?
    data + 2 * column.categories.reduce((sum, category) => sum + category.length, 0) : data;
}

/** Whether [e] says the browser ran out of memory: a `RangeError` of an allocation or an array length, or any error
 * or text of out of memory or an allocation size overflow; a stack overflow is not. */
export function isMemoryError(e: unknown): boolean {
  if (e instanceof RangeError && /allocation|array length/i.test(e.message))
    return true;
  const message = e instanceof Error ? e.message : typeof e === 'string' ? e : '';
  return /out of memory|allocation size overflow/i.test(message);
}
