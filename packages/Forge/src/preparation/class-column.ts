import * as DG from 'datagrok-api/dg';

/** Marks the text copy of a classified integer target ({@link classColumnOf}). */
export const CLASS_COLUMN_TAG = '.forge-class-column';

/** The distinct non-empty values of an integer column [col]. */
export function intValuesOf(col: DG.Column): Set<number> {
  const raw = col.getRawData();
  const values = new Set<number>();
  for (let i = 0; i < col.length; i++) {
    if (raw[i] !== DG.INT_NULL)
      values.add(raw[i]);
  }
  return values;
}

/** The classes of an integer [target]: its distinct non-empty values, ascending by number. */
export function intClassesOf(target: DG.Column): number[] {
  return [...intValuesOf(target)].sort((a, b) => a - b);
}

/** The classes of an integer [target] as a text column of the same name: one category per distinct value, ascending
 * by number (`'2'` before `'10'`), `''` last for the empty cells. The one copy of a target a classification of an
 * integer column needs: the methods classify text columns. */
export function classColumnOf(target: DG.Column): DG.Column {
  const raw = target.getRawData();
  const sorted = intClassesOf(target);
  const indexOf = new Map(sorted.map((v, k) => [v, k]));
  const hasGaps = target.stats.missingValueCount > 0;
  const categories = [...sorted.map(String), ...(hasGaps ? [''] : [])];
  const indexes = new Int32Array(target.length);
  for (let i = 0; i < target.length; i++)
    indexes[i] = raw[i] === DG.INT_NULL ? sorted.length : indexOf.get(raw[i])!;
  const classes = DG.Column.fromIndexes(target.name, categories, indexes);
  classes.setTag(CLASS_COLUMN_TAG, 'true');
  return classes;
}

/** [col] is a class column of {@link classColumnOf} (or a clone of one: clones keep the tags). */
export function isClassColumn(col: DG.Column): boolean {
  return col.getTag(CLASS_COLUMN_TAG) === 'true';
}

/** The classes of [target], its empty category aside. */
export function classesOf(target: DG.Column): string[] {
  return target.categories.filter((c) => c !== '');
}

/** The two classes of a text or yes/no target, the positive one first: the first category, or for a class column the
 * larger value (1 of 0/1); null for any other target. */
export function twoClasses(target: DG.Column): [string, string] | null {
  if (!target.isCategorical)
    return null;
  const classes = classesOf(target);
  if (classes.length !== 2)
    return null;
  return isClassColumn(target) ? [classes[1], classes[0]] : [classes[0], classes[1]];
}

/** The positive class of [actual] when none is given: the first of its two classes ({@link twoClasses}), else its
 * first class. */
export function positiveClassOf(actual: DG.Column): string {
  return twoClasses(actual)?.[0] ?? classesOf(actual)[0];
}
