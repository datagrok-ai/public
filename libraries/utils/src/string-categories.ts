import * as DG from 'datagrok-api/dg';

// A string column's categories (its distinct values, sorted) read one at a time, without creating every string:
// DG.StringColumn's getCategory, categoryCount and getCategoryIndex where the column has them, Column.categories
// otherwise. Platforms without DG.StringColumn, virtual string columns (addNewVirtual) and non-string categorical
// columns are plain DG.Column. DG.StringColumn is not named here: older datagrok-api versions do not have it.

/** Reads a column's categories; the column must not change while it is used. */
export interface CategoryReader {
  /** The number of categories, as `col.categories.length`. */
  readonly count: number;
  /** Category [i], as `col.categories[i]`. */
  get(i: number): string;
  /** The index of [value] among the categories, as `col.categories.indexOf(value)`: -1 when absent. */
  indexOf(value: string): number;
}

interface StringColumnCategories {
  readonly categoryCount: number;
  getCategory(i: number): string;
  getCategoryIndex(value: string): number;
}

export function categoryReader(col: DG.Column): CategoryReader {
  const s = col as unknown as Partial<StringColumnCategories>;
  if (typeof s.getCategoryIndex === 'function') {
    const c = s as StringColumnCategories;
    return {
      get count() {return c.categoryCount;},
      get: (i) => c.getCategory(i),
      indexOf: (value) => c.getCategoryIndex(value),
    };
  }
  let cats: string[] | null = null;
  const all = (): string[] => cats ??= col.categories;
  return {
    get count() {return all().length;},
    get: (i) => all()[i],
    indexOf: (value) => all().indexOf(value),
  };
}

/** Category [i] of [col], as `col.categories[i]`. */
export function categoryOf(col: DG.Column, i: number): string {
  return categoryReader(col).get(i);
}

/** The number of [col]'s categories, as `col.categories.length`. */
export function categoryCount(col: DG.Column): number {
  return categoryReader(col).count;
}

/** The index of [value] among [col]'s categories, as `col.categories.indexOf(value)`: -1 when absent. */
export function categoryIndex(col: DG.Column, value: string): number {
  return categoryReader(col).indexOf(value);
}
