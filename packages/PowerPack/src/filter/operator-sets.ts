import * as DG from 'datagrok-api/dg';
import {Filters, OperatorRegistry} from '@datagrok-libraries/u2';
import type {FilterOperatorSet} from '@datagrok-libraries/u2';

/** The operator sets of the `meta.role: filterOperators` package functions (Chem's Molecule
 * operators): discovered, validated and registered once per page. */
export class OperatorSets {
  private static _discovery: Promise<void> | null = null;
  static done = false;

  static discover(): Promise<void> {
    return OperatorSets._discovery ??= OperatorSets._register()
      .catch((e: any) => console.warn(`Filter builder: operator discovery failed: ${e?.message ?? e}`))
      .finally(() => OperatorSets.done = true);
  }

  private static async _register(): Promise<void> {
    for (const f of DG.Func.find({meta: {role: 'filterOperators'}})) {
      try {
        const set: FilterOperatorSet = await f.apply();
        const problems = OperatorRegistry.checkSet(set);
        if (problems.length > 0)
          throw new Error(problems.join('; '));
        Filters.operators.registerSet(set);
      } catch (e: any) {
        console.warn(`Filter builder: operators from ${f.nqName} skipped: ${e?.message ?? e}`);
      }
    }
  }
}
