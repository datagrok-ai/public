import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';

import {before, category, expect, test, tests} from '@datagrok-libraries/test/src/test';

/** Chem's test hook: `held` true makes Crux count as still loading (the engine in effect is RDKit, as between Chem's
 * init and Crux's load), false ends it. */
const HOLD = 'setCruxLoadHeldForTests';

/** What `f` gives while Crux counts as still loading, and what it gives after. */
async function beforeAndAfterCrux<T>(f: () => T): Promise<[T, T]> {
  await grok.functions.call(`Chem:${HOLD}`, {held: true});
  let before: T;
  try {
    before = f();
  } finally {
    await grok.functions.call(`Chem:${HOLD}`, {held: false});
  }
  return [before, f()];
}

const CAT = 'Chem calls before Crux loads';

/** Bio's synchronous calls into Chem taken before Crux has loaded (Bio's init now waits for it, but a call may come
 * sooner): no throw, and the same answer class as after. */
category(CAT, () => {
  let canonical: (s: string) => string;

  before(async () => {
    if (DG.Func.find({package: 'Chem', name: HOLD}).length === 0) {
      for (const t of tests[CAT].tests!)
        t.options!.skipReason ??= `Chem has no ${HOLD} test hook yet`;
    }
    const chemModule = await grok.functions.call('Chem:getChemModule');
    canonical = (s: string) => {
      const mol = s ? chemModule.get_mol(s) : null;
      try {
        return mol ? mol.get_smiles() : `unread: ${s}`;
      } finally {
        mol?.delete();
      }
    };
  });

  /** `convert` before and after Crux loads: no throw, a string, and the same answer class (a molecule, or the same
   * unreadable value). The molecule itself may differ where RDKit.js 2024.09 and Crux (RDKit 2026.03) write it
   * differently (a `*` left unlabelled in a CXSMILES whose `$` labels name other atoms is written by 2026.03 as `R`
   * with an `M  ALS` "not H" list, read back as `[H]`, as Python RDKit 2026.03.6 does): such differences are logged,
   * not failed. */
  async function sameConversions(cases: [string, DG.chem.Notation, DG.chem.Notation][],
    convert: (s: string, from: DG.chem.Notation, to: DG.chem.Notation) => string): Promise<void> {
    const answerClass = (s: string) => s === 'MALFORMED_INPUT_VALUE' || canonical(s).startsWith('unread: ') ?
      'unreadable' : 'molecule';
    for (const [s, from, to] of cases) {
      const [early, late] = await beforeAndAfterCrux(() => convert(s, from, to));
      const what = `${from} to ${to} of ${s.split('\n')[0] || s.slice(0, 40)}`;
      expect(typeof early, 'string', what);
      expect(answerClass(early), answerClass(late), what);
      if (canonical(early) !== canonical(late))
        console.warn(`${CAT}: ${what}: ${canonical(early)} before Crux loads, ${canonical(late)} after`);
    }
  }

  /** `grok.chem.checkSmiles` before and after Crux loads: no throw, the same answer. */
  async function sameChecks(values: string[]): Promise<void> {
    for (const s of values) {
      const [early, late] = await beforeAndAfterCrux(() => grok.chem.checkSmiles(s));
      expect(early, late, `checkSmiles of ${s}`);
    }
  }

  test('grok.chem.convert: inline-SMILES monomers, the monomer manager and editor, Smiles to Monomer', async () => {
    const monomers = ['C[C@H](N[*:1])C([*:2])=O', 'O=C([*:2])[C@@H]1CCCN1[*:1]', '[*:1]N[C@@H](Cc1ccccc1)C([*:2])=O',
      'C[C@H](N*)C(*)=O |$;;;_R1;;_R2;$|', 'OC(=O)CC[C@H](N[*:1])C([*:2])=O', 'not a molecule'];
    const cases: [string, DG.chem.Notation, DG.chem.Notation][] = [];
    for (const m of monomers) {
      cases.push([m, DG.chem.Notation.Unknown, DG.chem.Notation.Smiles]);
      cases.push([m, DG.chem.Notation.Smiles, DG.chem.Notation.MolBlock]);
    }
    await sameConversions(cases, (s, from, to) => grok.chem.convert(s, from, to));
  });

  test('grok.chem.checkSmiles: the monomer editor and manager', async () => {
    await sameChecks(['C[C@H](N[*:1])C([*:2])=O', 'O=C([*:2])[C@@H]1CCCN1[*:1]', 'c1cc[nH]c1', 'C1CC', 'xyz', '']);
  });
});
