import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';

import {before, category, delay, expect, test, tests} from '@datagrok-libraries/test/src/test';
import {RDModule} from '@datagrok-libraries/chem-meta/src/rdkit-api';

import {enumeratorModule} from '../polytool/pt-chem-enum-engine';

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

/** SequenceTranslator's synchronous calls into Chem taken before Crux has loaded (its init waits for Helm's and Bio's,
 * which wait for Crux, but a call may come sooner): no throw, and the same answer class as after. */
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

  test('DG.chem.convert: the Translator\'s molecule, the monomer library handler, the rule editor', async () => {
    const molblock = DG.chem.convert('NC(Cc1ccccc1)C(=O)O', DG.chem.Notation.Smiles, DG.chem.Notation.MolBlock);
    const cases: [string, DG.chem.Notation, DG.chem.Notation][] = [
      [molblock, DG.chem.Notation.MolBlock, DG.chem.Notation.Smiles],
      ['[*:1]C(=O)[C@@H](N[*:2])CS[*:3]', DG.chem.Notation.Smiles, DG.chem.Notation.MolBlock],
      ['C(=O)[C@@H](N)CS[*:3]', DG.chem.Notation.Unknown, DG.chem.Notation.Smiles],
      ['[C:1](=O)[C@@H](N)CS', DG.chem.Notation.Unknown, DG.chem.Notation.Smiles],
      ['not a molecule', DG.chem.Notation.Unknown, DG.chem.Notation.Smiles],
    ];
    await sameConversions(cases, (s, from, to) => DG.chem.convert(s, from, to));
  });

  test('grok.chem.checkSmiles: the rule cards', async () => {
    await sameChecks(['[*:1]C(=O)[C@@H](N[*:2])CS[*:3]', 'C=CC[C@H](N[*:1])C([*:2])=O', 'c1cc[nH]c1', 'xyz', '']);
  });

  /** The Markush Enumerator's module (pt-chem-enum-engine.ts: Crux's in both engine modes) is asked for before Crux
   * has loaded: it waits for Crux, never giving the module in effect meanwhile, so the core keeps its E/Z. */
  test('the Markush Enumerator\'s module waits for Crux', async () => {
    if (DG.Func.find({package: 'Chem', name: 'getCruxModule'}).length === 0)
      return; // a Chem without Crux in both modes (before 2.1.0) has no getChemModule either: the enumerator throws
    await grok.functions.call(`Chem:${HOLD}`, {held: true});
    let pending: Promise<RDModule> | null = null;
    let settled = false;
    try {
      pending = enumeratorModule();
      pending.then(() => settled = true, () => settled = true);
      await delay(300);
      expect(settled, false, 'the module while Crux counts as loading');
    } finally {
      await grok.functions.call(`Chem:${HOLD}`, {held: false});
    }
    const mol = (await pending!).get_mol('[*:1]/C([*:2])=C(\\[*:3])[*:4]');
    try {
      expect(mol.get_smiles(), 'C(=C(/[*:3])[*:4])(/[*:1])[*:2]', 'the core by Crux, its E/Z kept');
    } finally {
      mol.delete();
    }
  });
});
