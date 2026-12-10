import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';

import {RDModule} from '@datagrok-libraries/chem-meta/src/rdkit-api';

/** The module of Chem's chemical engine in effect, RDKit.js's shape (`Chem:getChemModule`): Crux's in Crux mode (the
 * default; Chem waits for it to load, and gives RDKit's if it fails to), RDKit's in RDKit mode. Crux's module recovers
 * from a wasm trap by itself, so its molecules may be kept across calls; delete them as RDKit.js's. */
export async function getChemModule(): Promise<RDModule> {
  const funcList = DG.Func.find({package: 'Chem', name: 'getChemModule'});
  if (funcList.length === 0)
    throw new Error('Package "Chem" must be installed for getChemModule.');

  const res: RDModule = (await funcList[0].prepare().call()).getOutputParamValue() as RDModule;
  return res;
}

/** @deprecated RDKit's module in both engine modes: use {@link getChemModule}, the module of the engine in effect.
 * Nothing in this repository calls it any more; kept for packages outside it that import it. */
export async function getRdKitModule(): Promise<RDModule> {
  const funcList = DG.Func.find({package: 'Chem', name: 'getRdKitModule'});
  if (funcList.length === 0)
    throw new Error('Package "Chem" must be installed for getRdKitModule.');

  const res: RDModule = (await funcList[0].prepare().call()).getOutputParamValue() as RDModule;
  return res;
}
