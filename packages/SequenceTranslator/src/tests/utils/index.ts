import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';

import {DEFAULT_FORMATS} from '../../apps/common/model/const';
import {ITranslationHelper} from '../../types';

export class OligoToolkitTestPackage extends DG.Package {
  async getTranslationHelper(): Promise<ITranslationHelper> {
    return (await grok.functions.call(`${this.name}:getTranslationHelper`)) as ITranslationHelper;
  }
}

/** The InChIKey of a molecule by Chem's engine in effect (`Chem:getInchiKeys`, "InChI Keys": Crux's InChI input to the
 * InChI library in Crux mode, RDKit in RDKit mode): Chem's module has no InChI of its own under Crux (`get_inchi`
 * throws). */
export async function inchiKeyOf(molecule: string): Promise<string> {
  const col = DG.Column.fromStrings('molecule', [molecule]);
  col.semType = DG.SEMTYPE.MOLECULE;
  const keys: DG.Column = await grok.functions.call('Chem:getInchiKeys', {molecules: col});
  return keys.get(0);
}

export function getHelm(strand: string, format: string, th: ITranslationHelper): string {
  return th.createFormatConverter(strand, format).convertTo(DEFAULT_FORMATS.HELM);
}

export function getFormat(helm: string, format: string, th: ITranslationHelper): string {
  return th.createFormatConverter(helm, DEFAULT_FORMATS.HELM).convertTo(format);
}
