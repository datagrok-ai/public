import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';

import {DEFAULT_FORMATS} from '../../apps/common/model/const';
import {ITranslationHelper} from '../../types';
import {expect} from '@datagrok-libraries/test/src/test';

export class OligoToolkitTestPackage extends DG.Package {
  async getTranslationHelper(): Promise<ITranslationHelper> {
    return (await grok.functions.call(`${this.name}:getTranslationHelper`)) as ITranslationHelper;
  }
}

export function getHelm(strand: string, format: string, th: ITranslationHelper): string {
  return th.createFormatConverter(strand, format).convertTo(DEFAULT_FORMATS.HELM);
}

export function getFormat(helm: string, format: string, th: ITranslationHelper): string {
  return th.createFormatConverter(helm, DEFAULT_FORMATS.HELM).convertTo(format);
}

/** Opens table [prefix]-a, replaces it in its view so it leaves the workspace unclosed, then closes another table:
 * the open app's table input must not bring [prefix]-a back. */
export function orphanATableAndCloseAnother(prefix: string): void {
  const table = (name: string): DG.DataFrame => {
    const df = DG.DataFrame.fromColumns([DG.Column.fromStrings('Sequence', ['AUGC'])]);
    df.name = `${prefix}-${name}`;
    return df;
  };
  const a = table('a');
  const view = grok.shell.addTableView(a);
  const closed = grok.shell.addTable(table('c'));
  view.dataFrame = table('b');
  expect(grok.shell.tableNames.includes(a.name), false);

  grok.shell.closeTable(closed);
  expect(grok.shell.tableNames.includes(a.name), false);
}
