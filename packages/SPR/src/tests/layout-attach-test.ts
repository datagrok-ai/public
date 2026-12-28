import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import {category, test, expect} from '@datagrok-libraries/test/src/test';

import {parseX100Content} from '../parsers/x100-parser';
import {TAG_NAMES} from '../parsers/constants';
import {applyLayoutToDataFrame, markX100SensorgramDf} from '../layout-attach';
import {_package} from '../package-test';

const X100_MCK = 'demo-data/biacore-x100/FC2-1_MCK.csv';
const X100_MCK_LAYOUT = 'demo-data/biacore-x100/MCK_layout.xlsx';

/** Opens an X100 run the way the file viewer does, without the plots. */
function openRun(content: string, stem: string): {longDf: DG.DataFrame, wideDf: DG.DataFrame} {
  const {longDf, wideDf, cycleNumbers} = parseX100Content(content);
  longDf.name = `${stem} Sensorgram`;
  wideDf.name = `${stem} Wide`;
  markX100SensorgramDf(longDf, wideDf, cycleNumbers);
  grok.shell.addTableView(longDf);
  grok.shell.addTableView(wideDf);
  return {longDf, wideDf};
}

const hasLayout = (wideDf: DG.DataFrame): boolean =>
  wideDf.columns.toList().some((c) => !!c.getTag(TAG_NAMES.CONCENTRATION));

category('SPR: Layout attach', () => {
  test('A run opened twice: a layout goes to the wide table of its own import', async () => {
    const content = await _package.files.readAsText(X100_MCK);
    const layout = await _package.files.readAsBytes(X100_MCK_LAYOUT);
    // either import may be the one a lookup by name finds, so each gets its turn
    for (const target of [0, 1]) {
      const runs = [openRun(content, 'twice'), openRun(content, 'twice')];
      try {
        await applyLayoutToDataFrame(runs[target].longDf, layout, 'MCK_layout.xlsx');
        expect(hasLayout(runs[target].wideDf), true, `import ${target + 1} did not get its layout`);
        expect(hasLayout(runs[1 - target].wideDf), false, `the layout of import ${target + 1} went to the other one`);
      } finally {
        const dfs = runs.flatMap((r) => [r.longDf.id, r.wideDf.id]);
        for (const v of [...grok.shell.tableViews].filter((v) => dfs.includes(v.dataFrame.id)))
          v.close();
      }
    }
  });
});
