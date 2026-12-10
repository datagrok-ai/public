import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import {category, expect, expectArray, test} from '@datagrok-libraries/test/src/test';
import {_package} from '../package-test';
import {DEMO_FRESHNESS_TAG, DEMO_GROUP_TAG, DEMO_SETTINGS, demoTable, openDemo} from '../demo';
import {PROPS} from '../model';
import {parseLines} from '../settings/column-lines';
import {freshnessDateColumn, freshnessTooltip} from '../cards/freshness';
import {VIEWER_TYPE} from './viewer-utils';

const csv = () => _package.files.readAsText('demo/compounds.csv');

/** The selected rows in table order: the cards a Cherry pick grid shows, first to last. */
const cards = (df: DG.DataFrame) => Array.from(df.selection.getSelectedIndexes()).sort((a, b) => a - b);

category('Demo data', () => {
  test('formats, colours and the demo\'s own tags: groups, and a result linked to its date; curve ids are text',
    async () => {
      const df = demoTable(await csv(), Date.now());
      expect(df.name, 'Compounds');
      expect(df.rowCount, 360);
      expect(df.col('Id')!.get(0).startsWith('CPD-'), true);
      expect(df.col('IC50 [nM]')!.getTag(DEMO_FRESHNESS_TAG), 'IC50');
      expect(freshnessDateColumn(df.col('IC50 [nM]')!, DEMO_FRESHNESS_TAG)?.name, 'IC50 Date');
      expectArray(['Id', 'IC50 [nM]', 'LogD', 'Species'].map((name) => df.col(name)!.getTag(DEMO_GROUP_TAG)),
        ['Compound', 'Potency', 'ADMET', 'In vivo']);
      expect(df.col('IC50 Curve ID')!.type, DG.COLUMN_TYPE.STRING);
      expect(df.col('pIC50')!.meta.format, '0.00');
      expect(df.col('Permeability')!.meta.colors.getType(), DG.COLOR_CODING_TYPE.CATEGORICAL);
    });

  test('the first four cards are fresh at any time of day, across daylight saving changes', async () => {
    const text = await csv();
    const instants = ['2026-12-09T00:30:00Z', '2026-12-09T12:00:00Z', '2026-12-09T23:59:00Z', '2027-03-28T00:30:00Z',
      '2027-04-04T00:30:00Z', '2027-10-31T00:30:00Z', '2027-06-15T13:00:00Z'];
    for (const instant of instants) {
      const now = Date.parse(instant);
      const df = demoTable(text, now);
      const dates = df.col('IC50 Date')!;
      const shown = cards(df);
      expect(shown.length, 12, instant);
      expectArray(shown.slice(0, 4).map((row) => freshnessTooltip(dates, row, now) !== null), [true, true, true, true]);
      let fresh = 0;
      for (let i = 0; i < df.rowCount; i++)
        fresh += freshnessTooltip(dates, i, now) === null ? 0 : 1;
      expect(fresh >= 10, true, `${instant}: ${fresh} IC50 results 0–7 days old`);
    }
  });

  test('opens a table view with the Datagrid viewer configured', async () => {
    const view = await openDemo(_package);
    try {
      const viewer = Array.from(view.viewers).find((v) => v.type === VIEWER_TYPE);
      expect(viewer != null, true, 'the Datagrid viewer is added');
      const lines = parseLines(viewer!.props.get(PROPS.columns))!;
      expect(lines.length, 11);
      expect(lines[2].columns.join(' | '), 'Cell IC50 [nM] | Cell IC50 Std Dev');
      expect(lines[2].label, 'Cell IC50 ± SD');
      expect(viewer!.props.get(PROPS.structureColumnName), DEMO_SETTINGS[PROPS.structureColumnName]);
      expect(viewer!.props.get(PROPS.freshnessTag), DEMO_FRESHNESS_TAG);
      expect(viewer!.props.get(PROPS.columnGroupTag), DEMO_GROUP_TAG);
    } finally {
      view.close();
      grok.shell.closeTable(view.dataFrame);
    }
  }, {timeout: 60000});
});
