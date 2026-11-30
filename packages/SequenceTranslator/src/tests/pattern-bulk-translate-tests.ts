import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';

import $ from 'cash-dom';
import {after, category, expect, test, waitUntil} from '@datagrok-libraries/test/src/test';
import {bulkTranslate} from '../apps/pattern/model/translator';
import {EventBus} from '../apps/pattern/model/event-bus';
import {orphanATableAndCloseAnother} from './utils';

async function openPattern(): Promise<DG.ViewBase> {
  const view: DG.ViewBase = await grok.functions.call('SequenceTranslator:oligoPatternApp');
  grok.shell.addView(view);
  await waitUntil(() => $(view.root).find('label').filter((_, e) => e.textContent?.trim() === 'Tables').length > 0,
    'the bulk-convert table input did not appear', 10000);
  return view;
}

category('Pattern: Bulk translate', () => {
  after(async () => {
    grok.shell.closeAll();
  });

  test('Convert twice adds a column with an unused name', async () => {
    const df = DG.DataFrame.fromColumns([
      DG.Column.fromStrings('ID', ['1', '2']),
      DG.Column.fromStrings('Sense', ['', '']),
    ]);
    const eventBus = {
      getTableSelection: () => df,
      isAntisenseStrandActive: () => false,
      getSelectedStrandColumn: (strand: string) => strand === 'SS' ? 'Sense' : null,
      getSelectedIdColumn: () => 'ID',
      getPatternName: () => 'Pattern',
      getNucleotideSequences: () => ({SS: [], AS: []}),
      getTerminalModifications: () => ({SS: {'5\'': '', '3\'': ''}, AS: {'5\'': '', '3\'': ''}}),
      getPhosphorothioateLinkageFlags: () => ({SS: [false], AS: [false]}),
    } as unknown as EventBus;

    bulkTranslate(eventBus);
    bulkTranslate(eventBus);

    expect(df.columns.names().join(','), 'ID,Sense,Pattern(Sense),Pattern(Sense) (2)');
  });

  test('Closing a table does not reopen a table that left the workspace', async () => {
    await openPattern();
    orphanATableAndCloseAnother('pattern-orphan');
  });

  test('A closed Pattern app no longer follows the tables opened after it', async () => {
    const view = await openPattern();
    const root = view.root;
    view.close();
    const df = DG.DataFrame.fromColumns([DG.Column.fromStrings('Sequence', ['AUGC'])]);
    df.name = 'pattern-after-close';
    const added = new Promise<void>((resolve) => {
      const sub = grok.events.onTableAdded.subscribe(() => {
        sub.unsubscribe();
        resolve();
      });
    });
    grok.shell.addTableView(df);
    await added;
    const offered = Array.from(root.querySelectorAll('option')).map((o) => o.text);
    expect(offered.includes('pattern-after-close'), false);
  });
});
