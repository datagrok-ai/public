import type * as _grok from 'datagrok-api/grok';
import type * as _DG from 'datagrok-api/dg';
declare let grok: typeof _grok, DG: typeof _DG;

import * as ui from 'datagrok-api/ui';

import {category, expect, settled, test} from '@datagrok-libraries/test/src/test';
import {withRestrictedUser} from './domain-lifecycle';

// DG.DomainFrameEditor — THE single writer of the '~state'/'~changes'/'~errors'
// service columns — and DG.Grid.attachEditor, its platform grid host. NONE of the
// tests is pure — an editor probes the registry and the caller's access on
// create, so every test below needs a live server with the apitests schema
// registered.
//
// Fixture: the package's own 'apitests.item' (sku required+unique, name,
// quantity int min 0). Every test inserts inside its try and deletes its rows in
// the finally with ONE filtered deleteWhere.
category('Dapi: domain frame editor', () => {
  const DomainFrameEditor = DG.DomainFrameEditor;
  type DomainFrameEditor = _DG.DomainFrameEditor;
  type DomainSaveResult = _DG.DomainSaveResult;
  const {SERVICE_COLUMNS, STATE_COLUMN, CHANGES_COLUMN, ERRORS_COLUMN, validateCellValue} = DG.DomainFrameEditor;
  const items = () => grok.dapi.domains.table('apitests.item');
  const stamp = () => `${Date.now()}-${Math.floor(Math.random() * 1e6)}`;

  /** Inserts [n] fixture rows sharing a sku prefix; resolves to their ids. */
  async function seed(prefix: string, n: number): Promise<string[]> {
    const rows = [];
    for (let i = 0; i < n; i++)
      rows.push({sku: `${prefix}-${i}`, name: `Item ${i}`, quantity: i});
    return (await items().insert(rows)).map((r) => r.id);
  }

  /** Drops every row of the fixture prefix (rows the test inserted AND rows a
   * save inserted through the editor). */
  async function cleanup(prefix: string): Promise<void> {
    try {
      await items().deleteWhere({property: 'sku', operator: 'like', value: `${prefix}%`});
    } catch (e) {
      console.error(`frame-editor fixture ${prefix} not cleaned up: ${e}`);
    }
  }

  /** An editor over exactly the rows of [prefix], oldest first. */
  async function editorFor(prefix: string): Promise<DomainFrameEditor> {
    return await DomainFrameEditor.create(items() as any, {query: specFor(prefix)});
  }

  const specFor = (prefix: string): any =>
    ({filter: {property: 'sku', operator: 'like', value: `${prefix}%`} as any, sort: 'sku'});

  /** {@link DomainFrameEditor.changeCount} recomputed from the frame state alone —
   * the running counter is incremental, and only a full recount proves it did not
   * drift (a stale per-row cache, a shifted row index). */
  function recount(editor: DomainFrameEditor): number {
    let n = 0;
    for (let row = 0; row < editor.dataFrame.rowCount; row++) {
      const state = editor.stateOf(row);
      n += state === 'new' || state === 'deleted' || state === 'restored'
        ? 1 : Object.keys(editor.changesOf(row)).length;
    }
    return n;
  }

  /** Asserts the counter against the recount at a named point. */
  function expectCounted(editor: DomainFrameEditor, where: string): void {
    expect(editor.changeCount, recount(editor),
      `the running change counter drifted from the frame state ${where}`);
  }

  test('service columns: attached, tagged, and absent from csv/binary exports', async () => {
    const prefix = `fe-cols-${stamp()}`;
    await seed(prefix, 2);
    try {
      const editor = await editorFor(prefix);
      const df = editor.dataFrame;
      for (const name of SERVICE_COLUMNS) {
        const col = df.columns.byName(name);
        expect(col != null, true, `${name} was not attached`);
        expect(col!.meta.includeInBinaryExport, false, `${name} is not excluded from binary export`);
        expect(col!.meta.includeInCsvExport, false, `${name} is not excluded from csv export`);
      }

      // A DIRTY frame is the interesting one: state present, and still invisible
      // to every writer that could persist or upload it.
      editor.setValue(0, 'name', 'Renamed');
      editor.addRow({sku: `${prefix}-new`, name: 'Added', quantity: 1});
      editor.markDeleted(1);
      expect(editor.isDirty, true, 'the editor did not go dirty');

      const csv = df.toCsv();
      for (const name of SERVICE_COLUMNS)
        expect(csv.includes(name), false, `${name} leaked into toCsv()`);

      const roundTrip = DG.DataFrame.fromByteArray(df.toByteArray());
      for (const name of SERVICE_COLUMNS)
        expect(roundTrip.columns.contains(name), false, `${name} leaked into toByteArray()`);
      // The data columns DID survive — otherwise the assertion above is vacuous.
      expect(roundTrip.columns.contains('sku'), true, 'the binary round trip lost the data columns');

      editor.detach();
    } finally {
      await cleanup(prefix);
    }
  });

  test('state transitions: edit, revert, re-edit, add, delete, undelete', async () => {
    const prefix = `fe-state-${stamp()}`;
    await seed(prefix, 2);
    try {
      const editor = await editorFor(prefix);
      const df = editor.dataFrame;
      const original = df.get('name', 0);

      editor.setValue(0, 'name', 'Edited once');
      expect(editor.stateOf(0), 'modified', 'the row did not become modified');
      expect(editor.isChanged(0, 'name'), true, 'the cell is not marked changed');
      expect(editor.changesOf(0)['name'], original, '~changes does not hold the ORIGINAL value');
      expect(editor.changeCount, 1, 'wrong change count after one edit');

      // Back to the original: the cell is clean again, and so is the row.
      editor.setValue(0, 'name', original);
      expect(editor.stateOf(0), '', 'reverting by hand left the row modified');
      expect(editor.isChanged(0, 'name'), false, 'reverting by hand left the cell marked');
      expect(editor.isDirty, false, 'the editor stayed dirty after a manual revert');

      // Re-edit, then revert through the editor.
      editor.setValue(0, 'name', 'Edited twice');
      expect(editor.changesOf(0)['name'], original, 'the second edit re-captured the wrong original');
      editor.revertCell(0, 'name');
      expect(df.get('name', 0), original, 'revertCell did not restore the value');
      expect(editor.stateOf(0), '', 'revertCell left the row modified');

      // An invalid value STAYS pending even at the original value, so its marker
      // survives (the platform's own in-grid semantics).
      editor.setValue(0, 'quantity', -5);
      expect(editor.errorOf(0, 'quantity')?.kind, 'error', 'a min violation was not marked');
      expect(editor.errorCount, 1, 'wrong blocking-error count');
      editor.revertCell(0, 'quantity');
      expect(editor.errorOf(0, 'quantity'), null, 'revertCell left the error marker');

      // New row.
      const added = editor.addRow({sku: `${prefix}-added`, name: 'Added'});
      expect(editor.stateOf(added), 'new', 'addRow did not mark the row new');
      expect(editor.isChanged(added, 'name'), true, 'every cell of a new row counts as changed');
      expectCounted(editor, 'after addRow');

      // Deleted rows stay in the frame and leave the filter.
      const rowsBefore = df.rowCount;
      editor.markDeleted(0);
      expect(df.rowCount, rowsBefore, 'markDeleted removed the row from the frame');
      expect(editor.stateOf(0), 'deleted', 'markDeleted did not set the state');
      expect(df.filter.get(0), false, 'a deleted row is still in the filter');
      expectCounted(editor, 'after markDeleted');
      editor.unmarkDeleted(0);
      expect(editor.stateOf(0), '', 'unmarkDeleted did not restore the state');
      expect(df.filter.get(0), true, 'unmarkDeleted did not bring the row back');
      expectCounted(editor, 'after unmarkDeleted');

      // discard() takes everything back to the loaded state.
      editor.discard();
      expect(editor.isDirty, false, 'discard left the editor dirty');
      expectCounted(editor, 'after discard');
      expect(df.rowCount, rowsBefore - 1, 'discard did not remove the new row');
      expect(df.get('name', 0), original, 'discard did not restore the cell');
      editor.detach();
    } finally {
      await cleanup(prefix);
    }
  });

  test('an added-then-deleted row resolves locally on save', async () => {
    const prefix = `fe-addel-${stamp()}`;
    await seed(prefix, 1);
    try {
      const editor = await editorFor(prefix);
      const df = editor.dataFrame;
      const rows = df.rowCount;
      // Alone in the batch: save() resolves clean with NO transaction — the row
      // never reached the server, so nothing may survive as pending state.
      editor.markDeleted(editor.addRow({sku: `${prefix}-gone`, name: 'Gone', quantity: 1}));
      expect(await editor.save(), true, 'save refused an add-then-delete-only batch');
      expect(df.rowCount, rows, 'the added-then-deleted row survived the save');
      expect(editor.isDirty, false, 'phantom pending state after the save');
      // Mixed with a real edit: exactly one op reaches the server.
      editor.markDeleted(editor.addRow({sku: `${prefix}-gone2`, name: 'Gone2', quantity: 1}));
      editor.setValue(0, 'name', 'Kept');
      const saved = await new Promise<DomainSaveResult>((resolve) => {
        const sub = editor.onSaved.subscribe((r) => { sub.unsubscribe(); resolve(r); });
        editor.save();
      });
      expect(saved.updated, 1, 'the real edit did not land');
      expect(saved.inserted + saved.deleted, 0, 'the phantom row reached the server');
      expect(editor.isDirty, false, 'residual dirt after the mixed save');
      editor.detach();
    } finally {
      await cleanup(prefix);
    }
  });

  test('clearSnapshots: an in-place row rewrite does not corrupt originals', async () => {
    const prefix = `fe-snap-${stamp()}`;
    await seed(prefix, 1);
    try {
      const editor = await editorFor(prefix);
      const df = editor.dataFrame;
      const before = df.get('name', 0);
      editor.beginEdit(0);                            // snapshot holds `before`
      // A host's in-place refresh: raw value rewrite, no frame event (H8).
      df.columns.byName('name').set(0, 'Rewritten', false);
      editor.clearSnapshots();
      editor.beginEdit(0);                            // re-snapshots the rewritten value
      df.columns.byName('name').set(0, 'Edited', false);
      editor.commitEdit(0, 'name');
      expect(editor.changesOf(0)['name'], 'Rewritten',
        `stale original survived the rewrite (still '${before}')`);
      editor.discard();
      expect(df.get('name', 0), 'Rewritten', 'discard restored the pre-rewrite value');
      editor.detach();
    } finally {
      await cleanup(prefix);
    }
  });

  /** Edits a cell the way a grid does: writes it, then hands it to the editor. */
  function type(editor: DomainFrameEditor, row: number, value: string): void {
    editor.dataFrame.getCol('name').set(row, value, false);
    editor.commitEdit(row, 'name');
  }

  test('a cell put back and changed again after a walk over other rows is pending', async () => {
    const prefix = `fe-again-${stamp()}`;
    await seed(prefix, 10);
    try {
      const editor = await editorFor(prefix);
      const visit = () => {
        for (let row = 0; row < 10; row++)
          editor.beginEdit(row);
        editor.beginEdit(0);
      };
      visit();
      type(editor, 0, 'New');
      visit();
      type(editor, 0, 'Item 0');
      expect(editor.isDirty, false, 'the cell is back to its value');
      type(editor, 0, 'New');
      expect(editor.changesOf(0)['name'], 'Item 0', 'the edit is not pending');
      editor.detach();
    } finally {
      await cleanup(prefix);
    }
  });

  test('discard restores a cell edited again without leaving it', async () => {
    const prefix = `fe-twice-${stamp()}`;
    await seed(prefix, 1);
    try {
      const editor = await editorFor(prefix);
      const df = editor.dataFrame;
      df.currentRowIdx = 0;
      editor.beginEdit(0);
      for (const value of ['First', 'Second']) {
        type(editor, 0, value);
        editor.discard();
        expect(df.get('name', 0), 'Item 0', `discard after "${value}"`);
      }
      editor.detach();
    } finally {
      await cleanup(prefix);
    }
  });

  test('an edit of the last row is pending when the grid adds a new row before reporting it', async () => {
    const prefix = `fe-last-${stamp()}`;
    await seed(prefix, 1);
    try {
      const editor = await editorFor(prefix);
      editor.dataFrame.currentRowIdx = 0;
      editor.beginEdit(0);
      editor.dataFrame.getCol('name').set(0, 'Edited', false);
      editor.dataFrame.rows.addNew();
      editor.commitEdit(0, 'name', 'Item 0');
      expect(editor.changesOf(0)['name'], 'Item 0', 'the edit is not pending');
      editor.detach();
    } finally {
      await cleanup(prefix);
    }
  });

  test('an out-of-band row removal does not desync the per-row state', async () => {
    const prefix = `fe-shift-${stamp()}`;
    await seed(prefix, 3);
    try {
      const editor = await editorFor(prefix);
      const df = editor.dataFrame;
      editor.setValue(2, 'name', 'Edited on the last row');
      expectCounted(editor, 'after the edit');

      // A co-consumer of the frame (the grid's own Remove-rows command, another
      // widget) removes a row ABOVE the edited one: every index below it shifts,
      // and the editor's caches are keyed on exactly those indices.
      df.rows.removeAt(0, 1);
      expect(df.rowCount, 2, 'the row was not removed from the frame');
      expectCounted(editor, 'after an external row removal');
      expect(editor.isChanged(1, 'name'), true, 'the change entry did not follow its row');
      expect(editor.isChanged(0, 'name'), false, 'another row reports the moved change');
      expect(editor.changesOf(1)['name'], 'Item 2', 'the moved row lost its ORIGINAL value');
      editor.detach();
    } finally {
      await cleanup(prefix);
    }
  });

  test('transaction ops: changed columns only, expectedVersion, insert/delete shapes', async () => {
    const prefix = `fe-ops-${stamp()}`;
    await seed(prefix, 3);
    try {
      const editor = await editorFor(prefix);
      const df = editor.dataFrame;
      const version = df.get('version', 0);

      editor.setValue(0, 'name', 'Only this column');
      editor.addRow({sku: `${prefix}-ins`, name: 'Inserted', quantity: 7});
      editor.markDeleted(2);

      const ops = editor.buildOps().map((p) => p.op);
      expect(ops.length, 3, 'wrong number of ops');

      const update = ops.find((o) => o.op === 'update')!;
      expect(update.table, 'item', 'the op does not name the table');
      expect(Object.keys(update.values!).join(','), 'name',
        'the update carries columns that did not change');
      expect(update.expectedVersion, version, 'the update lost its optimistic-concurrency guard');
      expect(update.id, df.get('id', 0), 'the update addresses the wrong row');

      const insert = ops.find((o) => o.op === 'insert')!;
      expect((insert.values as any).sku, `${prefix}-ins`, 'the insert lost its values');
      expect('id' in (insert.values as any), false, 'a new row must not send an id');

      const del = ops.find((o) => o.op === 'delete')!;
      expect(del.id, df.get('id', 2), 'the delete addresses the wrong row');
      expect(del.expectedVersion, df.get('version', 2), 'the delete lost its optimistic-concurrency guard');

      // A row that was added and then deleted never reached the server: no op.
      const ghost = editor.addRow({sku: `${prefix}-ghost`, name: 'Ghost', quantity: 0});
      editor.markDeleted(ghost);
      expect(editor.buildOps().length, 3, 'an add-then-delete row produced an op');

      // Undeleting it puts it back where it was: a 'new' row (it has no id —
      // buildOps' own predicate — and nothing but the frame knows about it).
      editor.unmarkDeleted(ghost);
      expect(editor.stateOf(ghost), 'new', 'undelete did not restore the new row');
      expect(editor.buildOps().length, 4, 'the restored row is invisible to save');
      expect(await editor.save(), true, 'the batch did not save');
      expect(await items().count({property: 'sku', operator: '=',
        value: `${prefix}-ghost`} as any), 1, 'the restored row never reached the server');
      editor.detach();
    } finally {
      await cleanup(prefix);
    }
  });

  test('save: one transaction (shared tx_id), version bumps, server readback', async () => {
    const prefix = `fe-save-${stamp()}`;
    const ids = await seed(prefix, 3);
    try {
      const editor = await editorFor(prefix);
      const df = editor.dataFrame;
      const versionBefore = df.get('version', 0);

      editor.setValue(0, 'name', 'Saved name');
      editor.setValue(1, 'quantity', 42);
      editor.addRow({sku: `${prefix}-added`, name: 'Added row', quantity: 5});
      editor.markDeleted(2);

      expect(await editor.save(), true, 'save() failed');
      expect(editor.isDirty, false, 'the editor stayed dirty after a successful save');

      // In-frame: versions bumped, the new row got its id, the deleted row is gone.
      expect(df.get('version', 0) > versionBefore, true, 'the version was not bumped in the frame');
      expect(editor.stateOf(0), '', 'the row state was not cleared');
      expect(df.rowCount, 3, 'the deleted row was not removed after the save');
      const addedId = df.get('id', 2);
      expect(addedId != null && `${addedId}` !== '', true, 'the inserted row did not get its id');

      // Server readback: value for value.
      const server = await items().query({filter: {property: 'sku', operator: 'like',
        value: `${prefix}%`} as any, sort: 'sku'});
      expect(server.length, 3, 'the server does not show the expected rows');
      expect(server.find((r: any) => r.id === ids[0])!.name, 'Saved name', 'the edit did not land');
      expect(server.find((r: any) => r.id === ids[1])!.quantity, 42, 'the second edit did not land');
      expect(server.some((r: any) => r.id === ids[2]), false, 'the deleted row is still there');
      expect(server.some((r: any) => r.sku === `${prefix}-added`), true, 'the inserted row is missing');

      // ONE transaction: every write of the batch shares a tx_id.
      const log = await items().auditLog({limit: 100});
      const mine = log.filter((e) => ids.includes(`${e.row_id}`) || `${e.row_id}` === `${addedId}`);
      expect(mine.length >= 4, true, `expected the seed + batch audit rows, got ${mine.length}`);
      // The seed insert is its own transaction; the batch is exactly one more.
      // Assert on the NON-NULL ids and demand that every batch row carries one —
      // a set of all-null tx_ids would also have size 1 and prove nothing.
      const batch = mine.filter((e) => e.op !== 'insert' || `${e.row_id}` === `${addedId}`);
      const batchTx = new Set(batch.filter((e) => e.tx_id != null).map((e) => `${e.tx_id}`));
      expect(batch.every((e) => e.tx_id != null), true, 'a batch audit row carries no tx_id');
      expect(batchTx.size, 1, `the batch spanned ${batchTx.size} transactions, not one`);
      editor.detach();
    } finally {
      await cleanup(prefix);
    }
  });

  /** [cleanup] plus the trash: a `deleteWhere` only reaches live rows, so a row a
   * test left staged (or landed) in the trash has to come back first. */
  async function cleanupTrash(prefix: string): Promise<void> {
    try {
      for (const row of await items().query({filter: {property: 'sku', operator: 'like',
        value: `${prefix}%`} as any, deleted: 'only'}))
        await items().restore(row.id);
    } catch (e) {
      console.error(`frame-editor trash ${prefix} not cleaned up: ${e}`);
    }
    await cleanup(prefix);
  }

  test('staged restore: one restore op, and the save brings the row back live', async () => {
    const prefix = `fe-restore-${stamp()}`;
    const ids = await seed(prefix, 2);
    try {
      await items().delete(ids[0]);
      const editor = await DomainFrameEditor.create(items() as any,
        {query: {...specFor(prefix), deleted: 'only'} as any});
      const df = editor.dataFrame;
      expect(df.rowCount, 1, 'the trash frame does not hold exactly the deleted row');
      expect(df.get(DG.DOMAIN_DELETED_COLUMN, 0), true, 'the trash frame does not carry the deletion flag');
      const versionBefore = df.get('version', 0);

      editor.markRestored(0);
      expect(editor.stateOf(0), 'restored', 'the row was not staged as restored');
      expect(editor.isDirty, true, 'a staged restore did not make the editor dirty');
      expect(editor.changeCount, 1, 'a staged restore is not exactly one change');
      expectCounted(editor, 'after markRestored');

      const ops = editor.buildOps();
      expect(ops.length, 1, `a staged restore built ${ops.length} ops`);
      expect(ops[0].op.op, 'restore', `the op is not a restore: ${JSON.stringify(ops[0].op)}`);
      expect(`${ops[0].op.id}`, ids[0], 'the restore op does not name the row');
      expect(ops[0].op.values === undefined && ops[0].op.expectedVersion === versionBefore, true,
        `a restore op carries its id and the version it read: ${JSON.stringify(ops[0].op)}`);

      expect(await editor.save(), true, 'save() failed');
      expect(editor.isDirty, false, 'the editor stayed dirty after the restore landed');
      expect(editor.changeCount, 0, 'the staged restore was not counted out');
      expect(editor.stateOf(0), '', 'the row state was not cleared');
      expect(df.rowCount, 1, 'the restored row was removed from the frame');
      expect(df.get(DG.DOMAIN_DELETED_COLUMN, 0), false, 'the restored row still reads as deleted in the frame');
      expect(df.get('version', 0) > versionBefore, true, 'the version did not move');

      const live = await items().query({filter: {property: 'sku', operator: 'like', value: `${prefix}%`} as any});
      expect(live.length, 2, 'the restored row is not in a default query');
      expect((await items().query({filter: {property: 'sku', operator: 'like',
        value: `${prefix}%`} as any, deleted: 'only'})).length, 0, 'the row is still in the trash');
      editor.detach();
    } finally {
      await cleanupTrash(prefix);
    }
  });

  test('staged restore: a live row is refused, and discard takes a staged one back', async () => {
    const prefix = `fe-restore2-${stamp()}`;
    const ids = await seed(prefix, 2);
    try {
      await items().delete(ids[0]);
      const editor = await DomainFrameEditor.create(items() as any,
        {query: {...specFor(prefix), deleted: 'include'} as any});
      const df = editor.dataFrame;
      expect(df.rowCount, 2, 'the frame does not hold both rows');
      const deletedRow = df.get(DG.DOMAIN_DELETED_COLUMN, 0) === true ? 0 : 1;
      const liveRow = 1 - deletedRow;

      editor.markRestored(liveRow);
      expect(editor.stateOf(liveRow), '', 'a live row was staged as restored');
      expect(editor.isDirty, false, 'refusing a restore still made the editor dirty');

      editor.markRestored(deletedRow);
      expect(editor.changeCount, 1, 'the staged restore is not one change');
      editor.discard();
      expect(editor.stateOf(deletedRow), '', 'discard did not take the staged restore back');
      expect(editor.isDirty, false, 'the editor stayed dirty after discard');
      expect(df.get(DG.DOMAIN_DELETED_COLUMN, deletedRow), true, 'discard changed the deletion flag');
      expect((await items().query({filter: {property: 'sku', operator: 'like',
        value: `${prefix}%`} as any, deleted: 'only'})).length, 1, 'a discarded restore reached the server');

      // unmarkRestored says the same thing through the explicit member.
      editor.markRestored(deletedRow);
      editor.unmarkRestored(deletedRow);
      expect(editor.stateOf(deletedRow), '', 'unmarkRestored did not clear the state');
      expect(editor.changeCount, 0, 'unmarkRestored left the change counted');
      editor.detach();
    } finally {
      await cleanupTrash(prefix);
    }
  });

  test('attachTo: the host owns the frame, the platform class edits it', async () => {
    const prefix = `fe-attach-${stamp()}`;
    await seed(prefix, 2);
    try {
      // The host's own frame — what the Dart Domain View hands over: no client,
      // just the table address.
      const df = await items().queryDf(specFor(prefix) as any);
      const editor = await DomainFrameEditor.attachTo(df, 'apitests', 'item');
      try {
        expect(editor.dataFrame === df, true, 'attachTo rebuilt the frame instead of adopting it');
        expect(editor.table, 'apitests.item', 'attachTo resolved another table');
        for (const name of SERVICE_COLUMNS)
          expect(df.columns.contains(name), true, `${name} was not attached to the host frame`);

        // Driven exactly as a grid drives it — beginEdit, the host writes the
        // cell, commitEdit — and the state lands in the host's own frame.
        editor.beginEdit(0);
        const original = df.get('name', 0);
        df.set('name', 0, 'Written by the host');
        editor.commitEdit(0, 'name');
        expect(editor.stateOf(0), 'modified', 'the host edit was not tracked');
        expect(editor.changesOf(0)['name'], original, '~changes does not hold the ORIGINAL value');
        expect(df.getCol(STATE_COLUMN).get(0), 'modified',
          'the state did not reach the host frame');
        editor.discard();
        expect(df.get('name', 0), original, 'discard did not restore the host frame');
      } finally {
        editor.detach();
      }
    } finally {
      await cleanup(prefix);
    }
  });

  test('save: a server validation error lands on the offending cell', async () => {
    const prefix = `fe-invalid-${stamp()}`;
    await seed(prefix, 2);
    try {
      const editor = await editorFor(prefix);
      // Duplicate the other row's sku: unique server-side, and the CLIENT has no
      // uniqueness rule — so this exercises the server → ~errors mapping, not the
      // inline validator.
      const duplicate = editor.dataFrame.get('sku', 1);
      editor.setValue(0, 'sku', duplicate);
      expect(editor.errorCount, 0, 'the client rejected the value before the server saw it');

      expect(await editor.save(), false, 'a duplicate sku was accepted');
      expect(editor.errorOf(0, 'sku')?.kind, 'refused', 'the server error did not reach the cell');
      expect(editor.errorCount, 0, 'the server\'s answer does not hold the next save');
      expect(editor.isDirty, true, 'the rejected edit was dropped instead of staying pending');
      // Nothing landed: the transaction rolled back.
      const server = await items().first({filter: {property: 'sku', operator: '=', value: duplicate} as any});
      expect(server != null, true, 'the readback row disappeared');
      editor.detach();
    } finally {
      await cleanup(prefix);
    }
  });

  test('duplicate refusal on the UPDATE path names the key already in use', async () => {
    const prefix = `fe-dup-${stamp()}`;
    const tags = () => grok.dapi.domains.table('apitests.tag');
    const names = [`${prefix}-a`, `${prefix}-b`];
    await tags().insert(names.map((name) => ({name: name})));
    try {
      const editor = await DomainFrameEditor.create(tags() as any,
        {query: {filter: {property: 'name', operator: 'like', value: `${prefix}%`} as any, sort: 'name'}});
      const taken = `${editor.dataFrame.get('name', 1)}`;
      editor.setValue(0, 'name', taken);
      expect(await editor.save(), false, 'a duplicate business key was accepted');
      // the server's 409 carries the id of the row being SAVED, so the owner is looked up by the key
      // the owner's caption is the key itself, so naming it again would read "X already belongs to X"
      expect(editor.errorOf(0, 'name')?.message, `Name ${taken} is already used`);
      editor.detach();
    } finally {
      try {
        await tags().deleteWhere({property: 'name', operator: 'like', value: `${prefix}%`});
      } catch (e) {
        console.error(`frame-editor tag fixture ${prefix} not cleaned up: ${e}`);
      }
    }
  });

  test('refuse: a refusal the host detected reaches onRefused', async () => {
    const prefix = `fe-refused-${stamp()}`;
    await seed(prefix, 1);
    try {
      const editor = await editorFor(prefix);
      const seen: {row: number, column: string, message: string}[] = [];
      const sub = editor.onRefused.subscribe((r) => seen.push(r));
      editor.refuse(0, 'sku', 'Sku is read-only');
      expect(seen.length, 1, 'the refusal did not reach onRefused');
      expect(seen[0].column, 'sku');
      expect(seen[0].message, 'Sku is read-only');
      expect(editor.errorOf(0, 'sku'), null, 'a refused edit marked the cell');
      sub.unsubscribe();
      editor.detach();
    } finally {
      await cleanup(prefix);
    }
  });

  test('version conflict: reload drops that row edits, overwrite lands the value', async () => {
    const prefix = `fe-409-${stamp()}`;
    const ids = await seed(prefix, 1);
    const original = (DG.DomainObjectHandler as any).showConflictDialog;
    try {
      const id = ids[0];
      let decision: 'reload' | 'overwrite' | null = 'reload';
      let asked = 0;
      // The dialog itself is covered by the WO-5 opener tests; here the OUTCOME
      // is what matters, so the standard dialog is answered programmatically.
      (DG.DomainObjectHandler as any).showConflictDialog = async () => {
        asked++;
        return decision;
      };

      // RELOAD: an out-of-band write makes the pending edit stale.
      let editor = await editorFor(prefix);
      // The grid snapshots the row when it becomes current, BEFORE the edit — so
      // the reload has a pre-reload snapshot to invalidate.
      editor.beginEdit(0);
      editor.setValue(0, 'name', 'My name');
      await items().update(id, {name: 'Their name'});
      expect(await editor.save(), true, 'the reload path did not finish the save');
      expect(asked, 1, 'the conflict dialog was not consulted');
      expect(editor.isDirty, false, 'the reload path left edits pending');
      expect((await items().get(id)).name, 'Their name', 'reload did not keep the server value');
      expect(editor.dataFrame.get('name', 0), 'Their name', 'the frame kept the discarded edit');

      // The pre-reload snapshot is gone: the NEXT in-grid edit records the value
      // the cell actually held after the reload, so a revert restores THAT.
      editor.beginEdit(0);
      editor.dataFrame.set('name', 0, 'Typed after the reload');
      editor.commitEdit(0, 'name');
      expect(editor.changesOf(0)['name'], 'Their name',
        'the edit after a reload captured a pre-reload original');
      editor.revertCell(0, 'name');
      expect(editor.dataFrame.get('name', 0), 'Their name', 'revertCell restored a stale value');
      editor.detach();

      // OVERWRITE: the same setup, the other answer.
      decision = 'overwrite';
      asked = 0;
      editor = await editorFor(prefix);
      editor.setValue(0, 'name', 'Mine wins');
      await items().update(id, {name: 'Theirs again'});
      expect(await editor.save(), true, 'the overwrite path did not finish the save');
      expect(asked, 1, 'the conflict dialog was not consulted on overwrite');
      expect((await items().get(id)).name, 'Mine wins', 'overwrite did not land the value');
      editor.detach();

      // DISMISSED: nothing is written and the row says why.
      decision = null;
      editor = await editorFor(prefix);
      editor.setValue(0, 'name', 'Never saved');
      await items().update(id, {name: 'Server again'});
      expect(await editor.save(), false, 'a dismissed conflict reported success');
      expect(editor.errorOf(0, 'name')?.kind, 'conflict', 'the dismissed conflict left no marker');
      expect(editor.errorOf(0, 'name')?.message.endsWith(' changed since you read it'), true, 'the marker does not say why');
      expect(editor.isDirty, true, 'the dismissed conflict dropped the edit');
      expect((await items().get(id)).name, 'Server again', 'a dismissed conflict wrote anyway');
      editor.detach();
    } finally {
      (DG.DomainObjectHandler as any).showConflictDialog = original;
      await cleanup(prefix);
    }
  });

  test('a stale restore, RELOAD: the trashed row is re-read and the restore dropped', async () => {
    const prefix = `fe-409-del-${stamp()}`;
    const id = (await seed(prefix, 1))[0];
    const original = (DG.DomainObjectHandler as any).showConflictDialog;
    (DG.DomainObjectHandler as any).showConflictDialog = async () => 'reload';
    try {
      await items().delete(id);
      const editor = await DomainFrameEditor.create(items() as any,
        {query: {...specFor(prefix), deleted: 'only'} as any});
      editor.markRestored(0);
      await items().restore(id);
      await items().delete(id);
      const trashed = (await items().get(id, {deleted: 'include'})).version;
      const failing = editor.buildOps()[0];
      const {expectedVersion} = failing.op;
      const conflict = new DG.DomainVersionConflictError(`Version conflict: expected ${expectedVersion}`, 409,
        {error: 'version-conflict', id, currentVersion: trashed, expectedVersion, opIndex: 0});
      expect(await editor.resolveConflict(conflict, failing), true, 'reload did not resolve the restore conflict');
      expect(editor.stateOf(0), '', 'reload kept the restore staged');
      expect(editor.dataFrame.get('version', 0), trashed, 'reload did not read the trashed row');
      expect(editor.dataFrame.get(DG.DOMAIN_DELETED_COLUMN, 0), true, 'the reloaded row left the trash');
      editor.detach();
    } finally {
      (DG.DomainObjectHandler as any).showConflictDialog = original;
      await cleanup(prefix);
    }
  });

  test('a stale delete, RELOAD of a row deleted elsewhere: the row leaves the frame', async () => {
    const prefix = `fe-409-gone-${stamp()}`;
    const [id] = await seed(prefix, 1);
    const original = (DG.DomainObjectHandler as any).showConflictDialog;
    (DG.DomainObjectHandler as any).showConflictDialog = async () => 'reload';
    try {
      const editor = await editorFor(prefix);
      editor.markDeleted(0);
      const failing = editor.buildOps()[0];
      await items().delete(id);
      const conflict = new DG.DomainVersionConflictError('Version conflict', 409,
        {error: 'version-conflict', id, expectedVersion: failing.op.expectedVersion, opIndex: 0});
      expect(await editor.resolveConflict(conflict, failing), true, 'reload did not resolve the delete conflict');
      expect(editor.dataFrame.rowCount, 0, 'the deleted row is shown again as a live one');
      expect(editor.changeCount, 0, 'the resolved delete still counts as a change');
      editor.detach();
    } finally {
      (DG.DomainObjectHandler as any).showConflictDialog = original;
      await cleanup(prefix);
    }
  });

  test('refresh rebuilds and discards pending edits by design', async () => {
    const prefix = `fe-refresh-${stamp()}`;
    await seed(prefix, 2);
    try {
      const editor = await editorFor(prefix);
      const before = editor.dataFrame;
      editor.setValue(0, 'name', 'Doomed edit');
      editor.addRow({sku: `${prefix}-doomed`});
      editor.markDeleted(1);
      // Readable as dirty IMMEDIATELY before the call — this is the affordance
      // the contract tells callers to gate their refresh policy on.
      expect(editor.isDirty, true, 'the editor was not dirty before refresh()');

      const after = await editor.refresh();
      expect(after === before, false, 'refresh() did not rebuild the frame');
      expect(editor.dataFrame === after, true, 'the editor kept the stale frame');
      expect(editor.isDirty, false, 'refresh() carried the dirty state over');
      expect(editor.changeCount, 0, 'refresh() carried changes over');
      expect(after.rowCount, 2, 'the rebuilt frame does not match a fresh query');
      expect(after.get('name', 0), 'Item 0', 'the discarded edit survived the rebuild');
      for (let i = 0; i < after.rowCount; i++) {
        expect(editor.stateOf(i), '', `row ${i} kept service-column residue`);
        expect(after.getCol(CHANGES_COLUMN).get(i) ?? '', '', `row ${i} kept ~changes residue`);
        expect(after.getCol(ERRORS_COLUMN).get(i) ?? '', '', `row ${i} kept ~errors residue`);
      }
      // The server never saw any of it.
      expect((await items().count({property: 'sku', operator: 'like', value: `${prefix}%`} as any)), 2,
        'refresh() wrote something');
      editor.detach();
    } finally {
      await cleanup(prefix);
    }
  });

  test('refresh: rows that arrive after an edit or a newer refresh are dropped', async () => {
    const prefix = `fe-late-${stamp()}`;
    await seed(prefix, 2);
    try {
      const editor = await editorFor(prefix);
      const before = editor.dataFrame;
      const late = editor.refresh();
      editor.setValue(0, 'name', 'Mine');
      expect(await late === before, true, 'the frame was replaced under the edit');
      expect(before.get('name', 0), 'Mine');
      expect(editor.changeCount, 1);
      const frames = await Promise.all([editor.refresh({...specFor(prefix), limit: 1}), editor.refresh()]);
      expect(frames[1] === before, false, 'the last refresh did not land');
      expect(editor.dataFrame === frames[1], true, 'an older refresh won');
      expect(frames[1].rowCount, 1, 'the query of the superseded refresh is forgotten');
      const checked = editor.refresh();
      editor.validate();
      expect(await checked === frames[1], false, 'a refresh with nothing pending dropped its rows');
      editor.detach();
    } finally {
      await cleanup(prefix);
    }
  });

  test('onDirtyChanged: every transition, refresh() included', async () => {
    const prefix = `fe-dirty-${stamp()}`;
    await seed(prefix, 2);
    try {
      const editor = await editorFor(prefix);
      const seen: boolean[] = [];
      const sub = editor.onDirtyChanged.subscribe((dirty) => seen.push(dirty));
      try {
        editor.setValue(0, 'name', 'Edited');
        await editor.refresh();
        editor.setValue(0, 'name', 'Edited again');
        editor.discard();
        // The refresh transition is the one a save/discard prompt binds to: a
        // subscriber that saw `true` and never sees `false` prompts forever.
        expect(seen.join(','), 'true,false,true,false',
          `onDirtyChanged reported [${seen.join(', ')}]`);
        expect(editor.isDirty, false, 'the editor stayed dirty after discard()');
      } finally {
        sub.unsubscribe();
      }
      editor.detach();
    } finally {
      await cleanup(prefix);
    }
  });

  test('in-flight save: writes, discard and refresh are refused', async () => {
    const prefix = `fe-busy-${stamp()}`;
    await seed(prefix, 2);
    // Seam: pause the transaction so the whole save window is observable. The
    // data source is re-created on every `grok.dapi.domains` access, so the stub
    // goes on its prototype.
    const proto = Object.getPrototypeOf(grok.dapi.domains) as any;
    const realTransaction = proto.transaction;
    let release: () => void = () => {};
    const paused = new Promise<void>((resolve) => release = resolve);
    proto.transaction = async function(...args: any[]): Promise<any> {
      await paused;
      return await realTransaction.apply(this, args);
    };
    try {
      const editor = await editorFor(prefix);
      const grid = DG.Grid.create(editor.dataFrame);
      grid.attachEditor(editor);
      const rowsBefore = editor.dataFrame.rowCount;
      editor.setValue(0, 'name', 'Saved under the lock');

      const saving = editor.save();
      expect(editor.isSaving, true, 'the editor did not close for the save');
      expect(grid.props.allowEdit, false, 'the grid stayed editable during the save');

      // Every writer is refused — loudly, and without touching the batch the
      // in-flight transaction addresses.
      editor.setValue(1, 'name', 'Would be wiped');
      expect(editor.isChanged(1, 'name'), false, 'a write landed during the save');
      editor.addRow({sku: `${prefix}-nope`});
      expect(editor.dataFrame.rowCount, rowsBefore, 'addRow ran during the save');
      editor.discard();
      expect(editor.isDirty, true, 'discard() ran during the save');
      expect(await editor.refresh() === editor.dataFrame, true,
        'refresh() rebuilt the frame during the save');
      expect(editor.dataFrame.rowCount, rowsBefore, 'the frame moved under the save');

      release();
      expect(await saving, true, 'the save did not finish');
      expect(editor.isSaving, false, 'the editor stayed closed after the save');
      expect(grid.props.allowEdit, editor.writableColumns != null, 'the grid stayed locked after the save');
      expect(editor.isDirty, false, 'the save left the batch pending');
      const server = await items().query({filter: {property: 'sku', operator: 'like',
        value: `${prefix}%`} as any, sort: 'sku'});
      expect(server[0].name, 'Saved under the lock', 'the edit did not reach the server');
      grid.detach();
    } finally {
      // Before anything else: a failed assertion above would otherwise leave the
      // paused transaction — and the editor holding it — hanging for the run.
      release();
      proto.transaction = realTransaction;
      await cleanup(prefix);
    }
  });

  test('column security: a value that would be dropped blocks the save loudly', async () => {
    const prefix = `fe-rocol-${stamp()}`;
    await seed(prefix, 1);
    try {
      const access = await items().access();
      // A caller who may not write `quantity`. Access is an INPUT of the
      // editor (a grid passes its own), so the case is exercised without a
      // second session — what matters is that buildOps would drop the value.
      const editor = await DomainFrameEditor.create(items() as any,
        {query: specFor(prefix), access: {...access, fields: {...access.fields, quantity: 'readonly'}}});

      editor.setValue(0, 'name', 'A writable column');
      expect(editor.errorOf(0, 'name'), null, 'a writable column was refused');
      editor.setValue(0, 'quantity', 9);
      expect(editor.errorOf(0, 'quantity')?.kind, 'error',
        'an edit the payload would drop was not marked');
      expect(await editor.save(), false, 'the save accepted a change it would have dropped');

      // The NEW-row shape: a parent FK prefilled on a column the caller cannot
      // write would insert a child row with a null FK — silently, before.
      editor.revertCell(0, 'quantity');
      const added = editor.addRow({sku: `${prefix}-child`, name: 'Child', quantity: 3});
      expect(editor.errorOf(added, 'quantity')?.kind, 'error',
        'a prefilled non-writable value on a new row was not marked');
      // Untouched non-writable cells are NOT a problem: nothing of theirs is lost.
      expect(editor.errorOf(0, 'quantity'), null, 'an untouched read-only cell was marked');
      expect(await editor.save(), false, 'the insert with a dropped value was accepted');
      expect(await items().count({property: 'sku', operator: 'like', value: `${prefix}%`} as any), 1,
        'the refused batch reached the server anyway');
      editor.detach();
    } finally {
      await cleanup(prefix);
    }
  });

  test('immutable keys: typed on a new row, never patched on a persisted one', async () => {
    const prefix = `fe-imm-${stamp()}`;
    await seed(prefix, 1);
    try {
      const access = await items().access();
      // The key of an external table: the server marks it 'immutable' — access is an INPUT of
      // the editor, so the shape is exercised over the platform-stored fixture.
      const keyed: _DG.DomainAccess = {...access, fields: {...access.fields, sku: 'immutable'}};
      expect(DomainFrameEditor.writableColumns(keyed).includes('sku'), false,
        'an immutable column is writable off a draft');
      expect(DomainFrameEditor.writableColumns(keyed, {draft: true}).includes('sku'), true,
        'a draft cannot type its key');
      const editor = await DomainFrameEditor.create(items() as any, {query: specFor(prefix), access: keyed});
      expect(editor.writableColumns?.includes('sku'), true, 'the grid locks the key column for the drafts too');
      expect(editor.canEdit(0, 'sku'), false, 'a persisted row may change its key');
      expect(/cannot change once the row exists$/.test(editor.refusalOf(0, 'sku') ?? ''), true,
        `the refusal does not say the key was typed once: ${editor.refusalOf(0, 'sku')}`);

      const added = editor.addRow({sku: `${prefix}-new`, name: 'Keyed', quantity: 1});
      expect(editor.canEdit(added, 'sku'), true, 'a new row cannot type its key');
      expect(editor.errorOf(added, 'sku'), null, 'the key of a new row was marked as dropped');
      editor.setValue(0, 'name', 'Renamed');
      editor.setValue(0, 'sku', `${prefix}-changed`);
      expect(editor.errorOf(0, 'sku')?.kind, 'error', 'a key change on a persisted row was not marked');

      const ops = editor.buildOps().map((p) => p.op);
      expect((ops.find((o) => o.op === 'insert')!.values as any).sku, `${prefix}-new`, 'the insert dropped the key');
      expect('sku' in ops.find((o) => o.op === 'update')!.values!, false, 'the key change reached the update');

      editor.revertCell(0, 'sku');
      expect(await editor.save(), true, 'the batch did not save');
      expect(await items().count({property: 'sku', operator: '=', value: `${prefix}-new`} as any), 1,
        'the keyed row never reached the server');
      editor.detach();
    } finally {
      await cleanup(prefix);
    }
  });

  test('deleted rows stay hidden across a filter recompute', async () => {
    const prefix = `fe-filter-${stamp()}`;
    await seed(prefix, 3);
    try {
      const editor = await editorFor(prefix);
      const df = editor.dataFrame;
      editor.markDeleted(1);
      expect(df.filter.trueCount, 2, 'the deleted row was not excluded');

      // Another participant recomputes the filter (what a platform filter does
      // on every change): the cooperative AND must re-apply.
      df.filter.setAll(true, false);
      df.rows.requestFilter();
      expect(df.filter.get(1), false, 'a filter recompute un-hid the deleted row');
      expect(df.filter.trueCount, 2, 'the deleted row came back after a recompute');
      editor.detach();
    } finally {
      await cleanup(prefix);
    }
  });

  test('validateCellValue: server-parity messages', async () => {
    const properties = await grok.dapi.domains.registry.rowProperties('apitests.item');
    const quantity = properties.find((p) => p.name === 'quantity')!;
    const sku = properties.find((p) => p.name === 'sku')!;
    expect(validateCellValue(quantity, 3), null, 'a valid int was rejected');
    expect(validateCellValue(quantity, -1), 'Value should not be less than 0.0, passed: -1',
      'the min message does not match the server');
    expect(validateCellValue(quantity, 1.5), 'Types differ. Expected: int, passed: double',
      'a fractional int was not rejected');
    expect(validateCellValue(quantity, 'x'), 'Numerical value expected, passed: string',
      'a non-numeric int was not rejected');
    expect(validateCellValue(sku, ''), "Value can't be empty", 'a required empty value was accepted');
    expect(validateCellValue(sku, null), "Value can't be empty", 'a required null was accepted');
    const meta = DG.Property.fromOptions({name: 'meta', type: DG.TYPE.MAP, nullable: true});
    expect(validateCellValue(meta, '{"k":"v"}'), null, 'a json cell as its JSON text was rejected');
    expect(validateCellValue(meta, {k: 'v'}), null, 'a json cell as an object was rejected');
    expect(validateCellValue(meta, ['k']), 'Types differ. Expected: map, passed: list',
      'a list in a json cell was accepted');
  });

  test('Grid.attachEditor: platform decoration, hidden service columns, capability gating', async () => {
    const prefix = `fe-grid-${stamp()}`;
    await seed(prefix, 2);
    let grid: _DG.Grid | null = null;
    let editor: DomainFrameEditor | null = null;
    try {
      editor = await editorFor(prefix);
      grid = DG.Grid.create(editor.dataFrame);
      DG.DomainObjectHandler.decorateGrid(grid, 'apitests.item', editor.dataFrame);
      grid.attachEditor(editor);
      expect(grid.editor === editor, true, 'the grid does not report the attached editor');

      // The editing state is never visible or editable, whatever a handler does.
      for (const name of SERVICE_COLUMNS) {
        const gc = grid.col(name);
        expect(gc != null, true, `${name} is missing from the grid`);
        expect(gc!.visible, false, `${name} is visible in the grid`);
        expect(gc!.editable, false, `${name} is editable in the grid`);
      }
      // Platform decoration ran: system columns hidden (the renderGrid contract).
      expect(grid.col('id')?.visible, false, 'renderGrid did not hide the system columns');

      // Column security is the only in-grid editing gate (reference columns
      // included — they open their own anchored picker).
      if (editor.access.can.edit) {
        expect(grid.props.allowEdit, true, 'an editable table produced a read-only grid');
        for (const p of editor.properties) {
          const gc = grid.col(p.name);
          if (gc != null && editor.access.fields[p.name] !== 'editable')
            expect(gc.editable, false, `${p.name} is editable without write access`);
        }
        expect(grid.col('sku')?.editable, true, 'a writable column is not editable');
      }

      // The grid is the editor's mouth, never a second writer.
      editor.setValue(0, 'name', 'Through the editor');
      expect(editor.isChanged(0, 'name'), true, 'the edit was not tracked');
      expect(grid.dataFrame.dart === editor.dataFrame.dart, true, 'the grid and editor drifted apart');
    } finally {
      grid?.detach();
      editor?.detach();
      await cleanup(prefix);
    }
  });

  test('Grid.attachEditor: pasted rows are pending changes, and discard restores each', async () => {
    const prefix = `fe-paste-${stamp()}`;
    await seed(prefix, 3);
    let grid: _DG.Grid | null = null;
    let editor: DomainFrameEditor | null = null;
    try {
      editor = await editorFor(prefix);
      const df = editor.dataFrame;
      const names = () => df.getCol('name').toList().join('|');
      const original = names();
      grid = DG.Grid.create(df);
      document.body.append(grid.root);
      grid.attachEditor(editor);
      await settled(grid);
      df.currentCell = df.cell(0, 'name');
      grid.overlay.focus();
      const data = new DataTransfer();
      data.setData('text', 'p0\np1\np2\n');
      grid.overlay.dispatchEvent(new ClipboardEvent('paste', {clipboardData: data, bubbles: true, cancelable: true}));
      expect(names(), 'p0|p1|p2', 'the paste did not reach the frame');
      expect(editor.changeCount, 3, 'the pasted rows are not pending');
      editor.discard();
      expect(names(), original, 'discard did not restore the pasted rows');
    } finally {
      grid?.detach();
      grid?.root.remove();
      editor?.detach();
      await cleanup(prefix);
    }
  });

  test('ref columns: editable in the grid, cleared to an explicit null', async () => {
    const prefix = `fe-ref-${stamp()}`;
    const [itemId, otherItemId] = await seed(prefix, 2);
    const events = () => grok.dapi.domains.table('apitests.item_event');
    let grid: _DG.Grid | null = null;
    let editor: DomainFrameEditor | null = null;
    try {
      await events().insert([{item_id: itemId, kind: `${prefix}-in`, amount: 1}]);
      editor = await DomainFrameEditor.create(events() as any, {
        query: {filter: {property: 'kind', operator: 'like', value: `${prefix}%`} as any, sort: 'kind'},
      });
      grid = DG.Grid.create(editor.dataFrame);
      DG.DomainObjectHandler.decorateGrid(grid, 'apitests.item_event', editor.dataFrame);
      grid.attachEditor(editor);
      const access = editor.access;
      if (!access.can.edit || access.fields['item_id'] !== 'editable')
        throw new Error('the fixture is not editable: the ref gate cannot be exercised');

      // The gate lift: a writable ref column takes in-grid edits, so the
      // platform's own anchored picker can open on it.
      expect(grid.col('item_id')?.editable, true,
        'a writable ref column stayed read-only — the in-place picker cannot open');

      // DELETE / BACKSPACE clears a ref cell by writing '': it must reach the
      // wire as an explicit null, never as an empty string.
      editor.setValue(0, 'item_id', '');
      const ops = editor.buildOps();
      expect(ops.length, 1, 'the cleared ref did not produce one op');
      const values = (ops[0].op as any).values;
      expect('item_id' in values, true, 'the cleared ref is missing from the update op');
      expect(values.item_id, null, 'a cleared ref must go out as null');

      // item_id is a REQUIRED ref, so the same clear is a blocking error.
      expect(editor.errorOf(0, 'item_id')?.message, 'Value can\'t be empty',
        'clearing a required ref was accepted');
      expect(await editor.save(), false, 'the save was not refused by the required ref');

      // A pick writes the TARGET's id, and it is that id the update op carries.
      editor.setValue(0, 'item_id', otherItemId);
      expect(editor.errorOf(0, 'item_id'), null, 'a picked ref stayed invalid');
      expect(editor.isChanged(0, 'item_id'), true, 'the pick was not tracked as a change');
      const picked = editor.buildOps();
      expect(picked.length, 1, 'the pick did not produce one op');
      expect((picked[0].op as any).values.item_id, otherItemId,
        'the update op does not carry the picked row id');

      // Picking the original back is a revert, not a change.
      editor.setValue(0, 'item_id', itemId);
      expect(editor.isChanged(0, 'item_id'), false, 'the pick back to the original stayed pending');
    } finally {
      grid?.detach();
      editor?.detach();
      await cleanup(prefix);
    }
  });

  test('DomainObjectHandler.decorateGrid: an overriding handler of another type still wins', async () => {
    const seen: any[] = [];
    // A plugin handler that claims apitests.item rows through isApplicable while
    // declaring a type of its own — the shape the collapse rule must NOT drop.
    class ForeignHandler extends DG.ObjectHandler {
      retired = false;
      get type() { return this.retired ? 'apitests.foreign-retired' : 'apitests.foreign'; }
      isApplicable(x: any) {
        return !this.retired && x instanceof DG.DomainRow && x.typeName === 'apitests.item';
      }
      renderGrid(grid: _DG.Grid, options?: {items?: _DG.DataFrame}) {
        seen.push(options?.items ?? null);
        grid.columns.byName('quantity')!.visible = false;
      }
    }
    // The SAME shape without an override — the collapse branch: it must fall
    // through to the platform decoration, not to the base no-op.
    class QuietHandler extends DG.ObjectHandler {
      retired = false;
      get type() { return this.retired ? 'apitests.quiet-retired' : 'apitests.quiet'; }
      isApplicable(x: any) {
        return !this.retired && x instanceof DG.DomainRow && x.typeName === 'apitests.item';
      }
    }
    const handler = new ForeignHandler();
    const quiet = new QuietHandler();
    const prefix = `fe-sentinel-${stamp()}`;
    // Registered and seeded INSIDE the try: a throw before it would leave a
    // handler claiming every apitests.item row for the rest of the session.
    try {
      DG.ObjectHandler.register(handler);
      await seed(prefix, 1);
      const df = await items().queryDf({filter: {property: 'sku', operator: 'like',
        value: `${prefix}%`} as any});
      const grid = DG.Grid.create(df);
      DG.DomainObjectHandler.decorateGrid(grid, 'apitests.item', df);
      expect(seen.length, 1, 'the overriding handler was collapsed away');
      expect(grid.columns.byName('quantity')!.visible, false, 'its decoration did not land');

      // A foreign-typed handler that overrides NOTHING wins dispatch (registered
      // last) and must collapse: its inherited renderGrid is the platform no-op.
      handler.retired = true;
      DG.ObjectHandler.register(quiet);
      const collapsed = DG.Grid.create(df);
      DG.DomainObjectHandler.decorateGrid(collapsed, 'apitests.item', df);
      expect(seen.length, 1, 'the retired handler decorated again');
      expect(collapsed.col('id')?.visible, false,
        'a non-overriding handler of another type swallowed the platform decoration');

      // Retired: nothing claims the table, and the platform decoration is back
      // (the id column is a system column renderGrid hides).
      quiet.retired = true;
      const plain = DG.Grid.create(df);
      DG.DomainObjectHandler.decorateGrid(plain, 'apitests.item', df);
      expect(seen.length, 1, 'a retired handler still decorated');
      expect(plain.col('id')?.visible, false, 'the platform decoration did not run');
    } finally {
      handler.retired = true;
      quiet.retired = true;
      await cleanup(prefix);
    }
  });

  test('Grid.attachEditor: read-only degradation under a restricted user', async () => {
    const prefix = `fe-ro-${stamp()}`;
    await seed(prefix, 1);
    try {
      const outcome = await withRestrictedUser('wo7ro', async (probe) => {
        const table = items();
        // Give the throwaway user View only: rows are readable, nothing is writable.
        await table.grant(probe.group, 'View');
        try {
          await probe.asUser(async () => {
            grok.dapi.domains.invalidateUiCaches();
            const access = await grok.dapi.domains.table('apitests.item').access();
            expect(access.can.edit, false, 'a View-only user reports can.edit');
            const editor = await DomainFrameEditor.create(grok.dapi.domains.table('apitests.item') as any,
              {query: {filter: {property: 'sku', operator: 'like', value: `${prefix}%`} as any}});
            const grid = DG.Grid.create(editor.dataFrame);
            grid.attachEditor(editor);
            try {
              expect(editor.writableColumns, null, 'a View-only user has writable columns');
              expect(grid.props.allowEdit, false, 'allowEdit survived read-only degradation');
              for (const p of editor.properties) {
                const gc = grid.col(p.name);
                if (gc != null)
                  expect(gc.editable, false, `${p.name} is editable for a View-only user`);
              }
            } finally {
              grid.detach();
              editor.detach();
            }
          });
        } finally {
          // The grant is ours whatever the body did — never leave the probe
          // user holding View on the fixture table.
          await table.revoke(probe.group, 'View');
        }
        return 'checked';
      });
      // withRestrictedUser resolves null when it could not build a restricted
      // session — say so instead of reporting a green run that checked nothing.
      expect(outcome, 'checked',
        'read-only degradation was NOT verified: no restricted session (see the console for why)');
    } finally {
      grok.dapi.domains.invalidateUiCaches();
      await cleanup(prefix);
    }
  });

  test('detachEditor: the grid drops its subscriptions with the viewer, and attaching another editor replaces the first', async () => {
    const prefix = `fe-detach-${stamp()}`;
    await seed(prefix, 1);
    const first = await editorFor(prefix);
    const second = await editorFor(prefix);
    try {
      const grid = DG.Grid.create(first.dataFrame);
      grid.attachEditor(first);
      expect(grid.editor === first, true, 'the first editor was not attached');
      grid.attachEditor(second);
      expect(grid.editor === second, true, 'attaching another editor did not replace the first');
      expect(grid.dataFrame.dart === second.dataFrame.dart, false,
        'attaching an editor must not rebind the frame by itself — onRefreshed does');
      grid.detachEditor();
      expect(grid.editor, null, 'detachEditor left the editor attached');
      grid.attachEditor(first);
      grid.detach();
      expect(grid.editor, null, 'detach() did not drop the editor with the viewer');
    } finally {
      first.detach();
      second.detach();
      await cleanup(prefix);
    }
  });
  test('draftId() is a v4 uuid — no secure context required', async () => {
    const id = DomainFrameEditor.draftId();
    expect(DomainFrameEditor.isDraftId(id), true, `not a draft id: ${id}`);
    expect(/^~new:[0-9a-f]{8}-[0-9a-f]{4}-4[0-9a-f]{3}-[89ab][0-9a-f]{3}-[0-9a-f]{12}$/.test(id), true,
      `draftId() is not a v4 uuid: ${id}`);
    expect(DomainFrameEditor.draftId() === id, false, 'draftId() repeated itself');
  });

  test('the editing cell colors and the tooltip surface are the platform ones', async () => {
    expect(DG.Grid.INVALID_CELL_COLOR, DG.Color.gridWarningBackground,
      'the invalid-cell background left the platform palette');
    expect(typeof ui.tooltip.show, 'function', 'ui.tooltip lost show() when it moved to its own module');
    expect(ui.tooltip instanceof ui.Tooltip, true, 'ui.tooltip is no longer a Tooltip');
  });
});
