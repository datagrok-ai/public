import type * as _grok from 'datagrok-api/grok';
import type * as _DG from 'datagrok-api/dg';
declare let grok: typeof _grok, DG: typeof _DG;

import {category, expect, test, waitUntil} from '@datagrok-libraries/test/src/test';

// The unit of work: DG.DomainSession saves several DomainFrameEditors as ONE
// /transaction; a row that does not exist yet carries a draft id ('~new:…') the
// other editor's rows may reference. Fixture: apitests.item (parent) and
// apitests.item_event (child, item_id ref). Every test cleans its prefix up.
category('Dapi: domain session', () => {
  const items = () => grok.dapi.domains.table('apitests.item');
  const events = () => grok.dapi.domains.table('apitests.item_event');
  const stamp = () => `${Date.now()}-${Math.floor(Math.random() * 1e6)}`;
  const like = (property: string, prefix: string): any =>
    ({property, operator: 'like', value: `${prefix}%`});

  type Editor = _DG.DomainFrameEditor;

  const itemsEditor = (prefix: string): Promise<Editor> =>
    DG.DomainFrameEditor.create(items() as any, {query: {filter: like('sku', prefix), sort: 'sku'}, quiet: true});
  const eventsEditor = (prefix: string): Promise<Editor> =>
    DG.DomainFrameEditor.create(events() as any, {query: {filter: like('kind', prefix), sort: 'kind'}, quiet: true});

  async function cleanup(prefix: string): Promise<void> {
    try {
      await events().deleteWhere(like('kind', prefix));
      await items().deleteWhere(like('sku', prefix));
    } catch (e) {
      console.error(`session fixture ${prefix} not cleaned up: ${e}`);
    }
  }

  test('draft ids: addRow stamps ~new:, buildOps emits ref and $-rewrites a sibling draft reference', async () => {
    const prefix = `ds-draft-${stamp()}`;
    const parent = await itemsEditor(prefix);
    const child = await eventsEditor(prefix);
    try {
      const row = parent.addRow({sku: `${prefix}-0`, name: 'Draft item'});
      const draft = parent.dataFrame.get('id', row);
      expect(DG.DomainFrameEditor.isDraftId(draft), true, `addRow did not stamp a draft id: ${draft}`);
      child.addRow({item_id: draft, kind: `${prefix}-ev`, amount: 1});
      const [insert] = parent.buildOps();
      expect(insert.op.ref, draft, 'the insert op does not name its draft id as ref');
      expect('id' in (insert.op.values as any), false, 'the draft id leaked into the insert values');
      const [event] = child.buildOps(new Set([draft]));
      expect((event.op.values as any).item_id, `$${draft}`, 'the sibling draft reference was not rewritten to $ref');
    } finally {
      parent.detach();
      child.detach();
    }
  });

  test('onDirtyChanged reports the first edit and the discard', async () => {
    const editor = await itemsEditor(`ds-dirty-${stamp()}`);
    const session = new DG.DomainSession([editor]);
    const seen: boolean[] = [];
    const sub = session.onDirtyChanged.subscribe((dirty) => seen.push(dirty));
    try {
      editor.addRow({name: 'Draft item'});
      editor.discard();
      expect(seen.join(), 'true,false');
    } finally {
      sub.unsubscribe();
      session.dispose();
      editor.detach();
    }
  });

  test('draftIds lists the draft rows only', async () => {
    const prefix = `ds-ids-${stamp()}`;
    await items().insert({sku: `${prefix}-0`, name: 'Saved'});
    const editor = await itemsEditor(prefix);
    try {
      const draft = editor.dataFrame.get('id', editor.addRow({sku: `${prefix}-1`, name: 'Draft'}));
      expect([...editor.draftIds()].join(), draft);
    } finally {
      editor.detach();
      await cleanup(prefix);
    }
  });

  test('two editors, one transaction: a draft item referenced by a draft event', async () => {
    const prefix = `ds-tx-${stamp()}`;
    const parent = await itemsEditor(prefix);
    const child = await eventsEditor(prefix);
    try {
      const row = parent.addRow({sku: `${prefix}-0`, name: 'Draft item'});
      const draft = parent.dataFrame.get('id', row);
      child.addRow({item_id: draft, kind: `${prefix}-ev`, amount: 1});
      const session = new DG.DomainSession([parent, child]);
      expect(session.changeCount, 2, 'the session does not aggregate changeCount');
      let saved: _DG.DomainSaveResult | null = null;
      session.onSaved.subscribe((r: _DG.DomainSaveResult) => saved = r);
      expect(await session.save(), true, 'the session save did not land');
      expect(parent.isDirty || child.isDirty, false, 'an editor stayed dirty after the session save');
      const itemId = parent.dataFrame.get('id', 0);
      expect(DG.DomainFrameEditor.isDraftId(itemId), false, 'the draft id was not replaced by the server id');
      expect(saved!.inserted, 2, `the session result does not sum the slices: ${JSON.stringify(saved)}`);
      expect(saved!.assigned[draft], itemId, 'assigned does not map the draft id to the server id');
      expect(child.dataFrame.get('item_id', 0), itemId, 'the event does not point at the inserted item');
      const server = await events().get(child.dataFrame.get('id', 0));
      expect(server.item_id, itemId, 'the server resolved the $ref to another id');
      const audit = await items().audit(itemId);
      const eventAudit = await events().audit(server.id);
      expect(audit[0]?.tx_id != null && audit[0].tx_id === eventAudit[0]?.tx_id, true,
        `the two inserts do not share one tx_id: ${audit[0]?.tx_id} vs ${eventAudit[0]?.tx_id}`);
    } finally {
      parent.detach();
      child.detach();
      await cleanup(prefix);
    }
  });

  test('a failing post-save re-read still resolves the draft reference in the child frame', async () => {
    const prefix = `ds-ref-${stamp()}`;
    const parent = await itemsEditor(prefix);
    const child = await eventsEditor(prefix);
    try {
      const row = parent.addRow({sku: `${prefix}-0`, name: 'Draft item'});
      const draft = parent.dataFrame.get('id', row);
      child.addRow({item_id: draft, kind: `${prefix}-ev`, amount: 1});
      // Fault injection, restored in `finally` (not a mock): the post-save enrichment must not be what resolves the ref.
      (child.client as any).query = async () => { throw new Error('post-save re-read refused'); };
      const session = new DG.DomainSession([parent, child]);
      expect(await session.save(), true, 'the session save did not land');
      const itemId = parent.dataFrame.get('id', 0);
      expect(DG.DomainFrameEditor.isDraftId(child.dataFrame.get('item_id', 0)), false,
        'the draft reference survived the save in the child frame');
      expect(child.dataFrame.get('item_id', 0), itemId, 'the child does not point at the inserted item');
      expect(parent.isDirty || child.isDirty, false, 'a failed re-read left an editor dirty');
      const server = await events().get(child.dataFrame.get('id', 0));
      expect(server.item_id, itemId, 'the transaction did not commit the resolved reference');
    } finally {
      delete (child.client as any).query;
      parent.detach();
      child.detach();
      await cleanup(prefix);
    }
  });

  test('a 409 in the child retries the whole batch after reload; dismiss leaves both editors pending', async () => {
    const prefix = `ds-409-${stamp()}`;
    const [item] = await items().insert({sku: `${prefix}-0`, name: 'Item'});
    const [event] = await events().insert({item_id: item.id, kind: `${prefix}-ev`, amount: 1});
    const original = (DG.DomainObjectHandler as any).showConflictDialog;
    let decision: 'reload' | null = 'reload';
    let asked = 0;
    (DG.DomainObjectHandler as any).showConflictDialog = async () => {
      asked++;
      return decision;
    };
    try {
      let parent = await itemsEditor(prefix);
      let child = await eventsEditor(prefix);
      parent.setValue(0, 'name', 'Renamed');
      child.setValue(0, 'amount', 2);
      await events().update(event.id, {amount: 9});
      let session = new DG.DomainSession([parent, child]);
      expect(await session.save(), true, 'the reload path did not finish the save');
      expect(asked, 1, 'the conflict dialog was not consulted once');
      expect(parent.isDirty || child.isDirty, false, 'the retried batch left edits pending');
      expect((await items().get(item.id)).name, 'Renamed', 'the parent edit did not land on the retry');
      expect((await events().get(event.id)).amount, 9, 'reload did not keep the server value');
      parent.detach();
      child.detach();

      decision = null;
      asked = 0;
      parent = await itemsEditor(prefix);
      child = await eventsEditor(prefix);
      parent.setValue(0, 'name', 'Never saved');
      child.setValue(0, 'amount', 3);
      await events().update(event.id, {amount: 10});
      session = new DG.DomainSession([parent, child]);
      expect(await session.save(), false, 'a dismissed conflict reported success');
      expect(child.errorOf(0, 'amount')?.kind, 'conflict', 'the dismissed conflict left no marker');
      expect(parent.isDirty && child.isDirty, true, 'a dismissed conflict dropped an edit');
      expect((await items().get(item.id)).name, 'Renamed', 'the parent edit landed despite the dismissal');
      parent.detach();
      child.detach();
    } finally {
      (DG.DomainObjectHandler as any).showConflictDialog = original;
      await cleanup(prefix);
    }
  });

  test('a validation error in the second editor lands on its cell and nothing landed for the first', async () => {
    const prefix = `ds-invalid-${stamp()}`;
    const [item] = await items().insert({sku: `${prefix}-0`, name: 'Item'});
    await events().insert({item_id: item.id, kind: `${prefix}-ev`, amount: 1});
    const child = await eventsEditor(prefix);
    const parent = await itemsEditor(prefix);
    try {
      child.setValue(0, 'amount', 5);
      // A duplicate sku is unique server-side only: the client validator lets it through.
      const row = parent.addRow({sku: `${prefix}-0`, name: 'Duplicate'});
      expect(parent.errorCount, 0, 'the client rejected the duplicate before the server saw it');
      const session = new DG.DomainSession([child, parent]);
      expect(await session.save(), false, 'a duplicate sku was accepted');
      expect(parent.errorOf(row, 'sku')?.kind, 'refused', 'the server error did not reach the second editor');
      expect(child.isDirty, true, 'the first editor lost its edit');
      expect((await items().get(item.id)).name, 'Item', 'the transaction did not roll back');
    } finally {
      parent.detach();
      child.detach();
      await cleanup(prefix);
    }
  });

  test('lastRefusal holds the refusal sentence and a successful save clears it', async () => {
    const prefix = `ds-refusal-${stamp()}`;
    const [item] = await items().insert({sku: `${prefix}-0`, name: 'Item'});
    const child = await eventsEditor(prefix);
    const parent = await itemsEditor(prefix);
    try {
      child.addRow({item_id: item.id, kind: `${prefix}-ev`, amount: 1});
      const row = parent.addRow({sku: `${prefix}-0`, name: 'Duplicate'});
      const session = new DG.DomainSession([child, parent], {quiet: true});
      expect(session.lastRefusal, null, 'a session refused before its first save');
      expect(await session.save(), false, 'a duplicate sku was accepted');
      const refusal = session.lastRefusal!;
      expect(refusal != null, true, 'the refused save left no lastRefusal');
      expect(refusal.editor === parent, true, 'lastRefusal names the wrong editor');
      expect(refusal.message, parent.errorOf(row, 'sku')?.message,
        'lastRefusal does not say what the cell says');
      expect(typeof refusal.opIndex, 'number', 'lastRefusal carries no opIndex');
      expect(refusal.code, 'validation');
      parent.setValue(row, 'sku', `${prefix}-1`);
      expect(await session.save(), true, 'the corrected batch did not land');
      expect(session.lastRefusal, null, 'a successful save did not clear lastRefusal');
    } finally {
      parent.detach();
      child.detach();
      await cleanup(prefix);
    }
  });

  test('confirmDiscardChanges(session) saves once (one transaction)', async () => {
    const prefix = `ds-gate-${stamp()}`;
    const [item] = await items().insert({sku: `${prefix}-0`, name: 'Item'});
    const parent = await itemsEditor(prefix);
    const child = await eventsEditor(prefix);
    try {
      parent.setValue(0, 'name', 'Gated');
      child.addRow({item_id: item.id, kind: `${prefix}-ev`, amount: 1});
      const session = new DG.DomainSession([parent, child]);
      let saves = 0;
      session.onSaved.subscribe(() => saves++);
      const gate = DG.confirmDiscardChanges(session, {action: 'leave'});
      const saveButton = () => Array.from(document.querySelectorAll('.d4-dialog button'))
        .find((b) => b.textContent?.trim() === 'SAVE') as HTMLElement | undefined;
      await waitUntil(() => saveButton() != null, 'the unsaved-changes dialog did not open');
      saveButton()!.click();
      expect(await gate, true, 'the gate did not let the caller proceed after the save');
      expect(saves, 1, 'the session did not save exactly once');
      expect(session.isDirty, false, 'the gate left the session dirty');
      // The trail is oldest first, and the item was inserted before the gate:
      // its LAST entry is the update the gate save wrote.
      const last = (trail: any[]): any => trail[trail.length - 1];
      const audit = last(await items().audit(item.id));
      const eventAudit = last(await events().audit(child.dataFrame.get('id', 0)));
      expect(audit?.tx_id != null && audit.tx_id === eventAudit?.tx_id, true,
        `the gate save was not one transaction: ${audit?.tx_id} vs ${eventAudit?.tx_id}`);
    } finally {
      parent.detach();
      child.detach();
      await cleanup(prefix);
    }
  });

  test('editor.save() is a session of one — same counters as before', async () => {
    const prefix = `ds-one-${stamp()}`;
    await items().insert({sku: `${prefix}-0`, name: 'Item'});
    const editor = await itemsEditor(prefix);
    try {
      let result: _DG.DomainSaveResult | null = null;
      editor.onSaved.subscribe((r) => result = r);
      editor.setValue(0, 'name', 'Alone');
      expect(await editor.save(), true, 'the lone save did not land');
      expect(JSON.stringify(result), JSON.stringify({inserted: 0, updated: 1, deleted: 0, assigned: {}}),
        'the lone save reports other counters');
    } finally {
      editor.detach();
      await cleanup(prefix);
    }
  });

  test('a literal leading $ round-trips', async () => {
    const prefix = `ds-dollar-${stamp()}`;
    const [item] = await items().insert({sku: `${prefix}-0`, name: 'Item'});
    const editor = await itemsEditor(prefix);
    try {
      editor.setValue(0, 'name', '$100');
      expect((editor.buildOps()[0].op.values as any).name, '$$100', 'a leading $ was not escaped');
      expect(await editor.save(), true, 'the save did not land');
      expect((await items().get(item.id)).name, '$100', 'the literal $ did not round-trip');
    } finally {
      editor.detach();
      await cleanup(prefix);
    }
  });

  test('a cell holding a prototype key survives a save that assigned a draft id', async () => {
    const prefix = `ds-proto-${stamp()}`;
    const editor = await itemsEditor(prefix);
    try {
      // the post-save re-read would heal a corrupted cell; the frame must be right without it
      (editor.client as any).query = async () => { throw new Error('post-save re-read refused'); };
      const row = editor.addRow({sku: `${prefix}-0`, name: 'constructor'});
      expect(await editor.save(), true, 'the save did not land');
      expect(DG.DomainFrameEditor.isDraftId(editor.dataFrame.get('id', row)), false,
        'the draft id was not replaced by the server id');
      expect(editor.dataFrame.get('name', row), 'constructor',
        'the draft-id lookup wrote an inherited value into the cell');
    } finally {
      delete (editor.client as any).query;
      editor.detach();
      await cleanup(prefix);
    }
  });

  test('two editors holding the same row are refused before anything is sent', async () => {
    const prefix = `ds-overlap-${stamp()}`;
    const [item] = await items().insert({sku: `${prefix}-0`, name: 'Item'});
    const first = await itemsEditor(prefix);
    const second = await itemsEditor(prefix);
    try {
      first.setValue(0, 'name', 'First');
      second.setValue(0, 'quantity', 7);
      const session = new DG.DomainSession([first, second], {quiet: true});
      expect(await session.save(), false, 'an overlapping batch was sent');
      expect(first.isDirty && second.isDirty, true, 'the refusal dropped an edit');
      expect((await items().get(item.id)).name, 'Item', 'the overlapping batch reached the server');
    } finally {
      first.detach();
      second.detach();
      await cleanup(prefix);
    }
  });

  test('rebind resolves a draft reference in an editor that was not in the batch, pristine', async () => {
    const prefix = `ds-rebind-${stamp()}`;
    const parent = await itemsEditor(prefix);
    const child = await eventsEditor(prefix);
    try {
      const row = parent.addRow({sku: `${prefix}-0`, name: 'Draft item'});
      const draft = parent.dataFrame.get('id', row);
      const event = child.addRow({item_id: draft, kind: `${prefix}-ev`, amount: 1}, {pristine: true});
      expect(child.isDirty, false, 'a pristine row armed the child editor');
      const session = new DG.DomainSession([parent], {quiet: true});
      let assigned: {[draftId: string]: string} = {};
      session.onSaved.subscribe((r: _DG.DomainSaveResult) => assigned = r.assigned);
      expect(await session.save(), true, 'the parent save did not land');
      const itemId = parent.dataFrame.get('id', 0);
      child.rebind(assigned);
      expect(child.dataFrame.get('item_id', event), itemId, 'rebind did not resolve the draft reference');
      expect(child.isDirty, false, 'rebind made the pristine editor dirty');
      expect(child.changeCount, 0, 'rebind counted a change');
      expect(child.stateOf(event), 'new', 'rebind changed the row state');
      expect(Object.keys(child.changesOf(event)).length, 0, 'rebind recorded an original value');
      expect(await child.save(), true, 'the rebound child did not save');
      expect((await events().get(child.dataFrame.get('id', 0))).item_id, itemId,
        'the child does not point at the saved parent');
    } finally {
      parent.detach();
      child.detach();
      await cleanup(prefix);
    }
  });

  test('rebind rewrites exact draft ids only', async () => {
    const prefix = `ds-exact-${stamp()}`;
    const editor = await itemsEditor(prefix);
    try {
      const row = editor.addRow({sku: `${prefix}-0`});
      const draft = editor.dataFrame.get('id', row);
      editor.setValue(row, 'name', `$${draft}`);
      const other = editor.addRow({sku: `${prefix}-1`, name: 'constructor'});
      const before = editor.changeCount;
      editor.rebind({[`$${draft}`]: 'escaped', 'constructor': 'inherited'} as any);
      expect(editor.dataFrame.get('name', row), `$${draft}`, 'rebind rewrote the $-escaped wire form');
      expect(editor.dataFrame.get('name', other), 'constructor', 'rebind rewrote an inherited key');
      expect(editor.dataFrame.get('id', row), draft, 'rebind rewrote the editor\'s own draft id');
      expect(editor.changeCount, before, 'rebind changed the pending count');
    } finally {
      editor.detach();
    }
  });

  test('a staged restore rides the session save: one transaction with an insert beside it', async () => {
    const prefix = `ds-restore-${stamp()}`;
    const [gone] = await items().insert({sku: `${prefix}-0`, name: 'Deleted'});
    let trash: Editor | null = null;
    let child: Editor | null = null;
    try {
      await items().delete(gone.id);
      trash = await DG.DomainFrameEditor.create(items() as any,
        {query: {filter: like('sku', prefix), deleted: 'only'} as any, quiet: true});
      child = await eventsEditor(prefix);
      expect(trash.dataFrame.rowCount, 1, 'the trash editor does not hold the deleted row');
      trash.markRestored(0);
      child.addRow({item_id: gone.id, kind: `${prefix}-ev`, amount: 1});

      const session = new DG.DomainSession([trash, child]);
      expect(session.changeCount, 2, 'the session does not count the staged restore');
      expect(await session.save(), true, 'the session save did not land');
      expect(trash.isDirty || child.isDirty, false, 'an editor stayed dirty after the session save');
      expect(trash.dataFrame.get(DG.DOMAIN_DELETED_COLUMN, 0), false, 'the restored row still reads as deleted');
      expect((await items().query({filter: like('sku', prefix)})).length, 1,
        'the restored row is not in a default query');

      // The restore and the insert are ONE transaction: the parent is live by the
      // time its new child is written, and both audit rows share a tx_id.
      const undelete = (await items().audit(gone.id)).find((a) => a.op === 'undelete');
      const inserted = (await events().audit(child.dataFrame.get('id', 0)))[0];
      expect(undelete?.tx_id != null && undelete!.tx_id === inserted?.tx_id, true,
        `the restore and the insert do not share one tx_id: ${undelete?.tx_id} vs ${inserted?.tx_id}`);
    } finally {
      trash?.detach();
      child?.detach();
      await cleanup(prefix);
    }
  });

  test('a delete of a row deleted elsewhere lands, and the rest of the batch is sent', async () => {
    const prefix = `ds-gone-${stamp()}`;
    const [gone, other] = (await items().insert([{sku: `${prefix}-0`, name: 'Gone'}, {sku: `${prefix}-1`, name: 'Other'}]))
      .map((r) => r.id);
    const editor = await itemsEditor(prefix);
    try {
      editor.markDeleted([0, 1]);
      await items().delete(gone);
      expect(await new DG.DomainSession([editor]).save(), true, 'the batch was refused');
      expect(editor.dataFrame.rowCount, 0, 'a deleted row stayed in the frame');
      expect((await items().get(other, {deleted: 'include'}))['~is_deleted'], true, 'the other delete was not sent');
    } finally {
      editor.detach();
      await cleanup(prefix);
    }
  });

  test('a draft deleted before save produces no op; unmarkDeleted restores new', async () => {
    const prefix = `ds-drop-${stamp()}`;
    const editor = await itemsEditor(prefix);
    try {
      const row = editor.addRow({sku: `${prefix}-0`, name: 'Draft'});
      editor.markDeleted(row);
      expect(editor.buildOps().length, 0, 'a deleted draft produced an op');
      editor.unmarkDeleted(row);
      expect(editor.stateOf(row), 'new', 'unmarkDeleted did not restore the draft to new');
      editor.markDeleted(row);
      expect(editor.prepareSave()?.length, 0, 'prepareSave did not resolve the deleted draft locally');
      expect(editor.dataFrame.rowCount, 0, 'the deleted draft survived prepareSave');
      expect(editor.isDirty, false, 'the resolved draft held the editor dirty');
    } finally {
      editor.detach();
    }
  });
}, {owner: 'askalkin@datagrok.ai'});
