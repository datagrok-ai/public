import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import {after, category, expect, expectArray, waitUntil} from '@datagrok-libraries/test/src/test';
import {Control, Scope} from '@datagrok-libraries/u2';
import {byName, user} from '@datagrok-libraries/u2/testing';
import {PROPS} from '../model';
import {editColumns, openColumnsDialogs} from '../settings/columns-dialog';
import {openOrderByDialogs, orderByDialog} from '../viewer/order-by-dialog';
import {LINES, VIEWER_TYPE, addCards, gridOf, openMenu, openSpgi, pick, rendered, select, shown, shownIds,
  shownMenus, test, viewerOf} from './viewer-utils';
import {cardsPerSlide} from '../export/pptx';

const delay = (ms: number) => new Promise<void>((resolve) => setTimeout(resolve, ms));

/** What saving files does while `body` runs: the object URLs made and revoked, and the downloads started (their file
 * names); no file is saved. */
async function downloads(body: (seen: {made: string[], revoked: string[], saved: string[]}) => Promise<void>):
  Promise<void> {
  const seen = {made: [] as string[], revoked: [] as string[], saved: [] as string[]};
  const [create, revoke, click] = [URL.createObjectURL, URL.revokeObjectURL, HTMLAnchorElement.prototype.click];
  URL.createObjectURL = (file: Blob | MediaSource) => {
    const url = create.call(URL, file);
    seen.made.push(url);
    return url;
  };
  URL.revokeObjectURL = (url: string) => {
    seen.revoked.push(url);
    revoke.call(URL, url);
  };
  HTMLAnchorElement.prototype.click = function(this: HTMLAnchorElement) {
    if (this.download)
      seen.saved.push(this.download);
    else
      click.call(this);
  };
  try {
    await body(seen);
  } finally {
    [URL.createObjectURL, URL.revokeObjectURL, HTMLAnchorElement.prototype.click] = [create, revoke, click];
  }
}

category('Viewer: lifecycle', () => {
  after(async () => grok.shell.closeAll());

  // the platform's dock keeps a scrolled element of a closed panel for good (DockManager._savedScrolls): the cards'
  // grid, scrolled, is one; a test cannot collect garbage, so it checks what the element still links to
  test('closed while its cards are scrolled, the cards\' grid element is out of the page, empty and no control\'s: ' +
    'nothing of the viewer or its table is reachable from it', async () => {
    const tv = await openSpgi();
    select(tv.dataFrame, Array.from({length: 60}, (_, i) => i));
    const viewer = await addCards(tv, LINES);
    await rendered(viewer, 60);
    const grid = gridOf(viewer).root;
    grid.scrollTop = 600;
    await waitUntil(() => grid.scrollTop > 0, 'the cards did not scroll', 3000);
    viewer.close();
    await waitUntil(() => viewer.isDetached, 'the viewer did not close', 3000);
    expect(grid.parentNode, null, 'the grid is still in the cards\' DOM');
    expect(grid.childNodes.length, 0, 'the grid still holds its content');
    expect(Control.forElement(grid) === undefined, true, 'the grid is still a control\'s');
    tv.close();
  });

  // the platform keeps a closed JS viewer made by its function (its widget registry): what it keeps must be small
  test('closed, the viewer keeps nothing of its table: no cards, settings, DOM, canvases, menu or dialog',
    async () => {
      const tv = await openSpgi();
      select(tv.dataFrame, [0, 1, 2, 3]);
      const viewer = await addCards(tv, LINES);
      await rendered(viewer, 4);
      expect(viewer.root.querySelectorAll('canvas').length > 0, true, 'structures to let go of');
      await openMenu(viewer);
      viewer.close();
      await waitUntil(() => viewer.isDetached, 'the viewer did not close', 3000);
      expect(viewer.cards, null, 'the cards (their state holds the table and the view\'s grid) were kept');
      expect(viewer.settings, null, 'the settings (the table\'s columns) were kept');
      expect(viewer.root.childElementCount, 0, 'the cards\' DOM and canvases were kept');
      expect(viewer.attachment, null, 'what the viewer built for its table is still owned');
      expect(shownMenus().length, 0, 'a menu was left');
      tv.close();
    });

  test('closed or not, a closed Columns or Order by dialog leaves its registry', async () => {
    const tv = await openSpgi();
    select(tv.dataFrame, [0, 1, 2]);
    const handle = tv.addViewer(VIEWER_TYPE, {[PROPS.columns]: JSON.stringify(LINES.map((c) => ({columns: [c]})))});
    const viewer = await viewerOf(handle);
    await rendered(viewer, 3);
    const columns = editColumns(new DG.Viewer(handle.dart).propertyTarget, handle.props.getProperty(PROPS.columns));
    expect(openColumnsDialogs.get(viewer) === columns, true, 'the open Columns dialog is the viewer\'s');
    columns.close();
    expect(openColumnsDialogs.has(viewer), false, 'the closed Columns dialog stayed in the registry');
    // opened here, not from the menu: the menu's Order by is the package bundle's, whose registry this bundle cannot
    // read
    const state = viewer.cards!;
    const owner = viewer.attachment!;
    const orderBy = owner.build(() => orderByDialog(state, owner));
    expect(openOrderByDialogs.get(state) === orderBy, true, 'the open Order by dialog is the viewer\'s');
    orderBy.close();
    expect(openOrderByDialogs.has(state), false, 'the closed Order by dialog stayed in the registry');
    tv.close();
  });

  test('switched to another table, the viewer shows and follows it, and back; nothing left live', async () => {
    const tv = await openSpgi();
    const df = tv.dataFrame;
    const other = df.clone();
    other.name = 'SPGI copy';
    const otherView = grok.shell.addTableView(other);
    grok.shell.v = tv;
    select(df, [0, 1, 2]);
    select(other, [5, 6, 7, 8]);
    const viewer = await addCards(tv, LINES);
    await rendered(viewer, 3);
    const live = Scope.liveCount;
    viewer.dataFrame = other;
    await rendered(viewer, 4);
    expectArray(viewer.cards!.cards.peek(), [5, 6, 7, 8]);
    select(other, [9, 10]);
    await rendered(viewer, 2);
    expectArray(shownIds(viewer), [9, 10].map((row) => other.col('Id')!.getString(row)));
    viewer.dataFrame = df;
    await rendered(viewer, 3);
    select(df, [0]);
    await rendered(viewer, 1);
    expectArray(shownIds(viewer), [df.col('Id')!.getString(0)]);
    // the menu and Order by belong to the table it shows now
    pick(await openMenu(viewer, 300, 300), 'Order by...');
    await waitUntil(() => shown('dialog').length === 1, 'no Order by dialog after the switches', 3000);
    await delay(300);
    expect(shown('dialog').length, 1, 'the Order by dialog closed at once');
    user.click(byName(shown('dialog')[0], 'Close'));
    await waitUntil(() => Scope.liveCount <= live, `live scopes: ${Scope.liveCount}, were ${live}`, 3000);
    viewer.close();
    otherView.close();
    tv.close();
  });

  test('closed during a render, the structures on their way draw nothing and announce nothing', async () => {
    const tv = await openSpgi();
    select(tv.dataFrame, Array.from({length: 20}, (_, i) => i));
    const viewer = await addCards(tv, LINES);
    await rendered(viewer, 20);
    await waitUntil(() => !viewer.isRenderPending, 'the structures were not drawn', 5000);
    let renders = 0;
    const listening = Scope.root('test');
    listening.subscribe(viewer.onRendered, () => renders++);
    // every card again: new structure draws start, and the viewer closes in the same task
    viewer.props.setAll({[PROPS.cardWidth]: 170});
    const pending = viewer.isRenderPending;
    const canvases = [...viewer.root.querySelectorAll<HTMLCanvasElement>('.datagrid-card canvas')];
    viewer.close();
    await delay(1500);
    expect(pending, true, 'the cards were drawing when the viewer closed');
    expect(canvases.length > 0, true, 'canvases on their way');
    expect(canvases.filter((canvas) => canvas.width !== 300 || canvas.height !== 150).length, 0,
      'a closed card\'s structure was drawn');
    expect(renders, 0, 'onRendered fired for the closed viewer');
    listening.dispose();
    tv.close();
  });
});

category('PowerPoint export: download', () => {
  after(async () => grok.shell.closeAll());

  test('the deck is saved and its object URL let go once the browser has taken it', async () => {
    await downloads(async (seen) => {
      const tv = await openSpgi();
      select(tv.dataFrame, [0, 1, 2]);
      const viewer = await addCards(tv, LINES);
      await rendered(viewer, 3);
      pick(await openMenu(viewer), 'Export all to PowerPoint (3)');
      await waitUntil(() => seen.saved.length === 1, 'no deck was saved', 30000);
      await waitUntil(() => seen.revoked.length === seen.made.length, 'the deck\'s object URL was kept', 3000);
      expectArray(seen.saved, ['Datagrid.pptx']);
      expect(seen.made.length, 1, 'object URLs made');
      tv.close();
    });
  });

  test('past 1000 cards an export asks first, naming the cards and the slides: CANCEL saves nothing; at 1000 it ' +
    'starts at once', async () => {
    await downloads(async (seen) => {
      const tv = await openSpgi();
      const df = tv.dataFrame;
      select(df, Array.from({length: 1001}, (_, i) => i));
      const viewer = await addCards(tv, LINES);
      await rendered(viewer, 1001);
      const asking = () => shown('dialog').filter((dialog) => dialog.textContent!.includes('Export to PowerPoint'));
      pick(await openMenu(viewer), 'Export all to PowerPoint (1001)');
      await waitUntil(() => asking().length === 1, 'no question before 1001 cards', 3000);
      const slides = Math.ceil(1001 / cardsPerSlide(viewer.settings!));
      expect(asking()[0].textContent!.includes(`Export 1,001 cards to PowerPoint, on ${slides} slides?`), true,
        asking()[0].textContent!);
      user.click(byName(asking()[0], 'CANCEL'));
      await waitUntil(() => asking().length === 0, 'CANCEL did not close the question', 3000);
      df.selection.set(1000, false);
      await rendered(viewer, 1000);
      const exported = viewer.exportCards(viewer.cards!.cards.peek());
      expect(asking().length, 0, 'asked at 1000 cards');
      await exported;
      // the deck of 1000 cards is on its way: closing the viewer stops it
      tv.close();
      expect(seen.saved.length, 0);
    });
  });

  test('an export the viewer closes during stops, and saves nothing', async () => {
    await downloads(async (seen) => {
      const tv = await openSpgi();
      select(tv.dataFrame, Array.from({length: 25}, (_, i) => i));
      const viewer = await addCards(tv, LINES);
      await rendered(viewer, 25);
      pick(await openMenu(viewer), 'Export all to PowerPoint (25)');
      viewer.close();
      // a whole deck of 25 cards takes about 0.6 s here
      await delay(2000);
      expect(seen.saved.length, 0, 'a deck was saved after the viewer closed');
      expect(seen.made.length, 0, 'an object URL was made after the viewer closed');
      tv.close();
    });
  });
});
