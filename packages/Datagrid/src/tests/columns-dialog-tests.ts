import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import {after, category, expect, expectArray, test, waitUntil} from '@datagrok-libraries/test/src/test';
import {Control, Dialog} from '@datagrok-libraries/u2';
import {byItem, byKind, byName, byPart, state, u2test, user} from '@datagrok-libraries/u2/testing';
import {ColumnLine, PROPS} from '../model';
import {editColumns, showColumnsDialog} from '../settings/columns-dialog';
import {PackageFunctions} from '../package';
import {DataGridViewer} from '../viewer/data-grid-viewer';
import {VIEWER_TYPE, addCards, openSpgi, select, viewerOf} from './viewer-utils';

/** The tag whose values group the test table's columns in the picker, and those values. */
const GROUP_TAG = 'group';
const GROUPS: Record<string, string> = {'TPSA': 'Compound properties', 'LogD': 'Project datasets',
  'Average Mass': 'Compound properties', 'Series': 'Series and scaffolds', 'Competition assay': 'Project datasets'};
/** The test table's default columns, as a viewer's `defaultColumns` gives them. */
const DEFAULT_COLUMNS = JSON.stringify({Compounds: ['LogD', 'Competition assay']});

function table(name = 'Compounds'): DG.DataFrame {
  const columns = ['Id', 'TPSA', 'LogD', 'Average Mass', 'Series', 'Competition assay', '~hidden', 'Notes'];
  const df = DG.DataFrame.fromColumns(columns.map((column) => DG.Column.fromStrings(column, ['x'])));
  df.name = name;
  Object.entries(GROUPS).forEach(([column, group]) => df.col(column)!.setTag(GROUP_TAG, group));
  return df;
}

const START: ColumnLine[] = [{columns: ['TPSA']}, {columns: ['LogD', 'Series'], label: 'Mixed'},
  {columns: ['Average Mass']}];
const UNNAMED: ColumnLine[] = [{columns: ['TPSA']}, {columns: ['LogD', 'Series']}, {columns: ['Average Mass']}];

/** The Columns dialog over `lines` of a table of its own, its picker grouped unless `grouped` is false, and what
 * each OK handed over. */
function open(lines = START, grouped = true): {dialog: Dialog, written: ColumnLine[][], df: DG.DataFrame} {
  const written: ColumnLine[][] = [];
  const df = table();
  const dialog = showColumnsDialog(df, lines, (edited) => written.push(edited),
    {groupTag: grouped ? GROUP_TAG : ''});
  return {dialog, written, df};
}

/** A view of the test table with a datagrid whose `columns` is `columns` (its default columns those of
 * {@link DEFAULT_COLUMNS}), and the Columns editor opened on it as the property grid opens it; `writes` counts the
 * viewer's `columns` writes from then on. */
async function openEditor(columns = ''): Promise<{view: DG.TableView, handle: DG.Viewer, viewer: DataGridViewer,
  dialog: Dialog, writes: () => number}> {
  const view = grok.shell.addTableView(table());
  const handle = view.addViewer(VIEWER_TYPE, {[PROPS.defaultColumns]: DEFAULT_COLUMNS,
    [PROPS.columnGroupTag]: GROUP_TAG, ...columns === '' ? {} : {[PROPS.columns]: columns}});
  const viewer = await viewerOf(handle);
  const writes = countWrites(viewer);
  const dialog = editColumns(new DG.Viewer(handle.dart).propertyTarget, handle.props.getProperty(PROPS.columns));
  return {view, handle, viewer, dialog, writes};
}

/** Counts the viewer's `columns` writes from now on. */
function countWrites(viewer: DataGridViewer): () => number {
  let writes = 0;
  const changed = viewer.onPropertyChanged.bind(viewer);
  viewer.onPropertyChanged = (property) => {
    if (property?.name === PROPS.columns)
      writes++;
    changed(property);
  };
  return () => writes;
}

/** The "..." of the Columns row in the property grid the platform shows, or null. */
function columnsEllipsis(): HTMLElement | null {
  for (const item of document.querySelectorAll('.grok-prop-panel tr.property-grid-item')) {
    if (item.querySelector('.property-grid-item-name-text')?.textContent?.trim() === 'Columns')
      return item.querySelector('button.property-grid-ellipsis-editor-ellipsis');
  }
  return null;
}

/** Shows the viewer's properties, as its menu's Properties does, and clicks the Columns row's "..." as a user does;
 * answers the Columns dialog open then. */
async function clickEllipsis(viewer: DataGridViewer): Promise<Dialog> {
  if (grok.shell.o !== viewer) {
    grok.shell.o = viewer;
    grok.shell.windows.showProperties = true;
  }
  let ellipsis: HTMLElement | null = null;
  await waitUntil(() => (ellipsis = columnsEllipsis()) !== null, 'the property grid shows no Columns "..."', 5000);
  user.click(ellipsis!);
  await waitUntil(() => named('columns') !== null, 'no single Columns dialog is open');
  return Control.forElement(named('columns')!) as Dialog;
}

/** The focused element, for a message. */
const focused = () => {
  const el = document.activeElement as HTMLElement | null;
  return `${el?.tagName} "${el?.getAttribute('aria-label') ?? el?.textContent?.slice(0, 40)}"`;
};

const json = (value: unknown) => JSON.stringify(value);
const linesInput = (within: Element | Dialog) => Control.forElement(byKind(within, 'records-input')[0])!;
/** The lines the dialog holds now, each one's columns joined with "+". */
const shown = (within: Element | Dialog) =>
  (state(linesInput(within)).value as unknown as ColumnLine[]).map((line) => line.columns.join('+'));
const count = (dialog: Dialog) => state(linesInput(dialog)).label;

/** A line's row, by its key: its columns joined with " / ". */
const row = (dialog: Dialog, columns: string) => byItem(byKind(dialog, 'records-input')[0], columns);
const handle = (dialog: Dialog, columns: string) => byPart(row(dialog, columns), 'handle');

/** What each row reads in `field` ("Label", "Export"), in row order. */
function fields(dialog: Dialog, field: string): unknown[] {
  return linesInput(dialog).getItems()!.list.map((item) => state(byName(row(dialog, item.key), field)).value);
}

const finder = (dialog: Dialog) => byName(dialog, 'Find and add columns') as HTMLInputElement;

/** What the picker's popup lists: "group (count): column, column" per heading. */
function offered(picker: HTMLElement): string[] {
  const popup = document.getElementById(picker.getAttribute('aria-controls') ?? '');
  return Array.from(popup?.querySelectorAll('[role="group"]') ?? []).map((group) => {
    const name = document.getElementById(group.getAttribute('aria-labelledby')!)!.textContent!;
    const heading = group.querySelector('[role="presentation"]')!.textContent!;
    const columns = Array.from(group.querySelectorAll('[role="option"]')).map((option) => option.textContent);
    return `${name} (${heading.slice(name.length)}): ${columns.join(', ')}`;
  });
}

/** The element named `name` on the page (a dialog), or null. */
function named(name: string): HTMLElement | null {
  try {
    return byName(document, name);
  } catch {
    return null;
  }
}

/** Opens a line's action menu and picks `items` in turn ("Join with", then a line in its submenu). */
function act(dialog: Dialog, columns: string, ...items: string[]): void {
  const actions = byName(row(dialog, columns), 'Line actions');
  user.click(actions);
  items.forEach((item) => user.pick(actions, item));
}

/** What stops the user from picking a line's menu item: the testing kit's refusal, which states the reason. */
function refusal(dialog: Dialog, columns: string, item: string): string {
  const actions = byName(row(dialog, columns), 'Line actions');
  user.click(actions);
  try {
    user.pick(actions, item);
    return '';
  } catch (e) {
    user.press(document.activeElement!, 'Escape');
    return (e as Error).message;
  }
}

/** Answers the confirmation named `name` with `button`: its action, or CANCEL. */
async function answer(name: string, button: string): Promise<void> {
  await waitUntil(() => named(name) !== null, `no ${name} confirmation`);
  user.click(byName(named(name)!, button));
  await waitUntil(() => named(name) === null, `the ${name} confirmation stays open`);
}

async function pressOK(dialog: Dialog): Promise<void> {
  user.click(dialog.getButton('OK')!);
  await waitUntil(() => !dialog.isOpen.peek(), 'OK leaves the dialog open');
}

/** The focus is in the dialog, and Escape pressed where it is closes the dialog without a write. */
async function escapeCloses(dialog: Dialog, written: ColumnLine[][]): Promise<void> {
  const focused = document.activeElement as HTMLElement;
  expect(dialog.root.contains(focused), true, `the focus is on ${focused.tagName} outside the dialog`);
  user.press(focused, 'Escape');
  await waitUntil(() => !dialog.isOpen.peek(), 'Escape left the dialog open');
  expect(written.length, 0);
}

category('Settings: columns dialog', () => {
  after(async () => grok.shell.closeAll());

  test('opens on the lines in the table: a row each with its label and Export check, the line count',
    u2test(async () => {
      const warnings: string[] = [];
      const warn = console.warn;
      console.warn = (...args: unknown[]) => {
        warnings.push(args.map(String).join(' '));
        warn(...args);
      };
      let dialog: Dialog;
      try {
        dialog = open([...START, {columns: ['Gone']}, {columns: ['Notes'], export: false}]).dialog;
      } finally {
        console.warn = warn;
      }
      expectArray(warnings.filter((warning) => warning.startsWith('u2')), []);
      expect(state(dialog).label, 'Columns');
      expect(state(linesInput(dialog)).name, 'lines');
      expectArray(shown(dialog), ['TPSA', 'LogD+Series', 'Average Mass', 'Notes']);
      expectArray(fields(dialog, 'Label'), ['TPSA', 'Mixed', 'Average Mass', 'Notes']);
      expectArray(fields(dialog, 'Export'), [true, true, true, false]);
      expect(count(dialog), 'Columns (5)');
      user.click(dialog.getButton('CANCEL')!);
    }));

  test('a renamed line shows its columns beside its label', u2test(async () => {
    const {dialog} = open();
    expect(row(dialog, 'LogD / Series').textContent!.includes('LogD / Series'), true);
    expect(row(dialog, 'TPSA').textContent!.includes('TPSA'), false);
    user.type(byName(row(dialog, 'TPSA'), 'Label'), 'Polar surface', {replace: true});
    await waitUntil(() => row(dialog, 'TPSA').textContent!.includes('TPSA'), 'the renamed line shows no columns');
    user.click(dialog.getButton('CANCEL')!);
  }));

  test('the picker: the columns on no line yet under their groups; picks add lines, the query stays',
    u2test(async () => {
      const {dialog, written} = open();
      const picker = finder(dialog);
      user.press(picker, 'ArrowDown');
      await waitUntil(() => offered(picker).length > 0, 'the picker offers nothing');
      expectArray(offered(picker), ['Other (2): Id, Notes', 'Project datasets (1): Competition assay']);
      user.type(picker, 'n');
      await waitUntil(() => offered(picker)[0] === 'Other (1): Notes', () => `"n" offers ${offered(picker)}`);
      expectArray(offered(picker), ['Other (1): Notes', 'Project datasets (1): Competition assay']);
      user.pick(picker, 'Competition assay');
      await waitUntil(() => offered(picker).length === 1, () => `after a pick the picker offers ${offered(picker)}`);
      expectArray(offered(picker), ['Other (1): Notes']);
      user.pick(picker, 'Notes');
      await waitUntil(() => offered(picker).length === 0, () => `after two picks the picker offers ${offered(picker)}`);
      expect(picker.value, 'n');
      expect(document.activeElement, picker);
      expect(count(dialog), 'Columns (6)');
      user.press(picker, 'Backspace');
      expectArray(shown(dialog), ['TPSA', 'LogD+Series', 'Average Mass', 'Competition assay', 'Notes']);
      await pressOK(dialog);
      expect(json(written[0].slice(3)), '[{"columns":["Competition assay"]},{"columns":["Notes"]}]');
    }));

  test('a click into the search box opens the list', u2test(async () => {
    const {dialog} = open();
    const picker = finder(dialog);
    expect(state(picker).open, false);
    user.click(picker);
    await waitUntil(() => offered(picker).length > 0, 'a click opened no list');
    user.click(dialog.getButton('CANCEL')!);
  }));

  test('the picker matches a group\'s name too', u2test(async () => {
    const {dialog} = open();
    const picker = finder(dialog);
    user.type(picker, 'project');
    await waitUntil(() => offered(picker).length > 0, 'the picker offers nothing');
    expectArray(offered(picker), ['Project datasets (1): Competition assay']);
    user.click(dialog.getButton('CANCEL')!);
  }));

  test('without a group tag the picker lists the columns in table order, under no heading', u2test(async () => {
    const {dialog} = open(START, false);
    const picker = finder(dialog);
    user.press(picker, 'ArrowDown');
    await waitUntil(() => state(picker).items!.count > 0, 'the picker offers nothing');
    expectArray(offered(picker), []);
    expectArray(state(picker).items!.list.map((item) => item.label), ['Id', 'Competition assay', 'Notes']);
    user.click(dialog.getButton('CANCEL')!);
  }));

  test('a pick, then OK: the picked line is saved, leaving the box adds nothing', u2test(async () => {
    const {dialog, written} = open();
    const picker = finder(dialog);
    user.type(picker, 'comp');
    await waitUntil(() => offered(picker).length > 0, 'the picker offers nothing');
    user.pick(picker, 'Competition assay');
    await pressOK(dialog);
    expect(json(written), json([[...START, {columns: ['Competition assay']}]]));
  }));

  test('two picks, then OK: both picked lines are saved, in the order picked', u2test(async () => {
    const {dialog, written} = open();
    const picker = finder(dialog);
    user.press(picker, 'ArrowDown');
    await waitUntil(() => offered(picker).length > 0, 'the picker offers nothing');
    user.pick(picker, 'Notes');
    await waitUntil(() => offered(picker)[0] === 'Other (1): Id',
      () => `after a pick the picker offers ${offered(picker)}`);
    user.pick(picker, 'Id');
    await pressOK(dialog);
    expect(json(written), json([[...START, {columns: ['Notes']}, {columns: ['Id']}]]));
  }));

  test('leaving the box with text that is no pick adds no line and keeps OK on', u2test(async () => {
    const {dialog, written} = open();
    const picker = finder(dialog);
    user.type(picker, 'zz');
    picker.blur();
    expectArray(shown(dialog), ['TPSA', 'LogD+Series', 'Average Mass']);
    expect(dialog.getButton('OK')!.getAttribute('aria-disabled') === 'true', false, 'OK is off');
    await pressOK(dialog);
    expect(json(written), json([START]));
  }));

  test('Enter on text that matches nothing adds no line and does not close the dialog', u2test(async () => {
    const {dialog, written} = open();
    const picker = finder(dialog);
    user.type(picker, 'zzz');
    await waitUntil(() => state(picker).open === true, 'the picker did not open');
    user.press(picker, 'Enter');
    expect(dialog.isOpen.peek(), true);
    expectArray(shown(dialog), ['TPSA', 'LogD+Series', 'Average Mass']);
    await pressOK(dialog);
    expect(json(written), json([START]));
  }));

  test('typing, then Escape: the list closes, the dialog stays and no line is added', u2test(async () => {
    const {dialog, written} = open();
    const picker = finder(dialog);
    user.type(picker, 'Not');
    await waitUntil(() => offered(picker).length > 0, 'the picker offers nothing');
    user.press(picker, 'Escape');
    await waitUntil(() => state(picker).open === false, 'Escape left the list open');
    expect(dialog.isOpen.peek(), true);
    expectArray(shown(dialog), ['TPSA', 'LogD+Series', 'Average Mass']);
    await pressOK(dialog);
    expect(json(written), json([START]));
  }));

  test('Backspace in the empty search box removes no line',
    u2test(async () => {
      const {dialog, written} = open();
      const picker = finder(dialog);
      for (let i = 0; i < 3; i++)
        user.press(picker, 'Backspace');
      expectArray(shown(dialog), ['TPSA', 'LogD+Series', 'Average Mass']);
      await pressOK(dialog);
      expect(json(written), json([START]));
    }));

  test('a row moves with Alt+arrow, as its drag handle moves it; OK writes the new order', u2test(async () => {
    const {dialog, written} = open();
    user.press(byName(row(dialog, 'TPSA'), 'Label'), 'ArrowDown', {altKey: true});
    await waitUntil(() => shown(dialog)[0] !== 'TPSA', 'Alt+↓ moved nothing');
    expectArray(shown(dialog), ['LogD+Series', 'TPSA', 'Average Mass']);
    await pressOK(dialog);
    expectArray(written[0].map((line) => line.columns.join('+')), ['LogD+Series', 'TPSA', 'Average Mass']);
  }));

  test('a row dragged by its handle down or up lands beside the row it is let go at; OK writes that order',
    u2test(async () => {
      const {dialog, written} = open();
      user.drag(handle(dialog, 'TPSA'), row(dialog, 'Average Mass'));
      await waitUntil(() => shown(dialog)[2] === 'TPSA', () => `dragged down: ${shown(dialog)}`);
      user.drag(handle(dialog, 'Average Mass'), row(dialog, 'LogD / Series'));
      await waitUntil(() => shown(dialog)[0] === 'Average Mass', () => `dragged up: ${shown(dialog)}`);
      await pressOK(dialog);
      expectArray(written[0].map((line) => line.columns.join('+')), ['Average Mass', 'LogD+Series', 'TPSA']);
    }));

  test('a line dropped onto another, above or below, joins it: one line in its place, the dropped columns first',
    u2test(async () => {
      const {dialog, written} = open();
      user.drag(handle(dialog, 'Average Mass'), row(dialog, 'TPSA'), {onto: true});
      await waitUntil(() => shown(dialog).length === 2, 'the drop above joined nothing');
      expectArray(shown(dialog), ['Average Mass+TPSA', 'LogD+Series']);
      user.drag(handle(dialog, 'Average Mass / TPSA'), row(dialog, 'LogD / Series'), {onto: true});
      await waitUntil(() => shown(dialog).length === 1, 'the drop below joined nothing');
      await pressOK(dialog);
      expect(json(written[0]),
        '[{"columns":["Average Mass","TPSA","LogD","Series"],"label":"Average Mass / TPSA / Mixed"}]');
    }));

  test('"Join with" and Alt+Shift+arrow join too; a renamed line\'s label is kept in the joined one',
    u2test(async () => {
      const {dialog, written} = open();
      act(dialog, 'Average Mass', 'Join with', 'Mixed');
      await waitUntil(() => shown(dialog).length === 2, '"Join with" joined nothing');
      expectArray(shown(dialog), ['TPSA', 'Average Mass+LogD+Series']);
      user.press(byName(row(dialog, 'TPSA'), 'Label'), 'ArrowDown', {altKey: true, shiftKey: true});
      await waitUntil(() => shown(dialog).length === 1, 'Alt+Shift+↓ joined nothing');
      await pressOK(dialog);
      expect(json(written[0]),
        '[{"columns":["TPSA","Average Mass","LogD","Series"],"label":"TPSA / Average Mass / Mixed"}]');
    }));

  test('a joined line splits back into its columns, in their order; a single line says why it cannot',
    u2test(async () => {
      const {dialog, written} = open(UNNAMED);
      expect(refusal(dialog, 'TPSA', 'Split').includes('Only a joined line splits'), true);
      act(dialog, 'LogD / Series', 'Split');
      await waitUntil(() => shown(dialog).length === 4, 'no split');
      await pressOK(dialog);
      expect(json(written[0]), '[{"columns":["TPSA"]},{"columns":["LogD"]},{"columns":["Series"]},' +
      '{"columns":["Average Mass"]}]');
    }));

  test('after a Split the focus is on the first line split off; Escape there closes the dialog', u2test(async () => {
    const {dialog, written} = open(UNNAMED);
    act(dialog, 'LogD / Series', 'Split');
    await waitUntil(() => shown(dialog).length === 4, 'no split');
    await waitUntil(() => document.activeElement === byName(row(dialog, 'LogD'), 'Label'),
      () => `the focus is on ${document.activeElement?.tagName}`);
    await escapeCloses(dialog, written);
  }));

  test('Split of a renamed line asks first: CANCEL keeps it with its label; Split splits, the focus on the first part',
    u2test(async () => {
      const {dialog, written} = open();
      act(dialog, 'LogD / Series', 'Split');
      await answer('split-line', 'CANCEL');
      expectArray(shown(dialog), ['TPSA', 'LogD+Series', 'Average Mass']);
      expect(fields(dialog, 'Label')[1], 'Mixed');
      act(dialog, 'LogD / Series', 'Split');
      await answer('split-line', 'Split');
      await waitUntil(() => shown(dialog).length === 4, 'no split');
      await waitUntil(() => document.activeElement === byName(row(dialog, 'LogD'), 'Label'),
        () => `the focus is on ${focused()}`);
      await escapeCloses(dialog, written);
    }));

  test('a confirmation blocks the Columns dialog while it is open and closes with it', u2test(async () => {
    const askers: Record<string, (dialog: Dialog) => void> = {
      'remove-line': (dialog) => user.click(byName(row(dialog, 'LogD / Series'), 'Remove')),
      'restore-label': (dialog) => act(dialog, 'LogD / Series', 'Restore original label'),
      'split-line': (dialog) => act(dialog, 'LogD / Series', 'Split'),
    };
    for (const [name, ask] of Object.entries(askers)) {
      const {dialog, written} = open();
      ask(dialog);
      await waitUntil(() => named(name) !== null, `no ${name} confirmation`);
      expect((Control.forElement(named(name)!) as Dialog).modal, true, `${name} is not modal`);
      dialog.close();
      await waitUntil(() => named(name) === null, `${name} outlives the Columns dialog`);
      expect(written.length, 0);
    }
  }));

  test('after a removal the focus stays in the dialog; Escape there closes it', u2test(async () => {
    const single = open();
    user.click(byName(row(single.dialog, 'TPSA'), 'Remove'));
    await waitUntil(() => shown(single.dialog).length === 2, 'TPSA stays');
    await escapeCloses(single.dialog, single.written);
    const joined = open();
    user.click(byName(row(joined.dialog, 'LogD / Series'), 'Remove'));
    await answer('remove-line', 'Remove');
    await waitUntil(() => shown(joined.dialog).length === 2, 'the joined line stays');
    await escapeCloses(joined.dialog, joined.written);
  }));

  test('after Restore original label the focus stays in the dialog; Escape there closes it', u2test(async () => {
    const {dialog, written} = open();
    act(dialog, 'LogD / Series', 'Restore original label');
    await answer('restore-label', 'Restore');
    expect(fields(dialog, 'Label')[1], 'LogD / Series');
    await escapeCloses(dialog, written);
  }));

  test('a lone line says why it joins nothing', u2test(async () => {
    const {dialog} = open([{columns: ['TPSA']}]);
    expect(refusal(dialog, 'TPSA', 'Join with').includes('There is no other line to join'), true);
    user.click(dialog.getButton('CANCEL')!);
  }));

  test('rename in place; restoring the original label asks first', u2test(async () => {
    const {dialog, written} = open();
    expect(refusal(dialog, 'TPSA', 'Restore original label').includes('The label is the original one'), true);
    user.type(byName(row(dialog, 'TPSA'), 'Label'), 'Polar surface', {replace: true});
    user.type(byName(row(dialog, 'Average Mass'), 'Label'), 'MW', {replace: true});
    act(dialog, 'TPSA', 'Restore original label');
    await answer('restore-label', 'CANCEL');
    expect(fields(dialog, 'Label')[0], 'Polar surface');
    act(dialog, 'TPSA', 'Restore original label');
    await answer('restore-label', 'Restore');
    expect(fields(dialog, 'Label')[0], 'TPSA');
    await pressOK(dialog);
    expect(json(written[0]), '[{"columns":["TPSA"]},{"columns":["LogD","Series"],"label":"Mixed"},' +
      '{"columns":["Average Mass"],"label":"MW"}]');
  }));

  test('a cleared label comes back with Restore original label, without asking', u2test(async () => {
    const {dialog} = open();
    user.type(byName(row(dialog, 'TPSA'), 'Label'), ' ', {replace: true});
    act(dialog, 'TPSA', 'Restore original label');
    await waitUntil(() => fields(dialog, 'Label')[0] === 'TPSA', 'the label was not restored');
    expect(named('restore-label'), null);
    user.click(dialog.getButton('CANCEL')!);
  }));

  test('a column renamed while the dialog is open: its lines follow, OK writes the new name', u2test(async () => {
    const {dialog, written, df} = open();
    df.col('TPSA')!.name = 'Polar SA';
    df.col('Series')!.name = 'Chemical series';
    await waitUntil(() => shown(dialog).join() === 'Polar SA,LogD+Chemical series,Average Mass',
      () => `the lines are ${shown(dialog)}`);
    await pressOK(dialog);
    expect(json(written[0]), '[{"columns":["Polar SA"]},{"columns":["LogD","Chemical series"],"label":"Mixed"},' +
      '{"columns":["Average Mass"]}]');
  }));

  test('remove: a single line at once, a joined line once confirmed', u2test(async () => {
    const {dialog, written} = open();
    user.click(byName(row(dialog, 'TPSA'), 'Remove'));
    await waitUntil(() => shown(dialog).length === 2, 'TPSA stays');
    user.click(byName(row(dialog, 'LogD / Series'), 'Remove'));
    await answer('remove-line', 'CANCEL');
    expectArray(shown(dialog), ['LogD+Series', 'Average Mass']);
    user.click(byName(row(dialog, 'LogD / Series'), 'Remove'));
    await answer('remove-line', 'Remove');
    await waitUntil(() => shown(dialog).length === 1, 'the joined line stays');
    expect(count(dialog), 'Columns (1)');
    await pressOK(dialog);
    expect(json(written[0]), '[{"columns":["Average Mass"]}]');
  }));

  test('an unchecked Export leaves the line out of PowerPoint', u2test(async () => {
    const {dialog, written} = open();
    const exported = byName(row(dialog, 'LogD / Series'), 'Export');
    user.click(exported);
    await waitUntil(() => state(exported).value === false, 'Export stays checked');
    expectArray(fields(dialog, 'Export'), [true, false, true]);
    await pressOK(dialog);
    expect(json(written[0][1]), '{"columns":["LogD","Series"],"label":"Mixed","export":false}');
  }));

  test('the Export column is as wide as its header and an inset: the header whole, no wide gap after the check',
    u2test(async () => {
      const {dialog} = open();
      const header = [...dialog.root.querySelectorAll<HTMLElement>('[role="columnheader"]')]
        .find((h) => h.textContent === 'Export')!;
      const text = document.createRange();
      text.selectNodeContents(header);
      const room = header.getBoundingClientRect().width - parseFloat(getComputedStyle(header).paddingLeft) -
      text.getBoundingClientRect().width;
      expect(room >= 0 && room <= 8, true, `${room.toFixed(1)} px beside the header's text`);
      user.click(dialog.getButton('CANCEL')!);
    }));

  test('Export all and Export none set every line\'s Export check', u2test(async () => {
    const {dialog, written} = open([...START.slice(0, 2), {columns: ['Average Mass'], export: false}]);
    user.click(byName(dialog, 'Export all'));
    await waitUntil(() => fields(dialog, 'Export').every((exported) => exported === true), 'not every line exports');
    user.click(byName(dialog, 'Export none'));
    await waitUntil(() => fields(dialog, 'Export').every((exported) => exported === false), 'a line still exports');
    await pressOK(dialog);
    expect(written[0].every((line) => line.export === false), true);
  }));

  test('an empty label keeps OK off, saying why', u2test(async () => {
    const {dialog, written} = open();
    user.type(byName(row(dialog, 'TPSA'), 'Label'), ' ', {replace: true});
    const ok = dialog.getButton('OK')!;
    await waitUntil(() => ok.getAttribute('aria-disabled') === 'true', 'OK stays on');
    expect(ok.getAttribute('aria-description')?.includes('can\'t be empty'), true);
    user.click(dialog.getButton('CANCEL')!);
    expect(written.length, 0);
  }));

  test('OK hands the lines over once; CANCEL, the close button and Escape hand nothing', u2test(async () => {
    const accepted = open();
    await pressOK(accepted.dialog);
    expect(json(accepted.written), json([START]));
    const closes = [(d: Dialog) => user.click(d.getButton('CANCEL')!), (d: Dialog) => user.click(d.getButton('Close')!),
      (d: Dialog) => user.press(d.root, 'Escape')];
    for (const close of closes) {
      const {dialog, written} = open();
      user.type(byName(row(dialog, 'TPSA'), 'Label'), 'Changed', {replace: true});
      close(dialog);
      await waitUntil(() => !dialog.isOpen.peek(), 'the dialog stays open');
      expect(written.length, 0);
    }
  }));

  test('Datagrid:editColumns: the editor finds its viewer by the look it is handed, whatever the current object; ' +
    'a pick, then OK writes the property once', async () => {
    const func = DG.Func.byName('Datagrid:editColumns');
    expectArray(func.inputs.map((input) => input.propertyType), ['dynamic', 'dynamic']);
    const df = table();
    const view = grok.shell.addTableView(df);
    try {
      const handle = view.addViewer(VIEWER_TYPE,
        {[PROPS.defaultColumns]: DEFAULT_COLUMNS, [PROPS.columnGroupTag]: GROUP_TAG});
      const viewer = await viewerOf(handle);
      // a detached property grid leaves the viewer's properties open while something else is the current object
      grok.shell.o = df;
      const writes = countWrites(viewer);
      PackageFunctions.editColumns(new DG.Viewer(handle.dart).propertyTarget,
        handle.props.getProperty(PROPS.columns));
      await waitUntil(() => named('columns') !== null, 'no Columns dialog');
      const dialog = Control.forElement(named('columns')!) as Dialog;
      expectArray(shown(dialog), ['LogD', 'Competition assay']);
      const picker = finder(dialog);
      user.type(picker, 'TPSA');
      // the context panel the platform builds for grok.shell.o may take the focus, which closes the list
      await waitUntil(() => state(picker).items!.count > 0, 'the picker found nothing');
      user.press(picker, 'ArrowDown');
      await waitUntil(() => offered(picker).length > 0, () => `the picker offers nothing: ${json(state(picker))}`);
      user.pick(picker, 'TPSA');
      await pressOK(dialog);
      expect(writes(), 1);
      expect(viewer.columns, '[{"columns":["LogD"]},{"columns":["Competition assay"]},{"columns":["TPSA"]}]');
    } finally {
      view.close();
      grok.shell.closeTable(df);
    }
  });

  test('opened by the property grid\'s "...", the dialog has the focus: Escape closes it and keeps the selection, ' +
    'typing goes into the search box', async () => {
    const tv = await openSpgi();
    select(tv.dataFrame, [0, 1, 2, 3]);
    const viewer = await addCards(tv, ['TPSA', 'Average Mass']);
    const escaped = await clickEllipsis(viewer);
    await waitUntil(() => document.activeElement === finder(escaped), () => `the focus is on ${focused()}`);
    user.press(document.activeElement as HTMLElement, 'Escape');
    await waitUntil(() => !escaped.isOpen.peek(), 'Escape left the dialog open');
    expect(tv.dataFrame.selection.trueCount, 4);
    expect(viewer.cards!.cards.peek().length, 4);
    const typed = await clickEllipsis(viewer);
    await waitUntil(() => document.activeElement === finder(typed), () => `the focus is on ${focused()}`);
    user.type(document.activeElement as HTMLElement, 'TP');
    expect(finder(typed).value, 'TP');
    user.click(typed.getButton('CANCEL')!);
    expect(viewer.columns, '[{"columns":["TPSA"]},{"columns":["Average Mass"]}]');
    tv.close();
  });

  test('a second "..." brings the viewer\'s open dialog to the front with the focus: one dialog, OK writes once',
    async () => {
      const tv = await openSpgi();
      const viewer = await addCards(tv, ['TPSA', 'Average Mass']);
      const writes = countWrites(viewer);
      const first = await clickEllipsis(viewer);
      const other = new Dialog('Other', {name: 'other'}).show();
      try {
        const second = await clickEllipsis(viewer);
        expect(second === first, true, 'a second dialog opened');
        expect(Number(first.root.style.zIndex) > Number(other.root.style.zIndex), true, 'the dialog is not in front');
        await waitUntil(() => first.root.contains(document.activeElement), () => `the focus is on ${focused()}`);
        user.click(byName(row(first, 'TPSA'), 'Remove'));
        await waitUntil(() => shown(first).length === 1, 'TPSA stays');
        await pressOK(first);
        expect(writes(), 1);
        expect(viewer.columns, '[{"columns":["Average Mass"]}]');
      } finally {
        other.close();
        tv.close();
      }
    });

  test('closing the viewer closes its Columns dialog and a confirmation open over it', async () => {
    const {view, handle, dialog} = await openEditor('[{"columns":["LogD","Series"]}]');
    user.click(byName(row(dialog, 'LogD / Series'), 'Remove'));
    await waitUntil(() => named('remove-line') !== null, 'no remove-line confirmation');
    handle.close();
    await waitUntil(() => named('remove-line') === null && !dialog.isOpen.peek(), 'a dialog outlives the viewer');
    view.close();
  });
});

category('Settings: columns dialog: defaults and no lines', () => {
  after(async () => grok.shell.closeAll());

  test('with no lines there is nothing to export: the Export link hides, and shows again with lines',
    u2test(async () => {
      const dialog = showColumnsDialog(table(), [], () => {}, {defaults: [{columns: ['LogD']}]});
      // every one of no lines exports, so the link would read "Export none"
      const exportLink = () => byName(dialog, 'Export none');
      expect(exportLink().checkVisibility(), false, 'the link shows over no lines');
      user.click(byName(dialog, 'Use the table\'s defaults'));
      await waitUntil(() => exportLink().checkVisibility(), 'the link stays hidden over a line');
      expectArray(shown(dialog), ['LogD']);
      user.click(dialog.getButton('CANCEL')!);
    }));

  test('OK on the table\'s default lines, unchanged, writes nothing: the lines keep following the table', async () => {
    const {view, viewer, dialog, writes} = await openEditor();
    expectArray(shown(dialog), ['LogD', 'Competition assay']);
    await pressOK(dialog);
    expect(writes(), 0);
    expect(viewer.columns, '');
    view.close();
  });

  test('"Use the table\'s defaults" shows the default lines; OK then empties the property, so the defaults apply',
    async () => {
      const {view, viewer, dialog, writes} = await openEditor('[{"columns":["TPSA"]}]');
      expectArray(shown(dialog), ['TPSA']);
      user.click(byName(dialog, 'Use the table\'s defaults'));
      await waitUntil(() => shown(dialog).length === 2, () => `the lines are ${shown(dialog)}`);
      expectArray(shown(dialog), ['LogD', 'Competition assay']);
      await pressOK(dialog);
      expect(writes(), 1);
      expect(viewer.columns, '');
      expectArray(viewer.settings!.lines.map((line) => line.label), ['LogD', 'Competition assay']);
      view.close();
    });

  test('a table with no default columns: the dialog opens on the automatic lines the cards show; OK unchanged ' +
    'writes nothing', async () => {
    const view = grok.shell.addTableView(table());
    // the viewer's own empty map, so whatever the package settings say on the server
    const handle = view.addViewer(VIEWER_TYPE, {[PROPS.defaultColumns]: '{}', [PROPS.columnGroupTag]: GROUP_TAG});
    const viewer = await viewerOf(handle);
    const writes = countWrites(viewer);
    const automatic = ['TPSA', 'LogD', 'Average Mass', 'Series', 'Competition assay'];
    expectArray(viewer.settings!.lines.map((line) => line.label), automatic);
    const dialog = editColumns(new DG.Viewer(handle.dart).propertyTarget, handle.props.getProperty(PROPS.columns));
    expectArray(shown(dialog), automatic);
    await pressOK(dialog);
    expect(writes(), 0);
    expect(viewer.columns, '');
    view.close();
  });
});
