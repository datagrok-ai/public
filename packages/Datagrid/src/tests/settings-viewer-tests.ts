import * as grok from 'datagrok-api/grok';
import {after, category, expect, expectArray, test, waitUntil} from '@datagrok-libraries/test/src/test';
import {DEFAULT_FONT, PACKAGE_SETTINGS, PROPS} from '../model';
import {packageSettings} from '../package-instance';
import {fontSize} from '../settings/settings';
import {LINE_HEIGHT, STRUCTURE_HEIGHT} from '../viewer/card-view';
import {DataGridViewer} from '../viewer/data-grid-viewer';
import {addCards, cardElements, gridOf, openSpgi, rendered, select} from './viewer-utils';

const labels = (viewer: DataGridViewer) => viewer.settings!.lines.map((line) => line.label);

/** The lines of SPGI's cards with nothing configured: its five assay results, its only qualified-number columns. */
const SPGI_AUTOMATIC = ['Competition assay', 'Cellular assay 1', 'Whole blood assay 1', 'Whole blood assay 2',
  'Cellular assay 2'];

category('Settings: viewer', () => {
  after(async () => grok.shell.closeAll());

  test('the structure and header the cards default to go into their unset properties; columns stays empty',
    async () => {
      const tv = await openSpgi();
      const viewer = await addCards(tv);
      expect(viewer.props.get(PROPS.structureColumnName), 'Structure');
      expect(viewer.props.get(PROPS.headerColumnName), 'Id');
      expect(viewer.props.get(PROPS.columns), '');
      const chosen = await addCards(tv, undefined,
        {[PROPS.structureColumnName]: 'Core', [PROPS.headerColumnName]: 'CAST Idea ID'});
      expect(chosen.props.get(PROPS.structureColumnName), 'Core');
      expect(chosen.props.get(PROPS.headerColumnName), 'CAST Idea ID');
      tv.close();
    });

  test('the property grid: Data, Layout, Format and Export; widths 40 to 500; the package settings each a ' +
    'property whose empty value means the package\'s', async () => {
    const tv = await openSpgi();
    const viewer = await addCards(tv);
    const properties = viewer.props.getProperties();
    const prop = (name: string) => properties.find((p) => p.name === name)!;
    // userEditable is null unless set: only the hidden ones say false
    const shown = properties.filter((p) => p.userEditable !== false);
    expect(shown.map((p) => `${p.category}: ${p.name}`).join(', '), [
      'Data: structureColumnName', 'Data: headerColumnName', 'Data: columns', 'Data: mode',
      'Data: autoScrollToCurrentRow', 'Layout: labelColumnWidth', 'Layout: cardWidth',
      'Format: headerFont', 'Format: labelFont', 'Format: valueFont', 'Export: exportInBlackAndWhite',
      'Export: structureLink'].join(', '));
    expectArray(properties.filter((p) => p.userEditable === false).map((p) => p.name),
      [PROPS.defaultColumns, PROPS.columnGroupTag, PROPS.freshnessTag, PROPS.curveSemType, PROPS.curveImageUrl]);
    for (const name of [PROPS.labelColumnWidth, PROPS.cardWidth]) {
      expect(prop(name).min, 40, name);
      expect(prop(name).max, 500, name);
    }
    for (const name of PACKAGE_SETTINGS) {
      expect(viewer.props.get(name), '', name);
      expect(prop(name).description.endsWith('Empty: the Datagrid package setting'), true, name);
    }
    tv.close();
  });

  test('the package settings are read: one string each', async () => {
    const settings = packageSettings();
    expectArray(Object.keys(settings), [...PACKAGE_SETTINGS]);
    expect(Object.values(settings).every((value) => typeof value === 'string'), true);
  });

  test('a table renamed after the viewer came gets the default columns of its new name at once', async () => {
    const tv = await openSpgi();
    const viewer = await addCards(tv, undefined, {defaultColumns: '{"Renamed": ["TPSA", "Series"]}'});
    expectArray(labels(viewer), SPGI_AUTOMATIC);
    tv.dataFrame.name = 'Renamed';
    await waitUntil(() => labels(viewer)[0] === 'TPSA', 'the renamed table kept its lines', 3000);
    expectArray(labels(viewer), ['TPSA', 'Series']);
    tv.close();
  });

  test('with no columns and no default columns for the table, SPGI and cars show five measurements of their own, ' +
    'no IDs or flags, in table order; columns stays empty', async () => {
    // the viewer's own empty map, so whatever the package settings say on the server
    const nothing = {[PROPS.defaultColumns]: '{}'};
    const spgi = await openSpgi();
    const viewer = await addCards(spgi, undefined, nothing);
    expect(viewer.settings!.headerColumn?.name, 'Id');
    // CAST Idea ID, Idea ID and CASTExportID are IDs; the qualified numbers come before the decimals
    expectArray(labels(viewer), SPGI_AUTOMATIC);
    expect(viewer.props.get(PROPS.columns), '');
    // the header is never a line: an assay as the header gives way to the first decimal column
    viewer.setOptions({[PROPS.headerColumnName]: 'Competition assay'});
    await waitUntil(() => labels(viewer)[0] === 'Chemical Space X', () => `the lines are ${labels(viewer)}`, 3000);
    expectArray(labels(viewer), ['Chemical Space X', ...SPGI_AUTOMATIC.slice(1)]);
    const df = await grok.dapi.files.readCsv('System:DemoFiles/cars.csv');
    df.name = 'cars';
    const cars = await addCards(grok.shell.addTableView(df), undefined, nothing);
    expect(cars.settings!.structureColumn, null);
    expect(cars.settings!.headerColumn?.name, 'model');
    // diesel, turbo, two.doors and hatchback are 0/1 flags; the four decimals, then the first integer column
    expectArray(labels(cars), ['wheel.base', 'length', 'width', 'height', 'curb.weight']);
    grok.shell.closeAll();
  });

  test('default columns listing a column twice in two cases show it once', async () => {
    const tv = await openSpgi();
    const viewer = await addCards(tv, undefined, {defaultColumns: '{"SPGI": ["TPSA", "tpsa", "Series", "TPSA"]}'});
    expectArray(labels(viewer), ['TPSA', 'Series']);
    tv.close();
  });

  test('a default column renamed leaves the default columns, which name their columns; columns stays empty',
    async () => {
      const tv = await openSpgi();
      const df = tv.dataFrame;
      const viewer = await addCards(tv, undefined, {defaultColumns: '{"SPGI": ["TPSA", "Series"]}'});
      expectArray(labels(viewer), ['TPSA', 'Series']);
      df.col('TPSA')!.name = 'Polar SA';
      await waitUntil(() => labels(viewer).length === 1, () => `the lines are ${labels(viewer)}`, 3000);
      expectArray(labels(viewer), ['Series']);
      expect(viewer.props.get(PROPS.columns), '');
      tv.close();
    });

  test('fonts in pt, em or a keyword make the lines as tall as their size: every text inside its line; ' +
    'one under 6 px is the default font', async () => {
    const tv = await openSpgi();
    select(tv.dataFrame, [0, 1]);
    const valued = ['CAST Idea ID', 'Average Mass', 'TPSA', 'Series'];
    const viewer = await addCards(tv, valued,
      {headerFont: 'xx-large Roboto', labelFont: '2em Roboto', valueFont: 'bold 30pt Roboto'});
    await rendered(viewer, 2);
    const card = cardElements(viewer)[0];
    const lines = [...card.querySelectorAll<HTMLElement>('.datagrid-header, .datagrid-line')];
    for (const line of lines) {
      const [text, box] = [line.querySelector('.datagrid-header-value, .datagrid-value')!.getBoundingClientRect(),
        line.getBoundingClientRect()];
      expect(text.height > 0 && text.top >= box.top - 0.5 && text.bottom <= box.bottom + 0.5, true,
        `"${line.textContent}" runs out of its line`);
    }
    for (const label of viewer.root.querySelectorAll('.datagrid-label')) {
      const [text, box] = [label.querySelector('.datagrid-label-text')!.getBoundingClientRect(),
        label.getBoundingClientRect()];
      expect(text.top >= box.top - 0.5 && text.bottom <= box.bottom + 0.5, true, `the label ${label.textContent}`);
    }
    // 30 pt is 40 px
    expect(fontSize('bold 30pt Roboto'), 40);
    expect(lines[1].offsetHeight, Math.ceil(40 * 1.25));
    viewer.setOptions({headerFont: '0.1em Roboto', labelFont: '12px Roboto', valueFont: '2pt Roboto'});
    await waitUntil(() => viewer.settings!.valueFont === DEFAULT_FONT, 'a 2 pt font was kept', 3000);
    expect(viewer.settings!.headerFont, DEFAULT_FONT);
    const usual = STRUCTURE_HEIGHT + LINE_HEIGHT * (valued.length + 1);
    await waitUntil(() => gridOf(viewer).cellAt(0)?.offsetHeight === usual, 'not back to the usual heights', 3000);
    tv.close();
  });

  test('the viewer\'s help is the package\'s README', async () => {
    const tv = await openSpgi();
    const viewer = await addCards(tv);
    expect(/^https?:\/\/.+\/README\.md$/.test(viewer.helpUrl), true, viewer.helpUrl);
    tv.close();
  });
});
