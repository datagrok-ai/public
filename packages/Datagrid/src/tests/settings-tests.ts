import * as DG from 'datagrok-api/dg';
import {category, expect, expectArray, test} from '@datagrok-libraries/test/src/test';
import {ColumnLine, DEFAULT_CARD_WIDTH, DEFAULT_FONT, DEFAULT_LABEL_COLUMN_WIDTH, MODES, PACKAGE_SETTINGS,
  PackageSettings} from '../model';
import {columnChoices, columnLine, joinLine, parseLines, pruneLines, renameColumn, resolveLines, serializeLines,
  splitLine} from '../settings/column-lines';
import {automaticLines, columnGroup, defaultHeaderColumn, defaultLines, defaultStructureColumn}
  from '../settings/defaults';
import {effectiveSettings, fontSize, readSettings, tableDefaults, toFont, toWidth} from '../settings/settings';

/** A table of string columns; `molecules` get the Molecule semantic type. */
function table(name: string, columns: string[], molecules: string[] = []): DG.DataFrame {
  const df = DG.DataFrame.fromColumns(columns.map((column) => DG.Column.fromStrings(column, ['x'])));
  df.name = name;
  molecules.forEach((column) => df.col(column)!.semType = DG.SEMTYPE.MOLECULE);
  return df;
}

/** A table of one row whose columns are numbers (a name starting with #), molecules (@) or text, the mark dropped. */
function typed(name: string, columns: string[]): DG.DataFrame {
  const df = DG.DataFrame.fromColumns(columns.map((column) => column.startsWith('#') ?
    DG.Column.fromFloat32Array(column.slice(1), new Float32Array([1])) :
    DG.Column.fromStrings(column.replace(/^@/, ''), ['x'])));
  df.name = name;
  columns.filter((column) => column.startsWith('@'))
    .forEach((column) => df.col(column.slice(1))!.semType = DG.SEMTYPE.MOLECULE);
  return df;
}

/** No package setting set, or those given. */
const packaged = (settings: Partial<PackageSettings> = {}): PackageSettings =>
  ({...Object.fromEntries(PACKAGE_SETTINGS.map((name) => [name, ''])), ...settings} as PackageSettings);

const json = (value: unknown) => JSON.stringify(value);
const names = (lines: ColumnLine[]) => lines.map((line) => line.columns.join('+'));

/** Runs `body` and answers what it wrote to the console as warnings and errors. */
function consoleNoise(body: () => void): string[] {
  const noise: string[] = [];
  const [warn, error] = [console.warn, console.error];
  console.warn = console.error = (...args: unknown[]) => noise.push(args.join(' '));
  try {
    body();
  } finally {
    [console.warn, console.error] = [warn, error];
  }
  return noise;
}

category('Settings: column lines', () => {
  test('an empty or unreadable columns value holds no lines: the defaults apply', async () => {
    for (const value of ['', '  ', 'not json', '{"columns": ["A"]}', null, undefined])
      expect(parseLines(value), null, `${value}`);
    expect(json(parseLines('[]')), '[]');
  });

  test('a stored line keeps its columns, a custom label and export: false', async () => {
    const lines = parseLines('[{"columns":["A"]},{"columns":["B","C"],"label":"B and C","export":false}]');
    expect(json(lines), '[{"columns":["A"]},{"columns":["B","C"],"label":"B and C","export":false}]');
  });

  test('parsing drops malformed lines, repeated columns and labels equal to the default one', async () => {
    const lines = parseLines(json([{columns: ['A', 'A', 7]}, {label: 'no columns'}, 'B', {columns: ['A', 'B']},
      {columns: ['C', 'D'], label: 'C / D'}, {columns: ['E'], label: '  ', export: 'no'}]));
    expect(json(lines), '[{"columns":["A"]},{"columns":["B"]},{"columns":["C","D"]},{"columns":["E"]}]');
  });

  test('serializing stores only what differs from the defaults', async () => {
    const lines: ColumnLine[] = [{columns: ['A'], label: 'A', export: true},
      {columns: ['B'], label: ' Bee ', export: false}];
    expect(serializeLines(lines), '[{"columns":["A"]},{"columns":["B"],"label":"Bee","export":false}]');
    expect(serializeLines(parseLines(serializeLines(lines))!), serializeLines(lines));
  });

  test('missing columns are pruned, a line left empty goes, names take the table\'s case', async () => {
    const df = table('T', ['A', 'B', 'C']);
    const lines = pruneLines(
      [{columns: ['a', 'Gone']}, {columns: ['Gone too']}, {columns: ['B', 'C'], label: 'BC'}], df);
    expect(json(lines), '[{"columns":["A"]},{"columns":["B","C"],"label":"BC"}]');
  });

  test('resolved lines hold the columns, the shown label and the export flag', async () => {
    const df = table('T', ['A', 'B', 'C']);
    const lines = resolveLines([{columns: ['A', 'Gone', 'B']}, {columns: ['C'], label: 'Sea', export: false}], df);
    expectArray(lines.map((line) => line.columns.map((column) => column.name).join('+')), ['A+B', 'C']);
    expectArray(lines.map((line) => line.label), ['A / B', 'Sea']);
    expectArray(lines.map((line) => line.export), [true, false]);
  });

  test('a renamed column is followed; a default label follows with it, a custom one stays', async () => {
    const lines = renameColumn([{columns: ['A', 'B']}, {columns: ['C'], label: 'Sea'}], 'B', 'Bee');
    expect(json(lines), '[{"columns":["A","Bee"]},{"columns":["C"],"label":"Sea"}]');
    expectArray(resolveLines(lines, table('T', ['A', 'Bee', 'C'])).map((line) => line.label), ['A / Bee', 'Sea']);
  });

  test('a joined line: the moved line\'s columns first, the target\'s export choice', async () => {
    expect(json(joinLine({columns: ['C']}, {columns: ['A']})), '{"columns":["C","A"]}');
    expect(json(joinLine({columns: ['A']}, {columns: ['B', 'C'], export: false})),
      '{"columns":["A","B","C"],"export":false}');
    expect(json(joinLine({columns: ['A'], export: false}, {columns: ['B']})), '{"columns":["A","B"]}');
  });

  test('a joined line keeps the default label unless a line was renamed; then it reads both labels', async () => {
    expect(json(joinLine({columns: ['A'], label: 'A'}, {columns: ['B']})), '{"columns":["A","B"]}');
    expect(json(joinLine({columns: ['A'], label: 'Ay'}, {columns: ['B', 'C'], label: 'Group'})),
      '{"columns":["A","B","C"],"label":"Ay / Group"}');
    expect(json(joinLine({columns: ['A']}, {columns: ['B'], label: 'Bee'})), '{"columns":["A","B"],"label":"A / Bee"}');
  });

  test('splitting gives one line per column in the joined order, each keeping the export choice', async () => {
    const lines = splitLine([{columns: ['X']}, {columns: ['A', 'B', 'C'], label: 'ABC', export: false}], 1);
    expect(json(lines), '[{"columns":["X"]},{"columns":["A"],"export":false},{"columns":["B"],"export":false},' +
      '{"columns":["C"],"export":false}]');
  });

  test('the pickers offer the columns not hidden by a ~; with a group tag, by its value, untagged as Other',
    async () => {
      const df = table('T', ['Id', 'TPSA', '~hidden', 'LogD', 'Mass', 'Series']);
      df.col('TPSA')!.setTag('group', 'Properties');
      df.col('LogD')!.setTag('group', 'ADMET');
      df.col('Mass')!.setTag('group', 'Properties');
      expectArray(columnChoices(df, 'group').map((choice) => `${choice.group}: ${choice.column}`),
        ['ADMET: LogD', 'Other: Id', 'Other: Series', 'Properties: TPSA', 'Properties: Mass']);
      // no group tag: no groups, in table order
      expectArray(columnChoices(df, '').map((choice) => `${choice.group}: ${choice.column}`),
        [': Id', ': TPSA', ': LogD', ': Mass', ': Series']);
      expect(columnGroup(df.col('TPSA')!, 'another'), 'Other');
    });

  test('columnLine keeps only a label unlike the default one and export: false', async () => {
    expect(json(columnLine(['A', 'B'], 'A / B', true)), '{"columns":["A","B"]}');
    expect(json(columnLine(['A'], ' Ay ', false)), '{"columns":["A"],"label":"Ay","export":false}');
  });
});

category('Settings: defaults', () => {
  test('default columns: the ones listed for the table\'s name, in the listed order, each once, those it lacks ' +
    'left out', async () => {
    const map = json({Compounds: ['LogD', 'TPSA', 'Gone', 'LogD', 5], Other: ['Mass']});
    const df = table('Compounds', ['TPSA', 'LogD']);
    expectArray(names(defaultLines(df, map, null)), ['LogD', 'TPSA']);
    expectArray(resolveLines(defaultLines(df, map, null), df).map((line) => line.label), ['LogD', 'TPSA']);
    // an empty list is the table's choice: no lines
    expectArray(names(defaultLines(df, json({Compounds: []}), null)), []);
  });

  test('default columns are the table\'s columns whatever their case: a column listed twice in two cases is one ' +
    'line, named as the table names it', async () => {
    const df = table('SPGI', ['Id', 'TPSA', 'Series', 'LogD']);
    const map = json({SPGI: ['TPSA', 'tpsa', 'Series', 'LOGD', 'series']});
    expectArray(names(defaultLines(df, map, null)), ['TPSA', 'Series', 'LogD']);
    const lines = readSettings({defaultColumns: map}, df, packaged()).lines;
    expectArray(lines.map((line) => line.label), ['TPSA', 'Series', 'LogD']);
    expectArray(pruneLines(defaultLines(df, map, null), df).map((line) => line.columns[0]), ['TPSA', 'Series', 'LogD']);
  });

  test('no default columns for the table, or unreadable ones: the automatic lines, without console noise',
    async () => {
      const df = typed('Compounds', ['Id', '#Dose', 'Note']);
      for (const map of ['', '{}', 'not json', '[1]', '{"Compounds": "Dose"}', 'null', '{"Other": ["Note"]}']) {
        const noise = consoleNoise(() => expectArray(names(defaultLines(df, map, df.col('Id'))), ['Dose', 'Note']));
        expectArray(noise, []);
      }
    });

  test('automatic lines: no ID, flag, date, boolean, empty, molecule, header or hidden column; measurements first, ' +
    'then integers, text only where numbers run out; shown in table order', async () => {
    const {INT, FLOAT, BOOL} = DG.COLUMN_TYPE;
    const df = DG.DataFrame.fromColumns([
      DG.Column.fromStrings('Id', ['a', 'b', 'c', 'd']),
      DG.Column.fromList(INT, 'CAST Idea ID', [1, 2, 2, 3]),
      DG.Column.fromList(FLOAT, 'Acid', [1.5, 2.5, 3.5, 1.5]),
      DG.Column.fromStrings('Batch_id', ['a', 'a', 'b', 'c']),
      DG.Column.fromList(FLOAT, 'CompoundID', [1.5, 2.5, 3.5, 1.5]),
      DG.Column.fromList(INT, 'Rank', [4, 1, 2, 3]),
      DG.Column.fromList(INT, 'Flag', [0, 1, null, 1]),
      DG.Column.fromList(BOOL, 'Done', [true, false, true, true]),
      DG.Column.fromList(INT, 'Count', [1, 1, 2, 3]),
      DG.Column.fromStrings('Note', ['n', 'm', 'n', 'o']),
      DG.Column.fromList(FLOAT, 'Empty', [null, null, null, null]),
      DG.Column.qnum('Measured', 4, [1, 2, 3, 1]),
      DG.Column.dateTime('When', 4),
      DG.Column.fromStrings('Structure', ['C', 'CC', 'CCC', 'CO']),
      DG.Column.fromList(FLOAT, '~hidden', [1.5, 2.5, 3.5, 1.5]),
      DG.Column.fromList(FLOAT, 'Mass', [1.5, 2.5, 3.5, 1.5]),
    ]);
    df.col('Structure')!.semType = DG.SEMTYPE.MOLECULE;
    expectArray(names(automaticLines(df, df.col('Id'))), ['Acid', 'Count', 'Note', 'Measured', 'Mass']);
    // the header is left out whichever column it is; Id stays out as an ID
    expectArray(names(automaticLines(df, df.col('Count'))), ['Acid', 'Note', 'Measured', 'Mass']);
  });

  test('automatic lines: five measurements leave out integers and text; integers come before text', async () => {
    const {INT, FLOAT, STRING} = DG.COLUMN_TYPE;
    // four rows, three values: neither a flag nor an ID
    const column = (type: DG.ColumnType, name: string) => DG.Column.fromList(type, name,
      type === STRING ? ['a', 'b', 'a', 'c'] : [1, 2, 1, 3]);
    const measured = DG.DataFrame.fromColumns([column(STRING, 'Key'), column(INT, 'I1'), column(STRING, 'S1'),
      ...['F1', 'F2', 'F3', 'F4', 'F5', 'F6'].map((name) => column(FLOAT, name))]);
    expectArray(names(automaticLines(measured, measured.col('Key'))), ['F1', 'F2', 'F3', 'F4', 'F5']);
    const counted = DG.DataFrame.fromColumns([column(STRING, 'Key'), column(STRING, 'S1'), column(INT, 'I1'),
      column(FLOAT, 'F1'), column(STRING, 'S2'), column(INT, 'I2'), column(STRING, 'S3'), column(STRING, 'S4')]);
    expectArray(names(automaticLines(counted, counted.col('Key'))), ['S1', 'I1', 'F1', 'S2', 'I2']);
    expectArray(names(automaticLines(typed('T', ['@Structure', '~hidden']), null)), []);
  });

  test('structure: Structure when it is a molecule column, else the first molecule column, else none', async () => {
    expect(defaultStructureColumn(table('T', ['Core', 'Structure'], ['Core', 'Structure']))?.name, 'Structure');
    expect(defaultStructureColumn(table('T', ['Structure', 'Core', 'R1'], ['Core', 'R1']))?.name, 'Core');
    expect(defaultStructureColumn(table('T', ['Structure', 'Id'])), null);
  });

  test('header: a column named ID in any case, else the first column neither a molecule nor hidden by a ~',
    async () => {
      expect(defaultHeaderColumn(table('T', ['Smiles', '~row', 'Name', 'Id'], ['Smiles']))?.name, 'Id');
      expect(defaultHeaderColumn(table('T', ['Smiles', 'Name', 'ID'], ['Smiles']))?.name, 'ID');
      expect(defaultHeaderColumn(table('T', ['Smiles', 'Name', 'id'], ['Smiles']))?.name, 'id');
      expect(defaultHeaderColumn(table('T', ['Smiles', '~row', 'Name', 'Idea'], ['Smiles']))?.name, 'Name');
      expect(defaultHeaderColumn(table('T', ['Smiles'], ['Smiles'])), null);
    });
});

category('Settings: read', () => {
  test('nothing set: every default', async () => {
    const df = table('Compounds', ['Id', 'Structure', 'Dose'], ['Structure']);
    const settings = readSettings({}, df, packaged());
    expect(settings.structureColumn?.name, 'Structure');
    expect(settings.headerColumn?.name, 'Id');
    // no default columns for the table: the automatic lines
    expectArray(settings.lines.map((line) => line.label), ['Dose']);
    expect(settings.mode, MODES.cherryPick);
    expect(settings.autoScroll, false);
    expect(settings.labelColumnWidth, DEFAULT_LABEL_COLUMN_WIDTH);
    expect(settings.cardWidth, DEFAULT_CARD_WIDTH);
    expectArray([settings.headerFont, settings.labelFont, settings.valueFont],
      [DEFAULT_FONT, DEFAULT_FONT, DEFAULT_FONT]);
    expect(settings.exportInBlackAndWhite, false);
    expectArray([settings.columnGroupTag, settings.freshnessTag, settings.curveSemType, settings.curveImageUrl,
      settings.structureLink], ['', '', '', '', '']);
  });

  test('values set are read as set', async () => {
    const df = table('T', ['Id', 'Name', 'Structure', 'Core', 'A', 'B'], ['Structure', 'Core']);
    const settings = readSettings({structureColumnName: 'Core', headerColumnName: 'Name', mode: MODES.select,
      columns: '[{"columns":["B","A"],"label":"Both","export":false}]', autoScrollToCurrentRow: true,
      labelColumnWidth: 120, cardWidth: 90, headerFont: 'italic 14px Roboto', labelFont: '10px Arial',
      valueFont: 'bold italic 16px Roboto', exportInBlackAndWhite: true}, df, packaged());
    expect(settings.structureColumn?.name, 'Core');
    expect(settings.headerColumn?.name, 'Name');
    expect(settings.mode, MODES.select);
    expect(json(settings.lines.map((line) => [line.columns.map((c) => c.name), line.label, line.export])),
      '[[["B","A"],"Both",false]]');
    expect(settings.autoScroll, true);
    expectArray([settings.labelColumnWidth, settings.cardWidth], [120, 90]);
    expectArray([settings.headerFont, settings.labelFont, settings.valueFont],
      ['italic 14px Roboto', '10px Arial', 'bold italic 16px Roboto']);
    expect(settings.exportInBlackAndWhite, true);
  });

  test('invalid values fall back to the defaults', async () => {
    const df = table('T', ['Id', 'Structure', 'Name', 'LogD'], ['Structure']);
    const settings = readSettings({structureColumnName: 'Name', headerColumnName: 'Gone', mode: 'cherryPick',
      labelColumnWidth: 0, cardWidth: NaN, headerFont: 'very big', labelFont: '', valueFont: undefined}, df,
    packaged());
    expect(settings.structureColumn?.name, 'Structure');
    expect(settings.headerColumn?.name, 'Id');
    expect(settings.mode, MODES.cherryPick);
    expectArray([settings.labelColumnWidth, settings.cardWidth], [DEFAULT_LABEL_COLUMN_WIDTH, DEFAULT_CARD_WIDTH]);
    expectArray([settings.headerFont, settings.labelFont, settings.valueFont],
      [DEFAULT_FONT, DEFAULT_FONT, DEFAULT_FONT]);
  });

  test('columns: empty takes the default columns, the viewer\'s over the package\'s; an empty list shows none',
    async () => {
      const df = table('Compounds', ['Id', 'LogD', 'TPSA']);
      const fromPackage = packaged({defaultColumns: '{"Compounds": ["LogD"]}'});
      expectArray(readSettings({columns: ''}, df, fromPackage).lines.map((line) => line.label), ['LogD']);
      const own = readSettings({defaultColumns: '{"Compounds": ["TPSA"]}'}, df, fromPackage);
      expectArray(own.lines.map((l) => l.label), ['TPSA']);
      expectArray(readSettings({columns: '[]'}, df, fromPackage).lines, []);
      // with neither listing the table, the automatic lines; with a list for it, the list, though no column is left
      expectArray(readSettings({}, df, packaged({defaultColumns: '{"Other": ["Id"]}'})).lines.map((l) => l.label),
        ['LogD', 'TPSA']);
      expectArray(readSettings({}, df, packaged({defaultColumns: '{"Compounds": ["Gone"]}'})).lines, []);
      expect(tableDefaults({}, df, fromPackage).map((line) => line.columns[0]).join(), 'LogD');
    });

  test('the package settings apply where the viewer leaves its own empty', async () => {
    const fromPackage = packaged({columnGroupTag: 'group', freshnessTag: 'measured', curveSemType: 'curve-id',
      curveImageUrl: 'https://p.example/{id}', structureLink: 'https://p.example/c/{id}', defaultColumns: '{}'});
    expect(json(effectiveSettings({}, fromPackage)), json(fromPackage));
    const own = effectiveSettings(
      {freshnessTag: 'dated', structureLink: '  ', curveImageUrl: ' https://v.example/{id} '}, fromPackage);
    expectArray([own.freshnessTag, own.structureLink, own.curveImageUrl, own.columnGroupTag],
      ['dated', 'https://p.example/c/{id}', 'https://v.example/{id}', 'group']);
    const settings = readSettings({freshnessTag: 'dated'}, table('T', ['Id']), fromPackage);
    expectArray([settings.freshnessTag, settings.curveSemType], ['dated', 'curve-id']);
  });

  test('widths: whole pixels, the fraction dropped as parseInt drops it, from 40 to 500; else the fallback',
    async () => {
      const cases: [unknown, number][] = [[260, 260], ['180', 180], [12.5, 40], ['150.7', 150], ['12.4', 40],
        [1, 40], [39, 40], ['40.9', 40], [41, 41], [0.3, 7], [900, 500], ['', 7], [0, 7], [-5, 7], ['abc', 7],
        [null, 7], [true, 7]];
      for (const [value, width] of cases)
        expect(toWidth(value, 7), width, `${value}`);
    });

  test('font sizes in px whatever the unit: pt, em and % of the page, rem of the root, keywords; 0 for no font',
    async () => {
      const px = (el: Element) => Number.parseFloat(getComputedStyle(el).fontSize);
      expect(fontSize('bold 12px Roboto'), 12);
      expect(fontSize('30pt Roboto'), 40);
      expect(fontSize('italic 2em Roboto'), 2 * px(document.body));
      expect(fontSize('50% Roboto'), px(document.body) / 2);
      expect(fontSize('1.5rem Roboto'), 1.5 * px(document.documentElement));
      expect(fontSize('xx-large Roboto') > fontSize('small Roboto'), true);
      for (const font of ['', 'bold', 'Roboto', '12'])
        expect(fontSize(font), 0, font);
    });

  test('fonts: a CSS font shorthand of at least 6 px, in any unit, is kept; anything else is the default font',
    async () => {
      for (const font of ['bold 12px Roboto', 'italic 10px "Open Sans"', '14px Roboto', 'bold italic 9px serif',
        '6px Roboto', '30pt Roboto', 'bold 3em Roboto', 'xx-large Roboto', '1.5rem Roboto', '200% Roboto'])
        expect(toFont(font), font);
      for (const font of ['', 'bold', 'Roboto', '12', 42, null, '0px Roboto', '5px Roboto', '2pt Roboto',
        '0pt Roboto', '0.1em Roboto', '1% Roboto'])
        expect(toFont(font), DEFAULT_FONT, `${font}`);
    });
});
