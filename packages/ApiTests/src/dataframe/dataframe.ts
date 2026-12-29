import * as DG from 'datagrok-api/dg';
import * as grok from 'datagrok-api/grok';
import dayjs from 'dayjs';

import {category, expect, expectArray, test, expectTable, expectFloat} from '@datagrok-libraries/test/src/test';

const createDf = (): DG.DataFrame => {
  const df = DG.DataFrame.create(2);
  df.columns.add(DG.Column.fromStrings('countries', ['USA', 'Canada']));
  df.columns.add(DG.Column.fromInt32Array('population', Int32Array.from([1, 4])));
  return df;
};

const createDf2 = (): DG.DataFrame => {
  const df = DG.DataFrame.create(4);
  df.columns.add(DG.Column.fromStrings('countries', ['USA', 'Canada', 'France', 'Mexico']));
  df.columns.add(DG.Column.fromInt32Array('population', Int32Array.from([1, 4, 2, 3])));
  return df;
};

const createDfTail = (): DG.DataFrame => {
  const df = DG.DataFrame.create(2);
  df.columns.add(DG.Column.fromStrings('countries', ['France', 'Mexico']));
  df.columns.add(DG.Column.fromInt32Array('population', Int32Array.from([2, 3])));
  return df;
};

// doubled[0] no longer matches its formula, so recalculating the original rows would show up
const createDfWithFormula = async (): Promise<DG.DataFrame> => {
  const df = createDf();
  await df.columns.addNewCalculated('doubled', '${population} * 2');
  df.col('doubled')!.set(0, 100);
  return df;
};

const createCol = (): DG.Column => DG.Column.fromStrings('countries', ['USA', 'Canada', 'France', 'Mexico']);

const createCol2 = (): DG.Column => DG.Column.fromInt32Array('population', Int32Array.from([1, 4, 2, 3]));

// DataFrame

category('DataFrame: Methods', () => {

  test('append', async () => {
    const df1 = createDf();
    const df2 = DG.DataFrame.create(2);
    df2.columns.add(DG.Column.fromStrings('countries', ['France', 'Mexico']));
    df2.columns.add(DG.Column.fromInt32Array('population', Int32Array.from([2, 3])));
    df1.append(df2, true);
    expectTable(df1, createDf2());
  });

  test('appendAsync', async () => {
    const df1 = await createDfWithFormula();
    await df1.appendAsync(createDfTail(), true);
    expectArray(df1.col('doubled')!.toList(), [100, 8, 4, 6]);
  });

  test('appendAsync: new table', async () => {
    const df1 = await createDfWithFormula();
    const appended = await df1.appendAsync(createDfTail());
    expectArray(appended.col('doubled')!.toList(), [100, 8, 4, 6]);
    expect(df1.rowCount, 2);
  });

  test('appendMergeAsync', async () => {
    const df1 = await createDfWithFormula();
    await df1.appendMergeAsync(createDfTail());
    expectArray(df1.col('doubled')!.toList(), [100, 8, 4, 6]);
  });

  test('recalculateFormulaColumns', async () => {
    const df1 = await createDfWithFormula();
    df1.append(createDfTail(), true);
    await df1.recalculateFormulaColumns();
    expectArray(df1.col('doubled')!.toList(), [2, 8, 4, 6]);
  });

  test('appendTables', async () => {
    const df1 = createDf();
    await df1.columns.addNewCalculated('doubled', '${population} * 2');
    const views = Array.from(grok.shell.views).length;
    const appended = await grok.data.appendTables([df1, createDfTail()]);
    expectArray(appended.col('doubled')!.toList(), [2, 8, 4, 6]);
    expect(Array.from(grok.shell.views).length, views, 'appendTables must not open a view');
  });

  test('cell', async () => {
    const df1 = createDf();
    expect(df1.cell(1, 'countries').toString(), 'countries : 1');
  });

  test('changeColumnsType', async () => {
    const df1 = createDf();
    df1.changeColumnsType(['countries'], 'int');
    expect(typeof(df1.get('countries', 1)), 'number');
  });

  test('clone', async () => {
    const df = createDf2();
    const dfCloned = df.clone();
    expectTable(dfCloned, df);
  });

  test('col', async () => {
    const df1 = createDf();
    const res = df1.col('population')?.getRawData();
    expect(res?.toString(), '1,4');
  });

  test('fireValuesChanged', async () => {
    const df = createDf();
    let fired = false;
    const sub = df.onValuesChanged.subscribe(() => fired = true);
    df.fireValuesChanged();
    sub.unsubscribe();
    expect(fired, true);
  });

  test('get', async () => {
    const df = createDf2();
    expect(df.get('countries', 1), 'Canada');
  });

  test('getCol', async () => {
    const df1 = createDf();
    const res = df1.getCol('population').getRawData();
    expect(res.toString(), '1,4');
  });

  test('getDensity', async () => {
    const t = DG.DataFrame.create(3);
    t.columns.add(DG.Column.fromInt32Array('numbers', Int32Array.from([1, 4, 2])));
    t.columns.add(DG.Column.fromInt32Array('digits', Int32Array.from([2, 1, 3])));
    t.getDensity(4, 2, 'numbers', 'digits');
  });

  test('getSortedOrder', async () => {
    const df = createDf2();
    const arr = [];
    arr.push(df.columns.names()[1]);
    const order = df.getSortedOrder(arr);
    expect(order.toString(), '0,2,3,1');
  });

  test('getTableInfo', async () => {
    const df1 = createDf();
    df1.getTableInfo();
  });

  test('getTag | setTag', async () => {
    const df1 = createDf();
    df1.columns.byName('population').meta.units = 'm';
    expect('m', df1.columns.byName('population').meta.units);
  });

  test('groupBy', async () => {
    const df = createDf();
    const df1 = DG.DataFrame.create(2);
    df1.columns.add(DG.Column.fromStrings('countries', ['Canada', 'USA']));
    expectTable(df.groupBy(['countries']).aggregate(), df1);
  });

  test('row', async () => {
    const df = createDf();
    expectArray([...df.row(0).cells].map((i) => i.value), ['USA', 1]);
  });

  test('set', async () => {
    const df1 = createDf();
    df1.set('population', 1, 5);
    expect(5, df1.get('population', 1));
  });

  test('toByteArray | fromByteArray', async () => {
    const t = createDf();
    const data = t.toByteArray();
    const t2 = DG.DataFrame.fromByteArray(data);
    expectTable(t2, t);
  });

  test('toCsv | fromCsv', async () => {
    const t = createDf();
    const data = t.toCsv();
    const t2 = DG.DataFrame.fromCsv(data);
    expect(t2 instanceof DG.DataFrame);
    expectTable(t2, t);
    const df = DG.DataFrame.fromColumns([]);
    const csv = df.toCsv();
    expect(csv, '');
  });

  test('toCsv with grid settings', async () => {
    const t = DG.DataFrame.fromCsv(`x, y, z, a
      1, 6, 3, 4
      5, 2, 7, 8
      9, 10, 11, 12`);
    const grid = DG.Grid.create(t);
    grid.columns.byName('a')!.visible = false;
    grid.columns.setOrder(['x', 'z', 'y', 'a']);
    grid.sort(['x'], [false]);

    const t2 = DG.DataFrame.fromCsv(t.toCsv({visibleColumnsOnly: true}, grid));
    expect(t2.columns.length === 3);
    expect(t2.columns.names()[1] === 'z');
    expect(t2.columns.names()[2] === 'y');
    expect(t2.columns.byName('x').getNumber(0) === 9);
    expect(t2.columns.byName('z').getNumber(1) === 7);
    expect(t2.columns.byName('y').getNumber(2) === 6);
  }, {skipReason: typeof process !== 'undefined' ? 'NodeJS environment' : undefined});

  test('toJson | fromJson', async () => {
    const t = createDf();
    //@ts-ignore
    const data = JSON.stringify(t.toJson());
    const t2 = DG.DataFrame.fromJson(data);
    expectTable(t2, t);
  });

  test('toString', async () => {
    const df = createDf();
    df.name = 'Table';
    expect(df.toString(), 'Table (2 rows, 2 columns)');
  });

  test('unpivot', async () => {
    const df = createDf();
    const df1 = DG.DataFrame.create(2);
    df1.columns.add(DG.Column.fromStrings('countries', ['USA', 'Canada']));
    df1.columns.add(DG.Column.fromStrings('Category', ['population', 'population']));
    df1.columns.add(DG.Column.fromInt32Array('Value', Int32Array.from([1, 4])));
    expectTable(df.unpivot(['countries'], ['population']), df1);
  });

  test('compareTables', async () => {
    const t1 = DG.DataFrame.fromCsv('name,city\nAnn,Oslo\nBob,Rome\nCid,Oslo');
    const t2 = DG.DataFrame.fromCsv('name,city\nAnn,Oslo\nBob,Paris\nDan,Oslo');
    const names = (t: DG.DataFrame): string =>
      Array.from({length: t.rowCount}, (_, i) => t.get('name', i)).sort().join();
    const r = grok.data.compareTables(t1, t2, ['name'], ['name'], ['city'], ['city']);
    expect(names(r.diffTable), 'Bob,Cid,Dan');
    expect(r.changedValues, 1);
    expect(r.changedColumns, 1);
    expect(r.t1MissingRows, 1);
    expect(r.t2MissingRows, 1);
    expect(r.missingRows, 2);
    const keysOnly = grok.data.compareTables(t1, t2, ['name'], ['name'], [], []);
    expect(names(keysOnly.diffTable), 'Cid,Dan');
    expect(keysOnly.changedValues, 0);
  });

  test('create', async () => {
    const df = createDf();
    const str = `countries,population
USA,1
Canada,4`;
    expect(df.toCsv(), str);
  });

  test('fromColumns', async () => {
    const df = DG.DataFrame.fromColumns([
      DG.Column.fromList('int', 'int', [1, 2, 3]),
      DG.Column.fromList('double', 'double', [1.1, 2.1, 3.1]),
      DG.Column.fromList('string', 'string', ['a', 'b', 'c']),
      DG.Column.fromList('object', 'object', [{}, null, {a: 1, b: 2}]),
    ]);
    const str = `int,double,string,object
1,1.100000023841858,a,[object Object]
2,2.0999999046325684,b,
3,3.0999999046325684,c,[object Object]`;
    expect(df.toCsv(), str);
  });

  test('fromObjects', async () => {
    const t = createDf();
    //@ts-ignore
    const data = t.toJson();
    const t2 = DG.DataFrame.fromObjects(data);
    expectTable(t2!, t);
  });

  test('fromObjects takes the keys of all objects', async () => {
    const df = DG.DataFrame.fromObjects([{a: 1}, {a: undefined, b: 'x'}, {a: 3, b: null}])!;
    expectArray(df.columns.names(), ['a', 'b']);
    expect(df.col('a')!.type, DG.COLUMN_TYPE.INT);
    expect(df.col('a')!.isNone(1), true);
    expectArray([0, 1, 2].map((i) => df.col('b')!.getString(i)), ['', 'x', '']);
  });

  test('fromProperties', async () => {
    const prop1 = DG.Property.fromOptions({name: 'countries', type: 'string'});
    const prop2 = DG.Property.fromOptions({name: 'population', type: 'int'});
    const df = DG.DataFrame.fromProperties([prop1, prop2], 4);
    expect(df.columns.length, 2);
    expect(df.rowCount, 4);
  });
}, {owner: 'aparamonov@datagrok.ai'});

// Column

category('DataFrame: Column', () => {
  const COL1 = createCol();
  const COL2 = createCol2();

  test('aggregate', async () => {
    expect(COL1.aggregate(DG.STR_AGG.CONCAT_ALL), 'USA,Canada,France,Mexico');
    expect(COL2.aggregate(DG.AGG.SUM), 10);
  });

  test('applyFormula', async () => {
    const df = createDf2();
    const col = df.columns.add(DG.Column.fromInt32Array('population2', Int32Array.from([0, 1, 2, 3])));
    await col.applyFormula('${population} + 5', 'int');
    expectArray(df.getCol('population2').toList(), [6, 9, 7, 8]);
  });

  // test('compact', async () => {
  // });

  test('convertTo', async () => {
    const col = createCol2();
    expectArray(col.convertTo('string').toList(), ['1', '4', '2', '3']);
  });

  test('get', async () => {
    expect(COL2.get(0), 1);
    expect(COL2.get(1), 4);
  });

  test('getCategory', async () => {
    expect(COL1.getCategory(0), 'Canada');
    expect(COL1.getCategory(1), 'France');
  });

  test('getCategoryOrder | setCategoryOrder', async () => {
    const col = createCol();
    col.setCategoryOrder(['Canada', 'France', 'USA', 'Mexico']);
    expectArray(col.getCategoryOrder(), ['Canada', 'France', 'USA', 'Mexico']);
  });

  test('getRawData | setRawData (int)', async () => {
    const col = DG.Column.int('col', 3);
    col.setRawData(Int32Array.from([1, 2, 3]));
    expectArray(col.getRawData(), [1, 2, 3]);
  });

  test('getRawData | setRawData (float)', async () => {
    const col = DG.Column.float('col', 3);
    col.setRawData(Float32Array.from([1.5, 2.5, 3.5]));
    expectArray(col.getRawData(), [1.5, 2.5, 3.5]);
  });

  test('getRawData | setRawData (datetime)', async () => {
    const col = DG.Column.dateTime('col', 3);
    const us = [
      new Date(2020, 0, 1).valueOf() * 1000,
      new Date(2021, 5, 15).valueOf() * 1000,
      new Date(2022, 11, 31).valueOf() * 1000,
    ];
    col.setRawData(Float64Array.from(us));
    expectArray(col.getRawData(), us);
  });

  test('getRawData | setRawData (bool)', async () => {
    const col = DG.Column.bool('col', 3);
    col.set(0, true);
    col.set(1, false);
    col.set(2, true);
    const raw = col.getRawData();
    expect(raw instanceof Uint32Array, true);
    col.setRawData(raw);
    expect(col.get(0), true);
    expect(col.get(1), false);
    expect(col.get(2), true);
  });

  test('getRawData | setRawData (qnum)', async () => {
    const col = DG.Column.fromType(DG.TYPE.QNUM, 'col', 3);
    col.setRawData(Float64Array.from([1.0, 2.0, 3.0]));
    const raw = col.getRawData();
    expect(raw instanceof Float64Array, true);
    expect(raw[0], 1.0);
    expect(raw[1], 2.0);
    expect(raw[2], 3.0);
  });

  test('getRawData | setRawData (string)', async () => {
    const col = DG.Column.fromStrings('col', ['A', 'B', 'C']);
    const raw = col.getRawData();
    expect(raw instanceof Int32Array, true);
    col.setRawData(raw);
    expect(col.get(0), 'A');
    expect(col.get(1), 'B');
    expect(col.get(2), 'C');
  });

  test('getRawData returns the live buffer (int)', async () => {
    const col = DG.Column.fromInt32Array('col', Int32Array.from([1, 2, 3]));
    const raw = col.getRawData();
    expect(raw instanceof Int32Array, true);
    expect(col.getRawData() === raw, true);
    raw[0] = 42;
    expect(col.get(0), 42);
  });

  test('getRawData returns the live buffer (float)', async () => {
    const col = DG.Column.fromFloat32Array('col', Float32Array.from([1.5, 2.5, 3.5]));
    const raw = col.getRawData();
    expect(raw instanceof Float32Array, true);
    expect(col.getRawData() === raw, true);
    raw[0] = 4.5;
    expect(col.get(0), 4.5);
  });

  test('getRawData returns the live buffer (double)', async () => {
    const col = DG.Column.fromFloat64Array('col', Float64Array.from([1.1, 2.2, 3.3]));
    const raw = col.getRawData();
    expect(raw instanceof Float64Array, true);
    expect(col.getRawData() === raw, true);
    raw[0] = 4.4;
    expect(col.get(0), 4.4);
  });

  test('getRawData returns the live buffer (string)', async () => {
    const col = DG.Column.fromStrings('col', ['A', 'B', 'C']);
    const raw = col.getRawData();
    expect(raw instanceof Int32Array, true);
    expect(col.getRawData() === raw, true);
    raw[0] = col.categories.indexOf('C');
    expect(col.get(0), 'C');
  });

  test('getRawData returns the live buffer (bool)', async () => {
    const col = DG.Column.bool('col', 3);
    const raw = col.getRawData();
    expect(raw instanceof Uint32Array, true);
    expect(col.getRawData() === raw, true);
    raw[0] |= 1 << 1;
    expect(col.get(0), false);
    expect(col.get(1), true);
  });

  test('getRawData returns the live buffer (datetime)', async () => {
    const col = DG.Column.dateTime('col', 3);
    const raw = col.getRawData();
    expect(raw instanceof Float64Array, true);
    expect(col.getRawData() === raw, true);
    const ms = new Date(2021, 5, 15).valueOf();
    raw[0] = ms * 1000;
    expect(col.get(0).valueOf(), ms);
  });

  test('getSortedOrder', async () => {
    expectArray(COL1.getSortedOrder(), [1, 2, 3, 0]);
    expectArray(COL2.getSortedOrder(), [0, 2, 3, 1]);
  });

  test('getString | setString', async () => {
    const col = createCol();
    expect(col.getString(0), 'USA');
    col.setString(1, '20');
    expect(col.getString(1), '20');
  });

  test('getTag | setTag', async () => {
    const col = createCol();
    col.setTag('tag', 'value');
    expect(col.getTag('tag'), 'value');
  });

  test('init', async () => {
    const col = DG.Column.int('col', 5);
    col.init((i: number) => i + 1);
    expectArray(col.toList(), [1, 2, 3, 4, 5]);
  });

  test('isNone', async () => {
    const col = DG.Column.int('col', 5);
    expect(col.isNone(0), true);
    expect(COL1.isNone(0), false);
  });

  test('matches', async () => {
    expect(COL1.matches('string'), true);
    expect(COL1.matches('int'), false);
  });

  test('scale', async () => {
    expect(COL2.scale(0), 0);
    expect(COL2.scale(1), 1);
    expectFloat(COL2.scale(2), 0.33, 0.01);
    expectFloat(COL2.scale(3), 0.66, 0.01);
  });

  test('set', async () => {
    const col = createCol();
    col.set(0, 'UK');
    expect(col.get(0), 'UK');
  });

  test('toList', async () => {
    expectArray(createCol2().toList(), [1, 4, 2, 3]);
  });

  test('toString', async () => {
    expect(COL1.toString(), 'countries');
  });

  test('values', async () => {
    const gen = COL1.values()[Symbol.iterator]();
    expect(gen.next().value, 'USA');
    expect(gen.next().value, 'Canada');
  });

  test('bool', async () => {
    const col = DG.Column.bool('col', 3);
    col.init((_: number) => true);
    expect(col.type, 'bool');
    expectArray(col.toList(), [true, true, true]);
  });

  test('dataFrame', async () => {
    const col = DG.Column.dataFrame('col', 3);
    expect(col.type, 'dataframe');
  });

  test('dateTime', async () => {
    const col = DG.Column.dateTime('col', 3);
    col.init((_: number) => Date.now());
    expect(col.type, 'datetime');
  });

  test('float', async () => {
    const col = DG.Column.float('col', 3);
    col.init((_: any) => 1.1);
    expect(col.type, 'double');
    expectFloat(col.get(0) ?? 0, 1.1);
  });

  test('fromBitSet', async () => {
    const bitset = DG.BitSet.create(COL1.length, (_) => true);
    bitset.set(0, false);
    expectArray(DG.Column.fromBitSet('a', bitset).toList(), [false, true, true, true]);
  });

  test('fromFloat32Array', async () => {
    const col = DG.Column.fromFloat32Array('col', Float32Array.from([1.23, 4.45, 3.34]), 3);
    expectFloat(col.get(0) ?? 0, 1.23);
  });

  test('fromInt32Array', async () => {
    const col = DG.Column.fromInt32Array('col', Int32Array.from([1, 2, 3]), 3);
    expect(col.get(0) ?? 0, 1);
  });

  test('fromList', async () => {
    const col = DG.Column.fromList('string', 'col', ['a', 'b', 'c']);
    expect(col.get(0), 'a');
  });

  test('fromList bigint', async () => {
    const col = DG.Column.fromList('bigint', 'col', [12345678901234567890n, 0n, null]);
    expect(col.get(0), 12345678901234567890n);
    expect(col.get(1), 0n);
    expect(col.isNone(2), true);
    expect(DG.Column.fromBigInt64Array('col', BigInt64Array.from([-5n])).get(0), -5n);
  });

  test('fromStrings', async () => {
    const col = DG.Column.fromStrings('col', ['a', 'b', 'c']);
    expect(col.get(0), 'a');
  });

  test('fromType', async () => {
    const col = DG.Column.fromType('bigint', 'col', 5);
    expect(col.type, 'bigint');
  });

  test('int', async () => {
    const col = DG.Column.int('col', 3);
    col.init((_: any) => 1);
    expect(col.get(1), 1);
  });

  test('qnum', async () => {
    const col = DG.Column.qnum('col', 3, [1, 2, 3]);
    expectFloat(col.get(0) ?? 0, 1);

    let value = 10.111;
    let exact = DG.Qnum.create(value, DG.QNUM_EXACT);
    let greater = DG.Qnum.create(value, DG.QNUM_GREATER);
    let less = DG.Qnum.create(value, DG.QNUM_LESS);
    expect(value.toFixed(2), DG.Qnum.getValue(exact).toFixed(2));
    expect(value.toFixed(2), DG.Qnum.getValue(greater).toFixed(2));
    expect(value.toFixed(2), DG.Qnum.getValue(less).toFixed(2));
    expect(DG.QNUM_EXACT, DG.Qnum.getQ(exact));
    expect(DG.QNUM_GREATER, DG.Qnum.getQ(greater));
    expect(DG.QNUM_LESS, DG.Qnum.getQ(less));
  });

  test('string', async () => {
    const col = DG.Column.string('col', 3);
    col.init((_: any) => 'val');
    expect(col.get(0), 'val');
  });
}, {owner: 'aparamonov@datagrok.ai'});

// ColumnList

category('DataFrame: ColumnList', () => {

  test('iterator', async () => {
    const df = createDf();
    const gen = df.columns[Symbol.iterator]();
    const col: DG.Column = gen.next().value;
    expect(col.get(0), 'USA');
    expect(col.get(1), 'Canada');
  });

  test('add', async () => {
    const df1 = createDf();
    df1.columns.add(DG.Column.fromInt32Array('popularity', Int32Array.from([12, 10])));
    const res = df1.columns.byName('popularity').getRawData();
    expect(res.toString(), '12,10');
  });

  test('addNew', async () => {
    const df = createDf2();
    df.columns.addNew('newColumn', 'string');
    expect(typeof(df.get('newColumn', 1)), 'string');
  });

  test('addNewBool', async () => {
    const df = createDf2();
    df.columns.addNewBool('newColumnBool');
    expect(typeof(df.get('newColumnBool', 1)), 'boolean');
  });

  test('addNewBytes', async () => {
    const df = createDf();
    df.columns.addNewBytes('newColumnBytes');
    expect(typeof(df.get('newColumnBytes', 1)), 'object');
  });

  // addNewCalculated in separate file

  test('addNewDateTime', async () => {
    const df = createDf2();
    df.columns.addNewDateTime('newColumnDateTime');
    expect(typeof(df.get('newColumnDateTime', 1)), 'object');
  });

  test('addNewFloat', async () => {
    const df = createDf2();
    df.columns.addNewFloat('newColumnFloat');
    expect(typeof(df.get('newColumnFloat', 1)), 'number');
  });

  test('addNewInt', async () => {
    const df = createDf2();
    df.columns.addNewInt('newColumnInt');
    expect(typeof(df.get('newColumnInt', 1)), 'number');
  });

  test('addNewQnum', async () => {
    const df = createDf2();
    df.columns.addNewQnum('newColumnQnum');
    expect(typeof(df.get('newColumnQnum', 1)), 'number');
  });

  test('addNewQnum from qualifier+value columns', async () => {
    const df = DG.DataFrame.fromColumns([
      DG.Column.fromStrings('q', ['<', '', '>', '=']),
      DG.Column.fromList(DG.TYPE.FLOAT, 'v', [10, 20, 30, 40]),
    ]);

    const qnum = df.columns.addNewQnum('result', {
      qualifierColumn: 'q',
      valueColumn: df.col('v')!,
    });

    expect(qnum.type, DG.TYPE.QNUM);
    expect(qnum.length, 4);

    expect(DG.Qnum.getQ(qnum.get(0)!), DG.QNUM_LESS);
    expectFloat(DG.Qnum.getValue(qnum.get(0)!), 10);

    expect(DG.Qnum.getQ(qnum.get(1)!), DG.QNUM_EXACT);
    expectFloat(DG.Qnum.getValue(qnum.get(1)!), 20);

    expect(DG.Qnum.getQ(qnum.get(2)!), DG.QNUM_GREATER);
    expectFloat(DG.Qnum.getValue(qnum.get(2)!), 30);

    expect(DG.Qnum.getQ(qnum.get(3)!), DG.QNUM_EXACT);
    expectFloat(DG.Qnum.getValue(qnum.get(3)!), 40);
  });

  test('addNewString', async () => {
    const df = createDf2();
    df.columns.addNewString('newColumnString');
    expect(typeof(df.get('newColumnString', 1)), 'string');
  });

  test('addNewVirtual', async () => {
    const df = createDf();
    df.columns.addNewVirtual('newColumnVirtual', (i) => i * 2, DG.TYPE.INT);
    expect(typeof(df.get('newColumnVirtual', 1)), 'number');
  });

  test('addNewVirtual bigint', async () => {
    const df = DG.DataFrame.create(3);
    const col = df.columns.addNewVirtual('newColumnVirtual', (i) => BigInt(i * 10), DG.TYPE.BIG_INT);
    expect(col.stats.max, 20);
    expect(col.stats.avg, 10);
  });

  test('byIndex', async () => {
    const df = createDf2();
    expect(df.columns.byIndex(1).getRawData().toString(), '1,4,2,3');
  });

  test('byName', async () => {
    const df = createDf2();
    expect(df.columns.byName('population').getRawData().toString(), '1,4,2,3');
  });

  test('byNames', async () => {
    const df = createDf();
    const [col1, col2] = df.columns.byNames(['countries', 'population']);
    expect(col1.toList().toString(), 'USA,Canada');
    expect(col2.getRawData().toString(), '1,4');
  });

  test('bySemType', async () => {
    const df1 = createDf();
    df1.onSemanticTypeDetected.subscribe((_) => {
      const res = df1.columns.bySemType('country');
      expect(res?.toString(), 'countries');
    });
  });

  test('bySemTypeAll', async () => {
    const df1 = createDf();
    df1.onSemanticTypeDetected.subscribe((_) => {
      const res = df1.columns.bySemTypeAll('country');
      expect(res.toString(), 'countries');
    });
  });

  test('bySemTypesExact', async () => {
    const df1 = createDf();
    df1.onSemanticTypeDetected.subscribe((_) => {
      const res = df1.columns.bySemTypesExact(['country']);
      expect(res?.toString(), 'countries');
    });
  });

  test('byTags', async () => {
    const df = createDf();
    df.col('countries')?.setTag('tag1', 'value1');
    df.col('population')?.setTag('tag2', 'value2');
    const res1 = [...df.columns.byTags({tag1: 'value1'})];
    const res2 = [...df.columns.byTags({tag2: undefined})];
    expect(res1[0].name, 'countries');
    expect(res2[0].name, 'population');
  });

  test('contains', async () => {
    const df = createDf2();
    expect(df.columns.contains('population'), true);
  });

  test('getOrCreate', async () => {
    const df = createDf();
    df.columns.getOrCreate('countries', 'string');
    expect(df.columns.length, 2);
    df.columns.getOrCreate('countries1', 'string');
    expect(df.columns.length, 3);
  });

  test('getUnusedName', async () => {
    const df = createDf2();
    expect(df.columns.getUnusedName('population').toString(), 'population (2)');
  });

  test('insert', async () => {
    const df1 = createDf();
    const newColumn = DG.Column.fromStrings('data', ['12', '34']);
    df1.columns.insert(newColumn);
    expect(df1.get('data', 1).toString(), '34');
  });

  test('names', async () => {
    const df3 = createDf();
    expect(df3.columns.names().toString(), 'countries,population');
  });

  test('remove', async () => {
    const df3 = createDf();
    df3.columns.remove('population');
    expect(df3.columns.names().toString(), 'countries');
  });

  test('replace', async () => {
    const df4= createDf();
    const newColumn = DG.Column.fromStrings('data', ['12', '34']);
    df4.columns.replace('countries', newColumn);
    expect(df4.columns.names().toString(), 'data,population');
  });

  test('toList', async () => {
    const df1 = createDf();
    expect(df1.columns.toList().length, 2);
  });

  test('toString', async () => {
    const df1 = createDf();
    df1.columns.toString();
  });
}, {owner: 'aparamonov@datagrok.ai'});

// Row

category('DataFrame: Row', () => {
  const row = createDf().row(0);

  test('get', async () => {
    expect(row.get('countries'), 'USA');
    expect(row.get('population'), 1);
  });

  test('toDart', async () => {
    expect(typeof row.toDart(), 'object');
  });
}, {owner: 'aparamonov@datagrok.ai'});

// RowList

category('DataFrame: RowList', () => {

  test('iterator', async () => {
    const df = createDf();
    const gen = df.rows[Symbol.iterator]();
    const row = gen.next().value as DG.Row;
    expect(row.countries, 'USA');
    expect(row.population, 1);
  });

  test('addFilterState', async () => {
    const state = {
      column: 'population',
      type: 'string',
    };
    const df = createDf();
    df.rows.addFilterState(state);
  });

  test('addNew', async () => {
    const df5 = createDf();
    df5.rows.addNew(['12', 23]);
    expect(df5.get('countries', df5.rowCount - 1).toString(), '12');
  });

  test('filter', async () => {
    const df = createDf2();
    df.rows.filter((r) => r.get('population') < 3);
    expect(df.filter.trueCount, 2);
  });

  test('get', async () => {
    const df = createDf();
    expectArray([...df.rows.get(0).cells].map((i) => i.value), ['USA', 1]);
  });

  test('highlight', async () => {
    const df = createDf2();
    df.rows.highlight((i) => i > 1);
  });

  test('insertAt', async () => {
    const df6 = createDf();
    df6.rows.insertAt(2, 2);
    expect(df6.get('countries', 2), '');
  });

  test('match', async () => {
    const df5 = createDf();
    return df5.rows.match('countries = USA').highlight();
  });

  test('removeAt', async () => {
    const df = createDf2();
    df.rows.removeAt(1, 2);
    expect(df.rowCount, 2);
    expect(df.rows.table.rowCount, 2);
  });

  test('removeWhere', async () => {
    const df = createDf2();
    df.rows.removeWhere((r) => r.get('population') < 3);
    expect(df.rowCount, 2);
    expect(df.rows.table.rowCount, 2);
  });

  test('removeWhereIdx', async () => {
    const df = createDf2();
    df.rows.removeWhereIdx((i) => i > 1);
    expect(df.rowCount, 2);
    expect(df.rows.table.rowCount, 2);
  });

  test('requestFilter', async () => {
    const df = createDf2();
    df.rows.filter((r) => r.get('population') < 3);
    expect(df.filter.trueCount, 2);
    df.rows.requestFilter();
    expect(df.filter.trueCount, 4);
  });

  test('select', async () => {
    const df = createDf2();
    df.rows.select((r) => r.get('population') < 3);
    expect(df.selection.trueCount, 2);
  });

  test('setValues', async () => {
    const df = createDf();
    df.rows.setValues(0, ['France', 2]);
    expectArray([...df.rows.get(0).cells].map((i) => i.value), ['France', 2]);
  });

  test('setValues and addNew take the values column.set takes', async () => {
    const ms = Date.UTC(2024, 0, 15, 10, 30);
    const df = DG.DataFrame.fromColumns([DG.Column.fromType(DG.COLUMN_TYPE.DATE_TIME, 'date', 1),
      DG.Column.fromType(DG.COLUMN_TYPE.BIG_INT, 'big', 1)]);
    df.rows.setValues(0, [ms, 12345678901234567890n]);
    for (const date of [dayjs(ms), new Date(ms), '2024-01-15T10:30:00Z'])
      df.rows.addNew([date, 5n]);
    for (let i = 0; i < df.rowCount; i++)
      expect(df.col('date')!.get(i)!.valueOf(), ms);
    expect(df.col('big')!.get(0)!.toString(), '12345678901234567890');
  });

  test('init and set take the epoch, null and bigints', async () => {
    const dates = DG.Column.dateTime('d', 2);
    dates.init(() => 0);
    expect(dates.get(1)?.valueOf(), 0);
    expect(dates.init(null).isNone(1), true);
    const big = DG.Column.fromType(DG.COLUMN_TYPE.BIG_INT, 'b', 2);
    expect(big.init((i) => BigInt(i) + 12345678901234567890n).get(1), 12345678901234567891n);
    expect(big.init(5n).get(0), 5n);
    expect(big.init(null).isNone(0), true);
  });

  test('toString', async () => {
    const str: string = createDf().rows.toString();
    expect(str.startsWith('(Instance of '), true);
  });
}, {owner: 'aparamonov@datagrok.ai'});
