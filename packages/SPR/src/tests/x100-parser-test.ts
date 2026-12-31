import * as DG from 'datagrok-api/dg';
import {category, test, expect} from '@datagrok-libraries/test/src/test';

import {isX100Content, parseX100Content} from '../parsers/x100-parser';
import {_package} from '../package-test';

category('SPR: X100 Parser', () => {
  test('Detection: X100 header', async () => {
    const content = 'Cycle=1_Fc=2-1_X,Cycle=1_Fc=2-1_Y\r1,83.4375';
    expect(isX100Content(content), true);
  });

  test('Detection: generic CSV', async () => {
    const content = 'Name,Age,City\nJohn,30,NYC';
    expect(isX100Content(content), false);
  });

  test('Detection: empty', async () => {
    expect(isX100Content(''), false);
  });

  test('Parse: column count', async () => {
    const content = await _package.files.readAsText('demo-data/biacore-x100/FC2-1_MCK.csv');
    const {longDf} = parseX100Content(content);
    expect(longDf.columns.length, 5);
    expect(longDf.col('Time') !== null, true);
    expect(longDf.col('Response') !== null, true);
    expect(longDf.col('Cycle') !== null, true);
    expect(longDf.col('Concentration') !== null, true);
    expect(longDf.col('Analyte') !== null, true);
  });

  test('Parse: cycle numbers', async () => {
    const content = await _package.files.readAsText('demo-data/biacore-x100/FC2-1_MCK.csv');
    const {longDf} = parseX100Content(content);
    const cycleCol = longDf.col('Cycle')!;
    const uniqueCycles = new Set<number>();
    for (let i = 0; i < cycleCol.length; i++)
      uniqueCycles.add(cycleCol.get(i));
    // Should contain non-contiguous cycles like 1, 15, 16... not sequential 1, 2, 3...
    expect(uniqueCycles.has(1), true);
    expect(uniqueCycles.has(15), true);
    expect(uniqueCycles.has(16), true);
    // Should NOT have sequential cycle 2 (it does not exist in the demo data)
    expect(uniqueCycles.has(2), false);
  });

  test('Parse: wide format', async () => {
    const content = await _package.files.readAsText('demo-data/biacore-x100/FC2-1_MCK.csv');
    const {wideDf} = parseX100Content(content);
    // Wide-format columns should contain "Cycle=" in their names
    let hasCyclePattern = false;
    for (const col of wideDf.columns) {
      if (col.name.includes('Cycle=')) {
        hasCyclePattern = true;
        break;
      }
    }
    expect(hasCyclePattern, true);
  });

  test('Parse: units', async () => {
    const content = await _package.files.readAsText('demo-data/biacore-x100/FC2-1_MCK.csv');
    const {longDf} = parseX100Content(content);
    expect(longDf.col('Time')!.getTag(DG.TAGS.UNITS), 's');
    expect(longDf.col('Response')!.getTag(DG.TAGS.UNITS), 'RU');
  });

  test('Parse: two DataFrames', async () => {
    const content = await _package.files.readAsText('demo-data/biacore-x100/FC2-1_MCK.csv');
    const {longDf, wideDf} = parseX100Content(content);
    expect(longDf.rowCount > 0, true);
    expect(wideDf.rowCount > 0, true);
  });
});
