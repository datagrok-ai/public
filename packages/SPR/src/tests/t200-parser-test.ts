import * as DG from 'datagrok-api/dg';
import {category, test, expect} from '@datagrok-libraries/test/src/test';

import {isT200Content, parseT200Content} from '../parsers/t200-parser';
import {_package} from '../package-test';

category('SPR: T200 Parser', () => {
  test('Detection: T200 header', async () => {
    const content = 'Cycle: 15  AE.A244  1.562_X\tCycle: 15  AE.A244  1.562_Y\r\n1,83.4375';
    expect(isT200Content(content), true);
  });

  test('Detection: generic TXT', async () => {
    const content = 'Name\tAge\tCity\nJohn\t30\tNYC';
    expect(isT200Content(content), false);
  });

  test('Detection: X100 header', async () => {
    const content = 'Cycle=1_Fc=2-1_X,Cycle=1_Fc=2-1_Y\r1,83.4375';
    expect(isT200Content(content), false);
  });

  test('Parse: column count', async () => {
    const content = await _package.files.readAsText('demo-data/biacore-t200/Example_T200_Chip1_Channel2.txt');
    const {longDf} = parseT200Content(content);
    expect(longDf.columns.length, 5);
    expect(longDf.col('Time') !== null, true);
    expect(longDf.col('Response') !== null, true);
    expect(longDf.col('Cycle') !== null, true);
    expect(longDf.col('Concentration') !== null, true);
    expect(longDf.col('Analyte') !== null, true);
  });

  test('Parse: analyte extraction', async () => {
    const content = await _package.files.readAsText('demo-data/biacore-t200/Example_T200_Chip1_Channel2.txt');
    const {longDf} = parseT200Content(content);
    const analyteCol = longDf.col('Analyte')!;
    // All rows should have a non-empty analyte value (T200 embeds it in headers)
    let hasNonEmpty = false;
    for (let i = 0; i < analyteCol.length; i++) {
      const v = analyteCol.get(i);
      if (v && v.length > 0) {
        hasNonEmpty = true;
        break;
      }
    }
    expect(hasNonEmpty, true);
  });

  test('Parse: concentration extraction', async () => {
    const content = await _package.files.readAsText('demo-data/biacore-t200/Example_T200_Chip1_Channel2.txt');
    const {longDf} = parseT200Content(content);
    const concCol = longDf.col('Concentration')!;
    // T200 concentrations should be numeric and > 0 (not NaN like X100 without layout)
    let hasPositive = false;
    for (let i = 0; i < concCol.length; i++) {
      const val = concCol.get(i);
      if (!isNaN(val) && val > 0) {
        hasPositive = true;
        break;
      }
    }
    expect(hasPositive, true);
  });

  test('Parse: wide format columns', async () => {
    const content = await _package.files.readAsText('demo-data/biacore-t200/Example_T200_Chip1_Channel2.txt');
    const {wideDf} = parseT200Content(content);
    // Wide-format columns should contain "Cycle:" in their names
    let hasCyclePattern = false;
    for (const col of wideDf.columns) {
      if (col.name.includes('Cycle:')) {
        hasCyclePattern = true;
        break;
      }
    }
    expect(hasCyclePattern, true);
  });

  test('Parse: two DataFrames', async () => {
    const content = await _package.files.readAsText('demo-data/biacore-t200/Example_T200_Chip1_Channel2.txt');
    const {longDf, wideDf} = parseT200Content(content);
    expect(longDf.rowCount > 0, true);
    expect(wideDf.rowCount > 0, true);
  });
});
