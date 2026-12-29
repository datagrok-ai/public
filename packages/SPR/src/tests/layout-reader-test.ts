import * as DG from 'datagrok-api/dg';
import {category, test, expect} from '@datagrok-libraries/test/src/test';

import {readLayoutXlsx, mergeLayoutMetadata, discoverLayoutFile} from '../parsers/layout-reader';
import {LayoutMetadata} from '../parsers/types';
import {_package} from '../package-test';

category('SPR: Layout Reader', () => {
  test('MCK layout parse', async () => {
    const bytes = await _package.files.readAsBytes('demo-data/biacore-x100/MCK_layout.xlsx');
    const metadata = await readLayoutXlsx(bytes);
    // MCK layout should have entries
    expect(metadata.length > 0, true);
    // Each entry should have numeric concentration and non-empty analyte
    for (const entry of metadata) {
      expect(typeof entry.concentration, 'number');
      expect(!isNaN(entry.concentration), true);
      expect(entry.analyte.length > 0, true);
    }
  });

  test('SCK layout parse', async () => {
    const bytes = await _package.files.readAsBytes('demo-data/biacore-x100/SCK_layout.xlsx');
    const metadata = await readLayoutXlsx(bytes);
    expect(metadata.length > 0, true);
    // Empty cells are legitimately NaN; what matters is that formula cells resolve
    // to a number (NaN or finite), not to a literal formula string like "=D7/5".
    let hasFinite = false;
    for (const entry of metadata) {
      expect(typeof entry.concentration, 'number');
      expect(String(entry.concentration).startsWith('='), false);
      if (!isNaN(entry.concentration))
        hasFinite = true;
    }
    expect(hasFinite, true);
    // one entry per cycle: its five injections, the highest as the cycle's concentration
    expect(metadata.length, 21);
    expect(metadata[3].steps?.length, 5);
    expect(metadata[3].concentration, Math.max(...metadata[3].steps!));
  });

  test('Merge: long format populated', async () => {
    // Create a minimal long-format DataFrame with empty Concentration/Analyte
    const timeCol = DG.Column.fromFloat32Array('Time', new Float32Array([1, 2, 3, 4, 5, 6]));
    const responseCol = DG.Column.fromFloat32Array('Response', new Float32Array([10, 20, 30, 40, 50, 60]));
    const cycleCol = DG.Column.fromInt32Array('Cycle', new Int32Array([1, 1, 2, 2, 3, 3]));
    const concCol = DG.Column.fromFloat32Array('Concentration', new Float32Array(6).fill(NaN));
    const analyteCol = DG.Column.fromStrings('Analyte', new Array(6).fill(''));
    const longDf = DG.DataFrame.fromColumns([timeCol, responseCol, cycleCol, concCol, analyteCol]);

    // Create minimal wide-format
    const wideDf = DG.DataFrame.fromColumns([
      DG.Column.fromFloat32Array('Cycle=1_Fc=2-1_X', new Float32Array([1, 2])),
      DG.Column.fromFloat32Array('Cycle=1_Fc=2-1_Y', new Float32Array([10, 20])),
      DG.Column.fromFloat32Array('Cycle=2_Fc=2-1_X', new Float32Array([1, 2])),
      DG.Column.fromFloat32Array('Cycle=2_Fc=2-1_Y', new Float32Array([30, 40])),
      DG.Column.fromFloat32Array('Cycle=3_Fc=2-1_X', new Float32Array([1, 2])),
      DG.Column.fromFloat32Array('Cycle=3_Fc=2-1_Y', new Float32Array([50, 60])),
    ]);

    const metadata: LayoutMetadata[] = [
      {concentration: 100, analyte: 'TestAnalyte'},
      {concentration: 200, analyte: 'TestAnalyte'},
    ];

    // Cycles [1, 2, 3] -- skip cycle 1 (baseline), map metadata to cycles 2 and 3
    mergeLayoutMetadata(longDf, wideDf, metadata, [1, 2, 3]);

    // Cycle 1 (baseline) should remain missing -- check via isNone so the test passes
    // regardless of whether the underlying storage holds raw NaN or null (the bulk
    // `col.init` path normalizes NaN to the null bitmask, which is how parsed long DFs
    // arrive in production after the parser's NaN-to-null sweep).
    const concValues = longDf.col('Concentration')!;
    expect(concValues.isNone(0), true);
    expect(concValues.isNone(1), true);

    // Cycle 2 should have concentration 100 (first metadata entry)
    expect(concValues.get(2), 100);
    expect(concValues.get(3), 100);

    // Cycle 3 should have concentration 200 (second metadata entry)
    expect(concValues.get(4), 200);
    expect(concValues.get(5), 200);
  });

  test('Merge: long format analyte populated', async () => {
    const timeCol = DG.Column.fromFloat32Array('Time', new Float32Array([1, 2, 3, 4]));
    const responseCol = DG.Column.fromFloat32Array('Response', new Float32Array([10, 20, 30, 40]));
    const cycleCol = DG.Column.fromInt32Array('Cycle', new Int32Array([1, 1, 2, 2]));
    const concCol = DG.Column.fromFloat32Array('Concentration', new Float32Array(4).fill(NaN));
    const analyteCol = DG.Column.fromStrings('Analyte', new Array(4).fill(''));
    const longDf = DG.DataFrame.fromColumns([timeCol, responseCol, cycleCol, concCol, analyteCol]);

    const wideDf = DG.DataFrame.fromColumns([
      DG.Column.fromFloat32Array('Cycle=1_Fc=2-1_X', new Float32Array([1, 2])),
      DG.Column.fromFloat32Array('Cycle=1_Fc=2-1_Y', new Float32Array([10, 20])),
      DG.Column.fromFloat32Array('Cycle=2_Fc=2-1_X', new Float32Array([1, 2])),
      DG.Column.fromFloat32Array('Cycle=2_Fc=2-1_Y', new Float32Array([30, 40])),
    ]);

    const metadata: LayoutMetadata[] = [
      {concentration: 50, analyte: 'MyAnalyte'},
    ];

    mergeLayoutMetadata(longDf, wideDf, metadata, [1, 2]);

    // Cycle 2 should have analyte from metadata
    const analyteValues = longDf.col('Analyte')!;
    expect(analyteValues.get(2), 'MyAnalyte');
    expect(analyteValues.get(3), 'MyAnalyte');
  });

  test('Merge: wide format tags', async () => {
    const longDf = DG.DataFrame.fromColumns([
      DG.Column.fromFloat32Array('Time', new Float32Array([1])),
      DG.Column.fromFloat32Array('Response', new Float32Array([10])),
      DG.Column.fromInt32Array('Cycle', new Int32Array([2])),
      DG.Column.fromFloat32Array('Concentration', new Float32Array([NaN])),
      DG.Column.fromStrings('Analyte', ['']),
    ]);

    const wideDf = DG.DataFrame.fromColumns([
      DG.Column.fromFloat32Array('Cycle=1_Fc=2-1_X', new Float32Array([1])),
      DG.Column.fromFloat32Array('Cycle=1_Fc=2-1_Y', new Float32Array([10])),
      DG.Column.fromFloat32Array('Cycle=2_Fc=2-1_X', new Float32Array([1])),
      DG.Column.fromFloat32Array('Cycle=2_Fc=2-1_Y', new Float32Array([20])),
    ]);

    const metadata: LayoutMetadata[] = [
      {concentration: 75, analyte: 'TagAnalyte'},
    ];

    mergeLayoutMetadata(longDf, wideDf, metadata, [1, 2]);

    // Y column for cycle 2 should have tags (cycle 1 is baseline, cycle 2 gets first metadata)
    const yCol = wideDf.col('Cycle=2_Fc=2-1_Y')!;
    expect(yCol.getTag('concentration'), '75');
    expect(yCol.getTag('analyte'), 'TagAnalyte');
  });

  test('Discovery: MCK matches sibling layout', async () => {
    const csv = (await _package.files.list('demo-data/biacore-x100/')).find((f) => f.fileName === 'FC2-1_MCK.csv');
    expect(csv !== undefined, true);
    const result = await discoverLayoutFile(csv!);
    expect(result.layoutFile !== null, true);
    expect(result.layoutFile!.fileName, 'MCK_layout.xlsx');
  });

  test('Discovery: SCK matches sibling layout', async () => {
    const csv = (await _package.files.list('demo-data/biacore-x100/')).find((f) => f.fileName === 'FC2-1_SCK.csv');
    expect(csv !== undefined, true);
    const result = await discoverLayoutFile(csv!);
    expect(result.layoutFile !== null, true);
    expect(result.layoutFile!.fileName, 'SCK_layout.xlsx');
  });

  test('Merge: graceful cycle mismatch', async () => {
    const longDf = DG.DataFrame.fromColumns([
      DG.Column.fromFloat32Array('Time', new Float32Array([1, 2, 3, 4, 5, 6])),
      DG.Column.fromFloat32Array('Response', new Float32Array([10, 20, 30, 40, 50, 60])),
      DG.Column.fromInt32Array('Cycle', new Int32Array([1, 1, 2, 2, 3, 3])),
      DG.Column.fromFloat32Array('Concentration', new Float32Array(6).fill(NaN)),
      DG.Column.fromStrings('Analyte', new Array(6).fill('')),
    ]);

    const wideDf = DG.DataFrame.fromColumns([
      DG.Column.fromFloat32Array('Cycle=1_Fc=2-1_X', new Float32Array([1, 2])),
      DG.Column.fromFloat32Array('Cycle=1_Fc=2-1_Y', new Float32Array([10, 20])),
    ]);

    // Only 1 metadata entry for 2 non-baseline cycles -- should not throw
    const metadata: LayoutMetadata[] = [
      {concentration: 50, analyte: 'Partial'},
    ];

    mergeLayoutMetadata(longDf, wideDf, metadata, [1, 2, 3]);

    // Cycle 2 gets metadata, cycle 3 stays missing (null bitmask under the new bulk-init merge)
    const concValues = longDf.col('Concentration')!;
    expect(concValues.get(2), 50);
    expect(concValues.isNone(4), true);
  });
});
