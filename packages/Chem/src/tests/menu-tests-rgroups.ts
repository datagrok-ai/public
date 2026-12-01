import * as DG from 'datagrok-api/dg';
import * as grok from 'datagrok-api/grok';

import {category, expect, test, before, after, expectArray} from '@datagrok-libraries/test/src/test';
import {_package} from '../package-test';
import * as chemCommonRdKit from '../utils/chem-common-rdkit';
import {readDataframe} from './utils';
import {getMCS} from '../utils/most-common-subs';
import {RGroupDecompRes, rGroupsMinilib} from '../analysis/r-group-analysis';
import {newChemOpId, runCancellableChemOp} from '../utils/chem-common';


category('top menu r-groups', () => {
  let empty: DG.DataFrame;
  let malformed: DG.DataFrame;
  let dfForMcs: DG.DataFrame;
  let coreEmpty: string;
  let coreMalformed: string;
  const rGroupOpts = {
    matchingStrategy: 'Greedy',
    includeTargetMolInResults: true,
    onlyMatchAtRGroups: false,
  };

  before(async () => {
    if (!chemCommonRdKit.moduleInitialized) {
      chemCommonRdKit.setRdKitWebRoot(_package.webRoot);
      await chemCommonRdKit.initRdKitModuleLocal();
    }
    empty = await readDataframe('tests/sar-small_empty_vals.csv');
    await grok.data.detectSemanticTypes(empty);
    malformed = await readDataframe('tests/sar-small_test_malformed.csv');
    await grok.data.detectSemanticTypes(malformed);
    coreEmpty = await getMCS(empty.col('smiles')!, true, true)!;
    coreMalformed = await getMCS(malformed.col('smiles')!, true, true)!;
    dfForMcs = DG.Test.isInBenchmark ? await readDataframe('smiles.csv') :
      await readDataframe('tests/spgi-100.csv');
  });

  test('mcs.exactAtomsExactBonds', async () => {
    const mcs = await getMCS(dfForMcs.col(DG.Test.isInBenchmark ? `canonical_smiles` : `Structure`)!, true, true);
    expect(mcs, DG.Test.isInBenchmark ? '[#6]' : '[#6]-[#6]-[#7]-[#6]');
  }, {benchmark: true});

  test('mcs.anyAtomsExactBonds', async () => {
    const mcs = await getMCS(dfForMcs.col(DG.Test.isInBenchmark ? `canonical_smiles` : `Structure`)!, false, true);
    // eslint-disable-next-line max-len
    expect(mcs, DG.Test.isInBenchmark ? '[#7,#6,#8,#9,#16,#17,#35,#53]-[#6,#7,#8,#16,#53]' : '[#6,#7,#8,#9]-[#6,#7,#8]-[#7,#6](-[#6,#8,#9,#16])-[#6,#7,#9]');
  }, {benchmark: true});

  test('mcs.exactAtomsAnyBonds', async () => {
    const mcs = await getMCS(dfForMcs.col(DG.Test.isInBenchmark ? `canonical_smiles` : `Structure`)!, true, false);
    expect(mcs, DG.Test.isInBenchmark ? '[#6]-,:[#6]' : '[#6]-,:[#6]-,:[#7]-,:[#6]-,:[#6]');
  }, {benchmark: true});

  test('mcs.anyAtomsAnyBonds', async () => {
    const mcs = await getMCS(dfForMcs.col(DG.Test.isInBenchmark ? `canonical_smiles` : `Structure`)!, false, false);
    expect(mcs, DG.Test.isInBenchmark ?
      // eslint-disable-next-line max-len
      `[#7,#6,#8,#9,#16,#17,#35,#53]-,:[#6,#7,#8,#16]-,:[#6,#7,#8,#16]:,-[#6,#7,#8,#16]:,-[#7,#6,#8,#16]:,-[#7,#6,#8,#9,#16,#17,#35]` :
      // eslint-disable-next-line max-len
      `[#6,#8,#9]-,:[#6,#7,#8]-,:[#7,#6](-,:[#6,#7,#8,#16]-,:[#6,#7,#8]-,:[#6,#7]-,:[#7,#6,#8]-,:[#6,#7,#8,#16]-,:[#6,#7,#8,#16])-,:[#6,#7,#8]-,:[#6,#7]-,:[#6,#7,#8]-,:[#6,#7,#8,#9]`);
  }, {benchmark: true});

  test('rgroups.smiles', async () => {
    if (DG.Test.isInBenchmark) {
      /*       await grok.functions.call('Chem:FindRGroups', {
              molecules: 'canonical_smiles',
              df: await grok.data.files.openTable('System:AppData/Chem/tests/smiles_200K.zip'),
              core: 'c1ccccc1',
              prefix: 'R',
            }); */
      const df = await readDataframe('smiles.csv');
      await rGroupsMinilib(df.col('canonical_smiles')!, 'c1ccccc1', false, 0, rGroupOpts);
      return;
    }
    /*     const rgroups: DG.DataFrame = await grok.functions.call('Chem:FindRGroups', {
          molecules: 'smiles',
          df: t,
          core: 'c1ccccc1',
          prefix: 'R',
        }); */
    const rgroups = DG.DataFrame.fromColumns((await rGroupsMinilib(sampleTable.col('smiles')!,
      'c1ccccc1', false, 0, rGroupOpts)).rGroups);
    if (!DG.Test.isInBenchmark) {
      expect(rgroups.getCol('R1').get(0), 'O=C(C/N=C(/C1CCCCC1)[*:4])N[*:1]');
      expect(rgroups.getCol('R1').get(1), '[H][*:1]');
      expect(rgroups.getCol('R1').get(2), 'CCCCN(C(=O)C/N=C(/C1CCCCC1)[*:1])[*:4]');
      expect(rgroups.getCol('R1').get(3), 'CC(C)CCN(C(=O)C/N=C(/C1CCCCC1)[*:1])[*:4]');
      expect(rgroups.getCol('R1').get(4), 'O=C(C/N=C(/C1CCCCC1)[*:1])N(CC1CCCCC1)[*:4]');
      expect(rgroups.getCol('R1').get(5), 'O=C(C/N=C(/C1CCCCC1)[*:4])N[*:1]');
      expect(rgroups.getCol('R1').get(6), 'CN(C(=O)C/N=C(/C1CCCCC1)[*:4])[*:1]');
      expect(rgroups.getCol('R2').get(5), 'Cl[*:2]');
      expect(rgroups.getCol('R2').get(6), 'Cl[*:2]');
    }
  }, {benchmark: true});

  test('rgroups.molV2000', async () => {
    const df = DG.DataFrame.fromColumns([(await readDataframe('tests/spgi-100.csv')).getCol('Structure')]);
    const core = `
Actelion Java MolfileCreator 1.0

  5  4  0  0  0  0  0  0  0  0999 V2000
   11.6207  -11.5938    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   12.9198  -10.8438    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   14.2188  -11.5938    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0
   15.5177  -10.8438    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   16.8168  -11.5938    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
  2  3  1  0  0  0  0
  3  4  1  0  0  0  0
  4  5  1  0  0  0  0
M  END
`;
    /*     await grok.functions.call('Chem:FindRGroups', {
          molecules: 'Structure',
          df: df,
          core: core,
          prefix: 'R',
        }); */
    await rGroupsMinilib(df.col('Structure')!, core, false, 0, rGroupOpts);
  });

  test('rgroups.molV3000', async () => {
    const df = await readDataframe('tests/approved-drugs-100.csv');
    const core = `
Actelion Java MolfileCreator 1.0

  2  1  0  0  0  0  0  0  0  0999 V2000
   13.5692  -11.3437    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   14.8683  -12.0938    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
M  END
`;
    /*     await grok.functions.call('Chem:FindRGroups', {
          molecules: 'molecule',
          df: df,
          core: core,
          prefix: 'R',
        }); */
    await rGroupsMinilib(df.col('molecule')!, core, false, 0, rGroupOpts);
  }, {timeout: 60000});

  test('rgroups.emptyValues', async () => {
    //const res = await findRGroups('smiles', empty, coreEmpty, 'R');
    const res = DG.DataFrame.fromColumns((await rGroupsMinilib(empty.col('smiles')!, coreEmpty,
      true, 0, rGroupOpts)).rGroups);
    expect(res.getCol('R1').stats.valueCount, 16);
    expect(res.getCol('R2').stats.valueCount, 16);
  }, {timeout: 60000});

  test('rgroups.emptyInput', async () => {
    //await findRGroups('smiles', empty, '', 'R');
    let exception = false;
    try {
      await rGroupsMinilib(empty.col('smiles')!, '', false, 0, rGroupOpts);
    } catch (e: any) {
      exception = true;
      expect(e.message === 'No core was provided');
    }
    expect(exception, true, 'Exception has not been generated on empty core');
  });

  test('rgroups.malformedData', async () => {
    //const res = await findRGroups('canonical_smiles', malformed, coreMalformed, 'R');
    const res = DG.DataFrame.fromColumns((await rGroupsMinilib(malformed.col('smiles')!,
      coreMalformed, true, 0, rGroupOpts)).rGroups);
    expect(res.getCol('R1').stats.valueCount, 16);
    expect(res.getCol('R2').stats.valueCount, 16);
  });

  test('rgroups.malformedInput', async () => {
    //const res = await findRGroups('canonical_smiles', malformed, malformed.getCol('canonical_smiles').get(2), 'R');
    const malformedInput = malformed.getCol('smiles').get(0);
    let exception = false;
    try {
      const res = DG.DataFrame.fromColumns((await rGroupsMinilib(malformed.col('smiles')!,
        malformedInput, false, 0, rGroupOpts)).rGroups);
      expect(res.rowCount, 0);
    } catch (e: any) {
      exception = true;
      expect(e.message === 'Core is possibly malformed');
    }
    expect(exception, true, 'Exception has not been generated on malformed core');
  });

  test('rgroups.matchCertainRGroups', async () => {
    await DG.Func.find({name: 'rGroupDecomposition'})[0].prepare({
      df: sampleTable,
      molColName: 'smiles',
      // eslint-disable-next-line max-len
      core: '[#8]=[#6]1-[#7]%91-[#6]2:[#6](:[#6]:[#6]:[#6]:[#6]:2)-[#6](-[#6]2-[#6]-[#6]-[#6]-[#6]-[#6]-2)=[#7]-[#6]-1.[*:1]-%91',
      rGroupName: 'R',
      rGroupMatchingStrategy: 'Greedy',
      visualAnalysis: false,
      onlyMatchAtRGroups: true,
    }).call(undefined, undefined, {processed: false});
    expect(sampleTable.columns.names().length, 5, 'Number of detected R Grpoups is incorrect');
    expect(['smiles', 'Core', 'R1', '~r-groups-highlight_0', 'isMatch']
      .every((it) => sampleTable.columns.names().includes(it)), true);
  });

  test('rgroups.prefixWithRegexCharacters', async () => {
    const df = DG.DataFrame.fromColumns([sampleTable.col('smiles')!.clone()]);
    for (let run = 0; run < 2; run++) {
      await DG.Func.find({name: 'rGroupDecomposition'})[0].prepare({
        df, molColName: 'smiles', core: 'c1ccccc1', rGroupName: 'R(', rGroupMatchingStrategy: 'Greedy',
        onlyMatchAtRGroups: false,
      }).call(undefined, undefined, {processed: false});
    }
    expect(df.col('R(1') != null, true, 'the R-group columns take the prefix as typed');
    expect(df.col('R(1_1') != null, true, 'a second run numbers its columns after the first');
  });

  test('rgroups.noRGroups.sameMolecules', async () => {
    const df = DG.DataFrame.fromColumns([DG.Column.fromStrings('smiles', new Array(5).fill('c1ccccc1'))]);
    await grok.data.detectSemanticTypes(df);
    const core = await getMCS(df.col('smiles')!, true, true);
    expect(core, '[#6]1:[#6]:[#6]:[#6]:[#6]:[#6]:1');
    const res = await _rGroupDecomposition(df, core);
    expect(res != null && !res.xAxisColName && !res.yAxisColName, true, 'R groups were found in five copies of benzene');
    expect(df.col('R1'), null);
    expect(df.rowCount, 5);
  });

  test('rgroups.noRGroups.unrelatedMolecules', async () => {
    const df = await readDataframe('smiles.csv');
    await grok.data.detectSemanticTypes(df);
    const core = await getMCS(df.col('canonical_smiles')!, true, true);
    expect(core, '[#6]');
    const columns = df.columns.names();
    const res = await _rGroupDecomposition(df, core, 'canonical_smiles');
    expect(res != null && !res.xAxisColName && !res.yAxisColName, true, 'R groups were found in unrelated molecules');
    expectArray(df.columns.names(), columns);
    expect(df.rowCount, 1000);
  }, {timeout: 60000});

  // --- kill-based cancellation machinery ---

  test('cancellable.runCancellableChemOp', async () => {
    expect(await runCancellableChemOp(newChemOpId(), () => false, async () => 42), 42, 'returns result when not cancelled');
    // cancelled while still queued: bails before running work
    const queuedCancel = await runCancellableChemOp(newChemOpId(), () => true, async () => 42);
    expect(queuedCancel === undefined, true, 'cancelled-before-work => undefined');
    // cancelled mid-run: a killed worker's rejected call must surface as undefined, not an error
    let canceled = false;
    const killed = await runCancellableChemOp(newChemOpId(), () => canceled, async () => {
      canceled = true; throw new Error('worker terminated');
    });
    expect(killed === undefined, true, 'cancelled + throw => undefined');
    let threw = false;
    try {
      await runCancellableChemOp(newChemOpId(), () => false, async () => {throw new Error('real failure');});
    } catch (_) {threw = true;}
    expect(threw, true, 'a real error is rethrown, not swallowed');
  });

  test('rgroups.cancel.recovery', async () => {
    const svc = await chemCommonRdKit.getRdKitService();
    // kill + reload RDKit worker 0 — what a cancel does in RDKit mode (in Crux mode the decomposition below runs on a
    // Crux worker, not on it)
    await svc.restartWorker(0);
    const res = await rGroupsMinilib(sampleTable.col('smiles')!, 'c1ccccc1', false, 0, rGroupOpts);
    expect(res.rGroups.length > 0, true, 'R-Group works after its worker is restarted');
  }, {timeout: 60000});

  // A long task runs normally while a second one is launched and cancelled: the first must finish
  // (not collaterally cancelled), the second must bail without running.
  test('rgroups.cancel.secondNotFirst', async () => {
    const opA = newChemOpId('opA');
    const opB = newChemOpId('opB');
    let bCanceled = false;
    let bWorkRan = false;
    let aStarted!: () => void;
    const aStartedP = new Promise<void>((r) => aStarted = r);
    let releaseA!: () => void;
    const aReleased = new Promise<void>((r) => releaseA = r);
    // process 1 (A): grabs the section (called first → wins the lock), holds it, completes; never cancelled
    const aProm = runCancellableChemOp(opA, () => false, async () => {
      aStarted();   // A now holds the section (runningOpId === opA)
      await aReleased; // A keeps the section until B has been cancelled
      return 'A-done';
    });
    // process 2 (B): launched second, so it queues behind A on the section
    const bProm = runCancellableChemOp(opB, () => bCanceled, async () => {
      bWorkRan = true;
      return 'B-done';
    });
    await aStartedP;   // A is now the running op (deterministic, no timing guess)
    bCanceled = true;
    // no-op while B is only queued — cancelChemOp must not touch A (the running op)
    await chemCommonRdKit.cancelChemOp(opB, [0]);
    releaseA();
    const [aRes, bRes] = await Promise.all([aProm, bProm]);
    expect(aRes, 'A-done', 'first (running) op completes — not collaterally cancelled');
    expect(bRes === undefined, true, 'second (queued) op is cancelled');
    expect(bWorkRan, false, 'second op bails before running its work');
  }, {timeout: 60000});

  // The actual kill path: cancelChemOp on the RUNNING op restarts its worker, rejecting the in-flight call.
  test('rgroups.cancel.killsRunningOp', async () => {
    const svc = await chemCommonRdKit.getRdKitService();
    const opId = newChemOpId('kill');
    let canceled = false;
    let started!: () => void;
    const startedP = new Promise<void>((r) => started = r);
    const opProm = runCancellableChemOp(opId, () => canceled, async () => {
      started();   // op holds the section AND its worker-0 call is posted
      return svc.parallelWorkers[0].mostCommonStructure(['c1ccccc1', 'c1ccccc1O'], false, false);
    });
    await startedP;
    canceled = true;
    await chemCommonRdKit.cancelChemOp(opId, [0]);   // opId IS running → restartWorker(0) rejects the in-flight call
    expect(await opProm === undefined, true, 'killing the running op returns undefined');
    // the kill's try/finally must have released the section — the next op acquires it (no deadlock).
    const next = await runCancellableChemOp(newChemOpId(), () => false, async () => 'ok');
    expect(next, 'ok', 'critical section released after the kill — next op runs');
  }, {timeout: 30000});
});

async function _rGroupDecomposition(df: DG.DataFrame, core: string, molColName = 'smiles'):
  Promise<RGroupDecompRes | undefined> {
  const call = await DG.Func.find({name: 'rGroupDecomposition'})[0].prepare({
    df: df,
    molColName: molColName,
    core: core,
    rGroupName: 'R',
    rGroupMatchingStrategy: 'Greedy',
    onlyMatchAtRGroups: false,
  }).call(undefined, undefined, {processed: false});
  return call.getOutputParamValue();
}

const sampleTable = DG.DataFrame.fromCsv(`smiles
O=C1CN=C(c2ccccc2N1)C3CCCCC3
CN1C(=O)CN=C(c2ccccc12)C3CCCCC3
CCCCN1C(=O)CN=C(c2ccccc12)C3CCCCC3
CC(C)CCN1C(=O)CN=C(c2ccccc12)C3CCCCC3
O=C1CN=C(c2ccccc2N1CC3CCCCC3)C4CCCCC4
O=C1CN=C(c2cc(Cl)ccc2N1)C3CCCCC3
CN1C(=O)CN=C(c2cc(Cl)ccc12)C3CCCCC3`);
