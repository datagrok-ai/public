import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import {
  category,
  test,
  expect,
} from '@datagrok-libraries/test/src/test';

// The csv tests run headless via the shared OpenFile fallback (grok_shared
// shared_actions.dart, dapi.files.readBinaryDataFrames); the browser supersedes it
// with xamgle's OpenFile.
category('Files: OpenFile', () => {
  test('Open big csv', async () => {
    const df: DG.DataFrame = await grok.functions.call('OpenFile', {'fullPath': 'System:DemoFiles/chem/zbb/99_p0_ph7.csv'});
    expect(df.name, '99_p0_ph7', 'Table name differs');
    expect(df.rowCount, 574356);
    // The server converts the 574k-row csv to d42 on first open (cached afterwards); same budget
    // as 'Project with big table csv', which opens the same file.
  }, {timeout: 120000, stressTest: true, node: true});

  test('Open small csv', async () => {
    const df: DG.DataFrame = await grok.functions.call('OpenFile', {'fullPath': 'System:DemoFiles/cars.csv'});
    expect(df.name, 'cars', 'Table name differs');
    expect(df.rowCount, 30);
  }, {stressTest: true, node: true});

  test('Open nc', async () => {
    const df: DG.DataFrame = await grok.functions.call('OpenFile', {'fullPath': 'System:AppData/CvmTests/variables.nc'});
    expect(df.col('name')!.toList().join(), 'temp,mask');
    expect(df.col('dims')!.get(0), 'x, time');
    expect(df.col('units')!.get(0), 'K');
  }, {timeout: 120000});

  test('Project with big table csv', async () => {
    const projectName = 'Test tables > 20mb';
    try {
      const df: DG.DataFrame = await grok.functions.call('OpenFile', {'fullPath': 'System:DemoFiles/chem/zbb/99_p0_ph7.csv'});
      const v = grok.shell.addTableView(df);
      const ti = df.getTableInfo();
      const layout = v.saveLayout();
      const project = DG.Project.create();
      project.name = projectName;
      project.addChild(ti);
      project.addChild(layout);
      await grok.dapi.layouts.save(layout);
      await grok.dapi.tables.uploadDataFrame(df);
      await grok.dapi.tables.save(ti);
      await grok.dapi.projects.save(project);
      grok.shell.closeAll();
      await grok.dapi.projects.open((await grok.dapi.projects.filter(project.name).first()).name);
      expect(grok.shell.t?.name, df.name);
      expect(grok.shell.t?.rowCount, df.rowCount);
      expect(grok.shell.project?.name, project.name);
      grok.shell.closeAll();
    } finally {
      try {
        await grok.dapi.projects.delete(await grok.dapi.projects.filter(projectName).first());
      } catch (_) {}
    }
  }, {timeout: 120000, stressTest: true}); // grok.shell table view / project open
});

