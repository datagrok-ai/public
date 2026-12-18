import * as DG from 'datagrok-api/dg';
import * as grok from 'datagrok-api/grok';
// import * as ui from 'datagrok-api/ui';
import {before, after, category, expect, test, testViewer, waitUntil} from '@datagrok-libraries/test/src/test';

import * as GUIUTILS from './gui-utils';
import {SEMTYPEGIS} from '../gis-semtypes';
import {GisViewer} from '../gis-viewer';


category('MapViewer', async () => {
  let testDF: DG.DataFrame; // | null = null;
  let testDF2: DG.DataFrame; // | null = null;

  before(async () => {
    testDF = grok.data.demo.geo(300);
    testDF2 = DG.DataFrame.fromCsv(await GUIUTILS.loadFileAsText('gistesttable.csv'));

    // await grok.functions.call('');
    // await delay(9000);
    // const v = grok.shell.tableView('');
  });

  test('Map', async () => {
    await testViewer('Map', testDF2.clone(), {detectSemanticTypes: true});
  });

  test('openMapViewer', async () => {
    const mapViewer = DG.Viewer.fromType('Map', testDF);
    expect(mapViewer.type, 'Map');
    // temporarily, because ids are undefined
    // expect(mapViewer.table.id, testDF.id);

    // const v = grok.shell.tableView('Map');
    // expect(v.name === 'Map', true);
    // expect(allViews.every(item => grok.shell.view(item) !== undefined), true);
    // expect(allTableViews.every(item => grok.shell.view(item) !== undefined), true);
  });

  test('viewerProperties', async () => {
    const mapViewer = (DG.Viewer.fromType('Map', testDF) as GisViewer);
    // the package creates the viewer after fromType returns, and its properties with it
    await waitUntil(() => (mapViewer.getOptions(true) as {look: GUIUTILS.Indexable}).look.markerOpacity !== undefined,
      'the map viewer did not register its properties');
    let options = await GUIUTILS.getOptions(mapViewer);
    expect(options.markerOpacity, 80);
    expect(options.markerDefaultSize, 5);
    expect(options.defaultColor, 0x1f77b4);
    expect(options.selectedColor, 0xff8c00);
    // mapViewer.markerDefaultSize = 13;
    // mapViewer.defaultColor = 0xff00ff;
    mapViewer.setOptions({markerDefaultSize: 13, defaultColor: 0xff00ff});
    //delay(200);
    options = await GUIUTILS.getOptions(mapViewer);
    expect(options.markerDefaultSize, 13);
    expect(options.defaultColor, 0xff00ff);
  });

  test('filterAfterRowsAdded', async () => {
    const df = grok.data.demo.geo(50);
    await grok.data.detectSemanticTypes(df);
    const tv = grok.shell.addTableView(df);
    try {
      const mapViewer = (await df.plot.fromType('Map')) as unknown as GisViewer;
      tv.addViewer(mapViewer);
      await waitUntil(() => mapViewer.featuresFull?.length === df.rowCount,
        () => `the map did not load its markers: ${mapViewer.featuresFull?.length} of ${df.rowCount}`);
      // the markers the map loaded no longer cover the table
      df.rows.addNew();
      df.rows.addNew();
      df.filter.set(0, false);
      const shown = df.filter.trueCount;
      await waitUntil(() => mapViewer.features.length === shown, 'the map did not apply the filter');
      expect(mapViewer.features.every((f) => f != null), true);
      expect(mapViewer.featuresFull.length, df.rowCount);
      // the reloaded markers cover the table again, so the next filter reuses them
      const firstFeature = mapViewer.featuresFull[2];
      df.filter.set(1, false);
      await waitUntil(() => mapViewer.features.length === shown - 1, 'the map did not apply the second filter');
      expect(mapViewer.featuresFull[2] === firstFeature, true);
    } finally {
      tv.close();
      grok.shell.closeTable(df);
    }
  });

  test('detectLonLat', async () => {
    if (!testDF)
      testDF = grok.data.demo.geo(300);
    if (testDF) {
      await grok.data.detectSemanticTypes(testDF);
      let col = testDF.columns.byName('lng');
      expect(col.semType, SEMTYPEGIS.LONGITUDE);
      col = testDF.columns.byName('lat');
      expect(col.semType, SEMTYPEGIS.LATIITUDE);
    }
  });

  test('detectAddress', async () => {
    if (!testDF2)
      testDF2 = DG.DataFrame.fromCsv(await GUIUTILS.loadFileAsText('gistesttable.csv'));
    if (testDF2) {
      await grok.data.detectSemanticTypes(testDF2);
      let col = testDF2.columns.byName('Street Address');
      expect(col.semType, SEMTYPEGIS.GISADDRESS);
      col = testDF2.columns.byName('Store Name');
      expect(false, col.semType === SEMTYPEGIS.GISADDRESS);
    }
  });

  test('detectCountry', async () => {
    if (!testDF2)
      testDF2 = DG.DataFrame.fromCsv(await GUIUTILS.loadFileAsText('gistesttable.csv'));
    if (testDF2) {
      await grok.data.detectSemanticTypes(testDF2);
      let col = testDF2.columns.byName('Country');
      expect(col.semType, SEMTYPEGIS.GISCOUNTRY);
      col = testDF2.columns.byName('City');
      expect(false, col.semType === SEMTYPEGIS.GISCOUNTRY);
    }
  });

  test('detectGisZipcode', async () => {
    if (!testDF2)
      testDF2 = DG.DataFrame.fromCsv(await GUIUTILS.loadFileAsText('gistesttable.csv'));
    if (testDF2) {
      await grok.data.detectSemanticTypes(testDF2);
      let col = testDF2.columns.byName('Postcode');
      expect(col.semType, SEMTYPEGIS.GISZIPCODE);
      col = testDF2.columns.byName('Store Number');
      expect(false, col.semType === SEMTYPEGIS.GISZIPCODE);
    }
  }, {skipReason: 'GROK-12555'});

  after(async () => {
    grok.shell.closeTable(testDF as DG.DataFrame);
    grok.shell.closeTable(testDF2 as DG.DataFrame);
  });
});
