import type * as _grok from 'datagrok-api/grok';
import type * as _DG from 'datagrok-api/dg';
declare let grok: typeof _grok, DG: typeof _DG;

import {category, expect, test, waitUntilAsync} from '@datagrok-libraries/test/src/test';

category('Dapi', () => {
  // One test per data source: the old combined test summed 14 sequential
  // round trips, so at high concurrency it drew a single misleading 3s+ band
  // in the stress report instead of showing which endpoint is actually slow.
  const sources: {[name: string]: () => Promise<any>} = {
    'queries': () => grok.dapi.queries.first(),
    'connections': () => grok.dapi.connections.first(),
    'credentials': () => grok.dapi.credentials.first(),
    'jobs': () => grok.dapi.jobs.first(),
    'notebooks': () => grok.dapi.notebooks.first(),
    'models': () => grok.dapi.models.first(),
    'packages': () => grok.dapi.packages.first(),
    'layouts': () => grok.dapi.layouts.first(),
    'tables': () => grok.dapi.tables.first(),
    'users': () => grok.dapi.users.first(),
    'groups': () => grok.dapi.groups.first(),
    'scripts': () => grok.dapi.scripts.first(),
    'projects': () => grok.dapi.projects.first(),
    'environments': () => grok.dapi.environments.first(),
  };
  for (const name of Object.keys(sources)) {
    test(`all data sources: ${name}`, async () => {
      await sources[name]();
    }, {owner: 'aparamonov@datagrok.ai', stressTest: true});
  }

  test('find without an id returns nothing', async () => {
    for (const id of [undefined, null, ''])
      for (const source of [grok.dapi.groups, grok.dapi.projects, grok.dapi.queries])
        expect((await source.find(id as any)) == null, true, `${JSON.stringify(id) ?? 'undefined'}`);
  });

  test('log.where keeps the filter and the page size', async () => {
    const start = (await grok.dapi.users.current()).joined;
    const log = grok.dapi.log;
    const before = await log.by(1).list();
    await log.where({entityId: '00000000-0000-0000-0000-000000000001'}).by(1).list();
    expect((await log.by(1).list()).length, before.length, 'the source itself');
    expect((await grok.dapi.log.by(2).where({start}).list()).length <= 2, true);
    expect((await grok.dapi.log.activity.by(2).where({start}).list()).length <= 2, true);
  });

  test('User.fromId keeps the id', async () => {
    const id = (await grok.dapi.users.current()).id;
    expect(DG.User.fromId(id).id, id);
    expect(!!DG.User.create().id, true, 'a new user gets an id');
  });

  test('admin.getMetrics', async () => {
    const isIso = (s: string) => typeof s === 'string' && !isNaN(Date.parse(s));
    const m = await grok.dapi.admin.getMetrics({date: 'last 7 days', limit: 5});
    expect(isIso(m.window.start) && isIso(m.window.end), true, 'window');
    expect(typeof m.http.now.count === 'number' && m.http.now.count >= 0, true, 'http.now.count');
    expect(Array.isArray(m.http.routes) && m.http.routes.length <= 5, true, 'http.routes');
    const q = m.queue;
    expect(q === null || [q.messages, q.ready, q.unacknowledged].every((n) => typeof n === 'number'), true, 'queue');
    expect(m.database.sizeBytes > 0, true, 'database.sizeBytes');
    expect(m.database.connections.total >= 1, true, 'database.connections.total');
    expect(typeof m.database.statements.available, 'boolean', 'database.statements.available');

    const dateEnd = new Date();
    const dateStart = new Date(dateEnd.getTime() - 60 * 60 * 1000);
    const w = await grok.dapi.admin.getMetrics({dateStart, dateEnd});
    expect(w.window.start, dateStart.toISOString(), 'window.start');
    expect(w.window.end, dateEnd.toISOString(), 'window.end');
  }, {owner: 'aparamonov@datagrok.ai'});

  test('admin.getGrowthMetrics', async () => {
    const isSeries = (s: _DG.GrowthMetricsSeries | null, days: number) => s === null ||
      (typeof s.now === 'number' && typeof s.estimated === 'boolean' && s.trend.length === days);
    const all = await grok.dapi.admin.getGrowthMetrics({days: 7});
    expect(Array.isArray(all.rows), true, 'rows');
    expect(typeof all.schedule.everyMinutes, 'number', 'schedule.everyMinutes');
    expect(typeof all.gc, 'object', 'gc');
    for (const r of all.rows) {
      expect(['database', 'storage', 'gc'].includes(r.area) && typeof r.key === 'string', true,
        `area and key of ${r.key}`);
      expect(isSeries(r.bytes, 7) && isSeries(r.count, 7), true, `series of ${r.key}`);
      expect(Array.isArray(r.alerts), true, `alerts of ${r.key}`);
      expect(r.key === '(run)', false, 'run marker');
    }
    if (all.collectedAt !== null)
      expect(all.rows.some((r) => r.area === 'database' && r.key === '(total)'), true, 'database (total)');

    const storage = await grok.dapi.admin.getGrowthMetrics({area: 'storage', days: 3});
    expect(storage.rows.every((r) => r.area === 'storage'), true, 'storage area');
    expect(storage.rows.every((r) => r.bytes === null || r.bytes.trend.length === 3), true, 'days honoured');

    let status: number | undefined;
    try {
      await grok.dapi.admin.getGrowthMetrics({days: 0});
    } catch (e: any) {
      status = e.status;
    }
    expect(status, 400, 'days 0');
  }, {owner: 'aparamonov@datagrok.ai'});

  test('logging', async () => {
    const logger = new DG.Logger((m) => (m.params as {[key: string]: any})['jsApiTest2'] = 'jsApiTest3');
    const jsApiTestType = 'jsApiTestType';
    logger.log('jsApiTest0', {jsApiTest1: 'jsApiTest2'}, jsApiTestType);
    await waitUntilAsync(async () => (await grok.dapi.logTypes.list({filter: jsApiTestType}))[0]?.name == jsApiTestType,
      'Log type not found');
    //TODO: find log
    // console.log(await grok.dapi.log.list({filter: 'jsApiTest1 = "jsApiTest2"'}));
  }, {owner: 'aparamonov@datagrok.ai', skipReason: typeof process !== 'undefined' ? 'NodeJS environment' : undefined});
});
