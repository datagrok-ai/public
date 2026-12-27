// Fills a database from a spec (perf/specs): groups and memberships, then every user's tables and projects,
// shared the way the spec says. The plan comes from the seed alone, so a spec and a seed always give the same
// database, whatever order the server sees the requests in.
import {readFileSync} from 'fs';
import {load} from 'js-yaml';
import type * as _grok from 'datagrok-api/grok';
import type * as _DG from 'datagrok-api/dg';
import {PerfContext, makeTable} from './operations';
import {emit, seeded} from './events';

declare let grok: typeof _grok, DG: typeof _DG;

type Range = [number, number];

export interface Spec {
  users: number;
  groups: number;
  /** Groups per user. */
  memberships: Range;
  /** Tables per user, and rows per table (spread evenly on a log scale). */
  tables: Range;
  rows: Range;
  /** Projects per user, and tables per project. */
  projects: Range;
  projectTables: Range;
  /** The chance an entity is shared with one of its owner's groups, with All users, with one other user. */
  sharing: {group: number; allUsers: number; user: number};
}

interface GenUser { index: number; ctx: PerfContext; }

interface Options {
  spec: string;
  seed: number;
  admin: GenUser;
  users: GenUser[];
  runAs<R>(u: GenUser, f: () => Promise<R>): Promise<R>;
}

interface Planned { owner: number; kind: 'table' | 'project'; name: string; rows: number[]; share: {groups: number[]; allUsers: boolean; users: number[]}; }

export function readSpec(file: string): Spec {
  const s = load(readFileSync(file, 'utf8')) as any;
  const range = (v: any, name: string): Range => Array.isArray(v) && v.length === 2 ? [v[0], v[1]] :
    typeof v === 'number' ? [v, v] : fail(`${file}: ${name} is a number or [from, to]`);
  return {users: s.users ?? fail(`${file}: users is required`), groups: s.groups ?? 0, memberships: range(s.memberships ?? 0, 'memberships'),
    tables: range(s.tables ?? 0, 'tables'), rows: range(s.rows ?? 100, 'rows'), projects: range(s.projects ?? 0, 'projects'),
    projectTables: range(s.projectTables ?? 1, 'projectTables'), sharing: {group: 0, allUsers: 0, user: 0, ...s.sharing}};
}

function fail(message: string): never {
  throw new Error(message);
}

const hash = (s: string): number => [...s].reduce((h, c) => Math.imul(h ^ c.charCodeAt(0), 16777619) >>> 0, 2166136261);

const between = (r: Range, random: () => number): number => r[0] + Math.floor(random() * (r[1] - r[0] + 1));
const logBetween = (r: Range, random: () => number): number => Math.round(Math.exp(Math.log(r[0]) + random() * (Math.log(r[1]) - Math.log(r[0]))));

/** Everything the database will hold, from the spec and the seed. */
export function plan(spec: Spec, seed: number): {memberships: number[][]; entities: Planned[]} {
  const random = seeded(seed);
  const memberships = Array.from({length: spec.users}, () => {
    const count = Math.min(spec.groups, between(spec.memberships, random));
    const groups = new Set<number>();
    while (groups.size < count)
      groups.add(Math.floor(random() * spec.groups));
    return [...groups].sort((a, b) => a - b);
  });
  const entities: Planned[] = [];
  const share = (owner: number): Planned['share'] => ({
    groups: memberships[owner].length && random() < spec.sharing.group ? [memberships[owner][Math.floor(random() * memberships[owner].length)]] : [],
    allUsers: random() < spec.sharing.allUsers,
    users: spec.users > 1 && random() < spec.sharing.user ? [(owner + 1 + Math.floor(random() * (spec.users - 1))) % spec.users] : [],
  });
  for (let u = 0; u < spec.users; u++) {
    for (let t = between(spec.tables, random); t > 0; t--)
      entities.push({owner: u, kind: 'table', name: `perf_table_${u}_${t}`, rows: [logBetween(spec.rows, random)], share: share(u)});
    for (let p = between(spec.projects, random); p > 0; p--)
      entities.push({owner: u, kind: 'project', name: `perf_project_${u}_${p}`,
        rows: Array.from({length: between(spec.projectTables, random)}, () => logBetween(spec.rows, random)), share: share(u)});
  }
  return {memberships, entities};
}

/** Runs [f] on [items], [width] at a time. */
async function pool<T>(items: T[], width: number, f: (item: T) => Promise<void>): Promise<void> {
  let next = 0;
  await Promise.all(Array.from({length: width}, async () => {
    while (next < items.length)
      await f(items[next++]);
  }));
}

export async function generate(o: Options): Promise<void> {
  const spec = readSpec(o.spec);
  if (o.users.length < spec.users)
    fail(`the spec has ${spec.users} users, the tokens file ${o.users.length}`);
  const {memberships, entities} = plan(spec, o.seed);
  const started = Date.now();
  const userGroups = await Promise.all(o.users.slice(0, spec.users).map((u) => o.runAs(u, async () =>
    (await u.ctx.api('GET', '/users/current')).group.id as string)));
  const groups = await o.runAs(o.admin, async () => {
    const result: _DG.Group[] = [];
    for (let g = 0; g < spec.groups; g++)
      result.push(await grok.dapi.groups.createNew(`perf_group_${g}`));
    // addMember reads the group and writes all its members back: two at once on one group lose one of them.
    await pool(result.map((_, g) => g), 8, async (g) => {
      for (let u = 0; u < memberships.length; u++)
        if (memberships[u].includes(g))
          await grok.dapi.groups.addMember(result[g], await grok.dapi.groups.find(userGroups[u]));
    });
    return result;
  });
  const allUsers = await o.runAs(o.admin, async () => await grok.dapi.groups.filter('name = "All users"').first());
  emit({type: 'generated', what: 'groups', groups: groups.length, memberships: memberships.flat().length, ms: Date.now() - started});

  const personal = new Map<number, _DG.Group>();
  const personalGroup = async (u: number): Promise<_DG.Group> => {
    if (!personal.has(u))
      personal.set(u, await grok.dapi.groups.find(userGroups[u]));
    return personal.get(u)!;
  };
  let done = 0;
  await pool(entities, 16, async (e) => {
    const u = o.users[e.owner];
    await o.runAs(u, async () => {
      const infos: _DG.TableInfo[] = [];
      for (let i = 0; i < e.rows.length; i++) {
        const name = e.rows.length > 1 ? `${e.name}_${i}` : e.name;
        const df = makeTable(seeded(o.seed + hash(name)), name, e.rows[i]);
        const info = df.getTableInfo();
        await grok.dapi.tables.uploadDataFrame(df);
        infos.push(await grok.dapi.tables.save(info));
      }
      let entity: _DG.Entity = infos[0];
      if (e.kind === 'project') {
        const project = DG.Project.create();
        project.name = e.name;
        for (const info of infos)
          project.addChild(info);
        entity = await grok.dapi.projects.save(project);
      }
      for (const g of e.share.groups)
        await grok.dapi.permissions.grant(entity, groups[g], false);
      if (e.share.allUsers)
        await grok.dapi.permissions.grant(entity, allUsers, false);
      for (const other of e.share.users)
        await grok.dapi.permissions.grant(entity, await personalGroup(other), false);
    });
    if (++done % 500 === 0)
      emit({type: 'progress', done, of: entities.length, ms: Date.now() - started});
  });

  // What is in the database the caller checks with SQL: through the API each user, admin too, sees only their share.
  const tables = entities.reduce((sum, e) => sum + e.rows.length, 0), projects = entities.filter((e) => e.kind === 'project').length;
  const problems: string[] = [];
  const sample = o.users[0];
  const visible = await o.runAs(sample, async () => await grok.dapi.tables.count());
  const own = entities.filter((e) => e.owner === 0).reduce((sum, e) => sum + e.rows.length, 0);
  if (visible < own)
    problems.push(`user 0 sees ${visible} tables, fewer than the ${own} they own`);
  emit({type: 'generated', what: 'entities', users: spec.users, groups: spec.groups, memberships: memberships.flat().length, tables, projects,
    shared: entities.filter((e) => e.share.groups.length || e.share.allUsers || e.share.users.length).length,
    userZeroSees: visible, ms: Date.now() - started, problems});
  if (problems.length)
    fail(`the database does not match the spec: ${problems.join('; ')}`);
}
