import {describe, it, expect, vi, afterEach} from 'vitest';
import {handleSharesRevoke} from '../commands/server';

const ENTITY = 'aaaaaaaa-aaaa-aaaa-aaaa-aaaaaaaaaaaa';
const PROJECT = 'bbbbbbbb-bbbb-bbbb-bbbb-bbbbbbbbbbbb';
const GROUP = 'cccccccc-cccc-cccc-cccc-cccccccccccc';

function row(id: string, permission: string, extra: any = {}) {
  return {id, entityId: ENTITY, userGroup: {id: GROUP}, permission: {name: permission}, ...extra};
}

function fakeDapi(rows: any[]) {
  const revoked: string[] = [];
  const dapi: any = {
    groups: {resolve: async (name: string) => name === 'Chemists' ? {id: GROUP, friendlyName: 'Chemists'} : {id: 'other', friendlyName: name}},
    shares: {list: async () => rows, revoke: async (id: string) => { revoked.push(id); }},
  };
  return {dapi, revoked};
}

describe('grok s shares revoke', () => {
  afterEach(() => { process.exitCode = undefined; vi.restoreAllMocks(); });

  it('deletes every grant the entity itself holds for the group', async () => {
    vi.spyOn(console, 'log').mockImplementation(() => {});
    const {dapi, revoked} = fakeDapi([row('p1', 'View'), row('p2', 'Edit'), row('p3', 'View', {userGroup: {id: 'other'}})]);
    await handleSharesRevoke(dapi, [ENTITY, 'Chemists'], {}, 'json');
    expect(revoked).toEqual(['p1', 'p2']);
    expect(process.exitCode).not.toBe(1);
  });

  it('narrows to one permission with --access, whatever its case', async () => {
    vi.spyOn(console, 'log').mockImplementation(() => {});
    const {dapi, revoked} = fakeDapi([row('p1', 'View'), row('p2', 'Edit')]);
    await handleSharesRevoke(dapi, [ENTITY, 'Chemists'], {access: 'edit'}, 'json');
    expect(revoked).toEqual(['p2']);
  });

  it('leaves grants of a link or a containing project and exits 1', async () => {
    const log = vi.spyOn(console, 'log').mockImplementation(() => {});
    const {dapi, revoked} = fakeDapi([row('p1', 'View', {inheritedByLink: true}), row('p2', 'View', {entityId: PROJECT})]);
    await handleSharesRevoke(dapi, [ENTITY, 'Chemists'], {}, 'json');
    expect(revoked).toEqual([]);
    expect(process.exitCode).toBe(1);
    expect(JSON.parse(log.mock.calls[0][0]).map((r: any) => [r.status, r.via])).toEqual([['inherited', ENTITY], ['inherited', PROJECT]]);
  });

  it('reports a group with no grants and exits 1', async () => {
    const log = vi.spyOn(console, 'log').mockImplementation(() => {});
    const {dapi, revoked} = fakeDapi([row('p1', 'View')]);
    await handleSharesRevoke(dapi, [ENTITY, 'Biologists'], {}, 'json');
    expect(revoked).toEqual([]);
    expect(JSON.parse(log.mock.calls[0][0])[0].status).toBe('not shared');
    expect(process.exitCode).toBe(1);
  });
});
