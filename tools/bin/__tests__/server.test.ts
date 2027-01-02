import {describe, it, expect, beforeEach, afterEach, vi} from 'vitest';
import * as os from 'os';
import * as fs from 'fs';
import * as path from 'path';
import {server, parseFuncCall, buildInlineManifest, resolveManifestSources} from '../commands/server';
import {createClient} from '../utils/server-client';

vi.mock('../utils/server-client', async (original) => ({...await original<object>(), createClient: vi.fn()}));

describe('server', () => {
  afterEach(() => vi.restoreAllMocks());

  it('files get writes the exact bytes', async () => {
    const bytes = Buffer.from([0x89, 0x50, 0xff, 0xfe, 0x00]);
    vi.mocked(createClient).mockResolvedValue({getBytes: async () => bytes, get: async () => bytes.toString()} as any);
    vi.spyOn(console, 'log').mockImplementation(() => {});
    const write = vi.spyOn(process.stdout, 'write').mockReturnValue(true);
    await server({_: ['s', 'files', 'get', 'System:DemoFiles/a.png']});
    expect(write.mock.calls).toEqual([[bytes]]);
  });

  it.each(['users', 'scripts'])('%s list --offset between two pages returns the asked rows', async (entity) => {
    const get = async (url: string) => {
      const query = new URLSearchParams(url.split('?')[1]);
      const limit = Number(query.get('limit'));
      return [0, 1, 2, 3, 4, 5, 6].slice((Number(query.get('page')) - 1) * limit).slice(0, limit);
    };
    vi.mocked(createClient).mockResolvedValue({get, request: (_: string, url: string) => get(url)} as any);
    const log = vi.spyOn(console, 'log').mockImplementation(() => {});
    await server({_: ['s', entity, 'list'], limit: 3, offset: 2, output: 'json'});
    expect(JSON.parse(log.mock.calls[0][0])).toEqual([2, 3, 4]);
  });
});

describe('parseFuncCall', () => {
  it('parses a single string argument', () => {
    expect(parseFuncCall('Chem:smilesToMw("ccc")')).toEqual({
      name: 'Chem:smilesToMw',
      params: {'0': 'ccc'},
    });
  });

  it('parses a single-quoted string argument', () => {
    expect(parseFuncCall("Pkg:fn('hello')")).toEqual({
      name: 'Pkg:fn',
      params: {'0': 'hello'},
    });
  });

  it('parses a numeric argument', () => {
    expect(parseFuncCall('Pkg:fn(42)')).toEqual({
      name: 'Pkg:fn',
      params: {'0': 42},
    });
  });

  it('parses multiple positional arguments', () => {
    expect(parseFuncCall('Pkg:fn(1, "hello", 3.14)')).toEqual({
      name: 'Pkg:fn',
      params: {'0': 1, '1': 'hello', '2': 3.14},
    });
  });

  it('keeps a comma inside quotes, and a quote or a backslash inside an argument', () => {
    expect(parseFuncCall(`fn("2,4-dinitrophenol", 'a, b', 5'-ACGT, "C/C=C\\C", 3)`).params)
      .toEqual({'0': '2,4-dinitrophenol', '1': 'a, b', '2': '5\'-ACGT', '3': 'C/C=C\\C', '4': 3});
  });

  it('leaves the strings of an object as they are, and refuses one that does not parse', () => {
    expect(parseFuncCall('fn({s: "a, b: 1"})').params).toEqual({s: 'a, b: 1'});
    expect(() => parseFuncCall(`fn({s: 'x'})`)).toThrow('Cannot parse the arguments');
  });

  it('parses an object argument with quoted keys', () => {
    expect(parseFuncCall('Pkg:fn({"a":5,"b":22})')).toEqual({
      name: 'Pkg:fn',
      params: {a: 5, b: 22},
    });
  });

  it('parses an object argument with unquoted keys', () => {
    expect(parseFuncCall('Pkg:fn({a:5,b:22})')).toEqual({
      name: 'Pkg:fn',
      params: {a: 5, b: 22},
    });
  });

  it('parses an object argument with a boolean value', () => {
    expect(parseFuncCall('Pkg:fn({unquoted:true})')).toEqual({
      name: 'Pkg:fn',
      params: {unquoted: true},
    });
  });

  it('returns empty params for a no-argument call', () => {
    expect(parseFuncCall('Pkg:fn()')).toEqual({
      name: 'Pkg:fn',
      params: {},
    });
  });

  it('returns empty params when there are no parentheses', () => {
    expect(parseFuncCall('Pkg:fn')).toEqual({
      name: 'Pkg:fn',
      params: {},
    });
  });

  it('handles a package-less function name', () => {
    expect(parseFuncCall('myFunc("arg")')).toEqual({
      name: 'myFunc',
      params: {'0': 'arg'},
    });
  });
});

describe('buildInlineManifest', () => {
  it('sets action to entity.verb', () => {
    const result = buildInlineManifest('users', 'delete', ['abc']);
    expect(result.operations[0].action).toBe('users.delete');
  });

  it('maps string args to {id} param for non-file entities', () => {
    const result = buildInlineManifest('users', 'delete', ['id1', 'id2']);
    expect(result.operations).toEqual([
      {id: 'op0', action: 'users.delete', params: {id: 'id1'}},
      {id: 'op1', action: 'users.delete', params: {id: 'id2'}},
    ]);
  });

  it('maps string args to {path} param for the files entity', () => {
    const result = buildInlineManifest('files', 'delete', ['System:AppData/a.txt', 'System:AppData/b.txt']);
    expect(result.operations).toEqual([
      {id: 'op0', action: 'files.delete', params: {path: 'System:AppData/a.txt'}},
      {id: 'op1', action: 'files.delete', params: {path: 'System:AppData/b.txt'}},
    ]);
  });

  it('passes object array args through as params directly', () => {
    const objs = [{name: 'Alice', email: 'a@x.com'}, {name: 'Bob', email: 'b@x.com'}];
    const result = buildInlineManifest('users', 'create', objs);
    expect(result.operations).toEqual([
      {id: 'op0', action: 'users.create', params: {name: 'Alice', email: 'a@x.com'}},
      {id: 'op1', action: 'users.create', params: {name: 'Bob', email: 'b@x.com'}},
    ]);
  });

  it('assigns sequential op ids starting at op0', () => {
    const result = buildInlineManifest('groups', 'delete', ['x', 'y', 'z']);
    expect(result.operations.map((o) => o.id)).toEqual(['op0', 'op1', 'op2']);
  });

  it('returns a single operation for a single arg', () => {
    const result = buildInlineManifest('connections', 'delete', ['conn-id']);
    expect(result.operations).toHaveLength(1);
  });
});

describe('resolveManifestSources', () => {
  let tmpFile: string;

  beforeEach(() => {
    tmpFile = path.join(os.tmpdir(), `grok-batch-test-${Date.now()}.bin`);
  });

  afterEach(() => {
    if (fs.existsSync(tmpFile)) fs.unlinkSync(tmpFile);
  });

  it('passes through a manifest with no files.put operations unchanged', () => {
    const manifest = {
      operations: [{id: 'op0', action: 'users.delete', params: {id: 'abc'}}],
    };
    expect(resolveManifestSources(manifest)).toEqual(manifest);
  });

  it('passes through a files.put operation that has no source field', () => {
    const manifest = {
      operations: [{id: 'op0', action: 'files.put', params: {path: 'System:AppData/f.txt', content: 'aGk='}}],
    };
    expect(resolveManifestSources(manifest)).toEqual(manifest);
  });

  it('reads the source file, base64-encodes its contents, and removes the source key', () => {
    const data = 'hello world';
    fs.writeFileSync(tmpFile, data);

    const manifest = {
      operations: [{id: 'op0', action: 'files.put', params: {path: 'System:AppData/f.txt', source: tmpFile}}],
    };
    const result = resolveManifestSources(manifest);
    const params = result.operations[0].params as any;
    expect(params.content).toBe(Buffer.from(data).toString('base64'));
    expect(params.source).toBeUndefined();
  });

  it('preserves other params alongside the injected content', () => {
    fs.writeFileSync(tmpFile, 'data');

    const manifest = {
      operations: [{id: 'op0', action: 'files.put', params: {path: 'System:AppData/f.txt', source: tmpFile, extra: 'val'}}],
    };
    const result = resolveManifestSources(manifest);
    const params = result.operations[0].params as any;
    expect(params.path).toBe('System:AppData/f.txt');
    expect(params.extra).toBe('val');
  });

  it('leaves non-files.put operations untouched in a mixed manifest', () => {
    fs.writeFileSync(tmpFile, 'x');

    const manifest = {
      operations: [
        {id: 'op0', action: 'users.delete', params: {id: 'u1'}},
        {id: 'op1', action: 'files.put', params: {path: 'System:AppData/f.txt', source: tmpFile}},
      ],
    };
    const result = resolveManifestSources(manifest);
    expect(result.operations[0]).toEqual({id: 'op0', action: 'users.delete', params: {id: 'u1'}});
    expect((result.operations[1].params as any).source).toBeUndefined();
    expect((result.operations[1].params as any).content).toBeDefined();
  });

  it('correctly encodes binary file contents', () => {
    const bytes = Buffer.from([0x00, 0xff, 0x10, 0xab]);
    fs.writeFileSync(tmpFile, bytes);

    const manifest = {
      operations: [{id: 'op0', action: 'files.put', params: {path: 'System:AppData/f.bin', source: tmpFile}}],
    };
    const result = resolveManifestSources(manifest);
    const decoded = Buffer.from((result.operations[0].params as any).content, 'base64');
    expect(decoded).toEqual(bytes);
  });
});
