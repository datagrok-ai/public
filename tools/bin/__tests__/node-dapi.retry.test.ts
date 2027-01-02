import {createServer} from 'http';
import {AddressInfo} from 'net';
import {describe, it, expect, afterEach, beforeEach, vi} from 'vitest';
import {NodeApiClient, NodeDapi} from '../utils/node-dapi';

const URL = 'http://stand/api';
const ok = (body: any) => new Response(JSON.stringify(body), {status: 200, headers: {'content-type': 'application/json'}});
const shed = (status: number) => new Response('<html>503</html>', {status, headers: {'content-type': 'text/html'}});

function stub(...responses: (() => Response | Promise<Response>)[]) {
  let call = 0;
  const spy = vi.fn(async () => responses[Math.min(call++, responses.length - 1)]());
  vi.stubGlobal('fetch', spy);
  return spy;
}

// The backoff is read per call, so the suite does not have to sleep through it.
beforeEach(() => { process.env['GROK_HTTP_BACKOFF'] = '0'; });
afterEach(() => { delete process.env['GROK_HTTP_BACKOFF']; vi.unstubAllGlobals(); });

describe('fetchOrRetry', () => {
  it('retries a load-shedding status and returns the answer that follows', async () => {
    const spy = stub(() => shed(503), () => shed(503), () => ok({id: 'x'}));
    const client = new NodeApiClient(URL, 'token');
    expect(await client.get('/projects/x')).toEqual({id: 'x'});
    expect(spy).toHaveBeenCalledTimes(3);
  });

  it('gives up after the retry budget and reports the status, not the HTML body', async () => {
    stub(() => shed(503));
    const client = new NodeApiClient(URL, 'token');
    await expect(client.get('/projects/x')).rejects.toThrow('HTTP 503');
  });

  it('caps the wait between attempts so a long budget is not minutes asleep', async () => {
    const waits: number[] = [];
    vi.stubGlobal('setTimeout', ((fn: any, ms: number) => { waits.push(ms); return (fn(), 0); }) as any);
    process.env['GROK_HTTP_BACKOFF'] = '1000';
    process.env['GROK_HTTP_BACKOFF_MAX'] = '4000';
    process.env['GROK_HTTP_RETRIES'] = '6';
    try {
      stub(() => shed(503));
      await expect(new NodeApiClient(URL, 'token').get('/projects/x')).rejects.toThrow('HTTP 503');
      expect(waits).toEqual([1000, 2000, 4000, 4000, 4000, 4000]);
    } finally {
      delete process.env['GROK_HTTP_BACKOFF_MAX'];
      delete process.env['GROK_HTTP_RETRIES'];
    }
  });

  it('does not retry a status the server meant', async () => {
    const spy = stub(() => new Response('{"message":"nope"}', {status: 403, headers: {'content-type': 'application/json'}}));
    const client = new NodeApiClient(URL, 'token');
    await expect(client.get('/projects/x')).rejects.toThrow('nope');
    expect(spy).toHaveBeenCalledTimes(1);
  });

  it('reports the reason behind the generic message of the server', async () => {
    stub(() => new Response('{"message":"Operation caused an exception","innerMessage":"limit: Expected a number"}', {status: 400}));
    await expect(new NodeApiClient(URL, 'token').get('/projects')).rejects.toThrow('limit: Expected a number');
  });

  it('does not retry a write — a POST the server may have applied is not repeated', async () => {
    const spy = stub(() => shed(503));
    const client = new NodeApiClient(URL, 'token');
    await expect(client.post('/projects', {id: 'x'})).rejects.toThrow('HTTP 503');
    expect(spy).toHaveBeenCalledTimes(1);
  });

  // A stand serving several isolates can reject a session one of them does not know.
  it('takes a new session when one is rejected mid-run, and replays the request', async () => {
    const denied = () => new Response('{"message":"Invalid session"}', {status: 401, headers: {'content-type': 'application/json'}});
    stub(denied, () => ok({token: 'fresh'}), () => ok({id: 'x'}));
    const client = new NodeApiClient(URL, 'stale', 'dev-key');
    expect(await client.get('/projects/x')).toEqual({id: 'x'});
    expect(client.token).toBe('fresh');
  });

  it.each([['getBytes'], ['putBytes'], ['postForBytes']] as const)('takes a new session once for %s too', async (method) => {
    const denied = () => new Response('{"message":"Invalid session"}', {status: 401});
    const spy = stub(denied, () => ok({token: 'fresh'}), () => new Response('data'));
    expect(String(await new NodeApiClient(URL, 'stale', 'dev-key')[method]('/x', Buffer.from('b')))).toBe('data');
    expect(spy).toHaveBeenCalledTimes(3);
    const refused = stub(denied, () => ok({token: 'fresh'}), denied);
    await expect(new NodeApiClient(URL, 'stale', 'dev-key')[method]('/x', Buffer.from('b'))).rejects.toThrow('Invalid session');
    expect(refused).toHaveBeenCalledTimes(3);
  });

  it('gives up when it has no key to re-authenticate with', async () => {
    stub(() => new Response('{"message":"Invalid session"}', {status: 401, headers: {'content-type': 'application/json'}}));
    const client = new NodeApiClient(URL, 'stale');
    await expect(client.get('/projects/x')).rejects.toThrow('Invalid session');
  });

  it('reads the body of every answer it does not return, so no connection is left checked out', async () => {
    // undici holds the socket until the body is consumed; an abandoned one leaks a connection and
    // the requests that follow queue before they start, where no deadline can reach them.
    const seen: Response[] = [];
    const make = (r: Response) => { seen.push(r); return r; };
    stub(
      () => make(new Response('{"message":"Invalid session"}', {status: 401, headers: {'content-type': 'application/json'}})),
      () => make(ok({token: 'fresh'})),
      () => make(new Response(null, {status: 204})),
    );
    const client = new NodeApiClient(URL, 'stale', 'dev-key');
    expect(await client.get('/projects/x')).toBeNull();
    const unread = seen.filter((r) => r.body && !r.bodyUsed);
    expect(unread).toEqual([]);
  });

  it('names the route when a request never answers', async () => {
    stub(() => { throw Object.assign(new Error('timed out'), {name: 'TimeoutError'}); });
    const client = new NodeApiClient(URL, 'token');
    await expect(client.get('/projects/x')).rejects.toThrow('GET http://stand/api/projects/x: no answer in');
  });

  it('waits an hour for calls and batches and 10 minutes for bytes, without the 300 s header limit of fetch', async () => {
    const deadline = vi.spyOn(AbortSignal, 'timeout');
    const spy = vi.fn(async (_url: string, _opts: any) => ok(1));
    vi.stubGlobal('fetch', spy);
    const dapi = new NodeDapi(new NodeApiClient(URL, 'token'));
    try {
      await dapi.functions.run('Pkg:slow');
      await dapi.packages.install('Chem');
      await dapi.batch({operations: []});
      await dapi.client.getBytes('/x');
      await dapi.client.putBytes('/x', Buffer.from('a'));
      await dapi.client.postForBytes('/x', {});
      await dapi.client.get('/projects/x');
      vi.stubEnv('GROK_HTTP_TIMEOUT', '1800000');
      await dapi.client.get('/projects/x');
      vi.stubEnv('GROK_HTTP_TIMEOUT', '5000');
      await dapi.functions.run('Pkg:slow');
      expect(deadline.mock.calls.flat()).toEqual([3600000, 3600000, 3600000, 600000, 600000, 600000, 60000, 1800000, 5000]);
      expect(spy.mock.calls.map(([, opts]) => !!opts.dispatcher)).toEqual([true, true, true, true, true, true, false, true, false]);
    }
    finally {
      vi.unstubAllEnvs();
      deadline.mockRestore();
    }
  });

  it('an answer cut off in the middle of a long call is an error', async () => {
    const server = createServer((_, res) => {
      res.writeHead(200, {'content-type': 'application/json', 'content-length': '1000'});
      res.write('{"a":', () => res.destroy());
    });
    await new Promise<void>((resolve) => server.listen(0, '127.0.0.1', resolve));
    const dapi = new NodeDapi(new NodeApiClient(`http://127.0.0.1:${(server.address() as AddressInfo).port}`, 'token'));
    try {
      await expect(dapi.functions.run('Pkg:slow')).rejects.toThrow('terminated');
    }
    finally {
      server.close();
    }
  });
});
