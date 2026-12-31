const test = require('node:test');
const assert = require('node:assert/strict');
const http = require('node:http');
const {spawnSync} = require('node:child_process');
const runtime = require('../../datagrok.js');

const USERS = 12;
const CALLS = 5;
/** [user the request was made for, token it carried] */
const requests = [];
let server;

/** Every user makes [call] at the same time, each in their own context, as the queue worker runs them. */
const together = (call) => Promise.all([...Array(USERS).keys()].map((i) =>
  runtime.datagrokAsyncLocalStorage.run({token: `user${i}x`}, async () => {
    for (let k = 0; k < CALLS; k++)
      await call(`user${i}x`);
  })));

test.before(async () => {
  server = http.createServer((req, res) => {
    const user = /user\d+x/.exec(decodeURIComponent(req.url));
    if (user)
      requests.push([user[0], req.headers.authorization]);
    res.end('text');
  });
  await new Promise((resolve) => server.listen(0, '127.0.0.1', resolve));
  await runtime.startDatagrok({apiUrl: `http://127.0.0.1:${server.address().port}`, detached: true});
});

test.after(() => {
  server.closeAllConnections();
  server.close();
});

test('requests of concurrent users carry their own tokens', async () => {
  await together((user) => grok.dapi.files.readAsText(`System:AppData/${user}/a.txt`));
  assert.equal(requests.length, USERS * CALLS);
  assert.deepEqual(requests.filter(([user, token]) => user !== token), []);
});

test('a JS function called through Dart runs in the context of its caller', async () => {
  grok.functions.register({signature: 'string whoCalls(string user)', isAsync: true, run: async () => {
    await new Promise((resolve) => setTimeout(resolve, 1));
    return runtime.getContext()?.token;
  }});
  const wrong = [];
  await together(async (user) => {
    const token = await grok.functions.call('whoCalls', {user});
    if (token !== user)
      wrong.push([user, token]);
  });
  assert.deepEqual(wrong, []);
});

test('a JS function called through Dart sees its own call', async () => {
  grok.functions.register({signature: 'string myName()', isAsync: true, run: async () => grok.functions.getCurrentCall()?.func?.name});
  assert.equal(await grok.functions.call('myName', {}), 'myName');
});

test('an error of a Dart function reaches the caller', async () => {
  await assert.rejects(runtime.datagrokAsyncLocalStorage.run({token: 'a'}, () => grok.functions.call('noSuchFunction', {})));
});

test('an uncaught error of a callback is reported as the user whose callback it is', () => {
  // In a process of its own: node:test fails a test that an uncaught error reaches.
  const script = `
    const runtime = require(${JSON.stringify(require.resolve('../../datagrok.js'))});
    process.on('uncaughtException', () => {
      console.log(runtime.getContext()?.token ?? 'none');
      process.exit(0);
    });
    (async () => {
      await runtime.startDatagrok({apiUrl: 'http://127.0.0.1:1', detached: true});
      const df = DG.DataFrame.create(1);
      runtime.datagrokAsyncLocalStorage.run({token: 'a'}, () =>
        window.grok_DataFrame_OnEvent(df.dart, 'ddt-values-changed', () => { throw new Error('boom'); }));
      runtime.datagrokAsyncLocalStorage.run({token: 'b'}, () => df.fireValuesChanged());
    })();`;
  const r = spawnSync(process.execPath, ['-e', script], {encoding: 'utf8', timeout: 60000});
  assert.equal(r.stdout.trim().split('\n').pop(), 'a', r.stderr);
});
