const test = require('node:test');
const assert = require('node:assert');
const http = require('node:http');

const TOKEN = 'eyJhbGciOiJSUzI1NiJ9.CONTAINER-TOKEN.sig';
const NOT_SET = /^No AI model credentials are set for you/;
let reply;
let seen;
const datlas = http.createServer((req, res) => {
  seen = {url: req.url, authorization: req.headers.authorization};
  res.writeHead(reply.status, {'content-type': 'application/json', ...reply.headers});
  res.end(JSON.stringify(reply.body ?? {}));
});
let credentials;

test.before(async () => {
  await new Promise((resolve) => datlas.listen(0, '127.0.0.1', resolve));
  process.env.DATAGROK_API_URL = `http://127.0.0.1:${datlas.address().port}`;
  credentials = require('../dist/credentials.js');
});

test.after(() => datlas.close());

test('the container token buys the caller\'s provider credentials, and only those', async () => {
  reply = {status: 200, body: {provider: 'Azure', apiKey: 'group-key', model: 'claude-x', region: '', dbPassword: 'p'}};
  const c = await credentials.userCredentials(TOKEN);
  assert.deepEqual(seen, {url: '/docker/credentials', authorization: `Bearer ${TOKEN}`});
  assert.deepEqual(c.values, {provider: 'Azure', apiKey: 'group-key', model: 'claude-x'});
});

test('a gateway\'s headers, key header and model alias come along', async () => {
  reply = {status: 200, body: {provider: 'Anthropic', apiKey: 'k', model: 'sonnet-prod', baseModel: 'claude-sonnet-5-5',
    apiKeyHeader: 'api-key', 'header.X-Team': 'chem', 'header.Empty': '', headerX: 'not a header', dbPassword: 'p'}};
  const c = await credentials.userCredentials(TOKEN);
  assert.deepEqual(c.values, {provider: 'Anthropic', apiKey: 'k', model: 'sonnet-prod', baseModel: 'claude-sonnet-5-5',
    apiKeyHeader: 'api-key', 'header.X-Team': 'chem'});
});

test('the external access policy comes with the credentials, and an invalid one fails them', async () => {
  reply = {status: 200, body: {provider: 'Anthropic', apiKey: 'k', externalAccess: 'restricted',
    allowedExternalTools: 'web_search'}};
  const c = await credentials.userCredentials(TOKEN);
  assert.deepEqual(c.values, {provider: 'Anthropic', apiKey: 'k'});
  assert.deepEqual(c.externalAccess, {restricted: true, allowedTools: ['web_search'], egressRestricted: false});
  reply = {status: 200, body: {provider: 'Anthropic', apiKey: 'k', externalAccess: 'yes'}};
  await assert.rejects(credentials.userCredentials(TOKEN), /externalAccess Grokky credential/);
});

test('without the caller\'s credentials there is nothing to run on', async () => {
  for (reply of [{status: 404}, {status: 200, headers: {'api-error': 'NotFound', 'api-error-code': '404'}},
    {status: 200, body: {dbPassword: 'p'}}])
    await assert.rejects(credentials.userCredentials(TOKEN), {message: NOT_SET});
  await assert.rejects(credentials.userCredentials(undefined),
    {message: 'The assistant could not read its credentials: the connection did not come through Datagrok'});
});

test('a refused token fails with its status, never the token', async () => {
  reply = {status: 200, headers: {'api-error': 'UserException', 'api-error-code': '401'}, body: {message: TOKEN}};
  await assert.rejects(credentials.userCredentials(TOKEN),
    {message: 'The assistant could not read its credentials: HTTP 401 from /docker/credentials'});
});
