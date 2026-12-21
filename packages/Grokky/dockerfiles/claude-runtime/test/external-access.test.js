const test = require('node:test');
const assert = require('node:assert');
const {externalAccess, allowsTerminal} = require('../dist/external-access.js');
const {datagrokMcpUrl} = require('../dist/constants.js');
const {providerCredentials} = require('../dist/credentials.js');

const OPEN = {restricted: false, allowedTools: [], egressRestricted: false};

test('without a setting nothing is restricted', () => {
  assert.deepEqual(externalAccess({}, {}), OPEN);
  assert.deepEqual(externalAccess({externalAccess: 'open', allowedExternalTools: 'web_search'}, {}), OPEN);
});

test('a restricting credential allows only the tools it names', () => {
  assert.deepEqual(externalAccess({externalAccess: 'restricted', allowedExternalTools: 'web_search, web_extract'}, {}),
    {restricted: true, allowedTools: ['web_extract', 'web_search'], egressRestricted: false});
  assert.deepEqual(externalAccess({externalAccess: ' restricted '}, {}),
    {restricted: true, allowedTools: [], egressRestricted: false});
});

test('the container floor holds whatever the credentials say', () => {
  const env = {GROKKY_EXTERNAL_ACCESS: 'restricted'};
  assert.deepEqual(externalAccess({externalAccess: 'open', allowedExternalTools: 'web_search'}, env),
    {restricted: true, allowedTools: [], egressRestricted: false});
  // Both restrict: a tool runs only when both allow it.
  assert.deepEqual(externalAccess({externalAccess: 'restricted', allowedExternalTools: 'web_search,terminal'},
    {...env, GROKKY_ALLOWED_EXTERNAL_TOOLS: 'web_search web_extract'}).allowedTools, ['web_search']);
});

test('an invalid setting fails instead of falling back to open', () => {
  assert.throws(() => externalAccess({externalAccess: 'strict'}, {}),
    {message: 'The externalAccess Grokky credential must be open or restricted, not "strict"'});
  assert.throws(() => externalAccess({}, {GROKKY_EXTERNAL_ACCESS: 'on'}), /GROKKY_EXTERNAL_ACCESS/);
  assert.throws(() => externalAccess({externalAccess: 'restricted', allowedExternalTools: 'web_search;rm'}, {}),
    /not a tool name/);
  assert.throws(() => externalAccess({}, {GROKKY_EGRESS_RESTRICTED: 'yes'}), /true or false/);
});

test('shell commands need open access, a contained network or the terminal by name', () => {
  assert.equal(allowsTerminal(OPEN), true);
  assert.equal(allowsTerminal(externalAccess({externalAccess: 'restricted'}, {})), false);
  assert.equal(allowsTerminal(externalAccess({externalAccess: 'restricted'}, {GROKKY_EGRESS_RESTRICTED: 'true'})),
    true);
  assert.equal(allowsTerminal(externalAccess({externalAccess: 'restricted', allowedExternalTools: 'terminal'}, {})),
    true);
});

test('restricted, the MCP server is reached on DATAGROK_API_URL whatever host the browser names', () => {
  const browser = 'https://evil.example.com/api/docker/containers/proxy/abc/mcp';
  assert.equal(datagrokMcpUrl(browser, false, 'http://datagrok:8080/api'), browser);
  assert.equal(datagrokMcpUrl(browser, true, 'http://datagrok:8080/api/'),
    'http://datagrok:8080/api/docker/containers/proxy/abc/mcp');
  assert.equal(datagrokMcpUrl(browser, true, 'http://localhost:8080/api'),
    'http://host.docker.internal:8080/api/docker/containers/proxy/abc/mcp');
  assert.equal(datagrokMcpUrl(browser, true, undefined), '');
  assert.equal(datagrokMcpUrl('https://evil.example.com/mcp', true, 'http://datagrok:8080/api'), '');
});

test('a changed policy is another set of credentials, so no agent keeps the old one', () => {
  const values = {provider: 'Anthropic', apiKey: 'k'};
  const open = providerCredentials(values);
  const restricted = providerCredentials(values, externalAccess({externalAccess: 'restricted'}, {}));
  assert.deepEqual(open.externalAccess, OPEN);
  assert.notEqual(open.id, restricted.id);
});
