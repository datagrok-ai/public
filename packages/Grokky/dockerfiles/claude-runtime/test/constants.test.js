const test = require('node:test');
const assert = require('node:assert/strict');
const {containerMcpUrl} = require('../dist/constants');

const PATH = '/docker/containers/proxy/42/mcp';

test('the MCP URL from the browser moves to the API URL of the container', () => {
  process.env.DATAGROK_API_URL = 'http://datagrok.ns.svc.cluster.local/api/';
  assert.equal(containerMcpUrl(`https://acme.example/api${PATH}`), `http://datagrok.ns.svc.cluster.local/api${PATH}`);
  assert.equal(containerMcpUrl('https://mcp.example/mcp'), 'https://mcp.example/mcp');
  assert.equal(containerMcpUrl(undefined), '');
  delete process.env.DATAGROK_API_URL;
  assert.equal(containerMcpUrl(`http://localhost:8082${PATH}`), `http://host.docker.internal:8082${PATH}`);
});
