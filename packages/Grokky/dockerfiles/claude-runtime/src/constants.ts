export const WORKSPACE = process.env['CLAUDE_WORKSPACE'] || '/workspace';

export function rewriteForDocker(url: string): string {
  return url.replace('//localhost', '//host.docker.internal');
}

const PROXY_PATH = '/docker/containers/proxy/';

export function apiUrlFromMcpUrl(mcpUrl: string): string | undefined {
  const idx = mcpUrl.indexOf(PROXY_PATH);
  return idx > 0 ? mcpUrl.substring(0, idx) : undefined;
}

/** The MCP server URL the browser sent, for the runtime to reach. Under restricted external access it is moved onto
 * DATAGROK_API_URL, keeping only its path, so the user's key and files go to no host the browser names; without
 * DATAGROK_API_URL or a proxy path there is none. */
export function datagrokMcpUrl(browserUrl: string, restricted: boolean,
  apiUrl = process.env.DATAGROK_API_URL): string {
  const url = rewriteForDocker(browserUrl);
  if (!restricted)
    return url;
  const idx = url.indexOf(PROXY_PATH);
  return apiUrl && idx > 0 ? rewriteForDocker(apiUrl).replace(/\/+$/, '') + url.substring(idx) : '';
}

export const PLUGIN_DIR = process.env['GROKKY_PLUGIN_DIR'] || '/app/plugin';
export const AGENT_DIR = process.env['GROKKY_AGENT_DIR'] || '/app/agent';
export const AGENT_PYTHON = process.env['GROKKY_AGENT_PYTHON'] || '/opt/hermes/.venv/bin/python';
// Not under /tmp, which an agent may clear.
export const HERMES_HOMES = process.env['GROKKY_HERMES_HOMES'] || '/var/lib/grokky/hermes';

/** The keys of Grokky's package credentials handed to the agent's provider (agent/grokky_agent/providers). */
export const PROVIDER_CREDENTIALS = ['provider', 'apiKey', 'apiKeyHeader', 'baseUrl', 'region', 'apiFormat', 'model',
  'baseModel', 'service', 'TEST_UPSTREAM'];
/** A `header.<name>` credential: the header <name> on every model request. Its value may be a secret. */
export const HEADER_CREDENTIAL = 'header.';
