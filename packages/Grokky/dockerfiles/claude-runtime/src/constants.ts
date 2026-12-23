export const WORKSPACE = process.env['CLAUDE_WORKSPACE'] || '/workspace';

export function rewriteForDocker(url: string): string {
  return url.replace('//localhost', '//host.docker.internal');
}

export function apiUrlFromMcpUrl(mcpUrl: string): string | undefined {
  const idx = mcpUrl.indexOf('/docker/containers/proxy/');
  return idx > 0 ? mcpUrl.substring(0, idx) : undefined;
}

/** The MCP URL the browser sent, moved from the server's public address to the container's own API URL: the public one
 * leaves the cluster and needs its TLS certificate trusted here. */
export function containerMcpUrl(mcpUrl?: string): string {
  const api = apiUrlFromMcpUrl(mcpUrl ?? '');
  const own = process.env.DATAGROK_API_URL;
  return rewriteForDocker(own && api ? own.replace(/\/+$/, '') + mcpUrl!.substring(api.length) : mcpUrl ?? '');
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
