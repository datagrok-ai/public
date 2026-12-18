import * as grok from 'datagrok-api/grok';

export async function setupEnvironment(environment, containerId) {
  const envUrl = `/notebook/helper/environments/${environment.name}`;
  const response = await grok.dapi.docker.dockerContainers.fetchProxy(containerId, `${envUrl}/exists`,
    {method: 'POST', body: environment.environment});
  if (response.status !== 200 && response.status !== 404) {
    const body = await response.text();
    throw body ?? response.statusText;
  }
  if (response.status === 200)
    return;
  const createResponse = await grok.dapi.docker.dockerContainers.fetchProxy(containerId, `${envUrl}/create`,
    {method: 'POST', body: environment.environment});
  const createBody = await createResponse.text();
  if (createBody !== 'created')
    throw createBody;
}

export async function editNotebook(notebook, containerId) {
  const resp = await grok.dapi.docker.dockerContainers.fetchProxy(containerId, '/notebook/api');
  if (resp.status !== 200 && resp.status !== 201) {
    const error = (await resp.json()).error;
    throw new Error(`Jupyter Notebook is not available: ${error}`);
  }
  // Without the datagrok metadata the container's post-save hook skips this upload, so only a user save syncs back
  const data = notebook.notebook;
  const {datagrok: _, ...metadata} = data['metadata'];
  const fileName = `${crypto.randomUUID()}.ipynb`;
  return await createFile(containerId, '', fileName, JSON.stringify({...data, metadata}));
}

export async function datagrokMetadata(notebook) {
  return {id: notebook.id, host: getApiRoot(), user_id: (await grok.dapi.users.current()).id,
    session_token: getAuthToken()};
}

async function createFile(containerId, path, name, content = '') {
  const filePath = (path === '') ? name : `${path}/${name}`;
  const params = (content === '') ? {'type': 'file'} : {'type': 'file', 'format': 'text', 'content': content};
  const response = await grok.dapi.docker.dockerContainers.fetchProxy(containerId, `/notebook/api/contents/${filePath}`,
    {method: 'PUT', body: JSON.stringify(params), headers: {'Content-Type': 'application/json'}});
  if (response.status > 201)
    throw await requestError(response, 'Creating the notebook file');
  return filePath;
}

// statusText is empty over HTTP/2, so the status code and the response body tell what failed
export async function requestError(response, action, scrub = (text) => text) {
  const body = scrub((await response.text().catch(() => '')).trim());
  return new Error(`${action} failed with HTTP ${response.status}${body ? `: ${body.slice(0, 500)}` : ''}`);
}

export function getApiRoot() {
  const parsedUrl = new URL(window.location.href);
  return `${parsedUrl.protocol}//${parsedUrl.host}/api`;
}

// The session cookie is HttpOnly and unreadable from script; the platform keeps
// the token itself for callers like the notebook kernel that must present one.
export function getAuthToken() {
  return grok.dapi.token;
}
