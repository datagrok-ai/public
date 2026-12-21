/** Which tools that can reach outside the organization a session may use. `restricted: false` is no restriction.
 * Under a restriction the agent refuses every tool it does not classify as internal (agent/grokky_agent/guard.py),
 * except those `allowedTools` names; `egressRestricted` says the deployment's network lets the container reach only
 * the model endpoint and Datagrok, which makes the terminal safe to run. */
export interface ExternalAccess {
  restricted: boolean;
  allowedTools: string[];
  egressRestricted: boolean;
}

/** The Grokky credentials that set the policy for a user's groups. */
export const EXTERNAL_ACCESS_CREDENTIALS = ['externalAccess', 'allowedExternalTools'];

const TOOL_NAME = /^[\w.-]+$/;

function level(value: string | undefined, name: string): boolean {
  const v = (value ?? '').trim();
  if (v !== '' && v !== 'open' && v !== 'restricted')
    throw new Error(`The ${name} must be open or restricted, not "${v}"`);
  return v === 'restricted';
}

function tools(value: string | undefined, name: string): string[] {
  const names = (value ?? '').split(/[\s,]+/).filter((t) => t);
  const bad = names.find((t) => !TOOL_NAME.test(t));
  if (bad)
    throw new Error(`The ${name} names "${bad}", which is not a tool name`);
  return names;
}

/** The policy of a user's credentials under the container's own floor: GROKKY_EXTERNAL_ACCESS=restricted holds for
 * every user, whatever their credentials say. Each restricting source allows only its own list, so a tool runs only
 * when every one allows it. An invalid value throws: the policy never falls back to open. */
export function externalAccess(credentials: Record<string, unknown>,
  env: Record<string, string | undefined> = process.env): ExternalAccess {
  const str = (k: string) => typeof credentials[k] === 'string' ? credentials[k] as string : undefined;
  const lists: string[][] = [];
  if (level(str('externalAccess'), 'externalAccess Grokky credential'))
    lists.push(tools(str('allowedExternalTools'), 'allowedExternalTools Grokky credential'));
  if (level(env['GROKKY_EXTERNAL_ACCESS'], 'GROKKY_EXTERNAL_ACCESS setting'))
    lists.push(tools(env['GROKKY_ALLOWED_EXTERNAL_TOOLS'], 'GROKKY_ALLOWED_EXTERNAL_TOOLS setting'));
  const egress = (env['GROKKY_EGRESS_RESTRICTED'] ?? '').trim();
  if (egress !== '' && egress !== 'true' && egress !== 'false')
    throw new Error(`The GROKKY_EGRESS_RESTRICTED setting must be true or false, not "${egress}"`);
  const allowedTools = lists.length ? lists.reduce((a, b) => a.filter((t) => b.includes(t))) : [];
  return {restricted: lists.length > 0, allowedTools: [...new Set(allowedTools)].sort(),
    egressRestricted: egress === 'true'};
}

/** Whether a `!cmd` turn can run: it has only the terminal tool. */
export function allowsTerminal(policy: ExternalAccess): boolean {
  return !policy.restricted || policy.egressRestricted || policy.allowedTools.includes('terminal');
}
