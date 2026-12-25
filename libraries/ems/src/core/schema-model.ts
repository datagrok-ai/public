/** What the schema page shows of a manifest: its tables with their access and rules in words. */
import {nounOf, toSingular} from './domain-backend.js';

export interface SchemaManifestColumn {
  type?: string;
  ref?: string;
  required?: boolean;
  [key: string]: unknown;
}

export interface SchemaManifestTable {
  columns: Record<string, SchemaManifestColumn>;
  businessKey?: string[];
  [key: string]: unknown;
}

export interface SchemaColumn {
  name: string;
  type: string;
  /** The table a reference points to; `<schema>.<table>` in another schema. */
  ref?: string;
  description?: string;
  required: boolean;
  rules: string[];
}

export interface SchemaTable {
  name: string;
  description?: string;
  access: {label: string, text: string};
  columns: SchemaColumn[];
}

type Tables = Record<string, SchemaManifestTable>;

/** The columns a diagram box has room for; a table with a few more shows them all. */
const SHOWN = 8;
const SHOWN_MAX = 10;

export function schemaTables(tables: Tables, managedBy?: string): SchemaTable[] {
  return Object.entries(tables).map(([name, t]) => ({
    name,
    description: t['description'] as string | undefined,
    access: managedBy === 'core' ?
      {label: 'Managed by the platform', text: 'Datagrok decides who sees these rows.'} : accessOf(tables, name),
    columns: Object.entries(t.columns).map(([column, c]) => ({
      name: column, type: c.type ?? '', ref: c.ref, description: c['description'] as string | undefined,
      required: c.required === true, rules: rulesOf(column, c, t.businessKey ?? []),
    })),
  }));
}

/** The columns a diagram box shows, in their declared order: every reference, then the required ones first. */
export function shownColumns(columns: readonly SchemaColumn[]): SchemaColumn[] {
  if (columns.length <= SHOWN_MAX)
    return [...columns];
  const rank = (c: SchemaColumn) => c.ref !== undefined ? 0 : c.required ? 1 : 2;
  const refs = columns.filter((c) => c.ref !== undefined).length;
  const kept = new Set([...columns].sort((a, b) => rank(a) - rank(b)).slice(0, Math.max(SHOWN, refs)));
  return columns.filter((c) => kept.has(c));
}

function accessOf(tables: Tables, name: string): {label: string, text: string} {
  const t = tables[name];
  const one = oneOf(tables, name);
  if (t['securityMode'] === 'master') {
    const path = [name];
    for (let at = t; at?.['securityMode'] === 'master' && path.length <= 3; at = tables[path[path.length - 1]]) {
      const target = at.columns[at['delegate'] as string]?.ref;
      if (target === undefined)
        break;
      path.push(target);
    }
    const master = oneOf(tables, path[path.length - 1]);
    const through = path.slice(1, -1).map((x) => oneOf(tables, x)).join(', ');
    return {label: `Same access as ${master}`, text: `You see these rows if you can see the ${master} they belong to` +
      `${through === '' ? '' : `, through ${through}`}. Access is given there, not here.`};
  }
  if (t['securityMode'] !== 'row') {
    return {label: 'One access for all rows',
      text: 'People with access to this table see every row. Single rows can\'t be shared.'};
  }
  if (t['defaultRowVisibility'] === 'none')
    return {label: 'Private until shared', text: `Only its author sees a new ${one}, until they share it.`};
  return {label: `Each ${one} can be shared`,
    text: `People with access to this table see every ${one}. A single ${one} can also be shared with someone else.`};
}

function oneOf(tables: Tables, name: string): string {
  return nounOf({singularName: tables[name]?.['singularName'] as string | undefined ?? toSingular(name)}, true);
}

function rulesOf(name: string, c: SchemaManifestColumn, key: readonly string[]): string[] {
  const {min, max, choices, onDelete} = c as {min?: number, max?: number, choices?: unknown[], onDelete?: string};
  const value = c['default'];
  const rules = [c.required ? 'Required' : 'Can be empty'];
  if (choices !== undefined)
    rules.push(`One of: ${choices.join(', ')}`);
  if (min !== undefined || max !== undefined)
    rules.push(max === undefined ? `${min} or more` : min === undefined ? `${max} or less` : `From ${min} to ${max}`);
  if (value !== undefined)
    rules.push(`Default: ${typeof value === 'object' ? JSON.stringify(value) : value}`);
  if (c['autoNumber'] !== undefined)
    rules.push('Numbered automatically');
  if (c['immutable'] === true)
    rules.push('Can\'t be changed once set');
  if (c['unique'] === true || key.length === 1 && key[0] === name)
    rules.push('Unique');
  else if (key.includes(name))
    rules.push(`No two rows have the same ${key.slice(0, -1).join(', ')} and ${key[key.length - 1]}`);
  if (onDelete === 'cascade')
    rules.push(`Deleted with its ${c.ref}`);
  else if (onDelete === 'setnull')
    rules.push(`Emptied when its ${c.ref} is deleted`);
  else if (onDelete === 'restrict')
    rules.push(`Its ${c.ref} can't be deleted while a row refers to it`);
  return rules;
}
