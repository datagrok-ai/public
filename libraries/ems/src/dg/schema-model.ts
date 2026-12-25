import type * as DG from 'datagrok-api/dg';
import {nounOf, toSingular} from '../core/domain-backend.js';

type Tables = Record<string, DG.DomainManifestTable>;

const MAX_DELEGATES = 2;

/** Who sees the rows of a table. The context panel says the same (`_access` in core's domain_registry_meta.dart). */
export function accessOf(tables: Tables, name: string, managedBy?: string): {label: string, text: string} {
  if (managedBy === 'core')
    return {label: 'Managed by the platform', text: 'Datagrok decides who sees these rows.'};
  const rowOf = (table: string) =>
    nounOf({singularName: tables[table]?.singularName as string ?? toSingular(table)}, true);
  const {securityMode, defaultRowVisibility} = tables[name];
  const row = rowOf(name);
  if (securityMode === 'master') {
    let master = name;
    for (let i = 0; i < MAX_DELEGATES && tables[master]?.securityMode === 'master'; i++)
      master = tables[master].columns[tables[master].delegate as string]?.ref ?? master;
    return {label: `Same access as ${rowOf(master)}`,
      text: `You see these rows if you can see the ${rowOf(master)} they belong to.`};
  }
  if (securityMode !== 'row')
    return {label: 'One access for all rows', text: 'People with access to this table see every row.'};
  if (defaultRowVisibility === 'none')
    return {label: 'Private until shared', text: `Only its author sees a new ${row}, until they share it.`};
  return {label: `Each ${row} can be shared`,
    text: `People with access to this table see every ${row}. A single ${row} can also be shared with someone else.`};
}

/** The tables a table refers to, itself and other schemas aside. */
export function targetsOf(tables: Tables, name: string): string[] {
  return Object.values(tables[name].columns).map((c) => c.ref)
    .filter((ref): ref is string => ref !== undefined && ref !== name && ref in tables);
}

/** Tables in columns, each to the right of the ones it refers to; `unrelated` ones apart. */
export function layersOf(tables: Tables): {layers: string[][], unrelated: string[]} {
  const names = Object.keys(tables);
  const depths = new Map<string, number>();
  const depthOf = (name: string): number => {
    if (!depths.has(name)) {
      depths.set(name, 0);
      depths.set(name, Math.max(0, ...targetsOf(tables, name).map((target) => depthOf(target) + 1)));
    }
    return depths.get(name)!;
  };
  const targets = new Set(names.flatMap((name) => targetsOf(tables, name)));
  const layers: string[][] = [];
  const unrelated: string[] = [];
  for (const name of names) {
    if (targets.has(name) || depthOf(name) > 0)
      (layers[depthOf(name)] ??= []).push(name);
    else
      unrelated.push(name);
  }
  const place = new Map<string, number>();
  for (const layer of layers) {
    const middle = (name: string) => {
      const places = targetsOf(tables, name).map((target) => place.get(target) ?? 0);
      return places.reduce((sum, p) => sum + p, 0) / Math.max(1, places.length);
    };
    layer?.sort((a, b) => middle(a) - middle(b)).forEach((name, i) => place.set(name, i / layer.length));
  }
  return {layers: layers.filter((layer) => layer !== undefined), unrelated};
}
