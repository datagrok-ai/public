import type * as DG from 'datagrok-api/dg';
import {emsBackends} from '../core/domain-backend.js';
import {domains} from './facade.js';
import {DomainAddress} from './address.js';
import {DomainApp} from './app.js';
import {DomainErrors} from './errors.js';
import {SchemaView} from './schema-view.js';

/** The view for a `/domains` address, null where the platform keeps the address: `/domains` itself (the
 * schema gallery stays Dart), and a schema or a table the registry does not answer for. An app already
 * open over the table takes the address and is answered AS ITSELF — null there would tell the platform
 * no u2 route exists, and the Dart domain view would open over the live app (Back off `?trash=1`). The
 * Dart router reaches it through the `domainRoutes` func PowerPack exposes, so the core bundle needs no u2. */
export async function route(address: string): Promise<DG.ViewBase | null> {
  const at = address.indexOf('?');
  const path = at < 0 ? address : address.slice(0, at);
  const schemaOnly = DomainAddress.SCHEMA_ROUTE.exec(path);
  if (schemaOnly !== null) {
    return SchemaView.open(schemaOnly[1]).catch((e) => {
      console.error(`EMS: ${schemaOnly[1]} did not open as a u2 view:`, e);
      return null;
    });
  }
  const match = DomainAddress.ROUTE.exec(path);
  if (match === null)
    return null;
  const [, schema, table, segment] = match;
  const base = `/domains/${schema}/${table}`;
  const rest = `${base}${segment ?? ''}${at < 0 ? '' : address.slice(at)}`;
  const open = DomainApp.openAt(DomainApp.baseOf(`${schema}.${table}`), rest);
  if (open !== undefined)
    return open;
  emsBackends.domain?.dropAccess();
  // the platform's own view opens instead; an unknown table is no failure worth logging
  const handle = await domains.table(`${schema}.${table}`).catch((e) => {
    if (!DomainErrors.isNotFound(e))
      console.error(`EMS: ${schema}.${table} did not open as a u2 view:`, e);
    return null;
  });
  if (handle === null)
    return null;
  // the platform's own address is the canonical one, and a list opened from it follows the server
  // like the app a package mounts does — two addresses onto one table must not behave differently
  const view = handle.app({path: base, live: true});
  await DomainApp.of(view)!.open(rest);
  return view;
}
