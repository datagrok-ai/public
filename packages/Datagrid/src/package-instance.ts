import * as DG from 'datagrok-api/dg';
import {PACKAGE_SETTINGS, PackageSettings} from './model';

/** The package, in a module of its own so the viewer reads its settings without importing package.ts. */
export const _package = new DG.Package();

/** The package's settings (package.json `properties`) now, '' for one not set. */
export function packageSettings(): PackageSettings {
  const values = _package.settings ?? {};
  return Object.fromEntries(PACKAGE_SETTINGS.map((name) =>
    [name, typeof values[name] === 'string' ? values[name].trim() : ''])) as PackageSettings;
}
