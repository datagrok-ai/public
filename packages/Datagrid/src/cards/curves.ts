import * as DG from 'datagrok-api/dg';
import {Settings} from '../model';

/** The URL of the image of a curve-id value: `settings.curveImageUrl` with `{id}` replaced by the value, URL-encoded;
 * null for a column not of `settings.curveSemType`, an empty value or no URL template. */
export function curveImageUrl(column: DG.Column, row: number,
  settings: Pick<Settings, 'curveSemType' | 'curveImageUrl'>): string | null {
  if (!settings.curveSemType || !settings.curveImageUrl || column.semType !== settings.curveSemType)
    return null;
  const id = column.getString(row).trim();
  return id === '' ? null : settings.curveImageUrl.replaceAll('{id}', encodeURIComponent(id));
}
