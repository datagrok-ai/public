/* What the server keeps as Sticky meta for the molecule of a row, read the way the grid's "Sticky meta" columns read it
   (AddStickyPropertiesColumns over a one-row copy of the cell, semantic type and units kept): the key is canonicalized
   as on a save, which grok.dapi.stickyMeta.getAllValues skips, so for a molecule it reads nothing. The proof of a save
   in the cell's dialog, which the pane and the tooltip alone cannot give: both read a cache the page keeps. */
import type {Page} from '@playwright/test';
import {Then} from '@datagrok-libraries/bdd';
import {expect, pollMs} from '@datagrok-libraries/bdd/runtime';

declare const grok: any;
declare const DG: any;

export const stickyMetaValueOnServer = Then(
  'the {string} sticky meta value of row {int} of {string} column in the {string} schema should be {string} on the server',
  async (page: Page, property: string, row: number, column: string, schema: string, value: string) => {
    await expect.poll(() => page.evaluate(async ([p, r, c, s]) => {
      const found = (await grok.dapi.stickyMeta.getSchemas()).find((x: any) => x.name === s);
      if (!found)
        return `no Sticky Meta schema "${s}" on the server`;
      const source = grok.shell.t?.col(c);
      if (!source)
        return `no "${c}" column in the current table`;
      const table = DG.DataFrame.fromColumns([DG.Column.fromStrings(c, [source.get(r - 1)])]);
      const key = table.col(c);
      key.semType = source.semType;
      const units = source.getTag('units');
      if (units)
        key.setTag('units', units);
      await grok.functions.call('AddStickyPropertiesColumns', {table: table, column: key,
        entityTypeName: found.entityTypes[0].name, propertyIds: found.properties.map((x: any) => new DG.Entity(x.dart).id)});
      const col = table.col(p);
      if (!col)
        return `no "${p}" property in the values; the table holds: ${table.columns.names().join(', ')}`;
      return col.isNone(0) ? '' : String(col.get(0));
    }, [property, row, column, schema] as [string, number, string, string]),
    {message: `the "${property}" value the server keeps for the molecule of row ${row} of ${column}`,
      timeout: pollMs(15000)}).toBe(value);
  }, {tier: 'api', description: 'the schema\'s property for the value of that row (1-based) of the column in the current table, ' +
    'read back from the server as the grid\'s Sticky meta columns read it; "" for no value'});
