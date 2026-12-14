import './platform-check';
import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import {DataGridViewer} from './viewer/data-grid-viewer';
import {editColumns} from './settings/columns-dialog';
import {openDemo} from './demo';
import {_package} from './package-instance';

export * from './package.g';
export {_package} from './package-instance';

export class PackageFunctions {
  @grok.decorators.func({
    name: 'Datagrid',
    description: 'Cards for the rows of a table: a structure, an ID and the chosen columns',
    tags: ['viewer'],
    // the toolbox flag lists it in the table view's Viewers pane
    meta: {icon: 'icons/datagrid-viewer.svg', toolbox: 'true'},
    outputs: [{name: 'result', type: 'viewer'}],
  })
  static datagridViewer(): DG.JsViewer {
    return new DataGridViewer(`${_package.webRoot.replace(/\/$/, '')}/README.md`);
  }

  // The editor the viewer's `columns` property names; the property grid calls it with the viewer's look and the
  // property.
  @grok.decorators.func({description: 'Edits the columns a Datagrid viewer shows on its cards'})
  static editColumns(
    @grok.decorators.param({type: 'dynamic'}) source: any,
    @grok.decorators.param({type: 'dynamic'}) prop: DG.Property): void {
    editColumns(source, prop);
  }

  @grok.decorators.demo({
    name: 'datagridDemo',
    description: 'Compound cards: 360 invented compounds with their assay results in a Datagrid viewer',
    demoPath: 'Cheminformatics | Compound cards',
  })
  static async datagridDemo(): Promise<void> {
    await openDemo(_package);
  }
}
