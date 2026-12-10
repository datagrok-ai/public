import {PackageFunctions} from './package';
import * as DG from 'datagrok-api/dg';

//name: Datagrid
//description: Cards for the rows of a table: a structure, an ID and the chosen columns
//tags: viewer
//output: viewer result
//meta.icon: icons/datagrid-viewer.svg
//meta.toolbox: true
export function datagridViewer() : any {
  return PackageFunctions.datagridViewer();
}

//description: Edits the columns a Datagrid viewer shows on its cards
//input: dynamic source 
//input: dynamic prop 
export function editColumns(source: any, prop: any) : void {
  PackageFunctions.editColumns(source, prop);
}

//description: Compound cards: 360 invented compounds with their assay results in a Datagrid viewer
//meta.demoPath: Cheminformatics | Compound cards
export async function datagridDemo() : Promise<void> {
  await PackageFunctions.datagridDemo();
}
