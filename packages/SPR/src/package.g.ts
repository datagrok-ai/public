import {SPRPackage} from './package';
import * as DG from 'datagrok-api/dg';

//description: Checks if CSV content is a Biacore X100 export
//input: string content 
//output: bool result
export function checkIsBiacoreX100(content: string) : boolean {
  return SPRPackage.checkIsBiacoreX100(content);
}

//description: Checks if TXT content is a Biacore T200 export
//input: string content 
//output: bool result
export function checkIsBiacoreT200(content: string) : boolean {
  return SPRPackage.checkIsBiacoreT200(content);
}

//description: True for columns belonging to an SPR sensorgram long-format DataFrame.
//input: column col 
//output: bool result
export function isSprSensorgramColumn(col: DG.Column) : boolean {
  return SPRPackage.isSprSensorgramColumn(col);
}

//name: SPR Layout
//input: column col 
//output: widget result
//meta.role: panel
//condition: SPR:isSprSensorgramColumn(col)
export function sprLayoutPanel(col: DG.Column) : any {
  return SPRPackage.sprLayoutPanel(col);
}

//input: file file 
//output: view result
//meta.role: fileViewer
//meta.fileViewer: csv
//meta.fileViewerCheck: SPR:checkIsBiacoreX100
export function previewBiacoreX100(file: DG.FileInfo) : any {
  return SPRPackage.previewBiacoreX100(file);
}

//input: file file 
//output: view result
//meta.role: fileViewer
//meta.fileViewer: txt
//meta.fileViewerCheck: SPR:checkIsBiacoreT200
export function previewBiacoreT200(file: DG.FileInfo) : any {
  return SPRPackage.previewBiacoreT200(file);
}

//input: file file 
//output: view result
//meta.role: fileViewer
//meta.fileViewer: blr
export function previewBiacoreBlr(file: DG.FileInfo) : any {
  return SPRPackage.previewBiacoreBlr(file);
}

//input: string fileContent 
//output: list<dataframe> result
//meta.role: fileHandler
//meta.ext: txt
//meta.fileViewerCheck: SPR:checkIsBiacoreT200
export async function importBiacoreT200(fileContent: string) : Promise<any> {
  return await SPRPackage.importBiacoreT200(fileContent);
}

//description: Global kinetic fit of a sensorgram: ka, kd, KD with its 95% interval, Rmax and QC per analyte
//input: dataframe sensorgram { description: A sensorgram long table (Time, Response, Cycle, Concentration, Analyte) }
//input: string model = 'one_to_one' { choices: ["one_to_one","one_to_one_mtl","one_to_one_if","two_to_one","heterogeneous_ligand"] }
//input: double injectionStart { optional: true; description: Injection start, s (detected if empty) }
//input: double injectionEnd { optional: true; description: Injection end, s (detected if empty) }
//output: dataframe result
export async function fitKinetics(sensorgram: DG.DataFrame, model: string, injectionStart?: number, injectionEnd?: number) : Promise<any> {
  return await SPRPackage.fitKinetics(sensorgram, model, injectionStart, injectionEnd);
}

//description: Re-runs the last kinetic fit of the current sensorgram, or of the one a Kinetics table is from
export async function refitKinetics() : Promise<void> {
  await SPRPackage.refitKinetics();
}
