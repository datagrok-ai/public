// The notebooks the Samples package ships, as the server names them.
export const SAMPLE_NOTEBOOKS: {name: string, friendlyName: string, nqName: string}[] = [
  {name: 'LogisticModelsOfWellSwitchingInBangladesh_1', friendlyName: 'Logistic models of well switching in Bangladesh',
    nqName: 'Samples:DemoNotebooks:LogisticModelsOfWellSwitchingInBangladesh_1'},
  {name: 'Reactions', friendlyName: 'Reactions', nqName: 'Samples:ChemicalPluginsDemo:Reactions'},
  {name: 'ChemicalSpaceUsingTSNE_1', friendlyName: 'Chemical Space Using tSNE',
    nqName: 'Samples:ChemicalSpaceUsingTSNE:ChemicalSpaceUsingTSNE_1'},
  {name: 'DatagrokAPI', friendlyName: 'Datagrok API', nqName: 'Samples:DemoDatagrokApi:DatagrokAPI'},
];

export const TOKEN_PATTERN = /Bearer [A-Za-z0-9_.-]{20,}|eyJ[A-Za-z0-9_-]{10,}\.[A-Za-z0-9_-]{10,}/;
