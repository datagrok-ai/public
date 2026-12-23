// Shows one HELM value in a one-row grid; the grid picks Helm's renderer from the column's tags

const col = DG.Column.fromStrings('helm', ['PEPTIDE1{C.A.D.E.F.G.H.I.K.C}$PEPTIDE1,PEPTIDE1,1:R3-10:R3$$$V2.0']);
col.semType = DG.SEMTYPE.MACROMOLECULE;
col.meta.units = 'helm';
const grid = DG.Grid.create(DG.DataFrame.fromColumns([col]));
grid.props.showColumnLabels = false;
grid.props.showRowHeader = false;
grid.props.rowHeight = 200;
grid.col('helm').width = 500;
grid.root.style.width = '510px';
grid.root.style.height = '210px';
grok.shell.newView('HELM in a grid', [grid.root]);

// Helm's renderer is loaded the first time a grid paints a HELM column
for (let i = 0; i < 50 && grid.cell('helm', 0).renderer?.name !== 'helm'; i++)
  await new Promise((resolve) => setTimeout(resolve, 100));
if (grid.cell('helm', 0).renderer?.name !== 'helm')
  throw new Error('the HELM renderer was not picked');
