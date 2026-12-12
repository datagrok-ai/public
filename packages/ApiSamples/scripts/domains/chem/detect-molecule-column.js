// A column of molecules: semantic type Molecule and units (smiles, molblock, ...), detected or set by hand

const df = DG.DataFrame.fromCsv(`structure
CC(=O)Oc1ccccc1C(=O)O
CN1C=NC2=C1C(=O)N(C(=O)N2C)C
CC(C)Cc1ccc(cc1)C(C)C(=O)O`);
await grok.data.detectSemanticTypes(df);
const col = df.col('structure');
if (col.semType !== DG.SEMTYPE.MOLECULE || col.meta.units !== DG.UNITS.Molecule.SMILES)
  throw new Error(`Detected ${col.semType} ${col.meta.units}`);

// set by hand, when you build the column yourself
const own = DG.Column.fromStrings('own', ['c1ccccc1O']);
own.semType = DG.SEMTYPE.MOLECULE;
own.meta.units = DG.UNITS.Molecule.SMILES;
grok.shell.info(`${col.name}: ${col.semType}, units ${col.meta.units}`);
