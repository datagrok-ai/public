import {PackageFunctions} from './package';
import * as DG from 'datagrok-api/dg';

//output: object module
export function getRdKitModule() : any {
  return PackageFunctions.getRdKitModule();
}

//output: object module
export async function getChemModule() : Promise<any> {
  return await PackageFunctions.getChemModule();
}

//output: object module
export function getChemModuleSync() : any {
  return PackageFunctions.getChemModuleSync();
}

//output: object module
export async function getCruxModule() : Promise<any> {
  return await PackageFunctions.getCruxModule();
}

//description: Tests: holds (true) or ends (false) the window before Chem's Crux module has loaded
//input: bool held 
export function setCruxLoadHeldForTests(held: boolean) : void {
  PackageFunctions.setCruxLoadHeldForTests(held);
}

//input: string molString 
//output: object handler
export function getMolFileHandler(molString: string) : any {
  return PackageFunctions.getMolFileHandler(molString);
}

//meta.role: init
export async function init() : Promise<void> {
  await PackageFunctions.init();
}

//meta.role: autostart
export async function initChemAutostart() : Promise<void> {
  await PackageFunctions.initChemAutostart();
}

//name: Recalculate Coordinates
//description: Recalculates 2D coordinates for molecules in the column using CoordGen (by the Chemical Engine setting: Crux or RDKit) or Open Chem Lib
//input: dataframe table 
//input: column molecules { semType: Molecule }
//input: string method { choices: ["OCL","CoordGen"] }
//input: bool join = true 
//output: column result
//meta.role: transform
//top-menu: Chem | Transform | Recalculate Coordinates...
export async function recalculateCoords(table: DG.DataFrame, molecules: DG.Column, method: string, join: boolean) : Promise<any> {
  return await PackageFunctions.recalculateCoords(table, molecules, method, join);
}

//name: Scaffold Tree
//output: viewer result
//meta.icon: files/icons/scaffold-tree-icon.svg
//meta.role: viewer
export function scaffoldTreeViewer() : any {
  return PackageFunctions.scaffoldTreeViewer();
}

//name: Substructure Filter
//description: Substructure filter, searching by the Chemical Engine setting (Crux, or RDKit)
//output: filter result
//meta.semType: Molecule
//meta.primaryFilter: true
//meta.allowMultipleFiltersForColumn: false
//meta.role: filter
export function substructureFilter() : any {
  return PackageFunctions.substructureFilter();
}

//description: Substructure, superstructure, exact, stereo-agnostic and similarity operators for Molecule columns in the filter builder
//output: object result
//meta.role: filterOperators
//meta.semType: Molecule
export function moleculeFilterOperators() : any {
  return PackageFunctions.moleculeFilterOperators();
}

//input: int x 
//input: int y 
//input: int w 
//input: int h 
//input: object canvas 
//input: string molString 
//input: string scaffoldMolString 
//input: object options { optional: true }
//input: object renderingOptions { optional: true }
export function canvasMol(x: number, y: number, w: number, h: number, canvas: any, molString: string, scaffoldMolString: any, options: any, renderingOptions: any) : void {
  PackageFunctions.canvasMol(x, y, w, h, canvas, molString, scaffoldMolString, options, renderingOptions);
}

//input: string molStr 
//input: int w { optional: true }
//input: int h { optional: true }
//input: bool popupMenu { optional: true }
//input: bool cache = true { optional: true; description: Keep the drawing in the renderer's caches. False keeps nothing, for very large one-off drawings }
//output: object canvas
export function drawMolecule(molStr: string, w?: number, h?: number, popupMenu?: boolean, cache?: boolean) : any {
  return PackageFunctions.drawMolecule(molStr, w, h, popupMenu, cache);
}

//input: string smiles { semType: Molecule }
//output: double result
export function getCLogP(smiles: string) : number {
  return PackageFunctions.getCLogP(smiles);
}

//output: grid_cell_renderer result
//meta.chemRendererName: RDKit
export async function rdKitCellRenderer() : Promise<any> {
  return await PackageFunctions.rdKitCellRenderer();
}

//name: chemCellRenderer
//output: grid_cell_renderer result
//meta.cellType: ChemicalReaction
//meta.role: cellRenderer
export async function rdKitReactionRenderer() : Promise<any> {
  return await PackageFunctions.rdKitReactionRenderer();
}

//description: Whether the Reaction panel shows: Crux draws reactions (Crux mode)
//input: string reaction 
//output: bool result
export function reactionPanelShown(reaction: string) : boolean {
  return PackageFunctions.reactionPanelShown(reaction);
}

//name: Reaction
//description: The reaction drawn large, with a full-screen view, and a route's steps
//input: string reaction { semType: ChemicalReaction }
//output: widget result
//meta.role: widgets,panel
//meta.domain: chem
//condition: Chem:reactionPanelShown(reaction)
export function reactionPanel(reaction: string) : any {
  return PackageFunctions.reactionPanel(reaction);
}

//description: Whether the Checks section shows for a molecule: Crux mode, and a flag to show
//input: string molecule 
//output: bool result
export function moleculeChecksShown(molecule: string) : boolean {
  return PackageFunctions.moleculeChecksShown(molecule);
}

//name: moleculeChecks
//description: What this molecule breaks downstream, in Crux mode: what Chem cannot read, what changes meaning
//input: semantic_value molecule { semType: Molecule }
//output: widget result
//meta.role: widgets,panel
//meta.domain: chem
//friendlyName: Checks
//condition: Chem:moleculeChecksShown(molecule)
export function moleculeChecksPanel(molecule: DG.SemanticValue) : any {
  return PackageFunctions.moleculeChecksPanel(molecule);
}

//description: Whether the Checks section shows for a reaction: Crux mode, and a flag to show
//input: string reaction 
//output: bool result
export function reactionChecksShown(reaction: string) : boolean {
  return PackageFunctions.reactionChecksShown(reaction);
}

//name: reactionChecks
//description: What this reaction or template breaks downstream, in Crux mode: what Chem cannot read, what a run gets wrong
//input: semantic_value reaction { semType: ChemicalReaction }
//output: widget result
//meta.role: widgets,panel
//meta.domain: chem
//friendlyName: Checks
//condition: Chem:reactionChecksShown(reaction)
export function reactionChecksPanel(reaction: DG.SemanticValue) : any {
  return PackageFunctions.reactionChecksPanel(reaction);
}

//name: chemMixtureRenderer
//output: grid_cell_renderer result
//meta.cellType: ChemicalMixture
//meta.role: cellRenderer
export async function rdKitMixtureRenderer() : Promise<any> {
  return await PackageFunctions.rdKitMixtureRenderer();
}

//output: grid_cell_renderer result
//meta.cellType: Molecule
//meta.role: cellRenderer
export async function chemCellRenderer() : Promise<any> {
  return await PackageFunctions.chemCellRenderer();
}

//name: Morgan Fingerprints
//description: Computes Morgan (circular) fingerprints for a column of molecules.
//input: column molColumn { semType: Molecule; caption: Molecules }
//output: column result
//meta.vectorFunc: true
export async function getMorganFingerprints(molColumn: DG.Column) : Promise<any> {
  return await PackageFunctions.getMorganFingerprints(molColumn);
}

//input: string molString { semType: Molecule }
//output: object fingerprintBitset { description: Fingerprints }
export function getMorganFingerprint(molString: string) : any {
  return PackageFunctions.getMorganFingerprint(molString);
}

//name: Similarities
//description: Computes Tanimoto similarity scores between a query molecule and each molecule in a column.
//input: column molStringsColumn { caption: Molecules }
//input: string molString { semType: Molecule; caption: Query molecule }
//output: dataframe result
export async function getSimilarities(molStringsColumn: DG.Column, molString: string) : Promise<any> {
  return await PackageFunctions.getSimilarities(molStringsColumn, molString);
}

//name: Diversities
//description: Selects a diverse representative subset of molecules from a column.
//input: column molStringsColumn { caption: Molecules }
//input: int limit { caption: Max molecules; description: Maximum number of diverse molecules to return }
//output: dataframe result
export async function getDiversities(molStringsColumn: DG.Column, limit: number) : Promise<any> {
  return await PackageFunctions.getDiversities(molStringsColumn, limit);
}

//name: Find Similar
//description: Finds the molecules most similar to a query molecule ranked by Tanimoto similarity.
//input: column molStringsColumn { caption: Molecules }
//input: string molString { semType: Molecule; caption: Query molecule }
//input: int limit = 100 { caption: Max hits; description: Maximum number of hits to return }
//input: int cutoff { caption: Min similarity; description: Minimum similarity score for a molecule to be returned }
//output: dataframe result
export async function findSimilar(molStringsColumn: DG.Column, molString: string, limit: number, cutoff: number) : Promise<any> {
  return await PackageFunctions.findSimilar(molStringsColumn, molString, limit, cutoff);
}

//name: Substructure Search
//description: Finds molecules that contain the query substructure.
//input: column molStringsColumn { caption: Molecules }
//input: string molString { semType: Molecule; caption: Query substructure }
//input: string molBlockFailover { description: Molblock used as a fallback query when the SMILES/SMARTS query cannot be parsed }
//output: column result
export async function searchSubstructure(molStringsColumn: DG.Column, molString: string, molBlockFailover: string) : Promise<any> {
  return await PackageFunctions.searchSubstructure(molStringsColumn, molString, molBlockFailover);
}

//name: Filter by Substructure
//description: Returns the rows whose molecules contain the query substructure.
//input: dataframe table { caption: Table; nullable: false }
//input: column molecules { semType: Molecule; caption: Molecules; nullable: false }
//input: string substructure { semType: Molecule; caption: Substructure; nullable: false }
//output: dataframe result
//meta.role: transform
export async function filterBySubstructure(table: DG.DataFrame, molecules: DG.Column, substructure: string) : Promise<any> {
  return await PackageFunctions.filterBySubstructure(table, molecules, substructure);
}

//name: Similarity To
//description: Adds a column of Tanimoto similarity scores between each molecule and a query molecule.
//input: dataframe table { caption: Table; nullable: false }
//input: column molecules { semType: Molecule; caption: Molecules; nullable: false }
//input: string query { semType: Molecule; caption: Query molecule; nullable: false }
//output: column result
//meta.role: transform
export async function similarityTo(table: DG.DataFrame, molecules: DG.Column, query: string) : Promise<any> {
  return await PackageFunctions.similarityTo(table, molecules, query);
}

//name: Diverse Subset
//description: Returns the rows holding a diverse representative subset of the molecules.
//input: dataframe table { caption: Table; nullable: false }
//input: column molecules { semType: Molecule; caption: Molecules; nullable: false }
//input: int limit = 10 { caption: Max molecules; nullable: false; description: How many diverse molecules to return }
//output: dataframe result
//meta.role: transform
export async function diverseSubset(table: DG.DataFrame, molecules: DG.Column, limit: number) : Promise<any> {
  return await PackageFunctions.diverseSubset(table, molecules, limit);
}

//description: As SDF...
//meta.role: fileExporter
export async function saveAsSdf() : Promise<void> {
  await PackageFunctions.saveAsSdf();
}

//name: Chem Similarity Search
//output: viewer result
//meta.icon: files/icons/chem-similarity-search-viewer.svg
//meta.role: viewer
export function similaritySearchViewer() : any {
  return PackageFunctions.similaritySearchViewer();
}

//name: Similarity Search
//top-menu: Chem | Search | Similarity Search...
//meta.requiresSemType: Molecule
export function similaritySearchTopMenu() : void {
  PackageFunctions.similaritySearchTopMenu();
}

//name: Chem Diversity Search
//output: viewer result
//meta.icon: files/icons/chem-diversity-search-viewer.svg
//meta.role: viewer
export function diversitySearchViewer() : any {
  return PackageFunctions.diversitySearchViewer();
}

//name: Diversity Search
//top-menu: Chem | Search | Diversity Search...
//meta.requiresSemType: Molecule
export function diversitySearchTopMenu() : void {
  PackageFunctions.diversitySearchTopMenu();
}

//name: Similarity Matrix
//description: Computes a full pairwise Tanimoto similarity matrix for the molecules, labeled by the symbol column.
//input: dataframe table 
//input: column molecules { semType: Molecule; description: Molecules to build the similarity matrix from }
//input: column symbols { caption: Symbols; description: Column whose values label the matrix rows and columns }
//input: string fingerprintType = 'Morgan' { caption: Fingerprint type; choices: ["Morgan","RDKit","Pattern","AtomPair","MACCS","TopologicalTorsion"] }
//output: dataframe result
//top-menu: Chem | Calculate | Similarity Matrix...
export async function similarityMatrixTopMenu(table: DG.DataFrame, molecules: DG.Column, symbols: DG.Column, fingerprintType: string) : Promise<any> {
  return await PackageFunctions.similarityMatrixTopMenu(table, molecules, symbols, fingerprintType);
}

//name: Chemical Descriptors
//description: Calculates RDKit's molecular descriptors for the molecules column: by Crux with the Chemical Engine setting on Crux, by RDKit in the chem-chem container with RDKit or where Crux fails
//input: dataframe table { description: Input data table }
//input: column molecules { semType: Molecule }
//input: list<string> selected { caption: Descriptors }
//top-menu: Chem | Calculate | Descriptors (RDKit)...
//editor: Chem:DescriptorsEditor
export async function descriptorsDocker(table: DG.DataFrame, molecules: DG.Column, selected: string[]) : Promise<void> {
  await PackageFunctions.descriptorsDocker(table, molecules, selected);
}

//name: DescriptorsEditor
//input: funccall call 
//output: widget result
//meta.role: editor
export function descriptorsEditor(call: DG.FuncCall) : any {
  return PackageFunctions.descriptorsEditor(call);
}

//input: dataframe table 
//input: column molecules { semType: Molecule }
//input: list<string> selected 
//meta.role: transform
export async function calculateDescriptorsTransform(table: DG.DataFrame, molecules: DG.Column, selected: string[]) : Promise<void> {
  await PackageFunctions.calculateDescriptorsTransform(table, molecules, selected);
}

//name: Chemical Descriptors
//description: Computes molecular descriptors for a column of molecules.
//input: column molecules { semType: Molecule }
//input: list<string> selected { optional: true; description: Descriptors to compute. all are computed when empty }
//output: dataframe result
//meta.vectorFunc: true
export async function getDescriptors(molecules: DG.Column, selected?: string[]) : Promise<any> {
  return await PackageFunctions.getDescriptors(molecules, selected);
}

//output: object descriptors
export async function chemDescriptorsTree() : Promise<any> {
  return await PackageFunctions.chemDescriptorsTree();
}

//name: Map Identifiers
//input: dataframe table { description: Input data table }
//input: column molecules { semType: Molecule }
//input: string fromSource 
//input: string toSource 
//top-menu: Chem | Calculate | Map Identifiers...
//editor: Chem:MapIdentifiersEditor
export async function getMapIdentifiers(table: DG.DataFrame, molecules: DG.Column, fromSource: string, toSource: string) : Promise<void> {
  await PackageFunctions.getMapIdentifiers(table, molecules, fromSource, toSource);
}

//name: MapIdentifiersEditor
//input: funccall call 
//output: widget result
//meta.role: editor
export function mapIdentifiersEditor(call: DG.FuncCall) : any {
  return PackageFunctions.mapIdentifiersEditor(call);
}

//input: dataframe table 
//input: column molecules { semType: Molecule }
//input: string fromSource 
//input: string toSource 
//meta.role: transform
export async function mapIdentifiersTransform(table: DG.DataFrame, molecules: DG.Column, fromSource: string, toSource: string) : Promise<void> {
  await PackageFunctions.mapIdentifiersTransform(table, molecules, fromSource, toSource);
}

//input: string molfile 
//output: string result
export async function freeTextToSmiles(molfile: string) : Promise<any> {
  return await PackageFunctions.freeTextToSmiles(molfile);
}

//input: dataframe table 
//input: column molecules 
//input: list<string> descriptors 
export async function chemDescriptors(table: DG.DataFrame, molecules: DG.Column, descriptors: string[]) : Promise<void> {
  await PackageFunctions.chemDescriptors(table, molecules, descriptors);
}

//name: SearchSubstructureEditor
//input: funccall call 
//meta.role: editor
export function searchSubstructureEditor(call: DG.FuncCall) : void {
  PackageFunctions.searchSubstructureEditor(call);
}

//name: Substructure Search
//input: column molecules { semType: Molecule }
//top-menu: Chem | Search | Substructure Search...
//editor: Chem:SearchSubstructureEditor
export function SubstructureSearchTopMenu(molecules: DG.Column) : void {
  PackageFunctions.SubstructureSearchTopMenu(molecules);
}

//name: BitBIRCH Clustering
//description: O(N) incremental clustering of molecules based on binary fingerprint similarity
//input: dataframe table 
//input: column molecules { semType: Molecule }
//input: double threshold = 0.55 { caption: Threshold; min: 0; max: 1 }
//input: string fingerprintType = 'Morgan' { caption: Fingerprint type; choices: ["Morgan","RDKit","Pattern","AtomPair","MACCS","TopologicalTorsion"] }
//top-menu: Chem | Calculate | BitBIRCH Clustering...
export async function bitbirchClusteringTopMenu(table: DG.DataFrame, molecules: DG.Column, threshold: number, fingerprintType: string) : Promise<void> {
  await PackageFunctions.bitbirchClusteringTopMenu(table, molecules, threshold, fingerprintType);
}

//name: Cluster MCS
//description: Calculates most common substructures for each cluster
//input: dataframe table 
//input: column molCol { semType: Molecule; caption: Molecules; description: Molecules to find common substructures in }
//input: column clusterCol { type: categorical; caption: Cluster; nullable: false; description: Column assigning each molecule to a cluster }
//top-menu: Chem | Calculate | Cluster MCS...
export async function clusterMCSTopMenu(table: DG.DataFrame, molCol: DG.Column, clusterCol: DG.Column) : Promise<void> {
  await PackageFunctions.clusterMCSTopMenu(table, molCol, clusterCol);
}

//name: clusterMCS
//description: Calculates most common substructures for each cluster
//input: column molCol { semType: Molecule }
//input: string clusterCol { type: string }
//output: column result { semType: Molecule }
//meta.vectorFunc: true
//friendlyName: Cluster MCS
export async function performClusterMCS(molCol: DG.Column, clusterCol: DG.Column) : Promise<any> {
  return await PackageFunctions.performClusterMCS(molCol, clusterCol);
}

//description: Joins the pieces of each molecule at their matching attachment points (RDKit's molzip, by Crux in both chemical engines): SMILES such as C[*:1].N[*:1] or MOL blocks of several fragments. Returns the joined molecules' canonical SMILES (an empty string for a molecule that is not joined)
//input: list<string> molecules { description: Molecules that each hold their pieces }
//input: object params { optional: true; description: RDKit's MolzipParams by name (Label, AtomSymbols, AtomProperty, EnforceValenceRules) }
//output: list<string> result
export async function molzip(molecules: string[], params?: any) : Promise<string[]> {
  return await PackageFunctions.molzip(molecules, params);
}

//output: object result
export async function getMacromoleculeAssembler() : Promise<any> {
  return await PackageFunctions.getMacromoleculeAssembler();
}

//description: The Chemical Engine setting in effect for this user: RDKit or Crux
//output: string result
export function chemicalEngine() : string {
  return PackageFunctions.chemicalEngine();
}

//input: funccall call 
//output: widget result
//meta.role: editor
export function ChemSpaceEditor(call: DG.FuncCall) : any {
  return PackageFunctions.ChemSpaceEditor(call);
}

//name: Fingerprints
//input: column col { semType: Molecule }
//input: string _metric { optional: true }
//input: string fingerprintType = 'Morgan' { caption: Fingerprint type; optional: true; choices: ["Morgan","RDKit","Pattern","AtomPair","MACCS","TopologicalTorsion"] }
//input: int radius = 2 { caption: Radius; optional: true; min: 0; max: 10; description: Morgan only. The radius (2 for ECFP4, 3 for ECFP6) }
//input: int size = 2048 { caption: Size; optional: true; min: 1; description: The number of bits (every type but MACCS, which has 167 keys) }
//input: bool useChirality = false { caption: Chirality; optional: true; description: Stereocentres count (Morgan, AtomPair, TopologicalTorsion). Computed by Crux in both chemical engines as RDKit 2026.03 does (Chem's RDKit.js gives L- and D-alanine the same Morgan bits) }
//input: bool useFeatures = false { caption: Features (FCFP); optional: true; description: Morgan only. Feature invariants (FCFP) instead of atom invariants (ECFP). Computed by Crux in both chemical engines bit for bit as RDKit (Chem's RDKit.js has no FCFP) }
//output: object result
//meta.supportedSemTypes: Molecule
//meta.supportedDistanceFunctions: Tanimoto,Asymmetric,Cosine,Sokal
//meta.role: dim-red-preprocessing-function
export async function getFingerprints(col: DG.Column, _metric: string | undefined, fingerprintType: any, radius?: number, size?: number, useChirality?: boolean, useFeatures?: boolean) {
  return await PackageFunctions.getFingerprints(col, _metric, fingerprintType, radius, size, useChirality, useFeatures);
}

//name: Chem Space
//description: Maps the dataset to 2D plot based on similarity
//input: dataframe table 
//input: column molecules { semType: Molecule }
//input: string methodName { choices: ["UMAP","t-SNE"] }
//input: string similarityMetric { choices: ["Tanimoto","Asymmetric","Cosine","Sokal"] }
//input: bool plotEmbeddings = true 
//input: object options { optional: true }
//input: func preprocessingFunction { optional: true }
//input: bool clusterEmbeddings { optional: true }
//input: bool clusterMCS { optional: true }
//output: viewer result
//top-menu: Chem | Analyze | Chemical Space...
//meta.requiresTableView: true
//editor: Chem:ChemSpaceEditor
export async function chemSpaceTopMenu(table: DG.DataFrame, molecules: DG.Column, methodName: any, similarityMetric: any, plotEmbeddings: boolean, options?: any, preprocessingFunction?: any, clusterEmbeddings?: boolean, clusterMCS?: boolean) : Promise<any> {
  return await PackageFunctions.chemSpaceTopMenu(table, molecules, methodName, similarityMetric, plotEmbeddings, options, preprocessingFunction, clusterEmbeddings, clusterMCS);
}

//input: dataframe table 
//input: column molecules { semType: Molecule }
//input: string methodName 
//input: string similarityMetric 
//input: bool plotEmbeddings = true 
//input: string options { optional: true }
//input: bool clusterEmbeddings { optional: true }
//input: list<string> embedColsNames { optional: true }
//input: string clusterColName { optional: true }
//output: viewer result
//meta.role: transform
export async function chemSpaceTransform(table: DG.DataFrame, molecules: DG.Column, methodName: any, similarityMetric: any, plotEmbeddings: boolean, options?: string, clusterEmbeddings?: boolean, embedColsNames?: string[], clusterColName?: string) : Promise<any> {
  return await PackageFunctions.chemSpaceTransform(table, molecules, methodName, similarityMetric, plotEmbeddings, options, clusterEmbeddings, embedColsNames, clusterColName);
}

//name: Chemical Space
//description: Reduces molecules to a 2D embedding (UMAP or t-SNE) and adds the coordinate — and, optionally, cluster and cluster-MCS — columns to the table.
//input: dataframe table { caption: Table; nullable: false }
//input: column molecules { semType: Molecule; caption: Molecules; nullable: false }
//input: string methodName = 'UMAP' { caption: Method; nullable: false; choices: ["UMAP","t-SNE"] }
//input: string similarityMetric = 'Tanimoto' { caption: Metric; nullable: false; choices: ["Tanimoto","Asymmetric","Cosine","Sokal"] }
//input: bool clusterEmbeddings { caption: Cluster; description: Also assign each molecule to a cluster }
//input: bool clusterMCS { caption: Cluster MCS; description: Add the most common substructure of each cluster — requires Cluster }
//output: column x { caption: X }
//output: column y { caption: Y }
//output: column clusters { caption: Cluster }
//output: column clusterMcs { caption: Cluster MCS; semType: Molecule }
//meta.role: transform
export async function chemSpaceColumns(table: DG.DataFrame, molecules: DG.Column, methodName: any, similarityMetric: any, clusterEmbeddings: boolean, clusterMCS: boolean) {
  return await PackageFunctions.chemSpaceColumns(table, molecules, methodName, similarityMetric, clusterEmbeddings, clusterMCS);
}

//name: Chem Space Embeddings
//input: string col 
//input: string methodName 
//input: string similarityMetric 
//input: string xAxis 
//input: string yAxis 
//input: object options { optional: true }
//output: object result
export async function getChemSpaceEmbeddings(col: DG.Column, methodName: any, similarityMetric: any, xAxis: string, yAxis: string, options?: any) : Promise<any> {
  return await PackageFunctions.getChemSpaceEmbeddings(col, methodName, similarityMetric, xAxis, yAxis, options);
}

//name: Chem Similarities Matrix
//input: int dim 
//input: column col 
//input: dataframe df 
//input: string colName 
//input: object simArr 
//output: object result
export async function getChemSimilaritiesMatrix(dim: number, col: DG.Column, df: DG.DataFrame, colName: string, simArr: DG.Column[]) : Promise<any> {
  return await PackageFunctions.getChemSimilaritiesMatrix(dim, col, df, colName, simArr);
}

//name: Elemental Analysis
//input: dataframe table 
//input: column molecules { semType: Molecule }
//input: bool radarViewer = false { description: Add a standalone radar viewer }
//input: bool radarGrid = false { description: Show radar in grid cells }
//top-menu: Chem | Analyze | Elemental Analysis...
export async function elementalAnalysis(table: DG.DataFrame, molecules: DG.Column, radarViewer: boolean, radarGrid: boolean) : Promise<void> {
  await PackageFunctions.elementalAnalysis(table, molecules, radarViewer, radarGrid);
}

//name: Elemental Analysis
//description: Counts atoms of each chemical element in the molecules and adds them as columns.
//input: dataframe table 
//input: column molecules { semType: Molecule }
//output: list res
//meta.role: transform
export async function runElementalAnalysis(table: DG.DataFrame, molecules: DG.Column) : Promise<string[]> {
  return await PackageFunctions.runElementalAnalysis(table, molecules);
}

//name: R-Groups Analysis
//top-menu: Chem | Analyze | R-Groups Analysis...
//meta.requiresSemType: Molecule
export function rGroupsAnalysisMenu() : void {
  PackageFunctions.rGroupsAnalysisMenu();
}

//name: R-Group Decomposition
//description: Decomposes molecules into a common core and R-groups at the specified attachment points.
//input: dataframe df 
//input: string molColName 
//input: string core { description: Core scaffold (SMILES/SMARTS) with R-group attachment points }
//input: string rGroupName { description: Prefix for the generated R-group column names }
//input: string rGroupMatchingStrategy 
//input: bool onlyMatchAtRGroups = false { optional: true; description: Match R-groups only at the marked attachment points }
//output: object result
//meta.role: transform
export async function rGroupDecomposition(df: DG.DataFrame, molColName: string, core: string, rGroupName: string, rGroupMatchingStrategy: string, onlyMatchAtRGroups: boolean) : Promise<any> {
  return await PackageFunctions.rGroupDecomposition(df, molColName, core, rGroupName, rGroupMatchingStrategy, onlyMatchAtRGroups);
}

//input: funccall call 
//output: widget result
//meta.role: editor
export function ActivityCliffsEditor(call: DG.FuncCall) : any {
  return PackageFunctions.ActivityCliffsEditor(call);
}

//name: Activity Cliffs
//description: Detects pairs of molecules with similar structure and significant difference in any given property
//input: dataframe table { description: Input data table }
//input: column molecules { type: categorical; semType: Molecule }
//input: column activities { type: numerical }
//input: double similarity = 80 { description: Similarity cutoff }
//input: string methodName { choices: ["UMAP","t-SNE"] }
//input: string similarityMetric { choices: ["Tanimoto","Asymmetric","Cosine","Sokal"] }
//input: func preprocessingFunction { optional: true }
//input: object options { optional: true }
//input: bool isDemo { optional: true }
//input: bool isTest { optional: true }
//top-menu: Chem | Analyze | Activity Cliffs...
//meta.requiresTableView: true
//editor: Chem:ActivityCliffsEditor
export async function activityCliffs(table: DG.DataFrame, molecules: DG.Column, activities: DG.Column, similarity: number, methodName: any, similarityMetric: any, preprocessingFunction: any, options?: any, isDemo?: boolean, isTest?: boolean) : Promise<void> {
  await PackageFunctions.activityCliffs(table, molecules, activities, similarity, methodName, similarityMetric, preprocessingFunction, options, isDemo, isTest);
}

//input: viewer sp 
export async function activityCliffsInitFunction(sp: any) : Promise<void> {
  await PackageFunctions.activityCliffsInitFunction(sp);
}

//input: dataframe table { description: Input data table }
//input: column molecules { type: categorical; semType: Molecule }
//input: column activities { type: numerical }
//input: double similarity = 80 { description: Similarity cutoff }
//input: string methodName { choices: ["UMAP","t-SNE"] }
//input: string similarityMetric { choices: ["Tanimoto","Asymmetric","Cosine","Sokal"] }
//input: string options { optional: true }
//input: bool isDemo { optional: true }
//input: list<string> axesNames { optional: true }
//meta.role: transform
export async function activityCliffsTransform(table: DG.DataFrame, molecules: DG.Column, activities: DG.Column, similarity: number, methodName: any, similarityMetric: any, options?: string, isDemo?: boolean, axesNames?: string[]) : Promise<void> {
  await PackageFunctions.activityCliffsTransform(table, molecules, activities, similarity, methodName, similarityMetric, options, isDemo, axesNames);
}

//name: To InchI
//input: dataframe table 
//input: column molecules { semType: Molecule }
//meta.role: transform
//top-menu: Chem | Calculate | To InchI...
export async function addInchisTopMenu(table: DG.DataFrame, col: DG.Column) : Promise<void> {
  await PackageFunctions.addInchisTopMenu(table, col);
}

//name: InChI
//description: Computes the InChI identifier for each molecule.
//input: column<string> molecules { semType: Molecule }
//output: column result
//meta.vectorFunc: true
export async function getInchis(molecules: DG.Column) : Promise<any> {
  return await PackageFunctions.getInchis(molecules);
}

//name: To InchI Keys
//input: dataframe table { description: Input data table }
//input: column molecules { semType: Molecule }
//meta.role: transform
//top-menu: Chem | Calculate | To InchI Keys...
export async function addInchisKeysTopMenu(table: DG.DataFrame, col: DG.Column) : Promise<void> {
  await PackageFunctions.addInchisKeysTopMenu(table, col);
}

//name: InChI Keys
//description: Computes the hashed InChI key for each molecule.
//input: column<string> molecules { semType: Molecule }
//output: column result
//meta.vectorFunc: true
export async function getInchiKeys(molecules: DG.Column) : Promise<any> {
  return await PackageFunctions.getInchiKeys(molecules);
}

//name: Structural Alerts
//description: Highlights the fragments that could lead to potential chemical hazards
//input: dataframe table { description: Input data table; caption: Table }
//input: column molecules { caption: Molecules; semType: Molecule; type: categorical }
//input: bool pains = true { caption: PAINS; description: "Pan Assay Interference Compounds filters" }
//input: bool bms = false { caption: BMS; description: "Bristol-Myers Squibb HTS Deck filters" }
//input: bool sureChembl = false { caption: SureChEMBL; description: "MedChem unfriendly compounds from SureChEMBL" }
//input: bool mlsmr = false { caption: MLSMR; description: "NIH MLSMR Excluded Functionality filters" }
//input: bool dundee = false { caption: Dundee; description: "University of Dundee NTD Screening Library filters" }
//input: bool inpharmatica = false { caption: Inpharmatica; description: "Inpharmatica filters" }
//input: bool lint = false { caption: LINT; description: "Pfizer LINT filters" }
//input: bool glaxo = false { caption: Glaxo; description: "Glaxo Wellcome Hard filters" }
//output: dataframe result
//meta.role: hitTriageFunction
//top-menu: Chem | Analyze | Structural Alerts...
export async function structuralAlertsTopMenu(table: DG.DataFrame, molecules: DG.Column, pains: boolean, bms: boolean, sureChembl: boolean, mlsmr: boolean, dundee: boolean, inpharmatica: boolean, lint: boolean, glaxo: boolean) : Promise<any> {
  return await PackageFunctions.structuralAlertsTopMenu(table, molecules, pains, bms, sureChembl, mlsmr, dundee, inpharmatica, lint, glaxo);
}

//input: dataframe table { caption: Table; description: Input data table }
//input: column molecules { caption: Molecules; type: categorical; semType: Molecule }
//input: bool pains = true { caption: PAINS; description: "Pan Assay Interference Compounds filters" }
//input: bool bms = false { caption: BMS; description: "Bristol-Myers Squibb HTS Deck filters" }
//input: bool sureChembl = false { caption: SureChEMBL; description: "MedChem unfriendly compounds from SureChEMBL" }
//input: bool mlsmr = false { caption: MLSMR; description: "NIH MLSMR Excluded Functionality filters" }
//input: bool dundee = false { caption: Dundee; description: "University of Dundee NTD Screening Library filters" }
//input: bool inpharmatica = false { caption: Inpharmatica; description: "Inpharmatica filters" }
//input: bool lint = false { caption: LINT; description: "Pfizer LINT filters" }
//input: bool glaxo = false { caption: Glaxo; description: "Glaxo Wellcome Hard filters" }
//output: dataframe result
//meta.role: transform
export async function runStructuralAlerts(table: DG.DataFrame, molecules: DG.Column, pains: boolean, bms: boolean, sureChembl: boolean, mlsmr: boolean, dundee: boolean, inpharmatica: boolean, lint: boolean, glaxo: boolean) {
  return await PackageFunctions.runStructuralAlerts(table, molecules, pains, bms, sureChembl, mlsmr, dundee, inpharmatica, lint, glaxo);
}

//input: column<string> molecules { semType: Molecule }
//input: list<string> alerts { optional: true }
//output: dataframe result
//meta.vectorFunc: true
export async function getStructuralAlerts(molecules: DG.Column, alerts?: string[]) : Promise<any> {
  return await PackageFunctions.getStructuralAlerts(molecules, alerts);
}

//name: Pharmacophores
//description: Detects pharmacophores (donors, acceptors, hydrophobic, etc.)
//input: dataframe table { description: Input data table; caption: Table }
//input: column molecules { caption: Molecules; semType: Molecule; type: categorical }
//input: bool donor = true { caption: Donor; description: "Hydrogen Bond Donor" }
//input: bool acceptor = true { caption: Acceptor; description: "Hydrogen Bond Acceptor" }
//input: bool hydrophobic = true { caption: Hydrophobic; description: "Hydrophobic features" }
//input: bool aromatic = true { caption: Aromatic; description: "Aromatic features" }
//input: bool positive = false { caption: Positive; description: "Positive ionizable" }
//input: bool negative = false { caption: Negative; description: "Negative ionizable" }
//input: bool halogenBond = false { caption: Halogen Bond; description: "Halogen bond donor" }
//output: dataframe result
//meta.role: hitTriageFunction
//top-menu: Chem | Analyze | Pharmacophores...
export async function pharmacophoreFeaturesTopMenu(table: DG.DataFrame, molecules: DG.Column, donor: boolean, acceptor: boolean, hydrophobic: boolean, aromatic: boolean, positive: boolean, negative: boolean, halogenBond: boolean) : Promise<any> {
  return await PackageFunctions.pharmacophoreFeaturesTopMenu(table, molecules, donor, acceptor, hydrophobic, aromatic, positive, negative, halogenBond);
}

//input: dataframe table { caption: Table; description: Input data table }
//input: column molecules { caption: Molecules; type: categorical; semType: Molecule }
//input: bool donor = true { caption: Donor; description: "Hydrogen Bond Donor" }
//input: bool acceptor = true { caption: Acceptor; description: "Hydrogen Bond Acceptor" }
//input: bool hydrophobic = true { caption: Hydrophobic; description: "Hydrophobic features" }
//input: bool aromatic = true { caption: Aromatic; description: "Aromatic features" }
//input: bool positive = false { caption: Positive; description: "Positive ionizable" }
//input: bool negative = false { caption: Negative; description: "Negative ionizable" }
//input: bool halogenBond = false { caption: Halogen Bond; description: "Halogen bond donor" }
//output: dataframe result
//meta.role: transform
export async function runPharmacophoreFeatures(table: DG.DataFrame, molecules: DG.Column, donor: boolean, acceptor: boolean, hydrophobic: boolean, aromatic: boolean, positive: boolean, negative: boolean, halogenBond: boolean) {
  return await PackageFunctions.runPharmacophoreFeatures(table, molecules, donor, acceptor, hydrophobic, aromatic, positive, negative, halogenBond);
}

//name: Chemistry | Rendering
//input: column molColumn { semType: Molecule }
//output: widget result
//meta.exclude-actions-panel: true
//meta.role: panel
export function molColumnPropertyPanel(molColumn: DG.Column) : any {
  return PackageFunctions.molColumnPropertyPanel(molColumn);
}

//name: Chemistry | Highlight
//input: column molColumn { semType: Molecule }
//output: widget result
//meta.exclude-actions-panel: true
//meta.role: panel
export function molColumnHighlights(molColumn: DG.Column) : any {
  return PackageFunctions.molColumnHighlights(molColumn);
}

//name: Chemistry | Descriptors
//input: string smiles { semType: Molecule }
//output: widget result
//meta.role: widgets,panel
//meta.domain: chem
export function descriptorsWidget(smiles: string) : any {
  return PackageFunctions.descriptorsWidget(smiles);
}

//name: Biology | Drug Likeness
//description: Drug likeness: OpenChemLib's score with the fragments contributing to it; with the Chemical Engine Crux, RDKit's QED with the properties it weighs.
//input: semantic_value smiles { semType: Molecule }
//output: widget result
//meta.role: widgets,panel
//meta.domain: chem
//help-url: /help/domains/chem/info-panels/drug-likeness.md
export function drugLikeness(smiles: DG.SemanticValue) : any {
  return PackageFunctions.drugLikeness(smiles);
}

//name: Chemistry | Properties
//description: Basic molecule properties
//input: semantic_value smiles { semType: Molecule }
//output: widget result
//meta.role: widgets,panel
//meta.domain: chem
export function properties(smiles: DG.SemanticValue) : any {
  return PackageFunctions.properties(smiles);
}

//description: Return chem property function
//input: string name 
//output: object result
export function getChemPropertyFunction(name: string) : any {
  return PackageFunctions.getChemPropertyFunction(name);
}

//name: Biology | Structural Alerts
//description: Screening drug candidates against structural alerts i.e. fragments associated to a toxicological response
//input: string smiles { semType: Molecule }
//output: widget result
//meta.role: widgets,panel
//meta.domain: chem
//help-url: /help/domains/chem/info-panels/structural-alerts.md
export async function structuralAlerts(smiles: string) : Promise<any> {
  return await PackageFunctions.structuralAlerts(smiles);
}

//name: Biology | Pharmacophores
//description: Detects and highlights pharmacophores (donors, acceptors, hydrophobic, aromatic, positive, negative)
//input: string smiles { semType: Molecule }
//output: widget result
//meta.role: widgets,panel
//meta.domain: chem
export async function pharmacophoreFeatures(smiles: string) : Promise<any> {
  return await PackageFunctions.pharmacophoreFeatures(smiles);
}

//name: Structure | Identifiers
//input: string smiles { semType: Molecule }
//output: widget result
//meta.role: widgets,panel
//meta.domain: chem
export async function identifiers(smiles: string) : Promise<any> {
  return await PackageFunctions.identifiers(smiles);
}

//name: Structure | 3D Structure
//description: 3D molecule representation
//input: string molecule { semType: Molecule }
//output: widget result
//meta.role: widgets,panel
//meta.domain: chem
export async function structure3D(molecule: string) : Promise<any> {
  return await PackageFunctions.structure3D(molecule);
}

//description: A molecule with 3D coordinates (a MOL block), by the Chemical Engine setting
//input: string molecule { semType: Molecule }
//output: string result
export async function embed3d(molecule: string) : Promise<string> {
  return await PackageFunctions.embed3d(molecule);
}

//name: Structure | 2D Structure
//description: 2D molecule representation
//input: string molecule { semType: Molecule }
//output: widget result
//meta.role: widgets,panel
//meta.domain: chem
export function structure2d(molecule: string) : any {
  return PackageFunctions.structure2d(molecule);
}

//name: Biology | Toxicity
//description: Toxicity: OpenChemLib's risk prediction; with the Chemical Engine Crux, RDKit's FilterCatalog Brenk and NIH alerts.
//input: semantic_value smiles { semType: Molecule }
//output: widget result
//meta.role: widgets,panel
//meta.domain: chem
//help-url: /help/domains/chem/info-panels/toxicity-risks.md
export function toxicity(smiles: DG.SemanticValue) : any {
  return PackageFunctions.toxicity(smiles);
}

//name: Databases | Synthon Search | Substructure Search
//description: Substructure search in synthon chemical space using RDKit SynthonSpaceSearch (in Crux mode on Crux)
//input: string molecule { semType: Molecule }
//output: widget result
//meta.role: widgets,panel
//meta.domain: chem
export async function synthonSubstructureSearchWidget(molecule: string) : Promise<any> {
  return await PackageFunctions.synthonSubstructureSearchWidget(molecule);
}

//name: Databases | Synthon Search | Similarity Search
//description: Fingerprint similarity search in synthon chemical space using RDKit SynthonSpaceSearch (in Crux mode on Crux)
//input: string molecule { semType: Molecule }
//output: widget result
//meta.role: widgets,panel
//meta.domain: chem
export async function synthonSimilaritySearchWidget(molecule: string) : Promise<any> {
  return await PackageFunctions.synthonSimilaritySearchWidget(molecule);
}

//name: Synthon Space Search
//description: Search in synthon chemical space using RDKit SynthonSpaceSearch (in Crux mode on Crux)
//input: string molecule { semType: Molecule }
//input: file synthonLibrary 
//input: string libraryName 
//input: int maxHits = 100 
//input: string searchType = 'substructure' { choices: ["substructure","similarity","exact"] }
//input: double similarityCutoff = 0.5 
//input: bool includeSynthons = false 
//output: dataframe result
export async function SynthonSearch(molecule: string, synthonLibrary: DG.FileInfo, libraryName: string, maxHits: number, searchType: string, similarityCutoff: number, includeSynthons: boolean) : Promise<any> {
  return await PackageFunctions.SynthonSearch(molecule, synthonLibrary, libraryName, maxHits, searchType, similarityCutoff, includeSynthons);
}

//name: Search Synthons
//description: Search in synthon chemical space and return products with synthon structures
//input: string spaceName { choices: Chem:getSynthonSpacesFunc(); nullable: false }
//input: string molecule { semType: Molecule }
//input: double maxHits = 100 
//input: string searchType { choices: ["substructure","similarity","exact"] }
//input: double similarityCutoff = 0.5 { optional: true; nullable: true; min: 0; max: 1 }
//input: bool includeSynthons = false 
//output: dataframe result
//meta.cache: client
//meta.cache.invalidateOn: 0 * * * *
export async function synthonSearchFunc(spaceName: string, molecule: string, maxHits: number, searchType: string, similarityCutoff?: number, includeSynthons?: boolean) : Promise<any> {
  return await PackageFunctions.synthonSearchFunc(spaceName, molecule, maxHits, searchType, similarityCutoff, includeSynthons);
}

//name: Get Synthon Spaces
//description: Get all available synthon spaces from Chem package files
//output: list<string> result
export async function getSynthonSpacesFunc() : Promise<string[]> {
  return await PackageFunctions.getSynthonSpacesFunc();
}

//input: column molecule { semType: Molecule }
//input: string targetNotation 
//input: bool kekulize = false { optional: true; nullable: true }
//output: column result
//meta.vectorFunc: true
export async function convertMoleculeNotation(molecule: DG.Column, targetNotation: any, kekulize?: boolean) : Promise<any> {
  return await PackageFunctions.convertMoleculeNotation(molecule, targetNotation, kekulize);
}

//description: Conversion between SMILES, CXSMILES, SMARTS, CXSMARTS, Molfile V2000 and Molfile V3000 by the chemical engine in effect (Crux in Crux mode once loaded, RDKit for a molecule Crux cannot read; RDKit in RDKit mode)
//input: string molecule { semType: Molecule }
//input: string sourceNotation { choices: ["smiles","cxsmiles","smarts","cxsmarts","molblock","v3Kmolblock"] }
//input: string targetNotation { choices: ["smiles","cxsmiles","smarts","cxsmarts","molblock","v3Kmolblock"] }
//output: string result { semType: Molecule }
//meta.role: unitConverter
export function convertMolNotation(molecule: string, sourceNotation: any, targetNotation: any) : string {
  return PackageFunctions.convertMolNotation(molecule, sourceNotation, targetNotation);
}

//name: Convert Notation
//description: Converts molecules between SMILES, SMARTS, and Molblock notations.
//input: dataframe data 
//input: column molecules { semType: Molecule }
//input: string targetNotation = 'smiles' { choices: ["smiles","cxsmiles","smarts","cxsmarts","molblock","v3Kmolblock"] }
//input: bool overwrite = false 
//input: bool join = true 
//input: bool kekulize = false { optional: true; nullable: true }
//output: column result
//meta.role: transform
//top-menu: Chem | Transform | Convert Notation...
export async function convertNotation(data: DG.DataFrame, molecules: DG.Column<any>, targetNotation: any, overwrite: boolean, join: boolean, kekulize?: boolean) : Promise<any> {
  return await PackageFunctions.convertNotation(data, molecules, targetNotation, overwrite, join, kekulize);
}

//description: The molecules of a column converted as Convert Notation converts them, by Crux in both chemical engines (for what runs on Crux whatever the setting: the Markush Enumerator's canonical SMILES). Returns a new column; throws when Crux does not load
//input: column molecules { semType: Molecule }
//input: string targetNotation = 'smiles' { choices: ["smiles","cxsmiles","smarts","cxsmarts","molblock","v3Kmolblock"] }
//input: bool kekulize = false { optional: true; nullable: true }
//output: column result
export async function convertNotationByCrux(molecules: DG.Column<any>, targetNotation: any, kekulize?: boolean) : Promise<any> {
  return await PackageFunctions.convertNotationByCrux(molecules, targetNotation, kekulize);
}

//name: Flatten Molecules
//description: Removes stereocenters (and optionally the E/Z of double bonds) and adds a column with flat SMILES.
//input: dataframe data 
//input: column molecules { semType: Molecule }
//input: bool overwrite = false 
//input: bool join = true 
//input: bool flattenDoubleBonds = false { caption: Flatten E/Z; description: Also remove the E/Z (cis/trans) configuration of double bonds }
//output: column result
//meta.role: transform
//top-menu: Chem | Transform | Flatten Molecules...
export async function flattenMolecules(data: DG.DataFrame, molecules: DG.Column<any>, overwrite: boolean, join: boolean, flattenDoubleBonds: boolean) : Promise<any> {
  return await PackageFunctions.flattenMolecules(data, molecules, overwrite, join, flattenDoubleBonds);
}

//name: Convert Notation...
//input: column col { semType: Molecule }
//meta.action: Convert Notation...
export function convertMolNotationAction(col: DG.Column) : void {
  PackageFunctions.convertMolNotationAction(col);
}

//name: Convert Mixture To Smiles...
//input: column col { semType: ChemicalMixture }
//meta.action: Convert mixture to smiles...
export function convertMixtureToSmiles(col: DG.Column) : void {
  PackageFunctions.convertMixtureToSmiles(col);
}

//description: Molecule
//input: grid_cell cell 
//meta.role: cellEditor
export async function editMoleculeCell(cell: any) : Promise<void> {
  await PackageFunctions.editMoleculeCell(cell);
}

//description: ChemicalReaction
//input: grid_cell cell 
//meta.role: cellEditor
//meta.columnTags: quality=ChemicalReaction
export async function editReactionCell(cell: any) : Promise<void> {
  await PackageFunctions.editReactionCell(cell);
}

//name: OpenChemLib
//output: widget sketcher
//meta.role: moleculeSketcher
export function openChemLibSketcher() : any {
  return PackageFunctions.openChemLibSketcher();
}

//name: Crux
//description: Crux Sketch: a molecule sketcher on the Crux chemistry engine (WebAssembly)
//output: widget sketcher
//meta.role: moleculeSketcher
export function cruxSketcher() : any {
  return PackageFunctions.cruxSketcher();
}

//description: Opens SDF file
//input: list bytes 
//output: list<dataframe> result
//meta.role: fileHandler
//meta.ext: sdf,mol
export function importSdf(bytes: Uint8Array) : any {
  return PackageFunctions.importSdf(bytes);
}

//description: Opens smi file
//input: list bytes 
//output: list<dataframe> result
//meta.role: fileHandler
//meta.ext: smi
export function importSmi(bytes: Uint8Array) : any {
  return PackageFunctions.importSmi(bytes);
}

//description: Opens MOL2 file
//input: list bytes 
//output: list<dataframe> result
//meta.role: fileHandler
//meta.ext: mol2
export function importMol2(bytes: Uint8Array) : any {
  return PackageFunctions.importMol2(bytes);
}

//description: Opens MOL file
//input: string content 
//output: list<dataframe> result
//meta.role: fileHandler
//meta.ext: mol
export function importMol(content: string) : any {
  return PackageFunctions.importMol(content);
}

//name: Sort by similarity
//description: Sorts a molecular column by similarity
//input: semantic_value value { semType: Molecule }
//meta.action: Sort by similarity
export async function sortBySimilarity(value: DG.SemanticValue) : Promise<void> {
  await PackageFunctions.sortBySimilarity(value);
}

//name: Use as filter
//description: Adds this structure as a substructure filter
//input: semantic_value value { semType: Molecule }
//meta.action: Use as filter
export function useAsSubstructureFilter(value: DG.SemanticValue) : void {
  PackageFunctions.useAsSubstructureFilter(value);
}

//name: Copy as...
//description: Copies structure in different formats
//input: semantic_value value { semType: Molecule }
//meta.action: Copy as...
//meta.exclude-current-value-menu: true
export function copyAsAction(value: DG.SemanticValue) : void {
  PackageFunctions.copyAsAction(value);
}

//name: Copy as SMILES
//description: Copies structure as smiles
//input: semantic_value value { semType: Molecule }
//meta.action: Copy as SMILES
//meta.exclude-actions-panel: true
export function copyAsSmiles(value: DG.SemanticValue) : void {
  PackageFunctions.copyAsSmiles(value);
}

//name: Copy as CXSMILES
//description: Copies structure as smiles
//input: semantic_value value { semType: Molecule }
//meta.action: Copy as CXSMILES
//meta.exclude-actions-panel: true
export function copyAsCXSmiles(value: DG.SemanticValue) : void {
  PackageFunctions.copyAsCXSmiles(value);
}

//name: Copy as MOLFILE V2000
//description: Copies structure as molfile V2000
//input: semantic_value value { semType: Molecule }
//meta.action: Copy as MOLFILE V2000
//meta.exclude-actions-panel: true
export function copyAsMolfileV2000(value: DG.SemanticValue) : void {
  PackageFunctions.copyAsMolfileV2000(value);
}

//name: Copy as MOLFILE V3000
//description: Copies structure as molfile V3000
//input: semantic_value value { semType: Molecule }
//meta.action: Copy as MOLFILE V3000
//meta.exclude-actions-panel: true
export function copyAsMolfileV3000(value: DG.SemanticValue) : void {
  PackageFunctions.copyAsMolfileV3000(value);
}

//name: Copy as SMARTS
//description: Copies structure as smarts
//input: semantic_value value { semType: Molecule }
//meta.action: Copy as SMARTS
//meta.exclude-actions-panel: true
export function copyAsSmarts(value: DG.SemanticValue) : void {
  PackageFunctions.copyAsSmarts(value);
}

//name: Copy as IMAGE
//description: Copies structure as Image
//input: semantic_value value { semType: Molecule }
//meta.action: Copy as Image
//meta.exclude-actions-panel: true
export function copyAsImage(value: DG.SemanticValue) : void {
  PackageFunctions.copyAsImage(value);
}

//name: Export as SVG
//description: Exports structure as SVG
//input: semantic_value value { semType: Molecule }
//meta.action: Export as SVG
//meta.exclude-actions-panel: true
export function exportAsSvg(value: DG.SemanticValue) : void {
  PackageFunctions.exportAsSvg(value);
}

//input: string s 
//output: bool result
export function isSmiles(s: string) : boolean {
  return PackageFunctions.isSmiles(s);
}

//input: string s 
//output: bool result
export function isSmarts(s: string) : boolean {
  return PackageFunctions.isSmarts(s);
}

//input: column col 
export function detectCdxmlReactions(col: DG.Column) : void {
  PackageFunctions.detectCdxmlReactions(col);
}

//input: column col 
//input: int min 
export function detectSmiles(col: DG.Column, min: number) : void {
  PackageFunctions.detectSmiles(col, min);
}

//name: Chemical Similarity Search
//description: Returns molecules from a column ranked by similarity to a query molecule.
//input: dataframe df { caption: Table }
//input: column col { semType: Molecule; caption: Molecules }
//input: string molecule { semType: Molecule; caption: Query molecule }
//input: string metricName = 'Tanimoto' { caption: Metric; choices: ["Tanimoto","Asymmetric","Cosine","Sokal"] }
//input: string fingerprint = 'Morgan' { caption: Fingerprint; choices: ["Morgan","RDKit","Pattern","AtomPair","MACCS","TopologicalTorsion"] }
//input: int limit = 100 { caption: Max hits; description: Maximum number of hits to return }
//input: double minScore = 0 { caption: Min similarity; description: Minimum similarity score, 0 to 1; min: 0; max: 1 }
//output: dataframe result
export async function callChemSimilaritySearch(df: DG.DataFrame, col: DG.Column, molecule: string, metricName: any, fingerprint: string, limit: number, minScore: number) : Promise<any> {
  return await PackageFunctions.callChemSimilaritySearch(df, col, molecule, metricName, fingerprint, limit, minScore);
}

//name: Chemical Diversity Search
//description: Returns a diverse representative subset of molecules from a column.
//input: column col 
//input: string metricName 
//input: string fingerprint 
//input: int limit 
//output: dataframe result
export async function callChemDiversitySearch(col: DG.Column, metricName: any, fingerprint: string, limit: number) : Promise<number[]> {
  return await PackageFunctions.callChemDiversitySearch(col, metricName, fingerprint, limit);
}

//name: Chemical Properties (OCL)
//description: Calculates chemical properties and adds them as columns to the input table. With the Chemical Engine setting on Crux (the default) they follow RDKit's definitions, on RDKit OpenChemLib calculates them; MW is the average molecular weight in both. Properties include Molecular Weight (MW), Hydrogen Bond Acceptors (HBA), Hydrogen Bond Donors (HBD), LogP (Partition), LogS (Solubility), Polar Surface Area (PSA), Rotatable Bonds, Stereo Centers, Molecule Charge.
//input: dataframe table { description: Input data table }
//input: column molecules { semType: Molecule }
//input: bool MW = true 
//input: bool HBA = false 
//input: bool HBD = false 
//input: bool logP = false 
//input: bool logS = false 
//input: bool PSA = false 
//input: bool rotatableBonds = false { caption: Rotatable bonds }
//input: bool stereoCenters = false { caption: Stereo centers }
//input: bool moleculeCharge = false { caption: Molecule charge }
//input: bool molecularFormula = false { caption: Molecular formula }
//meta.function_family: biochem-calculator
//meta.method_info.author: Open Chem Lib Team
//meta.method_info.year: 2024
//meta.method_info.github: https://github.com/actelion/openchemlib
//meta.method_info.crux_author: RDKit's definitions, calculated by Crux
//meta.method_info.crux_github: https://github.com/rdkit/rdkit
//meta.role: hitTriageFunction,transform
//friendlyName: Chemical Properties
export async function addChemPropertiesColumns(table: DG.DataFrame, molecules: DG.Column, MW?: boolean, HBA?: boolean, HBD?: boolean, logP?: boolean, logS?: boolean, PSA?: boolean, rotatableBonds?: boolean, stereoCenters?: boolean, moleculeCharge?: boolean, molecularFormula?: boolean) : Promise<void> {
  await PackageFunctions.addChemPropertiesColumns(table, molecules, MW, HBA, HBD, logP, logS, PSA, rotatableBonds, stereoCenters, moleculeCharge, molecularFormula);
}

//name: Chemical Properties
//description: Computes chemical properties (MW HBA HBD logP etc.) for a column of molecules.
//input: column molecules { semType: Molecule }
//input: list<string> selected { optional: true }
//output: dataframe result
//meta.vectorFunc: true
export async function getProperties(molecules: DG.Column, selected?: string[]) : Promise<any> {
  return await PackageFunctions.getProperties(molecules, selected);
}

//name: Molecular Property
//description: Computes one chemical property for a column of molecules so that the platform can sort and order them by it.
//input: column molecules { semType: Molecule }
//input: string property { choices: ["MW","HBA","HBD","LogP","LogS","PSA","Rotatable bonds","Stereo centers","Molecule charge"] }
//output: column result
//meta.role: categoryOrderer
export async function molecularProperty(molecules: DG.Column, property: string) : Promise<any> {
  return await PackageFunctions.molecularProperty(molecules, property);
}

//name: Toxicity Risks
//description: Predicts toxicity risks (mutagenicity, tumorigenicity, irritating and reproductive effects) and adds them as columns.
//input: dataframe table { description: Input data table }
//input: column molecules { semType: Molecule }
//input: bool mutagenicity = true { caption: Mutagenicity }
//input: bool tumorigenicity = false { caption: Tumorigenicity }
//input: bool irritatingEffects = false { caption: Irritating effects }
//input: bool reproductiveEffects = false { caption: Reproductive effects }
//meta.role: hitTriageFunction,transform
//top-menu: Chem | Calculate | Toxicity Risks...
export async function addChemRisksColumns(table: DG.DataFrame, molecules: DG.Column, mutagenicity?: boolean, tumorigenicity?: boolean, irritatingEffects?: boolean, reproductiveEffects?: boolean) : Promise<void> {
  await PackageFunctions.addChemRisksColumns(table, molecules, mutagenicity, tumorigenicity, irritatingEffects, reproductiveEffects);
}

//name: Toxicity Risks
//description: Predicts toxicity risks (mutagenicity, tumorigenicity, irritating and reproductive effects) for a column of molecules.
//input: column molecules { semType: Molecule }
//input: list<string> risks { optional: true }
//output: dataframe result
//meta.vectorFunc: true
export async function getToxicityRisks(molecules: DG.Column, risks?: string[]) : Promise<any> {
  return await PackageFunctions.getToxicityRisks(molecules, risks);
}

//name: Toxicity Alerts
//description: Counts the alerts of RDKit's FilterCatalog Brenk and NIH sets in each molecule, a column per set. Needs the Chemical Engine Crux.
//input: dataframe table { description: Input data table }
//input: column molecules { semType: Molecule }
//input: bool brenk = true { caption: Brenk }
//input: bool nih = true { caption: NIH }
//top-menu: Chem | Calculate | Toxicity Alerts...
export async function addToxicityAlertsColumns(table: DG.DataFrame, molecules: DG.Column, brenk?: boolean, nih?: boolean) : Promise<void> {
  await PackageFunctions.addToxicityAlertsColumns(table, molecules, brenk, nih);
}

//description: Generates a hierarchical tree based on the scaffolds presented in dataset
//top-menu: Chem | Analyze | Scaffold Tree
//meta.requiresSemType: Molecule
export function addScaffoldTree() : void {
  PackageFunctions.addScaffoldTree();
}

//name: Matched Molecular Pairs Analysis
//output: viewer result
//meta.showInGallery: false
//meta.role: viewer
export function mmpViewer() : any {
  return PackageFunctions.mmpViewer();
}

//input: funccall call 
//output: widget result
//meta.role: editor
export function MMPEditor(call: DG.FuncCall) : any {
  return PackageFunctions.MMPEditor(call);
}

//name: Matched Molecular Pairs
//description: Finds pairs of molecules differing by a single fragment and relates the change to activity.
//input: dataframe table 
//input: column molecules { semType: Molecule }
//input: column_list activities { type: numerical }
//input: string_list diffTypes 
//input: string_list scalings 
//input: double fragmentCutoff = 0.4 { description: Maximum fragment size relative to core }
//input: bool runOnFilteredData { optional: true; nullable: true }
//editor: Chem:MMPEditor
//top-menu: Chem | Analyze | Matched Molecular Pairs...
//meta.requiresTableView: true
export async function mmpAnalysis(table: DG.DataFrame, molecules: DG.Column, activities: DG.ColumnList, diffTypes: any, scalings: any, fragmentCutoff: number, runOnFilteredData: boolean) : Promise<void> {
  await PackageFunctions.mmpAnalysis(table, molecules, activities, diffTypes, scalings, fragmentCutoff, runOnFilteredData);
}

//name: SAR Matrix Viewer
//description: SAR Matrix viewer
//output: viewer result
//meta.showInGallery: false
//meta.role: viewer
export function sarMatrixViewer() : any {
  return PackageFunctions.sarMatrixViewer();
}

//description: Column names available for SAR Matrix series grouping
//output: list<string> result
export function sarSeriesColumnChoices() : string[] {
  return PackageFunctions.sarSeriesColumnChoices();
}

//name: SarMatrixEditor
//input: funccall call 
//output: widget result
//meta.role: editor
export function sarMatrixEditor(call: DG.FuncCall) : any {
  return PackageFunctions.sarMatrixEditor(call);
}

//name: SAR Matrix
//description: Groups related compound series into potency-colored matrices and predicts virtual analogs.
//input: dataframe table 
//input: column molecules { semType: Molecule }
//input: column activity { type: numerical }
//input: string scaling = '-lg' { choices: ["none","lg","-lg"]; description: Activity scaling before assembly }
//input: string activityDirection = 'Auto (from scaling)' { choices: ["Auto (from scaling)","Higher is better","Lower is better"]; description: Which end of the activity is more potent (set explicitly for pre-computed pIC50/pKi) }
//input: double fragmentCutoff = 0.4 { description: Maximum fragment size relative to core }
//input: int fragmentationLevels = 3 { caption: Series levels; min: 1; max: 5; description: Nested series tiers (L1/L2/L3): 1 is a flat list, each level folds matrices one cut broader }
//input: bool predictVirtual = true 
//input: bool useMcsAnchors = false { caption: Group leftovers by MCS; description: Off leaves out the compounds no shared core could group. On searches those for a common core and adds the matrices it finds, keeping every matrix the core grouping already produced. Slower on large sets }
//input: string seriesColumn { nullable: true; caption: Series column (Optional); choices: Chem:sarSeriesColumnChoices(); description: Optional. Your own grouping: compounds sharing a value become one matrix named with that value. Leave empty to group by structure }
//input: column coreColumn { nullable: true; caption: Core; description: Optional. Column with the core of an existing R-group decomposition, used instead of fragmenting the molecules }
//input: column_list rGroupColumns { nullable: true; caption: R-groups; description: Columns with the substituent at each attachment point of the core }
//input: string matrixColumns { nullable: true; caption: Matrix columns; description: The R-group whose substituents become the matrix columns. The core and the other R-groups make up the rows }
//top-menu: Chem | Analyze | SAR Matrix...
//meta.requiresTableView: true
//editor: Chem:SarMatrixEditor
export async function sarMatrixAnalysis(table: DG.DataFrame, molecules: DG.Column, activity: DG.Column, scaling: string, activityDirection: string, fragmentCutoff: number, fragmentationLevels: number, predictVirtual: boolean, useMcsAnchors: boolean, seriesColumn: string, coreColumn: any, rGroupColumns: any, matrixColumns: string) : Promise<void> {
  await PackageFunctions.sarMatrixAnalysis(table, molecules, activity, scaling, activityDirection, fragmentCutoff, fragmentationLevels, predictVirtual, useMcsAnchors, seriesColumn, coreColumn, rGroupColumns, matrixColumns);
}

//name: Scaffold Tree Filter
//description: Scaffold Tree filter
//output: filter result
//meta.semType: Molecule
//meta.allowMultipleFiltersForColumn: false
//meta.role: filter
export function scaffoldTreeFilter() : any {
  return PackageFunctions.scaffoldTreeFilter();
}

//input: dataframe data 
//input: int ringCutoff = 10 { description: Ignore molecules with # rings > N }
//input: bool dischargeAndDeradicalize = false { description: Remove charges and radicals from scaffolds }
//output: string result
export async function getScaffoldTree(data: DG.DataFrame, ringCutoff: number, dischargeAndDeradicalize: boolean) : Promise<string> {
  return await PackageFunctions.getScaffoldTree(data, ringCutoff, dischargeAndDeradicalize);
}

//input: list<string> molecules 
//input: string molecule 
//output: list<string> result
export function removeDuplicates(molecules: string[], molecule: string) : string[] {
  return PackageFunctions.removeDuplicates(molecules, molecule);
}

//name: Demo Similarity Search
//description: Searching for most similar or diverse molecules in dataset
//meta.demoPath: Cheminformatics | Similarity & Diversity Search
export async function demoSimilarityDiversitySearch() : Promise<void> {
  await PackageFunctions.demoSimilarityDiversitySearch();
}

//name: Demo Matched Molecular Pairs
//description: Detect matched molecule pairs calculate the difference in activity values between them
//meta.demoPath: Cheminformatics | Matched Molecular Pairs
export async function demoMMPA() : Promise<void> {
  await PackageFunctions.demoMMPA();
}

//name: Demo SAR Matrix
//description: Group analog series into potency matrices and predict the analogs worth making next
//meta.demoPath: Cheminformatics | SAR Matrix
export async function demoSarMatrix() : Promise<void> {
  await PackageFunctions.demoSarMatrix();
}

//name: Demo PROTAC SAR Matrix
//description: Rank warhead, linker and E3 ligand across 2792 patent degraders whose parts are columns
//meta.demoPath: Cheminformatics | PROTAC SAR Matrix
export async function demoSarMatrixProtac() : Promise<void> {
  await PackageFunctions.demoSarMatrixProtac();
}

//name: Demo R Group Analysis
//description: R Group Analysis including R-group decomposition and  visual analysis of the obtained R-groups
//meta.demoPath: Cheminformatics | R-Group Analysis
//meta.demoSkip: GROK-14320
//meta.isDemoDashboard: true
export async function demoRgroupAnalysis() : Promise<void> {
  await PackageFunctions.demoRgroupAnalysis();
}

//name: Demo Activity Cliffs
//description: Searching similar structures with significant activity difference
//meta.demoPath: Cheminformatics | Molecule Activity Cliffs
//meta.demoSkip: GROK-14320
//meta.isDemoDashboard: true
export async function demoMoleculeActivityCliffs() : Promise<void> {
  await PackageFunctions.demoMoleculeActivityCliffs();
}

//name: Demo Chemical Space
//description: Maps the dataset to 2D plot based on similarity
//meta.demoPath: Cheminformatics | Chemical Space
//meta.demoSkip: GROK-14320
export async function demoChemicalSpace() : Promise<void> {
  await PackageFunctions.demoChemicalSpace();
}

//name: Demo Scaffold Tree
//description: Running scaffold analysis with hierarchical tree
//meta.demoPath: Cheminformatics | Scaffold Tree
export async function demoScaffold() : Promise<void> {
  await PackageFunctions.demoScaffold();
}

//name: Names To Smiles
//description: Resolves chemical names to SMILES structures and adds them as a column.
//input: dataframe data 
//input: column names 
//meta.role: transform
//top-menu: Chem | Transform | Names To Smiles...
export async function namesToSmiles(data: DG.DataFrame, names: DG.Column<any>) : Promise<void> {
  await PackageFunctions.namesToSmiles(data, names);
}

//input: string molecule { semType: Molecule }
//output: string smiles { semType: Molecule }
//meta.role: canonicalizer
export function canonicalize(molecule: string) : string {
  return PackageFunctions.canonicalize(molecule);
}

//input: string molecule { semType: Molecule }
//output: string molecularFormula
export function getMolecularFormula(molecule: string) : string {
  return PackageFunctions.getMolecularFormula(molecule);
}

//description: Checks a molecule (SMILES, SMARTS or molfile): the error messages of the chemical engine on reading it, each line starting with its time, or an empty string when it reads without an error
//input: string s 
//output: object result
export function validateMolecule(s: string) : any {
  return PackageFunctions.validateMolecule(s);
}

//description: Checks every molecule of a column (SMILES, SMARTS or molfiles) in background workers: one cell per row with the error messages of the chemical engine on reading that molecule (those of validateMolecule without their times), empty for a molecule that reads without an error. As a formula in Add New Column it is called once for the whole column
//input: column<string> molecules { semType: Molecule }
//output: column result
//meta.vectorFunc: true
export async function validateMolecules(molecules: DG.Column) : Promise<any> {
  return await PackageFunctions.validateMolecules(molecules);
}

//name: Train Chemprop
//description: Trains a Chemprop message-passing neural network model on molecular structures.
//input: dataframe df 
//input: column predictColumn 
//input: string dataset_type = 'regression' { category: General; choices: ["regression","classification"]; description: Type of dataset,e.g. classification or regression. This determines the loss function used during training. }
//input: string metric = 'rmse' { category: General; choices: ["mse","mae","rmse","bounded-mse","bounded-mae","bounded-rmse","r2","binary-mcc","multiclass-mcc","roc","prc","accuracy","f1"]; description: Metric to use during evaluation. Note:Does NOT affect loss function used during training (loss is determined by the `dataset_type` argument). }
//input: int multiclass_num_classes = 3 { category: General; description: Number of classes when running multiclass classification }
//input: int num_folds = 1 { category: General; description: Number of folds when performing cross validation }
//input: int data_seed = 0 { category: General; description: Random seed to use when splitting data into train/val/test sets. When `num_folds` > 1,the first fold uses this seed and all subsequent folds add 1 to the seed. }
//input: list split_sizes = [0.8,0.1,0.1] { category: General; description: Split proportions for train/validation/test sets }
//input: string split_type = 'random' { category: General; choices: ["random","scaffold_balanced","cv","cv_no_val","kennard_stone","kmeans","random_with_repeated_smiles"]; description: Method of splitting the data into train/val/test }
//input: string activation = 'ReLU' { category: Model; choices: ["ReLU","LeakyReLU","PReLU","tanh","SELU","ELU"]; description: Activation function }
//input: bool atom_messages = false { category: Model; description: Use messages on atoms instead of messages on bonds }
//input: bool message_bias = false { category: Model; description: Whether to add bias to linear layers }
//input: int ensemble_size = 1 { category: Model; description: Number of models in ensemble }
//input: int message_hidden_dim = 300 { category: Model; description: Dimensionality of hidden layers in MPN }
//input: int depth = 3 { category: Model; description: Number of message passing step }
//input: double dropout = 0.0 { category: Model; description: Dropout probability }
//input: int ffn_hidden_dim = 300 { category: Model; description: Hidden dim for higher-capacity FFN (defaults to hidden_size) }
//input: int ffn_num_layers = 2 { category: Model; description: Number of layers in FFN after MPN encoding }
//input: int epochs = 50 { category: Training; description: Number of epochs to run }
//input: int batch_size = 64 { category: Training; description: Batch size }
//input: double warmup_epochs = 2.0 { category: Training; description: Number of epochs during which learning rate increases linearly from init_lr to max_lr. Afterwards,learning rate decreases exponentially from max_lr to final_lr. }
//input: double init_lr = 0.001 { category: Training; description: Initial learning rate }
//input: double max_lr = 0.001 { category: Training; description: Maximum learning rate }
//input: double final_lr = 0.0001 { category: Training; description: Final learning rate }
//input: bool no_descriptor_scaling = false { category: Training; description: Turn off scaling of features }
//output: dynamic model
//meta.mlname: Chemprop
//meta.mlrole: train
//meta.mlsemtypes: Molecule
export async function trainChemprop(df: DG.DataFrame, predictColumn: DG.Column, dataset_type: string, metric: string, multiclass_num_classes: number, num_folds: number, data_seed: number, split_sizes: any, split_type: string, activation: string, atom_messages: boolean, message_bias: boolean, ensemble_size: number, message_hidden_dim: number, depth: number, dropout: number, ffn_hidden_dim: number, ffn_num_layers: number, epochs: number, batch_size: number, warmup_epochs: number, init_lr: number, max_lr: number, final_lr: number, no_descriptor_scaling: boolean) : Promise<Uint8Array> {
  return await PackageFunctions.trainChemprop(df, predictColumn, dataset_type, metric, multiclass_num_classes, num_folds, data_seed, split_sizes, split_type, activation, atom_messages, message_bias, ensemble_size, message_hidden_dim, depth, dropout, ffn_hidden_dim, ffn_num_layers, epochs, batch_size, warmup_epochs, init_lr, max_lr, final_lr, no_descriptor_scaling);
}

//name: Apply Chemprop
//description: Runs predictions on molecules using a trained Chemprop model.
//input: dataframe df 
//input: dynamic model 
//output: dataframe data_out
//meta.mlname: Chemprop
//meta.mlrole: apply
export async function applyChemprop(df: DG.DataFrame, model: Uint8Array) {
  return await PackageFunctions.applyChemprop(df, model);
}

//input: dataframe df 
//input: column predictColumn 
//output: bool result
//meta.mlname: Chemprop
//meta.mlrole: isApplicable
export async function isApplicableNN(df: DG.DataFrame, predictColumn: DG.Column) {
  return await PackageFunctions.isApplicableNN(df, predictColumn);
}

//input: dataframe df 
//input: column predictColumn 
//output: bool result
//meta.mlname: Chemprop
//meta.mlrole: isInteractive
//meta.mlupdate: false
export async function isInteractiveNN(df: DG.DataFrame, predictColumn: DG.Column) {
  return await PackageFunctions.isInteractiveNN(df, predictColumn);
}

//name: Deprotect
//description: Removes drawn protecting groups / fragments from molecules
//input: dataframe table { description: Input data table }
//input: column molecules { semType: Molecule }
//input: string fragment = 'O=C(OCC1c2ccccc2-c2ccccc21)[*:1]' { semType: Molecule }
//meta.role: transform
//top-menu: Chem | Transform | Reactions | Deprotect...
//meta.requiresTableView: true
//editor: Chem:DeprotectEditor
export async function deprotect(table: DG.DataFrame, molecules: DG.Column, fragment: string) : Promise<void> {
  await PackageFunctions.deprotect(table, molecules, fragment);
}

//name: Deprotect Editor
//input: funccall call 
//output: widget result
//meta.role: editor
export function deprotectEditor(call: DG.FuncCall) : any {
  return PackageFunctions.deprotectEditor(call);
}

//description: Beautifies the list of molecules and returns the list of beautified molecules
//input: list<string> mols 
//output: list<string> result
export async function beautifyMols(mols: string[]) : Promise<string[]> {
  return await PackageFunctions.beautifyMols(mols);
}

//description: Converts the list of molecules to V3K format using OCL
//input: list<string> mols 
//output: list<string> result
export async function convertToV3KViaOCL(mols: string[]) : Promise<string[]> {
  return await PackageFunctions.convertToV3KViaOCL(mols);
}

//name: mpo
//description: Calculates the MPO score for the column of molecules
//top-menu: Chem | Calculate | MPO Score...
//meta.requiresSemType: Molecule
export async function _mpo() : Promise<void> {
  await PackageFunctions._mpo();
}

//name: MPO Score
//description: Computes a multi-parameter optimization (MPO) desirability score from the selected property columns.
//input: dataframe df 
//input: column_list columns 
//input: string profileName { caption: Score column; description: Name of the resulting score column, e.g. "MPO <profile name>". The desirability curves come from the desirabilityTemplate tag on each scored column, not from this name }
//input: string aggregation = 'Average' { choices: ["Average","Sum","Product","Geomean","Min","Max"] }
//input: bool createDesirabilityColumns 
//input: bool createCoverageColumn { optional: true; description: Add a column counting non-empty properties per row }
//output: dataframe result { action: join(df) }
//meta.vectorFunc: true
export function mpoCalculate(df: DG.DataFrame, columns: DG.ColumnList, profileName: string, aggregation: any, createDesirabilityColumns: boolean, createCoverageColumn: boolean) : any {
  return PackageFunctions.mpoCalculate(df, columns, profileName, aggregation, createDesirabilityColumns, createCoverageColumn);
}

//description: Names of the saved MPO desirability profiles
//output: list<string> result
export async function getMpoProfileNames() : Promise<string[]> {
  return await PackageFunctions.getMpoProfileNames();
}

//description: Property names scored by an MPO desirability profile
//input: string profileName { caption: Profile; nullable: false; choices: Chem:getMpoProfileNames() }
//output: list<string> result
export async function getMpoProfileProperties(profileName: string) : Promise<string[]> {
  return await PackageFunctions.getMpoProfileProperties(profileName);
}

//name: MPO Score by Profile
//description: Scores a table against a saved MPO desirability profile, adding the score column (and, optionally, one desirability column per property).
//input: dataframe table { caption: Table; nullable: false }
//input: string profileName { caption: Profile; nullable: false; choices: Chem:getMpoProfileNames(); description: One of the profiles saved in the MPO Profiles app }
//input: string columnMapping { caption: Column mapping; description: JSON object mapping each profile property to a column of this table. Properties left out fall back to a column of the same name. }
//input: string aggregation = 'Average' { caption: Aggregation; nullable: false; choices: ["Average","Sum","Product","Geomean","Min","Max"] }
//input: bool createDesirabilityColumns { caption: Per-property columns; description: Also add one desirability column per scored property }
//output: column result
//meta.role: transform
export async function mpoScoreByProfile(table: DG.DataFrame, profileName: string, columnMapping: string, aggregation: any, createDesirabilityColumns: boolean) : Promise<any> {
  return await PackageFunctions.mpoScoreByProfile(table, profileName, columnMapping, aggregation, createDesirabilityColumns);
}

//input: dataframe df 
//input: string profileName 
//input: string aggregation 
//input: string currentProperties 
//input: bool silent 
//output: list<column> result
//meta.role: transform
export function mpoTransformFunction(df: DG.DataFrame, profileName: string, aggregation: any, currentProperties: string, silent: boolean) : any {
  return PackageFunctions.mpoTransformFunction(df, profileName, aggregation, currentProperties, silent);
}

//input: file file 
//output: view result
//meta.role: fileViewer
//meta.fileViewer: json
//meta.fileViewerCheck: Chem:checkJsonMpoProfile
export function mpoProfileEditor(file: DG.FileInfo) : any {
  return PackageFunctions.mpoProfileEditor(file);
}

//input: string content 
//output: bool result
export function checkJsonMpoProfile(content: string) {
  return PackageFunctions.checkJsonMpoProfile(content);
}

//name: Chemistry | Mixture
//input: string mixture { semType: ChemicalMixture }
//output: widget result
//meta.role: widgets,panel
//meta.domain: chem
export async function mixtureWidget(mixture: string) : Promise<any> {
  return await PackageFunctions.mixtureWidget(mixture);
}

//name: Chemistry | MixtureTree
//input: string mixture { semType: ChemicalMixture }
//output: widget result
//meta.role: widgets,panel
//meta.domain: chem
export async function mixtureTreeWidget(mixture: string) : Promise<any> {
  return await PackageFunctions.mixtureTreeWidget(mixture);
}

//name: Chemical Properties
//description: Dynamically discovers and executes tagged biochemical calculators
//top-menu: Chem | Calculate | Chemical Properties...
//meta.requiresSemType: Molecule
export async function biochemPropsWidget() : Promise<void> {
  await PackageFunctions.biochemPropsWidget();
}

//description: Saves a DesirabilityProfile JSON as an MPO profile. Returns the profile id.
//input: string profileJson 
//output: string id
export async function saveMpoProfile(profileJson: string) : Promise<string> {
  return await PackageFunctions.saveMpoProfile(profileJson);
}

//description: Grants all users access to MPO profiles and seeds every profile in the System:AppData/Chem/mpo folder - the shipped defaults plus any profiles saved there by the old file-based storage. Idempotent - safe to run repeatedly.
//output: string result
export async function seedMpoProfiles() : Promise<string> {
  return await PackageFunctions.seedMpoProfiles();
}

//name: MPO profiles
//input: string path { meta.url: true; optional: true }
//output: view result
//meta.browsePath: Chem
//meta.icon: images/mpo.png
//meta.role: app
export async function mpoProfilesApp(path?: string) : Promise<any> {
  return await PackageFunctions.mpoProfilesApp(path);
}

//name: Reaction Enumerator
//description: Forward-reaction library enumeration over building blocks and SMARTS templates.
//output: view result
//meta.browsePath: Chem | Reactions
//meta.icon: images/reaction-enumerator.png
//meta.role: app
export async function reactionEnumeratorApp() : Promise<any> {
  return await PackageFunctions.reactionEnumeratorApp();
}

//name: Reaction Sketcher
//description: Draws, edits and exports reactions and multi-step routes
//output: view result
//meta.browsePath: Chem | Reactions
//meta.icon: images/reaction-sketcher.png
//meta.role: app
export async function reactionsApp() : Promise<any> {
  return await PackageFunctions.reactionsApp();
}

//name: Sketcher
//description: Draws a molecule or a query in the Crux sketcher; the page address is a link to the drawing
//input: string smiles { optional: true; description:  }
//output: view result
//meta.browsePath: Chem
//meta.icon: images/sketcher.png
//meta.role: app
export async function sketcherApp(smiles?: string) : Promise<any> {
  return await PackageFunctions.sketcherApp(smiles);
}

//input: dynamic treeNode 
//input: view _browseView 
export async function mpoProfilesAppTreeBrowser(treeNode: any, _browseView: any) : Promise<void> {
  await PackageFunctions.mpoProfilesAppTreeBrowser(treeNode, _browseView);
}

//name: Remove Water and Salts
//description: Removes water and salts from the list of molecules
//input: dataframe table { nullable: false }
//input: column molecules { semType: Molecule; nullable: false }
//output: column result { semType: Molecule }
//top-menu: Chem | Transform | Reactions | Remove Water and Salts...
export async function removeWaterAndSaltsTopMenu(table: DG.DataFrame, molecules: DG.Column) {
  return await PackageFunctions.removeWaterAndSaltsTopMenu(table, molecules);
}

//name: Run Reaction
//description: Runs reaction based on the reaction SMARTS and list of reactants
//top-menu: Chem | Transform | Reactions | Transformation...
//meta.requiresSemType: Molecule
export async function transformationReactionsTopMenu() : Promise<void> {
  await PackageFunctions.transformationReactionsTopMenu();
}

//name: Apply Reaction
//description: Applies a one-component reaction SMARTS to each molecule in a column, returning the products.
//input: dataframe table { caption: Table; nullable: false }
//input: column molecules { semType: Molecule; caption: Molecules; nullable: false }
//input: string reaction { semType: ChemicalReaction; caption: Reaction; nullable: false; description: Reaction SMARTS with exactly one reactant }
//input: bool removeSaltsAndWater = true { caption: Desalt; description: Strip water and salts from each reactant first }
//output: column result
//meta.role: transform
export async function applyReaction(table: DG.DataFrame, molecules: DG.Column, reaction: string, removeSaltsAndWater: boolean) : Promise<any> {
  return await PackageFunctions.applyReaction(table, molecules, reaction, removeSaltsAndWater);
}

//name: To SDF
//description: Serializes a table to SDF text, using the given column as the structure record and the remaining columns as data fields.
//input: dataframe table { caption: Table; nullable: false }
//input: column molecules { semType: Molecule; caption: Molecules; nullable: false }
//input: string molBlockFormat { caption: Notation; nullable: true; choices: ["molblock","v3Kmolblock"]; description: Leave empty to keep existing molblocks as they are }
//output: string result
export async function toSdf(table: DG.DataFrame, molecules: DG.Column, molBlockFormat?: string) : Promise<string> {
  return await PackageFunctions.toSdf(table, molecules, molBlockFormat);
}

//name: Two-Component Reaction
//description: Runs a reaction between molecules from two columns
//top-menu: Chem | Transform | Reactions | Two-Component Reaction...
//meta.requiresSemType: Molecule
export async function twoComponentReactionTopMenu() : Promise<void> {
  await PackageFunctions.twoComponentReactionTopMenu();
}

//name: Transformation Reactions
//tags: app
//input: string _path { meta.url: true; optional: true }
//output: view result
//meta.browsePath: Chem | Reactions
//meta.role: app
//meta.icon: images/transformation-reactions.png
export async function transformationReactionsApp(_path?: string) : Promise<any> {
  return await PackageFunctions.transformationReactionsApp(_path);
}

//name: Two-Component Reactions
//tags: app
//input: string _path { meta.url: true; optional: true }
//output: view result
//meta.browsePath: Chem | Reactions
//meta.role: app
//meta.icon: images/two-component-reactions.png
export async function twoComponentReactionsApp(_path?: string) : Promise<any> {
  return await PackageFunctions.twoComponentReactionsApp(_path);
}

//name: Chemistry | MPO
//input: semantic_value smiles { semType: Molecule }
//output: widget result
//meta.role: widgets,panel
//meta.domain: chem
export async function mpoWidget(semValue: DG.SemanticValue) : Promise<any> {
  return await PackageFunctions.mpoWidget(semValue);
}

//description: Standardizes the dataset
//input: dataframe data { nullable: false; description: Input data table }
//input: column molecules { type: categorical; semType: Molecule; nullable: false }
//input: bool kekulization = false { description: Write the result as a Kekule SMILES instead of an aromatic one }
//input: bool normalization = true { description: Apply RDKit functional-group normalization }
//input: bool reionization = true { description: Move protons to the strongest acidic sites }
//input: bool neutralization = true { description: Neutralize formal charges where possible }
//input: bool tautomerization = false { description: Canonicalize the tautomer — slow, and opinionated }
//input: bool mainFragment = true { description: Keep only the largest fragment, dropping salts and solvents }
//output: dataframe curated { action: join(data); semType: Molecule; description: Molecules, in SMILES format }
//meta.domain: chem
//top-menu: Chem | Transform | Curate...
export async function Curate(data: DG.DataFrame, molecules: DG.Column, kekulization: boolean, normalization: boolean, reionization: boolean, neutralization: boolean, tautomerization: boolean, mainFragment: boolean) : Promise<any> {
  return await PackageFunctions.Curate(data, molecules, kekulization, normalization, reionization, neutralization, tautomerization, mainFragment);
}

//description: Generates the new dataset based on the given structure. Generated table has a column named 'mutations' with mutated structures.
//input: string molecule = 'CN1C(CC(O)C1=O)C1=CN=CC=C1' { semType: Molecule }
//input: int steps = 1 { description: Number of mutation steps }
//input: bool randomize = true { description: Randomize mutations }
//input: int maxRandomResults = 100 { description: Maximum random results to calculate }
//output: dataframe mutations { semType: Molecule }
//meta.domain: chem
//help-url: https://datagrok.ai/help/domains/chem/functions/mutate
//top-menu: Chem | Transform | Mutate...
export async function Mutate(molecule: string, steps: number, randomize: boolean, maxRandomResults: number) : Promise<any> {
  return await PackageFunctions.Mutate(molecule, steps, randomize, maxRandomResults);
}

//name: Generate Conformers
//description: Generates multiple conformers for a molecule using RDKit (in Crux mode on Crux)
//input: string molecule = 'CCCC' { semType: Molecule }
//input: int num_conformers = 50 { caption: Num conformers; description: Number of conformers to generate }
//input: bool optimize = true { description: Optimize with MMFF94 force field }
//input: double rms_threshold = 0.1 { caption: RMS threshold; description: RMS threshold for conformer pruning - LOWER for butane }
//input: int max_attempts = 5000 { caption: Max attempts; description: Maximum generation attempts }
//input: int random_seed = 42 { caption: Random seed; description: Random seed for reproducibility }
//output: dataframe conformers
//meta.domain: chem
//help-url: https://datagrok.ai/help/domains/chem/functions/conformers
//top-menu: Chem | Calculate | Generate Conformers...
export async function GenerateConformers(molecule: string, num_conformers: number, optimize: boolean, rms_threshold: number, max_attempts: number, random_seed: number) : Promise<any> {
  return await PackageFunctions.GenerateConformers(molecule, num_conformers, optimize, rms_threshold, max_attempts, random_seed);
}

//name: Chemistry | Gasteiger Partial Charges
//description: The Gasteiger partial charges, drawn as a similarity map
//input: string mol { semType: Molecule; description: Molecule, in SMILES format }
//output: widget result
//meta.domain: chem
//meta.role: panel
//help-url: https://datagrok.ai/help/domains/chem/functions/gasteiger-charges
export function gasteigerPartialChargesPanel(mol: string) : any {
  return PackageFunctions.gasteigerPartialChargesPanel(mol);
}

//name: Butina Molecules Clustering
//description: Implementation of the clustering algorithm published in: Butina JCICS 39 747-750 (1999)
//input: dataframe data { nullable: false; description: Input data table }
//input: column molecules { semType: Molecule; nullable: false; description: Molecules, in SMILES and MolBlock format }
//input: double distanceCutoff = 0.4 { min: 0; max: 1; description: Tanimoto distance cutoff for clustering (0-1) }
//output: dataframe clusters { action: join(data); description: Clusters }
//meta.domain: chem
//meta.vectorFunc: true
//help-url: https://datagrok.ai/help/domains/chem/functions/butina-cluster
//top-menu: Chem | Analyze | Butina Cluster...
export async function ButinaMoleculesClustering(data: DG.DataFrame, molecules: DG.Column, distanceCutoff: number) : Promise<any> {
  return await PackageFunctions.ButinaMoleculesClustering(data, molecules, distanceCutoff);
}

//name: inchiToMol
//input: string id 
//output: string smiles { semType: Molecule }
//meta.role: converter
//meta.inputRegexp: (InChI\=.+)
export async function InchiToMol(id: string) : Promise<string> {
  return await PackageFunctions.InchiToMol(id);
}

//name: Calculate logP
//description: Calculates the octanol-water partition coefficient (logP) using RDKit's Crippen method.
//input: dataframe table 
//input: column molecules { semType: Molecule }
//output: dataframe result { action: join(table) }
//meta.function_family: biochem-calculator
//meta.timeout: 900000
//meta.role: transform
//meta.method_info.author: RDKit Team
//meta.method_info.year: 2024
//meta.method_info.package: rdkit-base
//meta.method_info.github: https://github.com/rdkit/rdkit
//meta.method_info.crux_author: RDKit's Crippen logP, calculated by Crux
//meta.method_info.crux_github: https://github.com/rdkit/rdkit
export async function CalculateLogP(table: DG.DataFrame, molecules: DG.Column) : Promise<any> {
  return await PackageFunctions.CalculateLogP(table, molecules);
}

//name: Murcko Scaffolds
//description: Generation of Murcko scaffolds from a molecule
//input: dataframe data { nullable: false; description: Input data table }
//input: column smiles { type: categorical; semType: Molecule; nullable: false; description: Molecules, in SMILES format }
//output: dataframe scaffolds { action: join(data); semType: Molecule; description: Murcko scaffolds, in SMILES format }
//meta.domain: chem
//help-url: https://datagrok.ai/help/domains/chem/functions/murcko-scaffolds
export async function MurckoScaffolds(data: DG.DataFrame, smiles: DG.Column) : Promise<any> {
  return await PackageFunctions.MurckoScaffolds(data, smiles);
}

//name: Filter by Catalogs
//description: Finds undesireable molecules based on various criteria
//input: dataframe data { description: Input data table }
//input: column smiles { type: categorical; semType: Molecule; description: Molecules in SMILES format }
//input: string catalog = 'BRENK' { choices: ["BRENK","NIH","PAINS_A","PAINS_B","PAINS_C","ZINC"] }
//output: dataframe filter { action: join(data); description: Column with filter matches }
//meta.domain: chem
//help-url: https://datagrok.ai/help/domains/chem/functions/filter-catalogs
export async function FilterByCatalogs(data: DG.DataFrame, smiles: DG.Column, catalog: string) : Promise<any> {
  return await PackageFunctions.FilterByCatalogs(data, smiles, catalog);
}
