import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';

import {SEMTYPE} from '../utils/proteomics-types';
import {focusProtein} from '../panels/protein-focus';
import {
  log2TransformColumns,
  copyAsLog2Columns,
  addPrimaryColumnIfNeeded,
  detectLog2Status,
  detectDelimiter,
  autoSuggestProteinIdColumn,
  autoSuggestIntensityColumns,
  autoSuggestGeneNameColumn,
} from './shared-utils';
import {resolveGeneLabels} from '../utils/gene-label-resolver';
import {BoolInput, Form} from '@datagrok-libraries/u2';
import {columnInput, columnsInput} from '@datagrok-libraries/u2/src/dg';
import {showU2Dialog} from '../utils/u2-dialog';
import '../../css/proteomics.css';

/** Opens a file picker and shows the column mapping dialog for generic matrix import. */
export function showGenericImportDialog(): void {
  DG.Utils.openFile({
    accept: '.csv,.tsv,.txt',
    open: (file: File) => {
      const reader = new FileReader();
      reader.onload = () => {
        try {
          const text = reader.result as string;
          const delimiter = detectDelimiter(text);
          const df = DG.DataFrame.fromCsv(text, {delimiter});
          showMappingDialog(df, file.name);
        } catch (e: any) {
          grok.shell.error('Failed to parse file: ' + e.message);
        }
      };
      reader.readAsText(file);
    },
  });
}

/** Shows the column mapping dialog for a parsed DataFrame.
 * @param df - Parsed DataFrame from the imported file
 * @param fileName - Original file name for naming the output DataFrame */
function showMappingDialog(df: DG.DataFrame, fileName: string): void {
  // Auto-suggest columns
  const suggestedProtein = autoSuggestProteinIdColumn(df);
  const suggestedGene = autoSuggestGeneNameColumn(df);
  const suggestedIntensityNames = autoSuggestIntensityColumns(df);

  const isString = (c: DG.Column) => c.type === DG.COLUMN_TYPE.STRING;

  // Protein ID input -- string columns only
  const proteinIdInput = columnInput('Protein ID', df, {filter: isString});
  proteinIdInput.value.value = suggestedProtein?.name ?? null;

  // Gene Name input -- optional, string columns only
  const geneNameInput = columnInput('Gene Name (optional)', df, {filter: isString});
  geneNameInput.value.value = suggestedGene?.name ?? null;

  // Intensity columns multi-select — show all numeric columns, pre-select keyword matches
  const isNumeric = (c: DG.Column) =>
    c.type === DG.COLUMN_TYPE.FLOAT || c.type === DG.COLUMN_TYPE.INT || c.type === DG.COLUMN_TYPE.BIG_INT;
  const intensityColsInput = columnsInput('Intensity Columns', df, {
    filter: isNumeric,
    value: suggestedIntensityNames.filter((n) => df.col(n) != null),
  });

  // Log2 detection on initial intensity columns
  const initialDetection = detectLog2Status(df, suggestedIntensityNames);

  // Log2 toggle -- ON means "needs transform" (raw intensities)
  const log2Toggle = new BoolInput({label: 'Log2 Transform', value: !initialDetection.isLog2});

  // Hint label for log2 detection message
  const hintDiv = ui.divText(initialDetection.message, 'proteomics-de-hint');

  const previewContainer = ui.div([], 'proteomics-import-preview');
  const previewMessage = (text: string) => ui.divText(text, 'proteomics-import-preview-message');

  /** Updates the preview grid with currently selected columns. */
  function updatePreview(proteinName: string | null, geneName: string | null, intensityNames: string[]): void {
    const selectedNames: string[] = [];
    if (proteinName) selectedNames.push(proteinName);
    if (geneName) selectedNames.push(geneName);
    selectedNames.push(...intensityNames);

    ui.empty(previewContainer);
    if (selectedNames.length === 0) {
      previewContainer.appendChild(previewMessage('Select columns to preview'));
      return;
    }

    try {
      const mask = DG.BitSet.create(df.rowCount, (i) => i < 5);
      const previewDf = df.clone(mask, selectedNames);
      const grid = DG.Viewer.grid(previewDf);
      grid.root.classList.add('proteomics-import-preview-grid');
      previewContainer.appendChild(
        ui.divText(`Preview: ${selectedNames.length} columns, 5 rows`, 'proteomics-import-preview-caption'));
      previewContainer.appendChild(grid.root);
    } catch {
      previewContainer.appendChild(previewMessage('Unable to generate preview'));
    }
  }

  /** Updates log2 detection hint based on current intensity columns. */
  function updateLog2Detection(names: string[]): void {
    if (names.length === 0) {
      hintDiv.textContent = 'Select intensity columns';
      return;
    }
    const detection = detectLog2Status(df, names);
    hintDiv.textContent = detection.message;
    log2Toggle.value.value = !detection.isLog2;
  }

  const form = new Form()
    .add(proteinIdInput)
    .add(geneNameInput)
    .add(intensityColsInput)
    .add(log2Toggle)
    .addElement(hintDiv)
    .addElement(previewContainer);

  // Re-runs on any column pick. Only an intensity change re-detects log2 — a protein or
  // gene pick must not reset a Log2 Transform choice the user made.
  let lastIntensity: readonly string[] | null = null;
  form.effect(() => {
    const intensityNames = intensityColsInput.value.value;
    if (lastIntensity !== null && intensityNames !== lastIntensity)
      updateLog2Detection([...intensityNames]);
    lastIntensity = intensityNames;
    updatePreview(proteinIdInput.value.value, geneNameInput.value.value, [...intensityNames]);
  });

  // Validation answers synchronously so a refused pick keeps the dialog open (an async
  // handler's Promise is never `false`); the import itself runs after.
  showU2Dialog('Import Generic Matrix', 'importGenericMatrix', form, () => {
    const proteinName = proteinIdInput.value.peek();
    const proteinCol = proteinName ? df.col(proteinName) : null;
    if (!proteinCol) {
      grok.shell.warning('Please select a Protein ID column');
      return false;
    }

    const intensityNames = [...intensityColsInput.value.peek()];
    if (intensityNames.length === 0) {
      grok.shell.warning('Please select at least one intensity column');
      return false;
    }

    importMapped(proteinCol, intensityNames).catch((e) => grok.shell.error(`Import failed: ${e?.message ?? e}`));
    return true;
  });

  async function importMapped(proteinCol: DG.Column, intensityNames: string[]): Promise<void> {
    // Assign semantic types
    proteinCol.semType = SEMTYPE.PROTEIN_ID;

    const geneName = geneNameInput.value.peek();
    const geneCol = geneName ? df.col(geneName) : null;
    if (geneCol)
      geneCol.semType = SEMTYPE.GENE_SYMBOL;

    // Log2 transform or copy
    if (log2Toggle.value.peek())
      log2TransformColumns(df, intensityNames);
    else
      copyAsLog2Columns(df, intensityNames);

    // Primary columns (splits semicolon-delimited values)
    addPrimaryColumnIfNeeded(df, proteinCol.name, 'Primary Protein ID', SEMTYPE.PROTEIN_ID);
    if (geneCol)
      addPrimaryColumnIfNeeded(df, geneCol.name, 'Primary Gene Name', SEMTYPE.GENE_SYMBOL);

    // Source tag
    df.setTag('proteomics.source', 'generic');

    await resolveGeneLabels(df);

    // Name from file
    df.name = fileName.replace(/\.[^.]+$/, '');

    // Open in table view
    grok.shell.addTableView(df);
    grok.shell.info(`Imported ${df.rowCount} proteins from ${fileName}`);
    focusProtein(df);
  }
}
