import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';

/** The part of the chemistry engine's molecule (RDKit.js's shape, which Chem's engines share) used here. */
interface EngineMol {
  has_coords(): number;
  set_new_coords(useCoordGen?: boolean): boolean;
  generate_aligned_coords(template: EngineMol, details: string): string;
  get_molblock(): string;
  delete(): void;
}

interface EngineModule {
  get_mol(molecule: string): EngineMol | null;
  get_qmol(query: string): EngineMol | null;
}

/** Every element drawn black. */
const BLACK_ATOMS = Object.fromEntries(Array.from({length: 119}, (_, atomicNumber) => [atomicNumber, [0, 0, 0]]));
/** Chem's bond width (`bondLineWidth`, in pixels of the drawing whatever its size). */
const BOND_WIDTH = 0.7;

export const NO_CHEM_WARNING = 'Structures need the Chem package';
/** What an empty structure box says without Chem, small and grey. */
const NO_CHEM_NOTE = 'Needs the Chem package';
const NO_CHEM_NOTE_SIZE = 11;
let warnedNoChem = false;

/** `load`'s result, loaded once it succeeds: a failure is not kept, the next call loads again. */
export function keptOnSuccess<T>(load: () => Promise<T>): () => Promise<T> {
  let kept: Promise<T> | null = null;
  return () => {
    const loading = kept ??= load();
    loading.catch(() => {
      if (kept === loading)
        kept = null;
    });
    return loading;
  };
}

/** Chem's engine module: Chem 2.1.0 and later have `getChemModule`. */
const chemModule = keptOnSuccess<EngineModule>(() => grok.functions.call('Chem:getChemModule'));

/** The tags naming a molecule column's scaffold column, as Chem reads them: the one its Rendering panel's "Scaffold
 * column" sets, then the one set before it. */
export const SCAFFOLD_COLUMN_TAGS = ['%scaffold-col', 'scaffold-col'];

/** The column whose value in a row is the template that row's structure is aligned to, as the platform's grid aligns
 * it: the scaffold column `structures` names. */
export function scaffoldColumn(structures: DG.Column): DG.Column | null {
  const name = SCAFFOLD_COLUMN_TAGS.map((tag) => structures.getTag(tag)).find((value) => value) ??
    structures.temp[SCAFFOLD_COLUMN_TAGS[1]];
  return name ? structures.dataFrame.col(name) : null;
}

/** `molecule` (SMILES, molblock, ...) as a molblock to draw, laid out on `scaffold` when one is given (its matching
 * part placed as in the scaffold); null when the chemistry engine cannot read the molecule, or there is none (no Chem,
 * or one older than 2.1.0): the molecule is then drawn as it is. */
export async function structureMolblock(molecule: string, scaffold: string | null): Promise<string | null> {
  const engine = await chemModule().catch(() => null);
  if (engine === null)
    return null;
  const mol = read(() => engine.get_mol(molecule));
  if (mol === null)
    return null;
  // a query, as the platform's grid reads a scaffold, so its R groups (`[*:1]`) match any substituent or none
  const template = scaffold ? read(() => engine.get_qmol(scaffold)) : null;
  try {
    if (template !== null) {
      if (!template.has_coords())
        template.set_new_coords(true);
      mol.generate_aligned_coords(template, JSON.stringify(
        {useCoordGen: true, allowRGroups: true, acceptFailure: true, alignOnly: mol.has_coords() > 0}));
    } else if (!mol.has_coords())
      mol.set_new_coords(true);
    return mol.get_molblock();
  } finally {
    mol.delete();
    template?.delete();
  }
}

/** Draws `molecule` by the platform's chemistry renderer (Chem's, by its settings) on `canvas`, resized to
 * `width` × `height` device pixels. With `fit`, a small molecule fills the box instead of keeping the renderer's
 * fixed bond length. A picture drawn `lineScale` times finer than the screen gets bonds that many times wider, to read
 * as the screen's at the same size. False without Chem: the canvas is left a box of that size saying so, and the user
 * is told once a session. */
export async function drawStructure(canvas: HTMLCanvasElement, molecule: string, width: number, height: number,
  blackAndWhite: boolean, fit = false, lineScale = 1): Promise<boolean> {
  // Chem draws at its size times the device pixel ratio
  const ratio = window.devicePixelRatio;
  const [w, h] = [Math.max(1, Math.round(width / ratio)), Math.max(1, Math.round(height / ratio))];
  try {
    await grok.functions.call('Chem:canvasMol', {
      x: 0, y: 0, w, h, canvas, molString: molecule, scaffoldMolString: '',
      options: {normalizeDepiction: true, straightenDepiction: true},
      renderingOptions: {...lineScale === 1 ? {} : {bondLineWidth: BOND_WIDTH * lineScale},
        ...blackAndWhite ? {atomColourPalette: BLACK_ATOMS} : {}, ...fit ? {fixedScale: null} : {}},
    });
    return true;
  } catch {
    canvas.width = Math.round(w * ratio);
    canvas.height = Math.round(h * ratio);
    canvas.style.width = `${w}px`;
    canvas.style.height = `${h}px`;
    noteNoChem(canvas, w, h, ratio);
    if (!warnedNoChem)
      grok.shell.warning(NO_CHEM_WARNING);
    warnedNoChem = true;
    return false;
  }
}

/** Writes in the middle of the `width` × `height` box, quietly (small, in the light text colour), why it holds no
 * structure, a word per line where a line is too narrow. */
function noteNoChem(canvas: HTMLCanvasElement, width: number, height: number, ratio: number): void {
  const context = canvas.getContext('2d')!;
  const root = getComputedStyle(document.documentElement);
  context.scale(ratio, ratio);
  context.font = `${NO_CHEM_NOTE_SIZE}px ${root.getPropertyValue('--dg-font-family')}`;
  context.fillStyle = root.getPropertyValue('--text-color-light');
  context.textAlign = 'center';
  context.textBaseline = 'middle';
  const lines: string[] = [];
  for (const word of NO_CHEM_NOTE.split(' ')) {
    const last = lines.at(-1);
    if (last !== undefined && context.measureText(`${last} ${word}`).width <= width)
      lines[lines.length - 1] = `${last} ${word}`;
    else
      lines.push(word);
  }
  const lineHeight = NO_CHEM_NOTE_SIZE * 1.4;
  lines.forEach((line, i) =>
    context.fillText(line, width / 2, height / 2 + (i - (lines.length - 1) / 2) * lineHeight));
}

/** The engine's molecule, or null where it reads none (it returns null or throws, by engine). */
function read(parse: () => EngineMol | null): EngineMol | null {
  try {
    return parse();
  } catch {
    return null;
  }
}
