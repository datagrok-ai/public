import * as DG from 'datagrok-api/dg';
import * as grok from 'datagrok-api/grok';
import {category, expect, settled, test} from '@datagrok-libraries/test/src/test';
import {df, uniqueName, until, withTableView} from '../helpers';

// 30 x 30 categories, 2 rows each.
function cellsDf(): DG.DataFrame {
  const n = 1800;
  return df([
    ['x', DG.COLUMN_TYPE.STRING, Array.from({length: n}, (_, i) => `x${i % 30}`)],
    ['y', DG.COLUMN_TYPE.STRING, Array.from({length: n}, (_, i) => `y${Math.floor(i / 30) % 30}`)],
  ]);
}

category('AI: Viewers: Trellis cell painter', () => {
  test('a JS viewer paints the trellis cells, and a click on the part its hitTest names selects that part\'s rows', async () => {
    let last: {r: DG.Rect, first: number, canvas: HTMLCanvasElement} | null = null;
    let painted = 0;
    let prepared = 0;
    let wrapped = true;

    class PaintingViewer extends DG.JsViewer {
      createTrellisCellPainter(): DG.TrellisCellPainter {
        return {
          prepare: (data, shown) => {
            prepared++;
            wrapped &&= data instanceof DG.DataFrame && shown instanceof DG.BitSet;
          },
          paint: (g, {rect: r, rows, shown, selected}) => {
            wrapped &&= rows instanceof Int32Array && shown instanceof DG.BitSet && selected instanceof DG.BitSet;
            last = {r, first: rows[0], canvas: g.canvas};
            painted++;
            g.fillRect(r.x, r.y, r.width, r.height);
          },
          hitTest: ({rows}) => ({part: 0, has: (row) => row === rows[0], info: {first: `${rows[0]}`}}),
        };
      }
    }

    const name = uniqueName('Trellis painting viewer');
    grok.shell.registerViewer(name, 'Paints its trellis cells', () => new PaintingViewer());
    await withTableView(cellsDf(), async (tv) => {
      // Paint Cells paints the cells in view even where inner viewers would fit
      const v = tv.addViewer(DG.VIEWER.TRELLIS_PLOT, {xColumnNames: ['x'], yColumnNames: ['y'], viewerType: name, paintCells: true});
      await until(() => painted >= 25);
      await settled(v);
      expect(prepared > 0, true);
      expect(wrapped, true);

      const cell = last!;
      const box = cell.canvas.getBoundingClientRect();
      const x = box.left + cell.r.x + cell.r.width / 2;
      const y = box.top + cell.r.y + cell.r.height / 2;
      document.elementFromPoint(x, y)!.dispatchEvent(new MouseEvent('click', {clientX: x, clientY: y, bubbles: true}));
      await until(() => tv.dataFrame.selection.trueCount === 1);
      expect(tv.dataFrame.selection.get(cell.first), true);
    });
  }, {timeout: 60000});
}, {owner: 'agolovko@datagrok.ai'});
