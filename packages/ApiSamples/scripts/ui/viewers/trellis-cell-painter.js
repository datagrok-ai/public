//api: DG.JsViewer.createTrellisCellPainter, DG.TrellisCellPainter, DG.TrellisCell
// A JS viewer that paints its own trellis cells. When a trellis plot paints its cells,
// each cell is a bar of its mean value, the selected share of its rows in orange at the foot; a click on a bar selects the cell's rows above the mean.

class MeanBarViewer extends DG.JsViewer {
  constructor() {
    super();
    this.valueColumnName = this.column('value');
  }

  createTrellisCellPainter() {
    const viewer = this;
    let col = null;
    let max = 1;
    const mean = (rows, shown) => {
      let sum = 0, n = 0;
      for (const row of rows)
        if (shown.get(row)) {
          sum += col.get(row);
          n++;
        }
      return n === 0 ? null : sum / n;
    };
    return {
      prepare(df, shown) {
        col = df.col(viewer.valueColumnName) ?? Array.from(df.columns.numerical)[0];
        max = col.stats.max || 1;
      },
      paint(g, {rect: r, rows, shown, selected}) {
        let sum = 0, n = 0, s = 0;
        for (const row of rows)
          if (shown.get(row)) {
            sum += col.get(row);
            n++;
            if (selected.get(row))
              s++;
          }
        if (n === 0)
          return;
        const h = r.height * sum / n / max, hs = h * s / n;
        g.fillStyle = '#2083d5';
        g.fillRect(r.x, r.y + r.height - h, r.width, h);
        g.fillStyle = '#ff8c00';
        g.fillRect(r.x, r.y + r.height - hs, r.width, hs);
      },
      hitTest({rows, shown}, p) {
        const m = mean(rows, shown);
        return m === null ? null : {part: 0, has: (row) => shown.get(row) && col.get(row) > m, info: {[`mean ${col.name}`]: m.toFixed(2)}};
      },
      // the trellis frames the hovered cell; this outlines its bar
      paintHit(g, {rect: r, rows, shown}) {
        const h = r.height * mean(rows, shown) / max;
        g.strokeStyle = '#000';
        g.strokeRect(r.x, r.y + r.height - h, r.width, h);
      },
    };
  }
}

grok.shell.registerViewer('Mean bar', 'Paints the mean of a column', () => new MeanBarViewer());

const n = 5000;
const df = DG.DataFrame.fromColumns([
  DG.Column.fromList('string', 'x', Array.from({length: n}, (_, i) => `x${i % 25}`)),
  DG.Column.fromList('string', 'y', Array.from({length: n}, (_, i) => `y${Math.floor(i / 25) % 20}`)),
  DG.Column.fromList('double', 'value', Array.from({length: n}, () => Math.random() * 100)),
]);
const tv = grok.shell.addTableView(df);
// Paint Cells paints the cells even where inner viewers would fit; without it, only a trellis of too many cells is painted.
tv.addViewer(DG.VIEWER.TRELLIS_PLOT, {xColumnNames: ['x'], yColumnNames: ['y'], viewerType: 'Mean bar', paintCells: true});
