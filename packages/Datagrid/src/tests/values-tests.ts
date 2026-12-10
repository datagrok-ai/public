import * as DG from 'datagrok-api/dg';
import {category, expect, test} from '@datagrok-libraries/test/src/test';
import {readableOnWhite, valueColor} from '../cards/values';

const channels = (rgb: number) => [(rgb >> 16) & 0xFF, (rgb >> 8) & 0xFF, rgb & 0xFF];

category('Values', () => {
  test('a colour that reads on white is kept', async () => {
    for (const color of [0x000000, 0x3c3cff, 0xd62728, 0x1f77b4])
      expect(readableOnWhite(color), color, DG.Color.toHtml(color));
  });

  test('a colour too light to read is darkened, its hue kept', async () => {
    for (const color of [0xffff00, 0xdcdcff, 0xffd8d8, 0x9fe39f]) {
      const dark = readableOnWhite(color);
      expect(dark !== color, true, `${DG.Color.toHtml(color)} darkened`);
      const [r, g, b] = channels(color);
      const [dr, dg, db] = channels(dark);
      const largest = Math.max(r, g, b);
      // channels scale by one factor, so their ratios (the hue) stay within a rounding step
      for (const [c, d] of [[r, dr], [g, dg], [b, db]]) {
        expect(Math.abs(c / largest - d / Math.max(dr, dg, db)) < 0.05, true,
          `${DG.Color.toHtml(color)} → ${DG.Color.toHtml(dark)}`);
      }
    }
  });

  test('a light colour coding is shown darker on a card; a dark one as it is', async () => {
    const df = DG.DataFrame.fromColumns([DG.Column.fromFloat32Array('x', new Float32Array([0, 1]))]);
    const x = df.col('x')!;
    x.meta.colors.setLinear([DG.Color.fromHtml('#ffffe0'), DG.Color.fromHtml('#e0f0ff')]);
    for (const row of [0, 1]) {
      const raw = x.meta.colors.getColor(row) & 0xFFFFFF;
      expect(valueColor(x, row) !== DG.Color.toHtml(raw), true, `${DG.Color.toHtml(raw)} is darkened`);
    }
    x.meta.colors.setLinear([DG.Color.fromHtml('#000080'), DG.Color.fromHtml('#800000')]);
    expect(valueColor(x, 0), DG.Color.toHtml(x.meta.colors.getColor(0) & 0xFFFFFF));
  });
});
