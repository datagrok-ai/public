import * as DG from 'datagrok-api/dg';

/** A value as a card shows it: the column's formatted text (its format tag applies), its lines joined with ", ". */
export function valueText(column: DG.Column, row: number): string {
  return column.getString(row).replace(/\n/g, ', ');
}

/** The text colour ('#rrggbb') the column's colour coding gives `row`; null without colour coding, and for white, which
 * would not show on a card: the caller's default colour applies. Colour codings are made for cell backgrounds, so a
 * colour too light to read as text on white is darkened, keeping its hue. */
export function valueColor(column: DG.Column, row: number): string | null {
  if (column.meta.colors.getType() === DG.COLOR_CODING_TYPE.OFF)
    return null;
  const color = column.meta.colors.getColor(row) & 0xFFFFFF;
  return color === 0xFFFFFF ? null : DG.Color.toHtml(readableOnWhite(color));
}

/** WCAG's minimum contrast for body text. */
const MIN_CONTRAST = 4.5;

export function readableOnWhite(rgb: number): number {
  let [r, g, b] = [(rgb >> 16) & 0xFF, (rgb >> 8) & 0xFF, rgb & 0xFF];
  while (contrastOnWhite(r, g, b) < MIN_CONTRAST) {
    r = Math.floor(r * 0.9);
    g = Math.floor(g * 0.9);
    b = Math.floor(b * 0.9);
  }
  return (r << 16) | (g << 8) | b;
}

function contrastOnWhite(r: number, g: number, b: number): number {
  const linear = (c: number) => {
    const s = c / 255;
    return s <= 0.03928 ? s / 12.92 : Math.pow((s + 0.055) / 1.055, 2.4);
  };
  const luminance = 0.2126 * linear(r) + 0.7152 * linear(g) + 0.0722 * linear(b);
  return 1.05 / (luminance + 0.05);
}
