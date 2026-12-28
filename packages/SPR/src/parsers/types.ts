/** Layout metadata for a single cycle (from XLSX layout file). */
export interface LayoutMetadata {
  /**
   * Analyte concentration in **MOLAR (M)** — the canonical unit for the
   * long-format DF `Concentration` column and the wide-DF concentration tags.
   *
   * Biacore X100 layout XLSX files do NOT store concentration in molar:
   *  - **MCK** layouts hold a bare column-D number with no unit cell; for the
   *    small-molecule X100 workflow these are **nanomolar (nM)** (e.g. a
   *    `128 / 25.6 / 5.12 / 1.024 / 0.1024` 5× nM titration series).
   *  - **SCK** layouts state the unit explicitly in the header cell
   *    (`Conc (n) (µM)` etc.).
   *
   * `readLayoutXlsx` converts every layout value to molar at the parse
   * boundary (`parseMckLayout` assumes nM; `parseSckLayout` reads the unit
   * token from the header), so all downstream consumers always see molar and
   * never re-scale. `0` (buffer blank) and `NaN` (unparseable cell) pass
   * through unscaled — the `concCol.init` null-routing in
   * `mergeLayoutMetadata` depends on NaN staying NaN.
   */
  concentration: number;
  analyte: string;
  /**
   * Single-cycle kinetics: the molar concentration of each of the cycle's injections, in order;
   * `concentration` is then the highest of them (0 for a buffer blank).
   */
  steps?: number[];
}
