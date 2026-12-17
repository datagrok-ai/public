// import * as grok from 'datagrok-api/grok';
// import * as DG from 'datagrok-api/dg';

import {category, expect, test} from '@datagrok-libraries/test/src/test';
import {
  intToHtmlA, intToHtml,
  intToRgba, intToRgb,
  htmlToInt, htmlToIntA,
  categoryColors, categorySlots, slotsAfter, paletteHue, setCategoryColors, copyColorCoding,
  REFERENCE_COLOR, MUTED_COLOR,
} from '@datagrok-libraries/utils/src/color';
import * as DG from 'datagrok-api/dg';

category('Utils: color', () => {
  const data: { [testName: string]: { src: any, tgt: any, to: (src: any) => any } } = {
    intToHex: {src: 0x00bfff, tgt: '#00bfff', to: intToHtml},
    intToHexA: {src: 0x3300bfff, tgt: '#00bfff33', to: intToHtmlA},
    intToRgb: {src: 0x00bfff, tgt: 'rgb(0, 191, 255)', to: intToRgb},
    intToRgbA: {src: 0x3300bfff, tgt: `rgba(0, 191, 255, ${0x33 / 255})`, to: intToRgba},
    htmlToInt: {src: '#00bfff', tgt: 0x00bfff, to: htmlToInt},
    htmlToIntA: {src: '#00bfff33', tgt: 0x3300bfff, to: htmlToIntA},
  };

  for (const [testName, testCfg] of Object.entries(data)) {
    test(testName, async () => {
      const res = testCfg.to(testCfg.src);
      expect(testCfg.tgt, res);
    });
  }
  
  test('DG.toHtml', async () => {
    const res = DG.Color.toHtml(10);
    expect("#00000a", res);
  });

  test('categoryColors', async () => {
    const colors = categoryColors(['B', 'Placebo', 'A', 'Screen fail'],
      {reference: ['Placebo'], muted: ['Screen fail']});
    expect(JSON.stringify(Object.keys(colors)), JSON.stringify(['B', 'Placebo', 'A', 'Screen fail']));
    expect(colors['Placebo'], REFERENCE_COLOR);
    expect(colors['Screen fail'], MUTED_COLOR);
    expect(colors['A'], paletteHue(0));
    expect(colors['B'], paletteHue(1));
    expect(categoryColors(['A', 'B'], {own: {B: '#123456'}})['B'], '#123456');
    expect(categoryColors(['A', 'B'], {slots: {B: 0}})['A'], paletteHue(1));
    expect(categoryColors(['A'], {own: JSON.parse('{"A": null}')})['A'], paletteHue(0));
    expect(categoryColors(['toString'])['toString'], paletteHue(0));
  });

  test('paletteHue skips greys', async () => {
    for (let k = 0; k < DG.Color.categoricalPalette.length; k++) {
      const c = DG.Color.fromHtml(paletteHue(k));
      const rgb = [DG.Color.r(c), DG.Color.g(c), DG.Color.b(c)];
      expect(Math.max(...rgb) - Math.min(...rgb) >= 24, true);
    }
  });

  test('categorySlots and slotsAfter', async () => {
    expect(JSON.stringify(categorySlots(['B', 'A', 'C'], {C: 0, x: 5})), JSON.stringify({C: 0, A: 1, B: 2}));
    expect(JSON.stringify(categorySlots(['A'], {A: -1})), JSON.stringify({A: 0}));
    expect(JSON.stringify(categorySlots(['30 mg/kg', '10 mg/kg', '3 mg/kg'])),
      JSON.stringify({'3 mg/kg': 0, '10 mg/kg': 1, '30 mg/kg': 2}));
    expect(JSON.stringify(slotsAfter({A: 0, B: 1}, ['A', 'B'], ['A', 'B2'])), JSON.stringify({A: 0, B2: 1}));
    expect(JSON.stringify(slotsAfter({A: 0, B: 1}, ['A', 'B'], ['B'])), JSON.stringify({B: 1}));
    expect(JSON.stringify(slotsAfter({A: 0}, ['A'], [])), JSON.stringify({A: 0}));
  });

  test('setCategoryColors', async () => {
    const col = DG.Column.fromStrings('arm', ['A', 'B', 'C']);
    setCategoryColors(col, {A: '#ff0000'});
    expect(col.getTag(DG.TAGS.COLOR_CODING_CATEGORICAL), JSON.stringify({A: '#ff0000'}));
    const shown = DG.Color.toHtml(DG.Color.getCategoryColor(col, 'B'));
    setCategoryColors(col, {C: '#00ff00'});
    const map = JSON.parse(col.getTag(DG.TAGS.COLOR_CODING_CATEGORICAL));
    expect(map['A'], '#ff0000');
    expect(map['B'], shown);
    expect(map['C'], '#00ff00');
    const kept = DG.Column.fromStrings('arm', ['A', 'B']);
    kept.meta.colors.setCategorical({Z: '#0000ff'});
    setCategoryColors(kept, {A: '#ff0000'});
    expect(JSON.parse(kept.getTag(DG.TAGS.COLOR_CODING_CATEGORICAL))['Z'], '#0000ff');
    const rules = DG.Column.fromStrings('arm', ['Drug A', 'Drug B']);
    rules.meta.colors.setCategorical({Drug: '#0000ff'}, {fallbackColor: '#cccccc', matchType: 'contains'});
    setCategoryColors(rules, {'Drug A': '#ff0000'});
    expect(rules.getTag(DG.TAGS.COLOR_CODING_CATEGORICAL), JSON.stringify({Drug: '#0000ff'}));
    rules.meta.colors.setDisabled();
    setCategoryColors(rules, {'Drug A': '#ff0000'});
    expect(rules.getTag(DG.TAGS.COLOR_CODING_CATEGORICAL), JSON.stringify({'Drug A': '#ff0000'}));
    expect(rules.tags.has(DG.TAGS.COLOR_CODING_MATCH_TYPE), false);
    const ints = DG.Column.fromInt32Array('n', new Int32Array([1, 2]));
    setCategoryColors(ints, {'1': '#ff0000'});
    expect(ints.meta.colors.getType(), DG.COLOR_CODING_TYPE.OFF);
  });

  test('copyColorCoding', async () => {
    const from = DG.Column.fromFloat32Array('x', new Float32Array([1, 2]));
    from.meta.colors.setLinear([DG.Color.fromHtml('#0000ff'), DG.Color.fromHtml('#ff0000')]);
    const to = DG.Column.fromFloat32Array('y', new Float32Array([3, 4]));
    to.meta.colors.setCategorical({'3': '#ff0000'});
    copyColorCoding(from, to);
    expect(to.meta.colors.getType(), DG.COLOR_CODING_TYPE.LINEAR);
    expect(to.getTag(DG.TAGS.COLOR_CODING_LINEAR), from.getTag(DG.TAGS.COLOR_CODING_LINEAR));
    expect(to.tags.has(DG.TAGS.COLOR_CODING_CATEGORICAL), false);
    copyColorCoding(to, to);
    expect(to.getTag(DG.TAGS.COLOR_CODING_LINEAR), from.getTag(DG.TAGS.COLOR_CODING_LINEAR));
  });
});
