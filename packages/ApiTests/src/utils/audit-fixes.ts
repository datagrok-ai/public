import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';

import {category, expect, expectArray, test, waitUntil} from '@datagrok-libraries/test/src/test';

// Regressions for the defects fixed after the 2026-09 JS API audit (core/docs/reviews/js-api-audit/defects.md)
// and the 2026-12 prop_gen audit.
category('JS API: audit fixes', () => {
  test('DataFrame.onDataChanged fires on column and row changes', async () => {
    const df = DG.DataFrame.fromColumns([DG.Column.fromList(DG.TYPE.INT, 'x', [1, 2, 3])]);
    let fired = 0;
    const sub = df.onDataChanged.subscribe(() => fired++);
    df.columns.addNewInt('y');
    df.rows.addNew([4, 5]);
    sub.unsubscribe();
    expect(fired >= 2, true, `expected column-add and row-add events, got ${fired}`);
  });

  test('Rect.getGridPart divides the height by yCount', async () => {
    const part = new DG.Rect(0, 0, 100, 40).getGridPart(2, 2, 1, 1);
    expect(part.x, 50);
    expect(part.y, 20);
    expect(part.width, 50);
    expect(part.height, 20);
  });

  test('Rect.fromCenterSize is static', async () => {
    const r = DG.Rect.fromCenterSize(50, 50, 20, 10);
    expect(r.x, 40);
    expect(r.y, 45);
    expect(r.width, 20);
    expect(r.height, 10);
  });

  test('FormulaLinesHelper.removeAt removes only the requested items', async () => {
    const lines = grok.data.demo.demog(10).meta.formulaLines;
    lines.clear();
    lines.addAll([{formula: '${age} = 1'}, {formula: '${age} = 2'}, {formula: '${age} = 3'}]);
    lines.removeAt(0);
    expect(lines.items.length, 2);
    expect(lines.items[0].formula, '${age} = 2');
    lines.removeAt(0, 2);
    expect(lines.items.length, 0);
  });

  test('removeWhere of formula lines and annotation regions removes the matching ones', async () => {
    const {formulaLines, annotationRegions} = grok.data.demo.demog(10).meta;
    formulaLines.addAll([{title: 'a'}, {title: 'b'}]);
    formulaLines.removeWhere((l) => l.title === 'a');
    expectArray(formulaLines.items.map((l) => l.title), ['b']);
    annotationRegions.addAll([{header: 'a'}, {header: 'b'}] as DG.AnnotationRegion[]);
    annotationRegions.removeWhere((r) => r.header === 'a');
    expectArray(annotationRegions.items.map((r) => r.header), ['b']);
  });

  test('Property.fromOptions uses caption unless there is a friendlyName', async () => {
    const caption = (options: object) =>
      ui.input.forProperty(DG.Property.fromOptions({name: 'x', type: DG.TYPE.STRING, ...options})).caption;
    expect(caption({caption: 'A'}), 'A');
    expect(caption({caption: 'A', friendlyName: 'B'}), 'B');
  });

  test('a resizable splitV keeps its sizes while it is hidden', async () => {
    const split = ui.splitV([ui.div(), ui.div()], {style: {width: '200px', height: '304px'}}, true);
    const panes = [split.children[0], split.children[2]] as HTMLElement[];
    document.body.append(split);
    try {
      await waitUntil(() => panes[1].style.height !== '', 'sized');
      panes[0].style.height = '100px';
      panes[1].style.height = '200px';
      const resized = () => new Promise<void>((resolve) => {
        const stop = ui.tools.handleResize(split, () => {
          stop();
          resolve();
        });
      });
      let next = resized();
      split.style.display = 'none';
      await next;
      next = resized();
      split.style.display = '';
      await next;
      expectArray(panes.map((p) => p.style.height), ['100px', '200px']);
    }
    finally {
      split.remove();
    }
  });

  test('Color.hexToPercentRgb scales by 255', async () => {
    expectArray(DG.Color.hexToPercentRgb('#ffffff')!, [1, 1, 1, 0.3]);
  });

  test('ui.iconImage resolves a bare file name under /images', async () => {
    const icon = ui.iconImage('logo', 'logo.png');
    expect(icon.style.backgroundImage.includes('/images/logo.png'), true, icon.style.backgroundImage);
  });

  test('viewer.props reports only existing properties for "in"', async () => {
    const viewer = DG.Viewer.scatterPlot(grok.data.demo.demog(10));
    try {
      expect('xColumnName' in viewer.props, true);
      expect('noSuchProperty' in viewer.props, false);
    } finally {
      viewer.detach();
    }
  });

  test('TableQueryBuilder join helpers keep the alias', async () => {
    const query = DG.TableQueryBuilder.from('orders').leftJoin('customers', ['customer_id'], ['id'], 'c').build();
    expect(query.joins.length, 1);
    expect(query.joins[0].rightTableAlias, 'c');
    expect(query.joins[0].joinType, DG.JOIN_TYPE.LEFT);
  });

  test('GroupByBuilder.getGroups returns a plain object', async () => {
    const groups = grok.data.demo.demog(100).groupBy(['sex']).getGroups();
    expect(Object.keys(groups).length > 0, true);
    expect(Object.values(groups)[0] instanceof DG.DataFrame, true);
  });

  test('DG.DataSourceType.GCP reads as a string (core#2532)', async () => {
    expect(DG.DataSourceType.GCP, 'GCP');
  });

  test('GridCellStyleEx.create() makes a style (core#2532)', async () => {
    const style = DG.GridCellStyleEx.create();
    style.horzAlign = DG.GridCellStyleEx.HORZ_ALIGN_RIGHT;
    expect(style.horzAlign, 'right');
  });

  test('histogram without options takes the Dart defaults (core#2532)', async () => {
    const df = DG.DataFrame.fromColumns([DG.Column.fromList(DG.TYPE.INT, 'x', [0, 1, 2, 3, 4, 5, 6, 7, 8, 9])]);
    const col = df.getCol('x');
    expectArray(Array.from(DG.histogram(col, df.filter, true)), [1, 1, 1, 1, 1, 1, 1, 1, 1, 1]);
    expectArray(Array.from(DG.histogram(col, df.filter, true, {bins: 2})), [5, 5]);
  });
});
