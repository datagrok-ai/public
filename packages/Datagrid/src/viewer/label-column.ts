import {ReadonlySignal, Tooltip, div, effect, on, span} from '@datagrok-libraries/u2';
import {Line, Settings} from '../model';
import {Order} from './card-rows';

/** The captions beside a row of cards: blank beside the structures, the header line's label, then one label per
 * line, striped like the card lines. A double-click on a line's label sorts by that line; the sorted line shows the
 * direction. A cut label shows its full text on hover, beside it, so no other label is covered. */
export function labelColumn(settings: Settings, order: ReadonlySignal<Order>, sortBy: (line: Line) => void):
  HTMLElement {
  const header = div([span(settings.headerColumn?.name ?? '', 'datagrid-label-text')],
    'datagrid-label datagrid-header-label');
  const labels = settings.lines.map((line, i) => {
    const text = span(line.label, 'datagrid-label-text');
    const direction = span('', 'datagrid-sort');
    const label = div([text, direction], i % 2 === 1 ? 'datagrid-label datagrid-line-odd' : 'datagrid-label');
    on(label, 'dblclick', () => sortBy(line));
    effect(() => {
      const current = order.value;
      const by = current.kind === 'sorted' ? current.by : null;
      direction.textContent = by !== null && by.columns.join('\n') === line.columns.map((c) => c.name).join('\n') ?
        by.ascending ? '↑' : '↓' : '';
    });
    Tooltip.bind(label, () => text.scrollWidth > text.clientWidth ? line.label : '', {placement: 'right'});
    return label;
  });
  const gap = div([], settings.structureColumn === null ? 'datagrid-row-gap' : 'datagrid-structure-gap');
  return div([gap, header, ...labels], 'datagrid-labels');
}
