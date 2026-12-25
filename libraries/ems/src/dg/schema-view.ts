import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import {BasicTable, Card, Control, TextInput, Tooltip, computed, div, each, effect, iconButton, link, on, plural,
  show, signal, span} from '@datagrok-libraries/u2';
import type {ReadonlySignal, Signal} from '@datagrok-libraries/u2';
import {ViewHost} from '@datagrok-libraries/u2/dg';
import {DomainErrors} from './errors.js';
import {accessOf, layersOf} from './schema-model.js';

const MAX_COLUMNS = 10;
const LANES = 6;

interface SchemaData {
  entity: DG.DomainSchema;
  tables: Record<string, DG.DomainManifestTable>;
}

/** A column as the current object: the platform has no entity for it. */
class SchemaColumn {
  constructor(readonly page: SchemaView, readonly table: string, readonly name: string,
    readonly options: DG.DomainManifestColumn) {}
}

class SchemaColumnHandler extends DG.ObjectHandler<SchemaColumn> {
  get type(): string {return 'domain-schema-column';}

  isApplicable(x: any): boolean {return x instanceof SchemaColumn;}

  getCaption(x: SchemaColumn): string {return x.name;}

  renderProperties({page, table, name, options}: SchemaColumn): HTMLElement {
    const {description, ref, ...rest} = options;
    return ui.divV([ui.h1(name), ui.divText(description as string ?? ''), ui.tableFromMap({
      table: ui.link(table, () => page.go(table)),
      ...rest,
      ...(ref === undefined ? {} : {ref: ui.link(ref, () => page.go(ref))}),
    })]);
  }
}

/** The tables of a domain schema, as a diagram or as a list. The selection is the platform's current object. */
export class SchemaView extends Control {
  readonly search: TextInput;
  readonly isDiagram = signal(true);
  private static _handler: SchemaColumnHandler | undefined;
  private readonly _data: Signal<SchemaData>;
  private readonly _current = signal<unknown>(grok.shell.o);
  private readonly _query: ReadonlySignal<string>;
  private readonly _cards = new Map<string, Card>();
  private readonly _resized = signal(0);
  private readonly _resizes = new ResizeObserver(() => this._resized.value++);

  private constructor(readonly schema: string, data: SchemaData) {
    super();
    if (SchemaView._handler === undefined)
      DG.ObjectHandler.register(SchemaView._handler = new SchemaColumnHandler());
    this.root.classList.add('u2-schema');
    this.root.dataset.u2 = 'domain-schema';
    this._data = signal(data);
    this.search = this.build(() => new TextInput({search: true, placeholder: 'Search tables and columns'}));
    this._query = computed(() => (this.search.value ?? '').trim().toLowerCase());
    this.own(() => this._resizes.disconnect());
    this.subscribe(grok.events.onCurrentObjectChanged, () => this._current.value = grok.shell.o);
    for (const event of ['d4-domain-schema-altered', 'd4-domain-table-created', 'd4-domain-table-deleted'])
      this.subscribe(grok.events.onEvent(event), () => void this._reload());
    this.build(() => each(this.root, () => [this._data.value], () => 'schema', (x) => {
      const host = div([]);
      show(host, this.isDiagram, () => this._diagram(x), () => this._list(x));
      return host;
    }));
  }

  /** Rejects when the registry has no such schema. */
  static async open(schema: string): Promise<DG.ViewBase> {
    const data = await SchemaView._load(schema);
    return ViewHost.create({name: schema, content: () => {
      const page = new SchemaView(schema, data);
      const toggle = (icon: string, tooltip: string, diagram: boolean) => {
        const button = iconButton(icon, () => page.isDiagram.value = diagram, {tooltip});
        effect(() => button.hidden = page.isDiagram.value === diagram);
        return button;
      };
      return {root: page, path: `/domains/${schema}`, ribbon: [[toggle('table', 'Show as a list', false),
        toggle('project-diagram', 'Show as a diagram', true)], [page.search]]};
    }}).view;
  }

  /** Selects a table and scrolls to it; a table of another schema opens that schema. */
  go(table: string): void {
    if (!(table in this._data.peek().tables)) {
      grok.shell.route(`/domains/${table.split('.')[0]}`);
      return;
    }
    this._select(this._entity(table));
    this._cards.get(table)?.root.scrollIntoView({block: 'nearest', inline: 'nearest'});
  }

  private static async _load(schema: string): Promise<SchemaData> {
    const [entities, {tables}] = await Promise.all([
      grok.dapi.domains.schemas.include('tables').filter(`name = ${JSON.stringify(schema)}`).list(),
      grok.dapi.domains.schema(schema).manifest()]);
    const entity = entities.find((s) => s.name === schema);
    if (entity === undefined)
      throw new Error(`${schema} is not a registered schema`);
    return {entity, tables};
  }

  private async _reload(): Promise<void> {
    try {
      this._data.value = await SchemaView._load(this.schema);
    } catch (e) {
      DomainErrors.report(e);
    }
  }

  private _entity(table: string): DG.DomainTable | undefined {
    return this._data.peek().entity.tables.find((t) => t.name === table);
  }

  private _select(x: unknown): void {
    if (x !== undefined)
      grok.shell.setCurrentObject(x, false);
  }

  private _hit(name: string): boolean {
    return this._query.value !== '' && name.toLowerCase().includes(this._query.value);
  }

  private _isCurrent(table: string, column?: string): boolean {
    const x = this._current.value;
    return x instanceof SchemaColumn ?
      x.page === this && x.table === table && (column === undefined || x.name === column) :
      column === undefined && x instanceof DG.DomainTable && x.id === this._entity(table)?.id;
  }

  private _columns(tables: SchemaData['tables'], table: string): SchemaColumn[] {
    return Object.entries(tables[table].columns).map(([name, options]) =>
      new SchemaColumn(this, table, name, options));
  }

  private _access(tables: SchemaData['tables'], table: string): HTMLElement {
    const {label, text} = accessOf(tables, table, this._data.peek().entity.managedBy);
    const el = span(label);
    Tooltip.bind(el, text);
    return el;
  }

  private _diagram({entity, tables}: SchemaData): HTMLElement {
    const {layers, unrelated} = layersOf(tables);
    const rows = new Map<SchemaColumn, HTMLElement>();
    this._cards.clear();
    const group = (names: string[], cls: string) => div(names.map((name) => this._card(tables, name, rows)), cls);
    const svg = document.createElementNS('http://www.w3.org/2000/svg', 'svg');
    const [lines, currentLines] = ['', 'u2-schema-current'].map((cls) => {
      const path = document.createElementNS('http://www.w3.org/2000/svg', 'path');
      path.setAttribute('class', cls);
      svg.append(path);
      return path;
    });
    const related = div(layers.map((names) => group(names, 'u2-schema-layer')), 'u2-schema-layers');
    const host = div([svg as unknown as HTMLElement, related, group(unrelated, 'u2-schema-unrelated')],
      'u2-schema-diagram');

    const layerOf = new Map(layers.flatMap((names, i) => names.map((name, lane) => [name, {i, lane}] as const)));
    const refs = [...rows].filter(([{table, options: {ref}}]) => ref !== undefined && ref !== table && ref in tables);
    this._resizes.disconnect();
    this._resizes.observe(related);
    effect(() => {
      this._resized.value;
      const paths = {near: '', current: ''};
      for (const [{table, options}, row] of refs) {
        const path = SchemaView._line(svg, row, this._cards.get(options.ref!)!.root, layerOf.get(options.ref!)!.lane);
        if (this._isCurrent(table) || this._isCurrent(options.ref!))
          paths.current += path;
        else if (layerOf.get(table)!.i - layerOf.get(options.ref!)!.i === 1)
          paths.near += path;
      }
      lines.setAttribute('d', paths.near);
      currentLines.setAttribute('d', paths.current);
    });
    on(host, 'click', (e) => {
      if ((e.target as Element).closest('.u2-card') === null)
        this._select(entity);
    });
    return host;
  }

  private static _line(svg: SVGElement, row: HTMLElement, card: HTMLElement, lane: number): string {
    const [o, from, to] = [svg, row, card.firstElementChild!].map((el) => el.getBoundingClientRect());
    const {left, right} = card.getBoundingClientRect();
    const forward = left < from.left;
    const end = forward ? right : left;
    const bend = end + (forward ? 1 : -1) * (lane % LANES + 1) * 6;
    return `M${(forward ? from.left : from.right) - o.left} ${from.top + from.height / 2 - o.top}` +
      `H${bend - o.left}V${to.top + to.height / 2 - o.top}H${end - o.left}`;
  }

  private _card(tables: SchemaData['tables'], name: string, rows: Map<SchemaColumn, HTMLElement>): Card {
    const columns = this._columns(tables, name);
    const isShown = ({options}: SchemaColumn) => columns.length <= MAX_COLUMNS ||
      options.ref !== undefined || options.required === true;
    const hidden = columns.filter((c) => !isShown(c)).length;
    const card = new Card({title: name, subtitle: tables[name].description as string, compact: true, selected: false,
      children: [this._access(tables, name), new BasicTable<SchemaColumn>({
        headerVisible: false,
        fixedLayout: true,
        items: computed(() => columns.filter((c) => isShown(c) || this._hit(c.name))),
        onRowClick: (c) => this._select(c),
        row: (c, _, tr) => {
          rows.set(c, tr);
          effect(() => tr.classList.toggle('u2-table-row-selected', this._isCurrent(name, c.name)));
          effect(() => tr.classList.toggle('u2-schema-match', this._hit(c.name)));
        },
        columns: [
          {header: 'Column', render: (c) => c.name},
          {header: 'Type', align: 'right', render: ({options: {type, ref}}) => ref === undefined ? type ?? '' :
            link(ref, (e) => {
              e.stopPropagation();
              this.go(ref);
            })},
        ],
      })],
      footer: hidden === 0 ? undefined :
        [link(plural(hidden, 'more column', 'more columns'), () => this._select(this._entity(name)))]});
    const header = card.root.firstElementChild as HTMLElement;
    ui.bind(this._entity(name), header, {contextMenu: true});
    effect(() => card.selected.value = this._isCurrent(name));
    effect(() => header.classList.toggle('u2-schema-match', this._hit(name)));
    this._cards.set(name, card);
    return card;
  }

  private _list({tables}: SchemaData): HTMLElement {
    const name = (text: string, select: () => void) => {
      const el = link(text, select);
      effect(() => el.classList.toggle('u2-schema-match', this._hit(text)));
      return el;
    };
    return div([new BasicTable<string>({
      items: computed(() => Object.keys(tables).filter((t) => this._query.value === '' || this._hit(t) ||
        Object.keys(tables[t].columns).some((c) => this._hit(c)))),
      row: (t, _, tr) => effect(() => tr.classList.toggle('u2-table-row-selected', this._isCurrent(t))),
      columns: [
        {header: 'Table', render: (t) => ui.bind(this._entity(t), name(t, () => this._select(this._entity(t))),
          {contextMenu: true})},
        {header: 'Description', render: (t) => tables[t].description as string ?? ''},
        {header: 'Who can see the rows', render: (t) => this._access(tables, t)},
        {header: 'Columns', render: (t) => div(this._columns(tables, t).flatMap((c) =>
          [name(c.name, () => this._select(c)), ' ']))},
      ],
    })], 'u2-schema-list');
  }
}
