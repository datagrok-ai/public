import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import {BasicTable, Card, Control, Tooltip, computed, div, each, effect, link, on, plural, show, signal, span}
  from '@datagrok-libraries/u2';
import type {Signal} from '@datagrok-libraries/u2';
import {ViewHost} from '@datagrok-libraries/u2/dg';
import {DomainErrors} from './errors.js';
import {accessOf, layersOf} from './schema-model.js';

/** A card shows this many columns, references and required ones first, until it is expanded; a few more all show. */
const SHOWN_COLUMNS = 8;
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
    const {type, ref, description, ...rest} = options;
    const facts: Record<string, unknown> = {Table: ui.link(table, () => page.go(table))};
    if (ref === undefined)
      facts['Type'] = type;
    else
      facts['Refers to'] = ui.link(ref, () => page.go(ref));
    for (const [key, value] of Object.entries(rest)) {
      const words = key.replace(/[A-Z]/g, (c) => ` ${c.toLowerCase()}`);
      facts[words[0].toUpperCase() + words.slice(1)] = value === true ? 'yes' : value === false ? 'no' : value;
    }
    const panel = ui.accordion();
    panel.addTitle(ui.span([ui.iconFA('columns'), ui.label(name)]));
    panel.addPane('Details', () => ui.divV([...(description === undefined ? [] : [ui.divText(description as string)]),
      ui.tableFromMap(facts)]), true);
    return panel.root;
  }
}

/** The tables of a domain schema, as a diagram or as a list. The selection is the platform's current object. */
export class SchemaView extends Control {
  readonly isDiagram = signal(true);
  private static _handler: SchemaColumnHandler | undefined;
  private readonly _data: Signal<SchemaData>;
  private readonly _current = signal<unknown>(grok.shell.o);
  private readonly _query = signal('');
  private readonly _cards = new Map<string, Card>();
  private readonly _moved = new Map<string, {x: number, y: number}>();
  private readonly _resized = signal(0);
  private readonly _resizes = new ResizeObserver(() => this._resized.value++);

  private constructor(readonly schema: string, data: SchemaData) {
    super();
    if (SchemaView._handler === undefined)
      DG.ObjectHandler.register(SchemaView._handler = new SchemaColumnHandler());
    this.root.classList.add('u2-schema');
    this.root.dataset.u2 = 'domain-schema';
    this._data = signal(data);
    this.own(() => this._resizes.disconnect());
    this.subscribe(grok.events.onCurrentObjectChanged, () => this._current.value = grok.shell.o);
    for (const event of ['d4-domain-schema-altered', 'd4-domain-table-created', 'd4-domain-table-deleted'])
      this.subscribe(grok.events.onEvent(event), () => void this._reload());
    const content = div([], 'u2-schema-content');
    this.root.append(this.build(() => this._toolbar()), content);
    this.build(() => each(content, () => [this._data.value], () => 'schema', (x) => {
      const host = div([]);
      show(host, this.isDiagram, () => this._diagram(x), () => this._list(x));
      return host;
    }));
  }

  /** Rejects when the registry has no such schema. */
  static async open(schema: string): Promise<DG.ViewBase> {
    const data = await SchemaView._load(schema);
    return ViewHost.create({name: schema, content: () =>
      ({root: new SchemaView(schema, data), path: `/domains/${schema}`})}).view;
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

  /** The platform gallery's toolbar, as Forge's catalog has it. */
  private _toolbar(): HTMLElement {
    const mode = (icon: string, tooltip: string, diagram: boolean) => {
      const el = ui.iconFA(icon, () => this.isDiagram.value = diagram, tooltip);
      effect(() => el.classList.toggle('d4-current', this.isDiagram.value === diagram));
      return el;
    };
    const search = ui.input.search('', {placeholder: 'Search tables and columns',
      onValueChanged: (value) => this._query.value = value.trim().toLowerCase()});
    const count = computed(() => {
      const {tables} = this._data.value;
      const [found, all] = [this._found(tables).length, Object.keys(tables).length];
      return found === all ? `${all}` : `${found} / ${all}`;
    });
    return ui.div([ui.div([ui.icons.sync(() => void this._reload(), 'Refresh')], 'grok-items-view-commands'),
      ui.div([search.root], 'd4-search-bar'),
      ui.div([mode('project-diagram', 'Show as a diagram', true), mode('table', 'Show as a list', false)],
        'grok-items-view-commands grok-items-view-toggle'),
      span(count, 'grok-items-view-counts')], 'grok-gallery-search-bar');
  }

  private _found(tables: SchemaData['tables']): string[] {
    return Object.keys(tables).filter((t) => this._query.value === '' || this._hit(t) ||
      Object.keys(tables[t].columns).some((c) => this._hit(c)));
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
    const el = span(label, 'u2-schema-access');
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
    const [o, from, to] = [svg, row, card.querySelector('.u2-card-title')!].map((el) => el.getBoundingClientRect());
    const {left, right} = card.getBoundingClientRect();
    const forward = left < from.left;
    const end = forward ? right : left;
    const bend = end + (forward ? 1 : -1) * (lane % LANES + 1) * 6;
    return `M${(forward ? from.left : from.right) - o.left} ${from.top + from.height / 2 - o.top}` +
      `H${bend - o.left}V${to.top + to.height / 2 - o.top}H${end - o.left}`;
  }

  private _card(tables: SchemaData['tables'], name: string, rows: Map<SchemaColumn, HTMLElement>): Card {
    const columns = this._columns(tables, name);
    const rank = ({options}: SchemaColumn) => options.ref !== undefined ? 0 : options.required === true ? 1 : 2;
    const limit = columns.length > MAX_COLUMNS ? SHOWN_COLUMNS : MAX_COLUMNS;
    const first = new Set([...columns].sort((a, b) => rank(a) - rank(b)).slice(0, limit));
    const hidden = columns.filter((c) => !first.has(c) && rank(c) > 0).length;
    const expanded = signal(false);
    const more = link(computed(() => expanded.value ? 'Show less' : plural(hidden, 'more column', 'more columns')),
      () => expanded.value = !expanded.value);
    const description = tables[name].description as string | undefined;
    const card = new Card({title: name, subtitle: description, compact: true, selected: false,
      children: [new BasicTable<SchemaColumn>({
        headerVisible: false,
        fixedLayout: true,
        items: computed(() => columns.filter((c) => expanded.value || first.has(c) || rank(c) === 0 ||
          this._hit(c.name))),
        onRowClick: (c) => this._select(c),
        row: (c, _, tr) => {
          rows.set(c, tr);
          effect(() => tr.classList.toggle('u2-table-row-selected', this._isCurrent(name, c.name)));
          effect(() => tr.classList.toggle('u2-schema-match', this._hit(c.name)));
        },
        columns: [
          {header: 'Column', width: '62%', render: (c) => SchemaView._columnName(c)},
          {header: 'Type', align: 'right', render: ({options: {type, ref}}) => ref === undefined ? type ?? '' :
            link(ref, (e) => {
              e.stopPropagation();
              this.go(ref);
            })},
        ],
      }), ...(hidden === 0 ? [] : [div([more], 'u2-schema-more')])]});
    const header = card.root.firstElementChild as HTMLElement;
    header.append(this._access(tables, name));
    this._makeMovable(card.root, header, name);
    ui.bind(this._entity(name), header, {contextMenu: true});
    effect(() => card.selected.value = this._isCurrent(name));
    effect(() => header.classList.toggle('u2-schema-match', this._hit(name)));
    this._cards.set(name, card);
    return card;
  }

  private static _columnName({name, options}: SchemaColumn): HTMLElement {
    return span(name, options.required === true ? 'u2-schema-required' : undefined);
  }

  /** A card moves by its header. Goes before `ui.bind`, whose mousedown would drag the table itself. */
  private _makeMovable(card: HTMLElement, header: HTMLElement, name: string): void {
    const place = ({x, y}: {x: number, y: number}) => {
      card.style.translate = `${x}px ${y}px`;
      this._moved.set(name, {x, y});
      this._resized.value++;
    };
    let start: {x: number, y: number} | undefined;
    on<MouseEvent>(header, 'mousedown', (e) => {
      if (e.button === 0)
        e.stopImmediatePropagation();
    });
    on<PointerEvent>(header, 'pointerdown', (e) => {
      if (e.button !== 0)
        return;
      const {x, y} = this._moved.get(name) ?? {x: 0, y: 0};
      start = {x: e.clientX - x, y: e.clientY - y};
      header.setPointerCapture(e.pointerId);
    });
    on<PointerEvent>(header, 'pointermove', (e) => {
      if (start !== undefined && header.hasPointerCapture(e.pointerId)) {
        place({x: Math.max(-card.offsetLeft, e.clientX - start.x),
          y: Math.max(-card.offsetTop, e.clientY - start.y)});
      }
    });
    const moved = this._moved.get(name);
    if (moved !== undefined)
      card.style.translate = `${moved.x}px ${moved.y}px`;
  }

  private _list({tables}: SchemaData): HTMLElement {
    const mark = (el: HTMLElement, name: string) => {
      effect(() => el.classList.toggle('u2-schema-match', this._hit(name)));
      return el;
    };
    return div([new BasicTable<string>({
      fixedLayout: true,
      items: computed(() => this._found(tables)),
      onRowClick: (t) => this._select(this._entity(t)),
      row: (t, _, tr) => effect(() => tr.classList.toggle('u2-table-row-selected', this._isCurrent(t))),
      columns: [
        {header: 'Table', width: '34%', render: (t) => div([
          ui.bind(this._entity(t), mark(span(t, 'u2-card-title'), t), {contextMenu: true}),
          div([tables[t].description as string ?? ''])])},
        {header: 'Who can see the rows', width: '20%', render: (t) => this._access(tables, t)},
        {header: 'Columns', render: (t) => {
          const all = this._columns(tables, t);
          const cell = div(all.flatMap((c, i) => {
            const el = mark(SchemaView._columnName(c), c.name);
            el.classList.add('u2-schema-column');
            effect(() => el.classList.toggle('u2-schema-column-current', this._isCurrent(t, c.name)));
            on(el, 'click', (e) => {
              e.stopPropagation();
              this._select(c);
            });
            return i === 0 ? [el] : [', ', el];
          }), 'u2-schema-columns');
          effect(() => cell.classList.toggle('u2-schema-columns-all', this._query.value !== ''));
          return cell;
        }},
      ],
    })], 'u2-schema-list');
  }
}
