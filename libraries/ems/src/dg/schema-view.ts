import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import {BasicTable, Control, Scope, TextInput, Tooltip, computed, div, divV, each, effect, h3, iconButton, link, on,
  plural, show, signal, span, tableFromMap} from '@datagrok-libraries/u2';
import type {ReadonlySignal, Signal} from '@datagrok-libraries/u2';
import {ViewHost} from '@datagrok-libraries/u2/dg';
import {layoutSchema} from '../core/schema-layout.js';
import {schemaTables, shownColumns} from '../core/schema-model.js';
import type {SchemaColumn, SchemaTable} from '../core/schema-model.js';
import {DomainErrors} from './errors.js';

const BOX_WIDTH = 232;
/** Every line of a box is this high, so a line of the diagram finds its row without measuring. */
const ROW = 22;

/** A table of the page beside its registry entity: the one the context panel and the commands work on. */
interface TableEntry extends SchemaTable {
  entity: DG.DomainTable | undefined;
  columnRefs: SchemaColumnRef[];
}

interface SchemaData {
  entity: DG.DomainSchema;
  tables: TableEntry[];
}

/** A column as the current object: a domain column is no platform entity, so the page brings its own. */
export class SchemaColumnRef {
  constructor(readonly page: SchemaView, readonly table: string, readonly column: SchemaColumn) {}
}

class SchemaColumnHandler extends DG.ObjectHandler<SchemaColumnRef> {
  private static _registered = false;

  static register(): void {
    if (!SchemaColumnHandler._registered)
      DG.ObjectHandler.register(new SchemaColumnHandler());
    SchemaColumnHandler._registered = true;
  }

  get type(): string {return 'domain-schema-column';}

  isApplicable(x: any): boolean {return x instanceof SchemaColumnRef;}

  getCaption(x: SchemaColumnRef): string {return x.column.name;}

  renderProperties({page, table, column}: SchemaColumnRef): HTMLElement {
    const scope = new Scope(undefined, {label: 'schema-column'});
    const root = scope.build(() => divV([
      h3(column.name),
      ...(column.description === undefined ? [] : [div([column.description])]),
      tableFromMap({
        'Table': link(table, () => page.go(table)),
        ...(column.ref === undefined ? {'Type': column.type} :
          {'Refers to': link(column.ref, () => page.go(column.ref!))}),
        'Rules': divV(column.rules.map((rule) => span(rule))),
      }),
    ], 'u2-schema-column'));
    DG.Widget.registerCleanup(root, () => scope.dispose());
    return root;
  }
}

/** The page of one domain schema: its tables as a diagram or as a list, with one search over both. What is selected
 * is the platform's current object, so the context panel, the Browse tree and the page agree. */
export class SchemaView extends Control {
  readonly search: TextInput;
  readonly isDiagram = signal(true);
  private readonly _data: Signal<SchemaData>;
  private readonly _current = signal<unknown>(null);
  private readonly _query: ReadonlySignal<string>;
  private readonly _found: ReadonlySignal<number>;
  private readonly _boxes = new Map<string, HTMLElement>();

  private constructor(readonly schema: string, load: (page: SchemaView) => SchemaData) {
    super();
    SchemaColumnHandler.register();
    this.root.classList.add('u2-schema');
    this.root.dataset.u2 = 'domain-schema';
    this._data = signal(load(this));
    this.search = this.build(() => new TextInput({search: true, placeholder: 'Search tables and columns'}));
    this.search.root.classList.add('u2-schema-search');
    this._query = computed(() => (this.search.value ?? '').trim().toLowerCase());
    this._found = computed(() => this._data.value.tables.reduce((sum, t) =>
      sum + Number(this._hit(t.name)) + t.columns.filter((c) => this._hit(c.name)).length, 0));
    this._current.value = grok.shell.o;
    this.subscribe(grok.events.onCurrentObjectChanged, () => this._current.value = grok.shell.o);
    for (const event of ['d4-domain-schema-altered', 'd4-domain-table-created', 'd4-domain-table-deleted'])
      this.subscribe(grok.events.onEvent(event), () => void this._reload());
    this.build(() => each(this.root, () => [this._data.value], () => 'schema', (data) => {
      const host = div([], 'u2-schema-content');
      show(host, this.isDiagram, () => this._diagram(data), () => this._list(data));
      return host;
    }));
  }

  /** The schema's page as a view; rejects when the registry has no such schema. */
  static async open(schema: string): Promise<DG.ViewBase> {
    const load = await SchemaView._load(schema);
    return ViewHost.create({name: schema, content: () => {
      const page = new SchemaView(schema, load);
      const found = span(computed(() => page._query.value === '' ? '' : plural(page._found.value, 'match', 'matches')));
      const toggle = (icon: string, tooltip: string, diagram: boolean) => {
        const button = iconButton(icon, () => page.isDiagram.value = diagram, {tooltip});
        effect(() => button.hidden = page.isDiagram.value === diagram);
        return button;
      };
      return {root: page, path: `/domains/${schema}`, ribbon: [[toggle('table', 'Show as a list', false),
        toggle('project-diagram', 'Show as a diagram', true)], [page.search, found]]};
    }}).view;
  }

  /** Selects a table, bringing its box into sight; a table of another schema opens that schema's page. */
  go(ref: string): void {
    const table = this._data.peek().tables.find((t) => t.name === ref);
    if (table === undefined) {
      grok.shell.route(`/domains/${ref.split('.')[0]}`);
      return;
    }
    this._select(table.entity);
    this._boxes.get(ref)?.scrollIntoView({block: 'nearest', inline: 'nearest'});
  }

  private static async _load(schema: string): Promise<(page: SchemaView) => SchemaData> {
    const [entities, manifest] = await Promise.all([
      grok.dapi.domains.schemas.include('tables').filter(`name = ${JSON.stringify(schema)}`).list(),
      grok.dapi.domains.schema(schema).manifest()]);
    const entity = entities.find((s) => s.name === schema);
    if (entity === undefined)
      throw new Error(`${schema} is not a registered schema`);
    const byName = new Map(entity.tables.map((t) => [t.name, t]));
    const tables = schemaTables(manifest.tables, entity.managedBy);
    return (page) => ({entity, tables: tables.map((t) => ({...t, entity: byName.get(t.name),
      columnRefs: t.columns.map((c) => new SchemaColumnRef(page, t.name, c))}))});
  }

  private async _reload(): Promise<void> {
    try {
      const load = await SchemaView._load(this.schema);
      if (!this.scope.isDisposed)
        this._data.value = load(this);
    } catch (e) {
      DomainErrors.report(e);
    }
  }

  private _select(x: unknown): void {
    if (x !== undefined)
      grok.shell.setCurrentObject(x, false);
  }

  private _hit(name: string): boolean {
    return this._query.value !== '' && name.toLowerCase().includes(this._query.value);
  }

  private _isCurrent(t: TableEntry): boolean {
    const x = this._current.value;
    return x instanceof SchemaColumnRef ? x.page === this && x.table === t.name :
      x instanceof DG.DomainTable && x.id === t.entity?.id;
  }

  private _isCurrentColumn(ref: SchemaColumnRef): boolean {
    const x = this._current.value;
    return x instanceof SchemaColumnRef && x.page === this && x.table === ref.table &&
      x.column.name === ref.column.name;
  }

  /** A name that selects on a click or Enter, marked while the search finds it and while it is current. */
  private _name(name: string, select: () => void, current: () => boolean): HTMLElement {
    const el = link(name, (e) => {
      e.stopPropagation();
      select();
    });
    el.classList.add('u2-schema-name');
    effect(() => el.classList.toggle('u2-schema-match', this._hit(name)));
    effect(() => el.classList.toggle('u2-schema-current', current()));
    return el;
  }

  private _columnName(ref: SchemaColumnRef): HTMLElement {
    return this._name(ref.column.name, () => this._select(ref), () => this._isCurrentColumn(ref));
  }

  private _tableName(t: TableEntry): HTMLElement {
    return this._name(t.name, () => this._select(t.entity), () => false);
  }

  private _access(t: TableEntry): HTMLElement {
    const el = span(t.access.label, 'u2-schema-access');
    Tooltip.bind(el, t.access.text);
    return el;
  }

  private _diagram(data: SchemaData): HTMLElement {
    const shown = new Map(data.tables.map((t) => [t.name, new Set(shownColumns(t.columns))]));
    const layout = layoutSchema(data.tables.map((t) => {
      const columns = t.columns.filter((c) => shown.get(t.name)!.has(c));
      const top = t.description === undefined ? 2 : 3;
      const lines = top + columns.length + Number(columns.length < t.columns.length);
      return {name: t.name, height: lines * ROW + 2, refs: columns.flatMap((c, i) =>
        c.ref === undefined ? [] : [{to: c.ref, y: (top + i + 0.5) * ROW + 1}])};
    }), {boxWidth: BOX_WIDTH, targetY: ROW / 2 + 1});

    const lines = document.createElementNS('http://www.w3.org/2000/svg', 'svg');
    lines.setAttribute('width', String(layout.width));
    lines.setAttribute('height', String(layout.height));
    const paths = layout.edges.map(({path}) => {
      const el = document.createElementNS('http://www.w3.org/2000/svg', 'path');
      el.setAttribute('d', path);
      lines.append(el);
      return el;
    });
    effect(() => {
      const current = new Set(data.tables.filter((t) => this._isCurrent(t)).map((t) => t.name));
      layout.edges.forEach(({from, to, near}, i) => {
        const on = current.has(from) || current.has(to);
        paths[i].setAttribute('class', on ? 'u2-schema-line-current' : near ? '' : 'u2-schema-line-far');
      });
    });

    this._boxes.clear();
    const canvas = div([lines as unknown as HTMLElement], 'u2-schema-canvas');
    canvas.style.width = `${layout.width}px`;
    canvas.style.height = `${layout.height}px`;
    for (const t of data.tables) {
      const box = this._box(t, shown.get(t.name)!);
      const {x, y} = layout.boxes.get(t.name)!;
      box.style.left = `${x}px`;
      box.style.top = `${y}px`;
      this._boxes.set(t.name, box);
      canvas.append(box);
    }
    effect(() => {
      const first = data.tables.find((t) => this._hit(t.name) || t.columns.some((c) => this._hit(c.name)));
      if (first !== undefined)
        this._boxes.get(first.name)!.scrollIntoView({block: 'nearest', inline: 'nearest'});
    });
    const host = div([canvas], 'u2-schema-diagram');
    on(host, 'click', (e) => {
      if (e.target === host || e.target === canvas)
        this._select(data.entity);
    });
    return host;
  }

  private _box(t: TableEntry, shown: ReadonlySet<SchemaColumn>): HTMLElement {
    const head = div([this._tableName(t),
      ...(t.description === undefined ? [] : [div([t.description], 'u2-schema-description')])], 'u2-schema-head');
    ui.bind(t.entity, head, {contextMenu: true});
    const access = div([this._access(t)], 'u2-schema-access-row');
    on(access, 'click', () => this._select(t.entity));
    const box = div([head, access], 'u2-schema-box');
    box.style.width = `${BOX_WIDTH}px`;
    box.style.setProperty('--u2-schema-row', `${ROW}px`);
    effect(() => box.classList.toggle('u2-schema-box-current', this._isCurrent(t)));
    for (const ref of t.columnRefs.filter((r) => shown.has(r.column))) {
      const {type, ref: target} = ref.column;
      const row = div([this._columnName(ref), target === undefined ? span(type, 'u2-schema-type') :
        link(target, (e) => {
          e.stopPropagation();
          this.go(target);
        })], 'u2-schema-row');
      on(row, 'click', () => this._select(ref));
      box.append(row);
    }
    const hidden = t.columns.filter((c) => !shown.has(c));
    if (hidden.length > 0) {
      const more = link(plural(hidden.length, 'more column', 'more columns'), () => this._select(t.entity));
      effect(() => more.classList.toggle('u2-schema-match', hidden.some((c) => this._hit(c.name))));
      box.append(div([more], 'u2-schema-row'));
    }
    return box;
  }

  private _list(data: SchemaData): HTMLElement {
    const table = new BasicTable<TableEntry>({
      fixedLayout: true,
      keyOf: (t) => t.name,
      items: computed(() => data.tables.filter((t) =>
        this._query.value === '' || this._hit(t.name) || t.columns.some((c) => this._hit(c.name)))),
      onRowClick: (t) => this._select(t.entity),
      row: (t, _, tr) => effect(() => tr.classList.toggle('u2-schema-row-current', this._isCurrent(t))),
      columns: [
        {header: 'Table', width: '34%', render: (t) =>
          divV([ui.bind(t.entity, this._tableName(t), {contextMenu: true}),
            ...(t.description === undefined ? [] : [div([t.description])])])},
        {header: 'Who can see the rows', width: '20%', render: (t) => this._access(t)},
        {header: 'Columns', render: (t) => {
          const names = div(t.columnRefs.flatMap((ref, i) => [...(i === 0 ? [] : [', ']), this._columnName(ref)]),
            'u2-schema-columns');
          effect(() => names.classList.toggle('u2-schema-columns-all', this._query.value !== ''));
          return names;
        }},
      ],
    });
    return div([table], 'u2-schema-list');
  }
}
