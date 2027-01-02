import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import * as ui from 'datagrok-api/ui';
import {merge, Observable, Subject} from 'rxjs';
import {IProperty, ValueMatcher} from 'datagrok-api/dg';

function isNumeric(type: string) {
  return type == DG.TYPE.INT || type == DG.TYPE.FLOAT || type == DG.TYPE.BIG_INT || type == DG.TYPE.QNUM;
}

function isApplicable(setting: DG.IProperty & {applicableTo?: string}, type: string): boolean {
  return setting.applicableTo == null || setting.applicableTo == type ||
    (setting.applicableTo == DG.TYPE.NUMERICAL && isNumeric(type));
}

/** Setter of a list setting: without blank items, and none instead of an empty list. */
function storeFilled(name: string): DG.PropertySetter {
  return (item: any, values: string[] | null) => {
    const filled = (values ?? []).map((it) => it.trim()).filter((it) => it);
    item[name] = filled.length > 0 ? filled : undefined;
  };
}

export class SchemaEditor extends DG.Widget {
  get type(): string {
    return 'SchemaEditor';
  }

  table: PropertyTable<DG.IProperty>;
  allowedTypes: string[] = [DG.TYPE.STRING, DG.TYPE.INT, DG.TYPE.FLOAT, DG.TYPE.BOOL, DG.TYPE.DATE_TIME];
  properties: DG.IProperty[] = [];
  extraPropertiesDiv: HTMLDivElement;
  extraProperties: string[] = [];

  constructor(
    options: {
      properties: DG.IProperty[], extraPropertiesDiv?: HTMLDivElement,
      allowRemove?: boolean, extraProperties?: string[]
    }
  ) {
    super(ui.div([]));
    this.properties = options.properties;
    this.extraPropertiesDiv = options.extraPropertiesDiv ?? ui.div([]);
    this.extraProperties = options.extraProperties ?? [];

    const typeProp: IProperty = {
      ...DG.Property.propertyOptions['type'],
      choices: this.allowedTypes
    };

    this.table = new PropertyTable({
      items: options.properties,
      mainProperties: [DG.Property.propertyOptions['name']!, typeProp],
      allowAdd: true,
      allowRemove: options.allowRemove ?? true,
    });

    let selected: DG.IProperty | null = null;
    let panel: HTMLElement | null = null;
    const showExtraProperties = (item: DG.IProperty) => {
      selected = item;
      ui.empty(this.extraPropertiesDiv);
      const excludedKeys = ['type', 'name', 'defaultValue', 'valueValidators'];
      const propKeys = this.extraProperties.length > 0 ?
        this.extraProperties :
        Object.keys(DG.Property.propertyOptions).filter((key) => !excludedKeys.includes(key));

      const extraProperties = propKeys
        .map((k) => DG.Property.propertyOptions[k as keyof typeof DG.Property.propertyOptions]!)
        .filter((p) => isApplicable(p, item.type!))
        .map((p) => DG.Property.fromOptions(p.type === DG.TYPE.STRING_LIST ? {...p, set: storeFilled(p.name!)} : p));
      const form = ui.input.form(item, extraProperties);

      panel = ui.divV([
        ui.h2(item.name!),
        form
      ]);
      this.extraPropertiesDiv.appendChild(panel);
    };
    this.table.onSelected.subscribe(showExtraProperties);
    const types = new Map(this.properties.map((p) => [p, p.type]));
    this.table.onItemChanged.subscribe((item) => {
      if (item.type === types.get(item))
        return;
      types.set(item, item.type);
      for (const p of Object.values(DG.Property.propertyOptions)) {
        if (!isApplicable(p!, item.type!))
          delete item[p!.name as keyof DG.IProperty];
      }
      if (item === selected && this.extraPropertiesDiv.contains(panel))
        showExtraProperties(item);
    });
    this.table.onItemRemoved.subscribe((item) => {
      if (item === selected)
        panel?.remove();
    });

    this.root.appendChild(this.table.root);
  }
}

export type TableFromPropertiesOptions<T = any> = {
  items: T[],
  mainProperties: DG.IProperty[],
  extraProperties?: DG.IProperty[],
  allowAdd?: boolean,
  allowRemove?: boolean,
  createNew?: () => T
}

export class PropertyTable<T = any> extends DG.Widget {
  get type(): string {
    return 'PropertyTable';
  }

  table?: HTMLTableElement;

  onSelected: Subject<T> = new Subject();
  onItemChanged: Subject<T> = new Subject();
  onItemAdded: Subject<T> = new Subject();
  onItemRemoved: Subject<T> = new Subject();

  /** Any change (ItemChanged, ItemAdded, ItemRemoved) */
  get onChanged(): Observable<T> {
    return merge(this.onItemChanged, this.onItemAdded, this.onItemRemoved);
  }

  constructor(public data: TableFromPropertiesOptions) {
    super(ui.div([]));
    this.refresh();
  }

  refresh() {
    const createAddIcon = (previous?: T) => ui.iconFAB('plus', () => {
      const newItem = this.data.createNew ? this.data.createNew() : {};
      this.data.items.splice(this.data.items.indexOf(previous) + 1, 0, newItem);
      this.refresh();
      this.onItemAdded.next(newItem);
    }, 'Add');

    const createRow = (item: T, i: number) => {
      const elements = this.data.mainProperties
        .map((p) => {
          const input = DG.InputBase.forProperty(DG.Property.fromOptions(p), item);
          for (const v of p.validators ?? [])
            input.addValidator((s) => ValueMatcher.forType(p.type!, v).validate(s));
          input.onChanged.subscribe(() => this.onItemChanged.next(item));
          input.input.onclick = () => this.onSelected.next(item);
          return input.input;
        });

      if (this.data.allowAdd ?? false)
        elements.push(createAddIcon(item));
      if (this.data.allowRemove ?? false) {
        elements.push(ui.iconFAB('times', () => {
          this.data.items.splice(this.data.items.indexOf(item), 1);
          this.refresh();
          this.onItemRemoved.next(item);
        }, 'Remove'));
      }
      return elements;
    };

    this.table = ui.table(this.data.items, createRow);
    ui.empty(this.root);
    this.root.appendChild(this.table);
    if (this.data.allowAdd && this.data.items.length === 0)
      this.root.appendChild(createAddIcon());
  }
}


export class PropertyValidator {
  static NOT_EMPTY = 'not empty';

  static validators: {[name: string]: (value: any) => string | null} = {
    NOT_EMPTY: (s: any) => s == null || s === '' ? 'Can\'t be empty' : null
  };

  static getValidator(obj: any, prop: DG.IProperty, expression: string): ((value: any) => string | null) {
    if (this.validators[expression] !== null)
      return this.validators[expression];

    if (ValueMatcher.supportedTypes.includes(prop.type!))
      return ValueMatcher.forType(prop.type!, expression).validate;

    return (_) => null;
  }

  static registerValidator(name: string, validator: ((x: any) => string | null)) {
    this.validators[name] = validator;
  }
}
