import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';

import {getAreaColumn, regionBoundary, setAreaColumn, tryGetMeta} from './formulas';
import {FormContext, ItemForm, savedColor} from './item-form';
import {ITEM_TYPE} from './types';

/** Inputs of an annotation region: an area drawn on the viewer, or the space between two formula lines. */
export class AnnotationRegionForm extends ItemForm<DG.AnnotationRegion> {
  public readonly root: HTMLElement;

  // The fields whose text is invalid; the region is valid when there are none
  private invalidFields = new Set<'formula1' | 'formula2' | 'area'>();

  constructor(item: DG.AnnotationRegion, ctx: FormContext) {
    super(item, ctx);

    const isArea = item.type === ITEM_TYPE.AREA_REGION_ANNOTATION;
    const mainPane = this.createPane();
    const descriptionPane = this.createPane();

    if (isArea) {
      mainPane.append(this.inputAreaColumn('x'));
      mainPane.append(this.inputAreaColumn('y'));
      mainPane.append(this.areaPointsInput());
    } else {
      mainPane.append(this.inputAnnotationFormula('formula1'));
      mainPane.append(this.inputAnnotationFormula('formula2'));
    }

    mainPane.append(this.inputColor());
    mainPane.append(this.inlineInputs(
      this.areaInputColor('Outline Color', 'outlineColor', DG.Color.toHtml(DG.Color.gray)),
      this.inputLineWidth(),
    ));
    mainPane.append(this.inputArrange(ctx.defaultItemZIndex));

    descriptionPane.append(this.inputAnnotationHeader());
    descriptionPane.append(this.inputDescription());
    descriptionPane.append(this.areaInputColor('Color', 'headerColor'));

    this.root = this.createAccordion({[isArea ? 'Area' : 'Formula']: mainPane, 'Description': descriptionPane});
  }

  private setFieldValidity(field: 'formula1' | 'formula2' | 'area', isValid: boolean): void {
    isValid ? this.invalidFields.delete(field) : this.invalidFields.add(field);
    this.ctx.onFormulaValidation(this.invalidFields.size === 0);
  }

  private inputAreaColumn(axis: 'x' | 'y'): HTMLElement {
    const item = this.item as DG.AreaAnnotationRegion;

    const ibColumn = ui.input.column(axis.toUpperCase() + ' column', {
      nullable: false,
      table: this.ctx.dataFrame,
      value: this.ctx.dataFrame.col(getAreaColumn(item, axis)) ?? undefined,
      onValueChanged: (value) => {
        setAreaColumn(item, axis, value?.name);
        this.ctx.onItemChanged();
      }});

    return ui.divH([ibColumn.root]);
  }

  private areaPointsInput(): HTMLElement {
    const item = this.item as DG.AreaAnnotationRegion;
    const isPoint = (p: unknown) => Array.isArray(p) && p.length === 2 &&
      typeof p[0] === 'number' && typeof p[1] === 'number';
    const pointsError = (points: unknown): string => Array.isArray(points) && points.length < 3 ?
      'Area must have at least 3 points' : Array.isArray(points) && points.every(isPoint) ? '' :
        'Points should be a list of [x, y] number pairs, e.g., [1, 2], [3, 4]';
    const value = item.area ? JSON.stringify(item.area).replaceAll(',', ', ') : '';

    const textArea = ui.input.textArea('Points', {
      value: value.substring(1, value.length - 1),
      onValueChanged: (value) => {
        let parsed: unknown;
        try {
          parsed = JSON.parse(`[${value}]`);
        } catch {}
        const error = pointsError(parsed);
        if (!error) {
          item.area = parsed as [number, number][];
          this.ctx.onItemChanged();
        }

        this.setFieldValidity('area', this.markInput(textArea, error));
      }});
    textArea.input.setAttribute('style', 'height: 75px; font-family: inherit; font-size: inherit;');
    this.formulaField = textArea;
    // the saved area: a typed one that is invalid is not saved
    if (this.ctx.recheck)
      this.setFieldValidity('area', pointsError(item.area) === '');

    return textArea.root;
  }

  private inputAnnotationFormula(key: 'formula1' | 'formula2'): HTMLElement {
    const item = this.item as DG.FormulaAnnotationRegion;

    // A formula is judged by its own parse, as the preview fails for both while either does not parse
    const check = () => {
      const formula = regionBoundary(item[key] ?? '');
      const parsed = tryGetMeta({type: ITEM_TYPE.LINE, formula}) != null;
      this.setFieldValidity(key, this.checkFormula(parsed, formula, ibFormula));
    };
    const caption = key === 'formula1' ? 'Formula 1' : 'Formula 2';
    const ibFormula = this.createFormulaInput({
      name: caption,
      inline: true,
      value: item[key] ?? '',
      onChanged: (value) => {
        item[key] = value;
        this.ctx.onItemChanged();
        check();
      },
    });
    this.formulaField ??= ibFormula;
    if (this.ctx.recheck)
      check();

    // the caption is the platform's, so that the form lines it up with the other ones
    const label = ui.element('label');
    label.className = 'ui-label ui-input-label';
    label.textContent = caption;
    return ui.div([label, ibFormula.root], 'ui-input-root power-pack-formula-row');
  }

  // The alpha of the fill is the opacity. A color saved before the alpha is read the way
  // the viewers draw it, and written back in the new format on the first edit.
  private inputColor(): HTMLElement {
    const item = this.item;
    const defaultColor = DG.Color.toHtml(DG.Color.gray);

    const ibColor = ui.input.color('Region Color', {
      value: DG.Color.toHtml(DG.AnnotationRegionsHelper.getFillColor(item)), useAlphaChannel: true,
      onValueChanged: (value) => {
        delete item.opacity;
        delete item.fillColor;
        item.fill = DG.Color.fromHtml(value);
        this.ctx.onItemChanged();
      }});
    (ibColor.input as HTMLInputElement).placeholder = defaultColor;
    return ibColor.root;
  }

  private areaInputColor(header: string, key: 'outlineColor' | 'headerColor',
    defaultColor: string = '#000000'): HTMLElement {
    const item = this.item;
    const saved: number | string | undefined = item[key];
    const ibColor = ui.input.color(header, {
      value: saved != null ? DG.Color.toHtml(savedColor(saved)) : defaultColor, useAlphaChannel: true,
      onValueChanged: (value) => {
        item[key] = DG.Color.fromHtml(value);
        this.ctx.onItemChanged();
      }});
    (ibColor.input as HTMLInputElement).placeholder = defaultColor;
    return ibColor.root;
  }

  private inputLineWidth(): HTMLElement {
    const ibWidth = ui.input.int('Width', {value: this.item.outlineWidth ?? 1,
      onValueChanged: this.setField('outlineWidth')});
    ibWidth.addPostfix('px');

    const elWidth = ibWidth.input as HTMLInputElement;
    elWidth.placeholder = '1';
    elWidth.setAttribute('style', 'padding-right: 24px;');

    return ibWidth.root;
  }

  private inputAnnotationHeader(): HTMLElement {
    const ibHeader = ui.input.string('Title', {value: this.item.header ?? '', onValueChanged: this.setField('header')});
    ibHeader.input.setAttribute('style', 'width: 204px; max-width: none;');
    return ui.divH([ibHeader.root]);
  }
}
