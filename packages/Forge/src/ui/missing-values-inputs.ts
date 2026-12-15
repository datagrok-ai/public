import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import {defaultValuesOf, Hyperparameters} from '../engines/engine';
import {imputeFunction, imputeSettings, imputeSettingsOf, MissingColumn, MissingValuesSettings}
  from '../preparation/missing-values';
import {LimitInputs} from './limit-inputs';
import {describeSetting, termHtml, termTooltip} from './term-tooltip';
import {TuneSettings} from './tune-settings';

const SKIP_ROWS = 'Skip rows';
const IMPUTE = 'Impute';

/** The **Missing values** radio (Skip rows / Impute) and the imputation inputs under it, shown for gapped columns. */
export class MissingValuesInputs {
  readonly choice: DG.InputBase<string | null>;
  private readonly imputeInputs = new Map<string, DG.InputBase>();
  private readonly defaults: Hyperparameters;
  private hasGaps = false;
  private isImputeShown = false;
  private keeps = false;

  constructor(onChanged: () => void, problem: () => string | null) {
    const func = imputeFunction();
    const properties = func === undefined ? [] : imputeSettingsOf(func);
    this.defaults = defaultValuesOf(properties);
    this.choice = ui.input.radio('Missing values', {items: func === undefined ? [SKIP_ROWS] : [SKIP_ROWS, IMPUTE],
      value: SKIP_ROWS, nullable: false, tooltipText: termHtml('missingValues'), onValueChanged: () => {
        this.updateVisibility();
        onChanged();
      }});
    this.choice.addValidator(problem);
    this.choice.root.classList.add('forge-inline-radio');
    LimitInputs.bindOptionTooltips(this.choice,
      (option) => () => termTooltip(option.textContent === IMPUTE ? 'knnImpute' : 'skipRows'));
    // The default goes in with the options, before the change handler: the owner is not built yet.
    for (const p of properties) {
      const input = ui.input.forProperty(p, null, {value: this.defaults[p.name], onValueChanged: () => onChanged()});
      describeSetting(input, p, func);
      this.imputeInputs.set(p.name, input);
    }
    this.updateVisibility();
  }

  get inputs(): DG.InputBase[] {
    return [this.choice, ...this.imputeInputs.values()];
  }

  get visibleInputs(): DG.InputBase[] {
    return [...(this.isChoiceShown ? [this.choice] : []), ...(this.isImpute ? this.imputeInputs.values() : [])];
  }

  get isImpute(): boolean {
    return this.isChoiceShown && this.choice.value === IMPUTE;
  }

  private get isChoiceShown(): boolean {
    return this.hasGaps && !this.keeps;
  }

  /** Hides the inputs while the method takes the rows with missing values as they are ([keeps]). */
  setKeeps(keeps: boolean): void {
    this.keeps = keeps;
    this.updateVisibility();
  }

  /** Shows the inputs when some columns have missing values ([missing], from `missingColumnsOf`); the tooltip lists
   * them with their counts. */
  update(missing: MissingColumn[]): void {
    this.hasGaps = missing.length > 0;
    this.choice.setTooltip(termHtml('missingValues',
      [`Rows with missing values in: ${missing.map((m) => `${m.name}: ${m.count}`).join(', ')}.`]));
    this.updateVisibility();
  }

  settings(): MissingValuesSettings {
    if (this.keeps)
      return {mode: 'keep'};
    if (!this.isImpute)
      return {mode: 'skip'};
    return imputeSettings(this.imputeInputs.get('neighbors')?.value, this.imputeInputs.get('distance')?.value);
  }

  /** Sets the inputs to [settings] without telling the owner: `keep` hides them; the choice and, for Impute, its
   * inputs are set only while the choice is shown. The owner checks the form itself when it needs to. */
  restore(settings: MissingValuesSettings): void {
    this.keeps = settings.mode === 'keep';
    this.updateVisibility();
    if (!this.isChoiceShown)
      return;
    const isImpute = settings.mode === 'impute' && this.imputeInputs.size > 0;
    const choice = isImpute ? IMPUTE : SKIP_ROWS;
    if (this.choice.value !== choice)
      TuneSettings.silently(this.choice, () => this.choice.value = choice);
    const impute = settings.impute;
    if (isImpute && impute !== undefined) {
      for (const [name, value] of Object.entries(impute)) {
        const input = this.imputeInputs.get(name);
        if (input !== undefined && input.value !== value)
          TuneSettings.silently(input, () => input.value = value);
      }
    }
    this.updateVisibility();
  }

  private updateVisibility(): void {
    const isImputeShown = this.isImpute;
    ui.setDisplay(this.choice.root, this.isChoiceShown);
    for (const input of this.imputeInputs.values())
      ui.setDisplay(input.root, isImputeShown);
    const isHiding = this.isImputeShown && !isImputeShown;
    this.isImputeShown = isImputeShown;
    // A hidden setting goes back to its default, so a value left invalid cannot block the form unseen; the settings
    // no longer read it, so the owner is not told.
    if (isHiding) {
      for (const [name, input] of this.imputeInputs) {
        const value = this.defaults[name];
        if (value !== undefined && input.value !== value)
          TuneSettings.silently(input, () => input.value = value);
      }
    }
  }
}
