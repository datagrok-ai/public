import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import {ModelTask} from '../generated/db';
import {DEFAULT_SEED, FOLDS, FOLDS_RANGE, TEST_FRACTION, TEST_FRACTION_RANGE, ValidationSettings}
  from '../training/k-fold';
import {MAX_SEED} from '../training/train-model';
import {CollapsibleGroup} from './collapsible-group';
import {describeOptions, TermKey, termHtml} from './term-tooltip';

const STRATIFIED = 'K-fold, stratified';
const K_FOLD = 'K-fold';
const HOLD_OUT = 'Hold-out';
const SCHEME_TERMS: {[item: string]: TermKey} = {[STRATIFIED]: 'stratifiedKFold', [K_FOLD]: 'kFold',
  [HOLD_OUT]: 'holdOut'};

/** The **Validation** group of the Train view, collapsed at first: Scheme, Folds (k-fold) or Hold-out fraction
 * (hold-out), Shuffle and Split seed (enabled while Shuffle is on). K-fold, stratified is listed for a classification
 * target only, and is its default. */
export class ValidationInputs {
  readonly group: CollapsibleGroup;
  readonly scheme: DG.ChoiceInput<string | null>;
  readonly folds: DG.InputBase<number | null>;
  readonly holdOutFraction: DG.InputBase<number | null>;
  readonly shuffle: DG.InputBase<boolean>;
  readonly seed: DG.InputBase<number | null>;
  private isClassification = true;
  /** The scheme of the last classification target, given back when a classification target follows a regression;
   * null before the first regression. */
  private classificationScheme: string | null = null;

  constructor(onChanged: () => void) {
    this.scheme = ui.input.choice<string | null>('Scheme', {items: [STRATIFIED, K_FOLD, HOLD_OUT], value: STRATIFIED,
      nullable: false, tooltipText: termHtml('validationScheme'),
      onValueChanged: () => {
        this.updateVisibility();
        onChanged();
      }});
    this.describeSchemes();
    const [fewestFolds, mostFolds] = FOLDS_RANGE;
    this.folds = ui.input.int('Folds', {value: FOLDS, min: fewestFolds, max: mostFolds, nullable: false,
      tooltipText: termHtml('folds'), onValueChanged: onChanged});
    const [fewest, most] = TEST_FRACTION_RANGE;
    this.holdOutFraction = ui.input.float('Hold-out fraction', {value: TEST_FRACTION, min: fewest, max: most,
      step: 0.05, nullable: false, tooltipText: termHtml('holdOutFraction'), onValueChanged: onChanged});
    this.shuffle = ui.input.bool('Shuffle', {value: true, tooltipText: termHtml('shuffle'),
      onValueChanged: () => {
        this.updateVisibility();
        onChanged();
      }});
    this.seed = ui.input.int('Split seed', {value: DEFAULT_SEED, min: 0, max: MAX_SEED, nullable: false,
      showPlusMinus: false, tooltipText: termHtml('splitSeed'), onValueChanged: onChanged});
    this.group = new CollapsibleGroup('Validation', this.inputs.map((input) => input.root), false);
    this.updateVisibility();
  }

  get inputs(): DG.InputBase[] {
    return [this.scheme, this.folds, this.holdOutFraction, this.shuffle, this.seed];
  }

  /** The inputs whose values the validation uses now: Folds or Hold-out fraction for the scheme, Split seed when
   * shuffled. */
  get usedInputs(): DG.InputBase[] {
    const isHoldOut = this.scheme.value === HOLD_OUT;
    return [this.scheme, isHoldOut ? this.holdOutFraction : this.folds, this.shuffle,
      ...(this.shuffle.value ? [this.seed] : [])];
  }

  get seedValue(): number {
    return this.seed.value ?? DEFAULT_SEED;
  }

  /** The validation as chosen; the hold out of a classification is stratified. */
  settings(): ValidationSettings {
    const scheme = this.scheme.value;
    return {scheme: scheme === HOLD_OUT ? 'holdout' : 'kfold', folds: this.folds.value ?? FOLDS,
      testFraction: this.holdOutFraction.value ?? TEST_FRACTION, stratified: scheme !== K_FOLD,
      shuffle: this.shuffle.value};
  }

  /** Lists the schemes of [task] (null without a target: unchanged). A regression has no stratified one, so K-fold
   * replaces it; the classification's scheme is remembered and comes back with the next classification, unless the
   * user picked another scheme meanwhile, which stays. */
  update(task: ModelTask | null): void {
    const isClassification = task === null ? this.isClassification : task === 'classification';
    if (isClassification === this.isClassification)
      return;
    this.isClassification = isClassification;
    const value = this.scheme.value;
    if (!isClassification)
      this.classificationScheme = value;
    const regressionScheme = this.classificationScheme === STRATIFIED ? K_FOLD : this.classificationScheme;
    this.scheme.items = isClassification ? [STRATIFIED, K_FOLD, HOLD_OUT] : [K_FOLD, HOLD_OUT];
    this.describeSchemes();
    this.scheme.value = isClassification ?
      (value === regressionScheme ? this.classificationScheme : value) : regressionScheme;
  }

  private describeSchemes(): void {
    describeOptions(this.scheme.input, (label) => SCHEME_TERMS[label]);
  }

  /** Sets the inputs to [validation] and [seed], as a user would. */
  restore(validation: ValidationSettings, seed: number): void {
    this.scheme.value = validation.scheme === 'holdout' ? HOLD_OUT :
      validation.stratified && this.isClassification ? STRATIFIED : K_FOLD;
    this.folds.value = validation.folds;
    this.holdOutFraction.value = validation.testFraction;
    this.shuffle.value = validation.shuffle;
    this.seed.value = seed;
  }

  private updateVisibility(): void {
    const isHoldOut = this.scheme.value === HOLD_OUT;
    ui.setDisplay(this.folds.root, !isHoldOut);
    ui.setDisplay(this.holdOutFraction.root, isHoldOut);
    this.seed.enabled = this.shuffle.value;
  }
}
