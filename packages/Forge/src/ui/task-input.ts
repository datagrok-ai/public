import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import {ModelTask} from '../generated/db';
import {TargetTasks, targetTasksOf} from '../training/target-task';
import {LimitInputs} from './limit-inputs';
import {termHtml, termTooltip} from './term-tooltip';
import {TuneSettings} from './tune-settings';

const CLASSIFICATION = 'Classification';
const REGRESSION = 'Regression';
const NO_TARGET: TargetTasks = {isChoosable: false, task: 'regression', values: 0};

/** The **Task** radio (Classification / Regression), shown only for a target that allows both
 * ({@link targetTasksOf}): an integer target with 2 to 20 values. */
export class TaskInput {
  readonly input: DG.InputBase<string | null>;
  private tasks: TargetTasks = NO_TARGET;
  private targetName = '';

  constructor(onChanged: () => void) {
    this.input = ui.input.radio('Task', {items: [CLASSIFICATION, REGRESSION], value: REGRESSION, nullable: false,
      tooltipText: termHtml('task'), onValueChanged: () => onChanged()});
    this.input.root.classList.add('forge-inline-radio');
    LimitInputs.bindOptionTooltips(this.input,
      (option) => () => termTooltip(option.textContent === CLASSIFICATION ? 'classification' : 'regression'));
    ui.setDisplay(this.input.root, false);
  }

  /** The chosen task, or the target's only one while the radio is hidden. */
  get task(): ModelTask {
    return !this.tasks.isChoosable ? this.tasks.task : this.input.value === CLASSIFICATION ? 'classification' :
      'regression';
  }

  /** A new [target]: the radio shows for a target that allows both tasks, set to its default without telling the
   * owner. */
  update(target: DG.Column | null): void {
    this.tasks = target === null ? NO_TARGET : targetTasksOf(target);
    this.targetName = target?.name ?? '';
    this.restore(this.tasks.task);
    this.refresh();
  }

  /** Sets the radio to [task] without telling the owner; a task the target does not allow is ignored. */
  restore(task: ModelTask): void {
    const value = task === 'classification' ? CLASSIFICATION : REGRESSION;
    if (this.tasks.isChoosable && this.input.value !== value)
      TuneSettings.silently(this.input, () => this.input.value = value);
  }

  /** The visibility and the caption's tooltip with the target's count of values. */
  private refresh(): void {
    ui.setDisplay(this.input.root, this.tasks.isChoosable);
    this.input.setTooltip(termHtml('task',
      this.tasks.isChoosable ? [`'${this.targetName}' has ${this.tasks.values} different values.`] : []));
  }
}
