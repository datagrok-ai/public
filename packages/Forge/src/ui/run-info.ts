import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import {visibleHyperparametersOf} from '../engines/engine';
import {METRIC_LABELS, MetricId} from '../metrics/metrics';
import {ESTIMATED_COUNTS, Quality, QUALITY_COLORS, QUALITY_LABELS, QualityColor, qualityRows,
  qualityText} from '../metrics/quality';
import {ComparisonVerdict, ModelOrigin} from '../training/comparison';
import {runQualityOf} from '../training/stored-quality';
import {metricIdsOf, valueColumns} from './metrics-table';
import {SessionRun} from './runs-panel';
import {TuneStatus} from './tune-settings';

const SETTINGS_KINDS: Record<TuneStatus, string> = {'Default': 'Default settings',
  'Customized': 'Customized settings', 'Auto-tuned': 'Auto-tuned settings'};
const AUTO_TUNED_MODEL = 'Auto-tuned model';
const COLOR_CLASSES: Record<QualityColor, string> = {good: 'forge-card-ok', warn: 'forge-card-warn',
  bad: 'forge-card-bad'};

/** A setting of a run's method as **Method settings** lists it. */
export interface MethodSetting {
  caption: string;
  value: string;
  /** The setting's Manual input tooltip; '' without one. */
  description: string;
}

/** What a trained model's run shows in **Compared models**, its heading and the context panel: its settings, its
 * kind, its metrics and its quality. */
export class RunInfo {
  static readonly NO_SETTINGS = 'This method has no settings.';

  /** How [run]'s settings were chosen: `Default settings`, `Customized settings`, `Auto-tuned settings`, or
   * `Auto-tuned model` for the winner of a Find best model search over two methods or more. */
  static kindLine({settingsStatus, search}: Pick<SessionRun, 'settingsStatus' | 'search'>): string {
    return settingsStatus === 'Auto-tuned' && search?.mode === 'best' && (search.methods?.length ?? 0) > 1 ?
      AUTO_TUNED_MODEL : SETTINGS_KINDS[settingsStatus];
  }

  /** `found` for a model of a best model search, `tuned` for a Tune's or any Auto-tuned one, else `hand`. */
  static originOf({search, settingsStatus}: Pick<SessionRun, 'search' | 'settingsStatus'>): ModelOrigin {
    return search?.mode === 'best' ? 'found' :
      search?.mode === 'tune' || settingsStatus === 'Auto-tuned' ? 'tuned' : 'hand';
  }

  /** Every visible setting of [run] with its caption, value and description (its Manual input's tooltip); none for a
   * method without settings. */
  static settingsOf({engine, hyperparameters}: Pick<SessionRun, 'engine' | 'hyperparameters'>): MethodSetting[] {
    return visibleHyperparametersOf(engine).map((p) => ({caption: RunInfo.captionOf(p),
      value: String(hyperparameters[p.name] ?? ''), description: p.description ?? ''}));
  }

  /** [settings] as a name-value table, one pair a row, each name and value with its description as the tooltip. */
  static settingsTable(settings: MethodSetting[]): HTMLTableElement {
    const described = (setting: MethodSetting, text: string) => {
      const element = ui.span([text]);
      if (setting.description !== '')
        ui.tooltip.bind(element, setting.description);
      return element;
    };
    const table = ui.table(settings, (s) => [described(s, s.caption), described(s, s.value)]);
    table.classList.add('forge-settings-table');
    return table;
  }

  /** Whether [run]'s method has a visible setting; false without a run. */
  static hasSettings(run: Pick<SessionRun, 'engine'> | undefined): boolean {
    return run !== undefined && visibleHyperparametersOf(run.engine).length > 0;
  }

  /** The kind {@link kindLine} the model tooltip of a row shows; none for a method without settings. */
  static headKind(run: Pick<SessionRun, 'engine' | 'settingsStatus' | 'search'>): string | undefined {
    return RunInfo.hasSettings(run) ? RunInfo.kindLine(run) : undefined;
  }

  /** Every metric of [run] with its Train and Validation values (never the Test of a search with a hold out), the row
   * of [metric] highlighted. */
  static metricsTooltip(run: SessionRun, metric: MetricId): HTMLElement {
    if (run.metrics === undefined)
      return ui.divText('No metrics');
    const columns = valueColumns({metrics: run.metrics}).filter(([column]) => column !== 'Test');
    const ids = metricIdsOf({metrics: run.metrics});
    const table = ui.table(ids, (id) => [METRIC_LABELS[id], ...columns.map(([, v]) => v[id]?.toFixed(3) ?? '')],
      ['Metric', ...columns.map(([column]) => column)]);
    table.classList.add('forge-card-tip-table');
    if (ids.includes(metric))
      table.rows[ids.indexOf(metric) + 1].classList.add('forge-card-tip-selected');
    return table;
  }

  /** The quality of [run]: the state's mark and word in its colour, its text and the split it was judged on, then,
   * unless [isShort], the table of its values under the primary metric's label (the judged split's row bold), the
   * rows' notes and, in grey, a note when the counts are estimated; null without a quality. */
  static statusTooltip(run: SessionRun, isShort = false): HTMLElement | null {
    const quality = RunInfo.qualityOfRun(run);
    if (quality === undefined)
      return null;
    const head = [ui.divH(RunInfo.stateMark(quality),
      `forge-quality-tip-state ${COLOR_CLASSES[QUALITY_COLORS[quality.state]]}`), ui.divText(qualityText(quality)),
    ui.divText(RunInfo.judgedLine(quality, run))];
    if (isShort)
      return ui.divV(head, 'forge-tooltip forge-quality-tip');
    const all = qualityRows(quality);
    const rows = all.filter((row) => row.note === undefined);
    const table = ui.table(rows, (row) => [row.caption, row.value], [METRIC_LABELS[quality.metric], '']);
    table.classList.add('forge-card-tip-table', 'forge-card-status-tip-table');
    for (const [i, row] of rows.entries()) {
      if (row.isJudged)
        table.rows[i + 1].classList.add('forge-card-tip-selected');
    }
    const notes = all.flatMap((row) => row.note === undefined ? [] : [ui.divText(row.note)]);
    const estimated = quality.isEstimated ? [ui.divText(ESTIMATED_COUNTS, 'forge-tooltip-minor')] : [];
    return ui.divV([...head, table, ...notes, ...estimated], 'forge-tooltip forge-quality-tip');
  }

  /** `Judged on Test (<n> rows).`, `Judged on Validation (<k> folds).` or, for a hold out, `Judged on Validation
   * (<n> rows).`; without the count when it is unknown. */
  static judgedLine(quality: Quality, {validation}: Pick<SessionRun, 'validation'>): string {
    const isTest = quality.split === 'test';
    const rows = isTest ? quality.testRows ?? quality.rows : quality.rows;
    const count = !isTest && validation.scheme === 'kfold' ? `${validation.folds} folds` :
      rows === undefined ? undefined : `${rows} rows`;
    return `Judged on ${isTest ? 'Test' : 'Validation'}${count === undefined ? '' : ` (${count})`}.`;
  }

  /** The quality of [run]'s record ({@link runQualityOf}); undefined without metrics or a quality. */
  static qualityOfRun({metrics, search}: Pick<SessionRun, 'metrics' | 'search'>): Quality | undefined {
    return runQualityOf(metrics, search);
  }

  /** A run's quality state ([quality], its {@link qualityOfRun}) in its colour; hidden without a quality. */
  static statusOf(quality: Quality | undefined): HTMLElement {
    const status = ui.divH(quality === undefined ? [] : RunInfo.stateMark(quality), 'forge-card-status');
    ui.setDisplay(status, quality !== undefined);
    if (quality !== undefined) {
      status.classList.add(COLOR_CLASSES[QUALITY_COLORS[quality.state]]);
      status.dataset.forgeQuality = quality.state;
    }
    return status;
  }

  /** The comparison's [verdict] as a run's status shows a state: the mark and the text in its colour; an amber one
   * with its reason as the tooltip. */
  static verdictOf(verdict: ComparisonVerdict): HTMLElement {
    const status = ui.divH(RunInfo.markOf(verdict.color, verdict.text),
      `forge-card-status forge-verdict ${COLOR_CLASSES[verdict.color]}`);
    status.dataset.forgeVerdict = verdict.color;
    const reason = verdict.reason;
    if (reason !== undefined)
      ui.tooltip.bind(status, () => ui.divText(reason));
    return status;
  }

  private static stateMark(quality: Quality): HTMLElement[] {
    return RunInfo.markOf(QUALITY_COLORS[quality.state], QUALITY_LABELS[quality.state]);
  }

  /** The mark of [color] (a check for green, else `!`) and [text]. */
  private static markOf(color: QualityColor, text: string): HTMLElement[] {
    return [ui.div([color === 'good' ? ui.iconFA('check') : ui.span(['!'])], 'forge-card-mark'), ui.span([text])];
  }

  private static captionOf(p: DG.Property): string {
    return DG.StringUtils.camelCaseToSentence(p.caption || p.name);
  }
}
