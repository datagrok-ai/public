import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import {visibleHyperparametersOf} from '../engines/engine';
import {METRIC_LABELS, MetricId} from '../metrics/metrics';
import {ESTIMATED_COUNTS, Quality, qualityAdvice, QUALITY_COLORS, QUALITY_LABELS, QualityColor, qualityRows,
  qualityText} from '../metrics/quality';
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

  /** The quality of [run]: the state's mark and word in its colour, its text and recommendation, then, unless
   * [isShort], the table of its values under the primary metric's label (the judged split's row bold), the rows' notes
   * and, in grey, a note when the counts are estimated; null without a quality. */
  static statusTooltip(run: SessionRun, isShort = false): HTMLElement | null {
    const quality = RunInfo.qualityOfRun(run);
    if (quality === undefined)
      return null;
    const head = [ui.divH(RunInfo.stateMark(quality),
      `forge-quality-tip-state ${COLOR_CLASSES[QUALITY_COLORS[quality.state]]}`), ui.divText(qualityText(quality)),
    ui.divText(qualityAdvice(quality))];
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

  /** The state's mark (a check for a green state, else `!`) and its word. */
  private static stateMark(quality: Quality): HTMLElement[] {
    return [ui.div([QUALITY_COLORS[quality.state] === 'good' ? ui.iconFA('check') : ui.span(['!'])], 'forge-card-mark'),
      ui.span([QUALITY_LABELS[quality.state]])];
  }

  private static captionOf(p: DG.Property): string {
    return DG.StringUtils.camelCaseToSentence(p.caption || p.name);
  }
}
