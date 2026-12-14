import * as ui from 'datagrok-api/ui';
import {category, expect, test} from '@datagrok-libraries/test/src/test';
import {METRIC_IDS} from '../metrics/metrics';
import {Quality, qualityAdvice, QUALITY_LABELS, QualityState} from '../metrics/quality';
import {STATISTIC_IDS} from '../metrics/statistics';
import {InsightTerm} from '../training/insights';
import {PANEL_TEXTS} from '../ui/results-viewers';
import {TERM_KEYS, termHtml, TERMS, termText, termTooltip} from '../ui/term-tooltip';

const CAPS = {title: 48, what: 140, howToRead: 140};

category('UI: Terms', () => {
  test('every term has a title, a what line and at most one grey line', async () => {
    for (const key of TERM_KEYS) {
      for (const part of ['title', 'what', 'howToRead'] as const) {
        const line = TERMS[key][part];
        if (part === 'howToRead' && line === undefined)
          continue;
        expect(line !== undefined && line.trim().length > 0 && !line.includes('\n') && line.length <= CAPS[part], true,
          `${key}.${part}: ${line}`);
      }
    }
    expect(TERMS.target.howToRead === undefined, true, 'target has a grey line');
  });

  test('every metric and statistic has a term', async () => {
    for (const id of [...METRIC_IDS, ...STATISTIC_IDS])
      expect(id in TERMS, true, `${id} has no term`);
  });

  test('every panel has a term', async () => {
    for (const [title, term] of Object.values(PANEL_TEXTS))
      expect(term in TERMS, true, `${title} has no term`);
  });

  test('the term tooltip has the lines and the values', async () => {
    const tooltip = termTooltip('auc');
    expect(`${tooltip.classList.contains('forge-term')} ${tooltip.childElementCount} ` +
      `${tooltip.firstElementChild?.classList.contains('forge-tooltip-title')}`, 'true 3 true');
    const withValues = termTooltip('auc', ['x']);
    expect(`${withValues.childElementCount} ${withValues.lastElementChild?.classList.contains('forge-term-values')}`,
      '4 true');
    const target = termTooltip('target');
    expect(`${target.childElementCount} ${target.querySelector('.forge-tooltip-minor') === null}`, '2 true');
  });

  test('termHtml escapes the term and the values', async () => {
    const host = ui.div();
    host.innerHTML = termHtml('target', ['<i>x</i> & y']);
    const values = host.querySelectorAll('.forge-term-values');
    expect(`${host.querySelector('i') === null} ${values.length} ` +
      `${host.querySelectorAll('.forge-tooltip-title').length} ${values[0]?.textContent}`, 'true 1 1 <i>x</i> & y');
    expect(host.querySelectorAll('.forge-tooltip-minor').length, 0);
  });

  test('termText has one line per part', async () => {
    expect(termText('auc').split('\n').length, 3);
    expect(termText('target').split('\n').length, 2);
  });

  test('the builders never throw', async () => {
    for (const key of TERM_KEYS) {
      termTooltip(key, ['x']);
      termHtml(key, ['x']);
      termText(key);
    }
  });

  test('every quality state has a recommendation', async () => {
    const states = Object.keys(QUALITY_LABELS) as QualityState[];
    const rules: Quality['rule'][] = ['notChecked', 'constantTarget', 'rowsUnknown', 'fewRows'];
    const cases: Pick<Quality, 'state' | 'rule'>[] = [...states.map((state) => ({state, rule: 'high' as const})),
      ...rules.map((rule) => ({state: 'uncertain' as const, rule}))];
    for (const q of cases)
      expect(qualityAdvice(q).trim().length > 0, true, `${q.state} ${q.rule} has no recommendation`);
  });

  test('every insight term is a term', async () => {
    const terms: InsightTerm[] = ['classImbalance', 'correlatedFeatures', 'uniqueValues', 'oneSidedErrors'];
    for (const term of terms)
      expect(term in TERMS, true, `${term} has no term`);
  });

  test('the Task radio\'s terms are terms', async () => {
    for (const term of ['task', 'classification', 'regression'])
      expect(term in TERMS, true, `${term} has no term`);
  });
});
