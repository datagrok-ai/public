import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import {category, expect, test} from '@datagrok-libraries/test/src/test';
import {METRIC_IDS} from '../metrics/metrics';
import {Quality, qualityAdvice, QUALITY_LABELS, QualityState} from '../metrics/quality';
import {STATISTIC_IDS} from '../metrics/statistics';
import {INSIGHT_TERMS} from '../training/insights';
import {PANEL_TEXTS} from '../ui/results-viewers';
import {visibleHyperparametersOf} from '../engines/engine';
import {EngineRegistry} from '../engines/engine-registry';
import {TrainView} from '../ui/train-view';
import {awaitTrained, closeTrainView, openIris, TIMEOUT, xgboost} from './test-data';
import {INPUT_TEXTS, inputHtml, inputTooltip, SETTING_NOTES, settingNote, settingText, settingTextOf, Term, TERM_KEYS,
  termHtml, TERMS, termText, termTooltip} from '../ui/term-tooltip';

const CAPS = {title: 48, what: 140, howToRead: 140};
const NOTE_WORDS = 8;

/** The words of [line]: its tokens with a letter; numbers and symbols do not count. */
const wordsOf = (line: string) => line.split(' ').filter((token) => /[A-Za-z]/.test(token)).length;
const namespaceOf = (nqName: string) => nqName.split(':')[0].toLowerCase();

/** Checks that [text] has a title, a what line and at most one grey line, each one line within its cap. */
function expectLines(key: string, text: Term): void {
  for (const part of ['title', 'what', 'howToRead'] as const) {
    const line = text[part];
    if (part === 'howToRead' && line === undefined)
      continue;
    expect(line !== undefined && line.trim().length > 0 && !line.includes('\n') && line.length <= CAPS[part], true,
      `${key}.${part}: ${line}`);
  }
}

category('UI: Terms', () => {
  test('every term has a title, a what line and at most one grey line', async () => {
    for (const key of TERM_KEYS)
      expectLines(key, TERMS[key]);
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
    for (const text of Object.values(INPUT_TEXTS)) {
      inputTooltip(text, ['x']);
      inputHtml(text, ['x']);
    }
  });

  test('every input text has a title, a what line and at most one grey line', async () => {
    for (const [key, text] of Object.entries(INPUT_TEXTS))
      expectLines(key, text);
  });

  test('inputHtml and inputTooltip have the term layout without the term class', async () => {
    const withGrey: Term = {title: 'T', what: 'W.', howToRead: 'H.'};
    const plain: Term = {title: 'T', what: 'W.'};
    const count = (html: string, selector: string) => {
      const host = ui.div();
      host.innerHTML = html;
      return host.querySelectorAll(selector).length;
    };
    const html = inputHtml(withGrey);
    expect(`${count(html, '.forge-tooltip')} ${count(html, '.forge-term')} ${count(html, '.forge-tooltip-title')} ` +
      `${count(html, '.forge-tooltip-minor')}`, '1 0 1 1');
    expect(count(inputHtml(plain), '.forge-tooltip-minor'), 0);
    const withValues = inputHtml(plain, ['<i>x</i>']);
    expect(`${count(withValues, '.forge-term-values')} ${count(withValues, 'i')}`, '1 0');

    const element = inputTooltip(withGrey);
    expect(`${element.childElementCount} ${element.classList.contains('forge-term')}`, '3 false');
    expect(inputTooltip(plain).childElementCount, 2);
    expect(inputTooltip(withGrey, ['x']).childElementCount, 4);
    expect(termTooltip('auc').classList.contains('forge-term'), true);
  });

  test('settingText splits a description at its first sentence', async () => {
    const cases: [string | null, string[], string | null, string | undefined][] = [
      ['A. B.', [], 'A.', 'B.'],
      ['A, e.g. 100 or 64,32.', [], 'A, e.g. 100 or 64,32.', undefined],
      ['Shrinkage of 0.5 each.', [], 'Shrinkage of 0.5 each.', undefined],
      ['Largest depth. 0 means no limit.', [], 'Largest depth.', '0 means no limit.'],
      ['No period', [], 'No period', undefined],
      ['  If true, x. If false, y.  ', [], 'If true, x.', 'If false, y.'],
      ['Type,e.g. a or b. This decides.', [], 'Type,e.g. a or b.', 'This decides.'],
      ['Uniform: a. Distance: b.', ['Uniform', 'Distance'], 'Uniform: a. Distance: b.', undefined],
      ['Uses `x` here.', [], 'Uses x here.', undefined],
      ['', [], null, undefined],
      [null, [], null, undefined],
    ];
    for (const [description, choices, what, howToRead] of cases) {
      const text = settingText('Caption', description, choices);
      expect(text?.what ?? null, what, `${description}: what`);
      expect(text?.howToRead === howToRead, true, `${description}: ${text?.howToRead}`);
      if (text !== null)
        expect(text.title, 'Caption');
    }
  });

  test('settingText loses nothing on the stand\'s methods', async () => {
    for (const engine of EngineRegistry.discover()) {
      for (const p of visibleHyperparametersOf(engine)) {
        if (!p.description)
          continue;
        const text = settingText(p.caption || p.name, p.description, p.choices ?? []);
        const normalized = p.description.trim().replace(/\s+/g, ' ').replace(/`([^`]*)`/g, '$1');
        expect(text !== null && text.what.length > 0, true, `${engine.name}.${p.name}: no what line`);
        expect([text?.what, text?.howToRead].filter(Boolean).join(' '), normalized, `${engine.name}.${p.name}`);
      }
    }
  });

  test('settingText puts a note in place of the grey line', async () => {
    const long = settingText('C', 'A. B c.', [], 'N.');
    expect(`${long?.what} ${long?.howToRead}`, 'A. N.');
    const short = settingText('C', 'A.', [], 'N.');
    expect(`${short?.what} ${short?.howToRead}`, 'A. N.');
    expect(settingText('C', '', [], 'N.') === null, true);
    expect(settingText('C', 'A. B c.', [])?.howToRead, 'B c.');
  });

  test('settingNote finds a note by the method\'s function and the setting', async () => {
    const engine = xgboost();
    const train = engine.functions.train;
    const iterations = SETTING_NOTES['Eda:trainXGBooster'].iterations;
    expect(settingNote(train?.nqName, 'iterations'), iterations);
    expect(settingNote('EDA:TRAINXGBOOSTER', 'iterations'), iterations);
    expect(settingNote(train?.nqName, 'lambda') === undefined, true);
    expect(settingNote(undefined, 'iterations') === undefined, true);
    const properties = visibleHyperparametersOf(engine);
    for (const name of ['lambda', 'iterations']) {
      const p = properties.find((x) => x.name === name);
      if (p === undefined)
        throw new Error(`XGBoost.${name}: no such setting`);
      const grey = settingTextOf(name, p, train)?.howToRead;
      const own = settingText(name, p.description, p.choices ?? [])?.howToRead;
      expect(grey, name === 'iterations' ? iterations : own, `XGBoost.${name}`);
    }
  });

  test('the Train view gives a method setting its note', async () => {
    const iris = await openIris();
    const tooltips: string[] = [];
    const setTooltip = DG.InputBase.prototype.setTooltip;
    DG.InputBase.prototype.setTooltip = function(this: DG.InputBase, msg: string, check?: (() => boolean) | null) {
      tooltips.push(msg);
      return setTooltip.call(this, msg, check ?? null);
    };
    let view: TrainView | undefined;
    try {
      view = await TrainView.create(iris, 'XGBoost');
      grok.shell.addView(view);
      await awaitTrained(view);
    } finally {
      DG.InputBase.prototype.setTooltip = setTooltip;
      if (view !== undefined)
        await closeTrainView(view, [iris]);
    }
    const note = SETTING_NOTES['Eda:trainXGBooster'].iterations;
    expect(tooltips.some((html) => html.includes('forge-tooltip-title') && html.includes(note)), true,
      `No tooltip with the note: ${tooltips.length} tooltips`);
  }, {timeout: TIMEOUT});

  test('every note replaces a long grey line of a setting of its method', async () => {
    const engines = EngineRegistry.discover();
    for (const [nqName, notes] of Object.entries(SETTING_NOTES)) {
      if (!engines.some((e) => e.namespace.toLowerCase() === namespaceOf(nqName)))
        continue;
      const engine = engines.find((e) => e.functions.train?.nqName.toLowerCase() === nqName.toLowerCase());
      expect(engine !== undefined, true, `${nqName}: no such train function`);
      const properties = engine === undefined ? [] : visibleHyperparametersOf(engine);
      for (const [name, note] of Object.entries(notes)) {
        const p = properties.find((x) => x.name === name);
        expect(p !== undefined, true, `${nqName}.${name}: no such setting`);
        const rest = settingText(name, p?.description, p?.choices ?? [])?.howToRead;
        expect(rest !== undefined && wordsOf(rest) > wordsOf(note), true,
          `${nqName}.${name}: the description's own grey line is no longer than the note, drop the note: ${rest}`);
        expect(wordsOf(note) <= NOTE_WORDS && note.endsWith('.'), true, `${nqName}.${name}: ${note}`);
      }
    }
  });

  test('no grey line of a method setting is over eight words', async () => {
    const namespaces = new Set(Object.keys(SETTING_NOTES).map(namespaceOf));
    for (const engine of EngineRegistry.discover()) {
      if (!namespaces.has(engine.namespace.toLowerCase()))
        continue;
      for (const p of visibleHyperparametersOf(engine)) {
        const grey = settingTextOf(p.caption || p.name, p, engine.functions.train)?.howToRead;
        expect(grey === undefined || wordsOf(grey) <= NOTE_WORDS, true, `${engine.name}.${p.name}: ${grey}`);
      }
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
    for (const term of INSIGHT_TERMS)
      expect(term in TERMS, true, `${term} has no term`);
  });

  test('the Task radio\'s terms are terms', async () => {
    for (const term of ['task', 'classification', 'regression'])
      expect(term in TERMS, true, `${term} has no term`);
  });
});
