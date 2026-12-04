import * as DG from 'datagrok-api/dg';
import {category, expect, test} from '@datagrok-libraries/test/src/test';
import {ChoiceInput, Scope} from '@datagrok-libraries/u2';

import {armsFrame} from '../plan/arms-input';
import {exampleStudy, same} from './example-study';
import {FROZEN_ATLAS_NOTE, PLAN_ATLAS_NOTE, PLAN_TAG, atlasHashOf, atlasNote, parsePlan, planOf, provenance, sha256Hex}
  from '../plan/plan-file';
import {SHEET_WIDTH, forPaper, reportHtml} from '../documents/report';
import {PlanFrames} from '../data/frames';
import {parseStudy, stamped, studyOf} from '../data/study-file';

category('Provenance', () => {
  test('sha256 of a known string', async () => {
    expect(await sha256Hex('abc'), 'ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad');
  });

  test('the atlas hash does not depend on the checkout\'s line ends', async () => {
    expect(await atlasHashOf('a\r\nb\r\n') === await atlasHashOf('a\nb\n'), true);
    expect(await atlasHashOf('a\nb\n') === await sha256Hex('a\nb\n'), true);
  });

  test('the current provenance is a hash and a version, cached', async () => {
    const p = await provenance();
    expect(/^[0-9a-f]{64}$/.test(p.atlas), true);
    expect(p.app.length > 0, true);
    expect((await provenance()).atlas, p.atlas);
  });

  test('a different atlas hash gives the sentence, the same or none says nothing', async () => {
    const now = await provenance();
    expect((await atlasNote({atlas: 'f'.repeat(64), app: '0'}, PLAN_ATLAS_NOTE)), PLAN_ATLAS_NOTE);
    expect((await atlasNote({atlas: 'f'.repeat(64), app: '0'}, FROZEN_ATLAS_NOTE)), FROZEN_ATLAS_NOTE);
    expect(await atlasNote(now, PLAN_ATLAS_NOTE), null);
    expect(await atlasNote(undefined, PLAN_ATLAS_NOTE), null);
  });

  test('the report says where its plan\'s atlas differs, and where it records none', async () => {
    const sub = async (planAtlas?: string | null) => {
      const html = await reportHtml({title: 'T', stage: 'Monitor', meta: null, content: document.createElement('div'),
        planAtlas});
      return html.match(/class="pmx-report-sub">([^<]*)</)![1];
    };
    const now = (await provenance()).atlas;
    expect((await sub('f'.repeat(64))).includes('its plan: atlas ffffffffffff'), true);
    expect((await sub(null)).includes('its plan: atlas not recorded'), true);
    expect((await sub(undefined)).includes('its plan'), false);
    expect((await sub(now)).includes('its plan'), false);
  });

  test('a choice in the text prints the word picked: "Randomize on a Thursday" (QA 0.1.5 night r1)', async () => {
    const root = Scope.root('report choice test');
    try {
      const day = root.build(() => new ChoiceInput({items: ['Monday', 'Thursday'], value: 'Thursday',
        nullable: false}));
      const content = document.createElement('div');
      content.append(Object.assign(document.createElement('span'), {textContent: 'Randomize on a '}), day.root,
        Object.assign(document.createElement('span'), {textContent: ' (day 0)'}));
      const html = await reportHtml({title: 'T', stage: 'Plan', meta: null, content});
      // (the words around it stay in their own spans: read as text, and the pick in bold)
      expect(html.replace(/<[^>]+>/g, '').includes('Randomize on a Thursday (day 0)') && html.includes('<b>Thursday</b>'),
        true, html.slice(html.indexOf('Randomize'), html.indexOf('Randomize') + 300));
    } finally {
      root.dispose();
    }
  });

  test('the report keeps no step on how to work the screen (#24)', async () => {
    const content = document.createElement('div');
    content.append(Object.assign(document.createElement('p'), {textContent: 'Body weight as weighed, tumor ' +
      'included: switch on Tumor-corrected to see the animal’s own weight. On day 16 the tumor weighs 1 g.'}),
    Object.assign(document.createElement('p'), {textContent: 'Each animal. Click an animal for its curve.'}));
    const html = await reportHtml({title: 'T', stage: 'Analyze', meta: null, content});
    expect(html.includes('switch on Tumor') || html.includes('Click an animal'), false, html);
    expect(html.includes('Body weight as weighed, tumor included. On day 16 the tumor weighs 1 g.'), true, html);
    expect(html.includes('Each animal.'), true, html);
  });

  test('the report is a document: no controls, figures as a table, † for the welfare limits (dev QA, user 1)',
    async () => {
      const page = document.createElement('div');
      page.innerHTML = '<div class="u2-input-root"><span>Tumor-corrected</span><span role="switch"></span></div>' +
        '<p>See <a href="#">the protocol</a> first.</p><button>Add…</button>' +
        '<div class="grid"><div class="u2-stat-card"><div class="u2-stat-value">90%</div>' +
        '<div class="pmx-stat-sub">A + B</div><span class="u2-stat-label">Best TGI · day 16</span>' +
        '<div class="u2-stat-delta">+5%</div></div></div>' +
        '<table><tr><td>A + B</td><td>Slows growth<span class="pmx-nci-mark" role="button" data-group="A + B" ' +
        'data-criteria="weight loss over 20%">!</span></td></tr></table>';
      forPaper(page);
      const text = page.textContent ?? '';
      expect(text.includes('Tumor-corrected') || text.includes('Add…') || text.includes('+5%'), false, text);
      expect(page.querySelector('a, [role], .u2-stat-card, .grid'), null, page.innerHTML);
      expect(text.includes('See the protocol first.'), true, text);
      const figures = page.querySelector('table.pmx-r-figures')!;
      expect([...figures.querySelectorAll('td')].map((td) => td.textContent).join(' | '),
        'Best TGI · day 16 | 90%A + B');
      expect(page.querySelector('.pmx-r-flag')?.textContent, '†');
      expect(text.includes('† Over the welfare limits: A + B, weight loss over 20%.'), true, text);
    });

  test('the report\'s figures at the sheet\'s text width, never wider: labels at the type scale (QA 0.1.5 V1-5)',
    async () => {
      // A4 less the @page's 15 mm margins: a chart's 12 px label prints at 9 pt, the text's size
      expect(SHEET_WIDTH, 680);
      const content = document.createElement('div');
      const viewer = Object.assign(document.createElement('div'), {className: 'd4-viewer'});
      viewer.style.cssText = 'width: 300px; height: 100px';
      content.append(viewer);
      document.body.append(content);
      try {
        const html = await reportHtml({title: 'T', stage: 'Analyze', meta: null, content});
        expect(html.includes('max-width: 680px'), true, html);
      } finally {
        content.remove();
      }
    });

  test('the report signs its pages, not the browser: PMX Studio, its version, the study, the date, the page',
    async () => {
      const html = await reportHtml({title: 'Study X', stage: 'Analyze', meta: null,
        content: document.createElement('div')});
      const app = (await provenance()).app;
      expect(html.includes(`@bottom-left{content:"PMX Studio ${app} · Study X · `), true);
      expect(html.includes('counter(page) " of " counter(pages)'), true);
      expect(html.includes('@top-left{content:""}'), true, 'the browser\'s header off');
    });

  const study = (extra: object) => JSON.stringify({format: 'pmx-study', version: 1, name: 's', plan: null, looks: '',
    humane: null, rows: [], log: [], ...extra});

  test('a study keeps its provenance and an old one has none', async () => {
    const p = {atlas: 'a'.repeat(64), app: '1.2.3'};
    same(parseStudy(study({provenance: p})).provenance, p);
    expect(parseStudy(study({})).provenance === undefined, true);
    expect(parseStudy(study({provenance: {atlas: 1}})).provenance === undefined, true);
  });

  test('a study keeps where its volumes come from; a damaged source is dropped', async () => {
    const p = {atlas: 'a'.repeat(64), app: '1.2.3', volume: {formula: 'LW2/2', source: 'deduced'}};
    same(parseStudy(study({provenance: p})).provenance, p);
    same(parseStudy(study({provenance: {volume: {formula: null, source: 'given'}}})).provenance,
      {volume: {formula: null, source: 'given'}});
    expect(parseStudy(study({provenance: {volume: {formula: 'L*W', source: 'computed'}}})).provenance === undefined,
      true);
  });

  test('the study export writes the current provenance', async () => {
    const df = await exampleStudy();
    same((await stamped(studyOf(df, 2000))).provenance, await provenance());
  });

  test('a plan round-trips its provenance; an old or damaged one reads unchanged', async () => {
    const plan = parsePlan((await exampleStudy()).getTag(PLAN_TAG)!);
    const p = {atlas: 'b'.repeat(64), app: '1.2.3'};
    same(parsePlan(JSON.stringify({...plan, provenance: p})).provenance, p);
    const {provenance: _, ...old} = plan as any;
    same(parsePlan(JSON.stringify(old)), old);
    expect('provenance' in parsePlan(JSON.stringify({...plan, provenance: 'x'})), false);
    expect('provenance' in parsePlan(JSON.stringify({...plan, provenance: {atlas: 1}})), false);
  });

  test('planOf writes the current provenance', async () => {
    const fc = DG.Func.find({package: 'PmxStudio', name: 'pmxPlanStudy'})[0].prepare({line: 'MC38', endpoint: 1000,
      power: 80, correction: 'holm', compareSchedules: false,
      arms: armsFrame([{name: 'Cpd-A', therapy: 'small_molecule', metric: 'TGI', effect: 60}])});
    await fc.call();
    const f = Object.fromEntries(['plan', 'armResults', 'powerCurve'].map((o) => [o, fc.outputs[o]])) as
      unknown as PlanFrames;
    same((await planOf('P', fc, f)).provenance, await provenance());
  }, {timeout: 120000});
});
