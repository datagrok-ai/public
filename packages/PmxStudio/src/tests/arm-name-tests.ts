import * as DG from 'datagrok-api/dg';
import {category, delay, expect, test} from '@datagrok-libraries/test/src/test';
import {Scope, signal} from '@datagrok-libraries/u2';

import {combinationHint, controlByName, describeArm, findCombinations, noBidi, parseArmName,
  readProblem, regimenDifferences, shortName, therapyOf, untreatedControls} from '../data/arm-name';
import {ArmsInput, armsFrame, armsOf, convertedEffect, independentEffect} from '../plan/arms-input';
import {tcOfTgi} from '../engine/engine';
import {twoControls} from '../analyze/analyze';
import {declaredControl} from '../analyze/study-effect';

// invented names only: the curated labels the parser was measured on stay on the machine that holds them
category('Arm names', () => {
  test('a CRO\'s group label and "mpk" (QA 0.1.4 CRO-8)', async () => {
    const [p] = parseArmName('G2 CMPD-123 10 mpk PO QD');
    expect([p.drug, p.dose?.value, p.dose?.unit, p.route].join('|'), 'CMPD-123|10|mg/kg|p.o.');
    expect(parseArmName('G1 Vehicle').length, 0);
    expect(untreatedControls(['G1 Vehicle', 'G2 CMPD-123 10 mpk PO QD']).join(), 'G1 Vehicle');
    expect(parseArmName('Group 3: Docetaxel 10 mpk IV Q7D')[0].drug, 'Docetaxel');
    // a name that is only a label stays one
    expect(parseArmName('G12')[0].drug, 'G12');
    expect(parseArmName('Gr2 X 10 mpk')[0].drug, 'X');
    expect(parseArmName('Arm 4 - Cpd-B')[0].drug, 'Cpd-B');
    // a letter glued to the digits is a name, not a label
    expect(parseArmName('G12C inhibitor 10 mpk')[0].drug, 'G12C inhibitor');
    expect(parseArmName('G12D inhibitor')[0].drug, 'G12D inhibitor');
    expect(parseArmName('Group A')[0].drug, 'Group A');
  });

  test('two untreated controls are asked about; a treated "control" is not one (QA 0.1.4 CHAOS-3)', async () => {
    expect(untreatedControls(['Vehicle', 'Control', 'Drug A']).join('|'), 'Vehicle|Control');
    expect(untreatedControls(['Vehicle control', 'Untreated']).join('|'), 'Vehicle control|Untreated');
    // a treatment, an isotype or a positive control read from the name: Vehicle, and nothing asked
    for (const other of ['Isotype control', 'Vehicle + anti-PD-1', 'Positive control', 'Rat IgG2a control']) {
      expect(untreatedControls(['Vehicle', other, 'Drug A']).join('|'), 'Vehicle', other);
      expect(controlByName(['Vehicle', other, 'Drug A']), 'Vehicle', other);
    }
    // the one a study's details declare wins, whatever the names (a saved study never asks)
    expect(declaredControl(['Vehicle', 'Control'], {groups: [{group: 'Control', compound: 'PBS'}]} as any), 'Control');
    expect(declaredControl(['Vehicle', 'Control', 'Drug A'], null, ['Drug A', 'Control']), 'Vehicle');
    // a plan whose arms are not all the study's groups says nothing (review of batch 7)
    expect(declaredControl(['Vehicle', 'Control', 'Drug A'], null, ['Drug A', 'Drug B']) === undefined, true);
    expect(twoControls(['Vehicle', 'Control']), '2 groups are named as controls (Vehicle, Control): pick the ' +
      'control in Control group; the others are then analyzed as treatments.');
  });

  test('a short name: each drug cut after its dose, a part without one kept whole', async () => {
    expect(shortName('Trametinib 1 mg/kg p.o. QD + anti-PD-1 10 mg/kg i.p. BIW'), 'Trametinib 1 + anti-PD-1 10');
    expect(shortName('Vehicle'), 'Vehicle');
    expect(shortName('5-FU 20 mg/kg'), '5-FU 20');
  });

  test('drugs, dose, schedule and route of each treatment', async () => {
    const [a, b] = parseArmName('Cpd-X 5 mg/kg Q7D i.p. + anti-PD-1 10 mg/kg twice weekly');
    expect(a.drug, 'Cpd-X');
    expect(JSON.stringify(a.dose), JSON.stringify({value: 5, unit: 'mg/kg'}));
    expect(a.schedule, 'Q7D');
    expect(a.route, 'i.p.');
    expect(b.drug, 'anti-PD-1');
    expect(b.schedule, 'twice weekly');
    expect(describeArm([a]), 'Cpd-X · 5 mg/kg · Q7D · i.p.');
    // one treatment: a parenthesis is a comment; the arm's own control is not a treatment; a dose in Gy is radiation
    expect(parseArmName('Cpd-Y (a TLR7 agonist + carrier)').length, 1);
    expect(parseArmName('Cpd-Y + vehicle').length, 1);
    expect(parseArmName('Cpd-Y + isotype IgG').length, 1);
    expect(parseArmName('Cpd-Y 20 ug i.t. + 8 Gy')[1].key, 'radiation');
    expect(parseArmName('anti-PD-1 in Rag1-/- hosts')[0].drug, 'anti-PD-1');
    // the X1 of a compound's name is not a repeat count; the + after CD8 joins when another antibody follows
    expect(parseArmName('Cpd-X1 5 mg/kg')[0].drug, 'Cpd-X1');
    expect(parseArmName('Cpd-X1 5 mg/kg x3')[0].schedule, '×3');
    expect(findCombinations(['Cpd-X1', 'Cpd-X2', 'Cpd-X1 + Cpd-X2']).length, 1);
    expect(parseArmName('anti-CD8+anti-PD-1').map((p) => p.drug).join(), 'anti-CD8,anti-PD-1');
    // marks after a name are not part of the drug; a name with no letter is no drug (QA 0.1.3 #7, #8)
    expect(parseArmName('Trametinib 1 mg/kg ✓ 中文 ½')[0].drug, 'Trametinib');
    expect(parseArmName('1').length, 0);
    expect(parseArmName('αPD-1 10 mg/kg')[0].drug, 'αPD-1');
  });

  test('under a group\'s name, only what could not be read', async () => {
    expect(readProblem(parseArmName('Cpd-X 20 mg/kg QD i.p.')), '');
    expect(readProblem(parseArmName('anti-PD-1 100 ug i.p. Q3D')), '100 ug: no dose in mg/kg');
    expect(readProblem(parseArmName('Cpd-X 5 mg/kg + anti-PD-1')), 'anti-PD-1: dose not given');
    expect(readProblem(parseArmName('Cpd-X 5 mg/kg + 8 Gy')), '');
  });

  test('a dose below 0 is no dose, and said so; the hyphen of a code is no minus (QA 0.1.3 final #7)', async () => {
    const [neg] = parseArmName('Cpd-A -5 mg/kg');
    expect(neg.dose, null);
    expect(neg.negative, true);
    expect(neg.drug, 'Cpd-A');
    expect(readProblem([neg]), 'Cpd-A: a dose cannot be below 0');
    expect(parseArmName('Cpd-5 mg/kg')[0].negative === undefined, true);
    expect(parseArmName('Cpd-A 5 mg/kg')[0].dose?.value, 5);
  });

  test('a combination giving a drug by another route or schedule than its own arm says which (QA 0.1.3 final #28)',
    async () => {
      expect(regimenDifferences('cpd-a 30 mg/kg qd po + CPD-B 10 mg/kg ip q3dx4',
        ['Cpd-A 30 mg/kg QD PO', 'Cpd-B 10 mg/kg QD PO']).join(), 'CPD-B: i.p. Q3D×4 here, p.o. QD alone');
      expect(regimenDifferences('Cpd-A 30 mg/kg QD + Cpd-B 10 mg/kg', ['Cpd-A 30 mg/kg QD', 'Cpd-B 10 mg/kg QD'])
        .length, 0);
    });

  test('text-direction controls leave a name, typed or escaped in JSON (QA 0.1.3 final #26)', async () => {
    expect(noBidi('Cpd‮-A 5 mg/kg'), 'Cpd-A 5 mg/kg');
    expect(noBidi('{"name": "Cpd\\u202e-A"}', true), '{"name": "Cpd-A"}');
  });

  test('an arm is the combination of two others whatever their doses and spellings', async () => {
    const found = findCombinations(['Cpd-X 5 mg/kg', 'aPD-1', 'Cpd-X 5 mg/kg + anti-PD-1 10 mg/kg']);
    expect(JSON.stringify(found), JSON.stringify([{ab: 2, a: 0, b: 1}]));
    // a single arm described at length is still that drug
    expect(findCombinations(['Cpd-X knockdown', 'anti-PD-1 antibody', 'Cpd-X + anti-PD-1']).length, 1);
    // units: case and the "mg kg-1" spellings are mg/kg
    expect(findCombinations(['Cpd-X 5 MG/KG', 'anti-PD-1', 'Cpd-X 5 mg/kg + anti-PD-1']).length, 1, 'unit case');
    for (const u of ['mg kg-1', 'mg·kg-1', 'mg kg^-1'])
      expect(parseArmName(`Cpd-X 5 ${u}`)[0].dose?.unit, 'mg/kg', u);
    // a drug at two doses, the combination's dose left out: which one is not said
    const two = ['Cpd-X 5 mg/kg', 'Cpd-X 10 mg/kg', 'anti-PD-1', 'Cpd-X + anti-PD-1'];
    expect(findCombinations(two).length, 0, 'ambiguous');
    expect(combinationHint('Cpd-X + anti-PD-1', two.slice(0, 3), false)?.includes('Write the dose of Cpd-X'), true);
    // two doses of one drug, or a drug with another not in the study, are not a combination of the arms
    expect(findCombinations(['Cpd-X 5 mg/kg', 'Cpd-X 10 mg/kg', 'Cpd-X 15 mg/kg']).length, 0);
    expect(findCombinations(['Cpd-X', 'Cpd-Z', 'Cpd-X + Cpd-W']).length, 0);
    // numbered compounds are different drugs
    expect(findCombinations(['Compound 1', 'Compound 2', 'Compound 1 + Compound 2']).length, 1);
    // a triplet: a pair of the study's and a third drug
    expect(JSON.stringify(findCombinations(['Cpd-X + Cpd-Z', 'Cpd-W', 'Cpd-X + Cpd-Z + Cpd-W'])),
      JSON.stringify([{ab: 2, a: 0, b: 1}]));
  });

  test('while a name is typed: a word on combinations only when it points there and none is found yet', async () => {
    const others = ['Cpd-X', 'anti-PD-1'];
    expect(combinationHint('Cpd-X +', others, false) !== null, true);
    expect(combinationHint('combo', others, false) !== null, true);
    expect(combinationHint('anti-PD-1 high dose', others, false) !== null, true, 'another arm\'s drug');
    expect(combinationHint('Cpd-Q 3 mg/kg', others, false), null);
    expect(combinationHint('Cpd-X + anti-PD-1', others, true), null, 'found: the checkbox says it');
    expect(combinationHint('Cpd-X +', ['Cpd-X'], false), null, 'one other arm: no pair to combine');
  });

  test('the kind of treatment read from the name; when in doubt, the one that asks for more animals', async () => {
    const kind = (n: string) => {
      const r = therapyOf(n);
      return r.known ? r.therapy : 'unknown';
    };
    expect(kind('anti-PD-1 10 mg/kg i.p.'), 'immunotherapy');
    expect(kind('aPD-L1'), 'immunotherapy');
    expect(kind('rmIL-12 1 ug'), 'immunotherapy');
    expect(kind('anti-Xyz1 mAb'), 'immunotherapy', 'an antibody nobody placed: the wider spread');
    expect(kind('trastuzumab 10 mg/kg'), 'biologic');
    expect(kind('Cpd-X ADC 3 mg/kg'), 'biologic');
    expect(kind('Cpd-X STING agonist i.t.'), 'immune_agonist');
    expect(kind('CAR-T 1e6 cells i.v.'), 'cell_therapy');
    expect(kind('activated CD8+ T cells'), 'cell_therapy', 'the + of CD8+ joins nothing');
    expect(kind('Cpd-X neoantigen vaccine'), 'vaccine_peptide');
    expect(kind('siXyz8 5 nmol'), 'oligo_rna');
    expect(kind('gemcitabine 50 mg/kg i.p.'), 'small_molecule');
    expect(kind('Cpd-X kinase inhibitor 30 mg/kg p.o.'), 'unknown', 'a small molecule; how it acts, not said');
    expect(kind('Cpd-X 5 mg/kg'), 'unknown', 'a code: small molecule, and the app says it could not tell');
    expect(therapyOf('Cpd-X 5 mg/kg').therapy, 'small_molecule');
    // a combination takes its most variable drug; one drug not placed leaves it not known, with the placed one's kind
    expect(kind('cisplatin 5 mg/kg + anti-PD-1'), 'immunotherapy');
    expect(kind('Cpd-X + cisplatin'), 'unknown');
    expect(therapyOf('Cpd-X + anti-PD-1').placed, 'immunotherapy');
    // radiation is no drug: its companions give the kind; alone, it acts on the tumor
    expect(kind('cisplatin 5 mg/kg + 8 Gy'), 'small_molecule');
    expect(kind('anti-PD-1 + 8 Gy'), 'immunotherapy');
    expect(kind('Cpd-A + RT'), 'unknown');
    expect(kind('8 Gy'), 'small_molecule');
    expect(therapyOf('8 Gy').radiation, true);
    // whole words: "STING", and a "si" code with its number
    expect(kind('Cpd-X testing dose'), 'unknown');
    expect(kind('single dose 5 mg/kg'), 'unknown');
  });
});

category('Arm cards', () => {
  test('the name is the title; the kind read from it, asked in a syngeneic model; TGI or T/C set once', async () => {
    const root = Scope.root('arm cards test');
    let shown: HTMLElement | undefined;
    try {
      const host = signal<string | null>('immunocompetent');
      const metric = signal<'TGI' | 'TC'>('TGI');
      const input = root.build(() => new ArmsInput({host, metric}));
      // in the document: a link outside it does not get clicks
      document.body.append(shown = input.root);
      input.value = armsFrame(['anti-PD-1 10 mg/kg', 'Cpd-X 5 mg/kg p.o.'].map((name) =>
        ({name, therapy: 'small_molecule' as const, metric: 'TGI' as const, effect: 50,
          therapySource: 'name' as const})));
      await delay(50);
      const cards = [...input.root.querySelectorAll<HTMLElement>('.pmx-arm')];
      const grey = (c: HTMLElement) => c.querySelector<HTMLElement>('[data-pmx=understood]')!;
      const therapy = (i: number) => armsOf(input.value)[i].therapy;
      expect((cards[0].querySelector('.pmx-arm-title textarea') as HTMLTextAreaElement).value, 'anti-PD-1 10 mg/kg');
      expect(cards[0].textContent!.includes('Arm 1'), false, 'no "Arm 1" over the name');
      expect(therapy(0), 'immunotherapy', 'read from the name');
      expect(grey(cards[0]).textContent!.includes('immunotherapy (antibody)'), true);
      // a code in a syngeneic model: the question, through the immune system until answered
      expect(therapy(1), 'immune_agonist');
      expect(grey(cards[1]).textContent!.includes('works on the tumor'), true);
      const link = (c: HTMLElement, text: string) =>
        [...grey(c).querySelectorAll<HTMLElement>('.pmx-hint-link')].find((e) => e.textContent === text)!;
      link(cards[1], 'directly').click();
      await delay(50);
      expect(therapy(1), 'small_molecule', 'answered: directly');
      expect(armsOf(input.value)[1].therapySource, 'user');
      // the study's T/C, every arm
      metric.value = 'TC';
      await delay(50);
      expect(armsOf(input.value).map((a) => a.metric).join(), 'TC,TC');
      expect(cards[0].textContent!.includes('Expected T/C'), true);
      // in immunodeficient mice the code is a small molecule, said, not asked (the answer above stays the user's)
      host.value = 'immunodeficient';
      input.value = armsFrame([{name: 'Cpd-Y 5 mg/kg', therapy: 'immune_agonist', metric: 'TGI', effect: 50,
        therapySource: 'name'}]);
      await delay(50);
      expect(therapy(0), 'small_molecule');
      const card = input.root.querySelector<HTMLElement>('.pmx-arm')!;
      expect(grey(card).textContent!.includes('not recognized'), true);
      // a combination is said as one, its drugs' kinds named (QA: it read as an antibody acting through the immune
      // system, the more variable drug it is sized on)
      input.value = armsFrame([{name: 'Trametinib 1 mg/kg + anti-PD-1 10 mg/kg', therapy: 'immunotherapy',
        metric: 'TGI', effect: 50, therapySource: 'name'}]);
      await delay(50);
      expect(grey(input.root.querySelector<HTMLElement>('.pmx-arm')!).textContent!.includes(
        'combination: small molecule + immunotherapy (antibody)'), true);
      // a table without the source column (a script, an older plan): the therapy is the user's, kept
      input.value = DG.DataFrame.fromColumns([DG.Column.fromStrings('name', ['Cpd-Z']),
        DG.Column.fromStrings('therapy', ['cell_therapy']), DG.Column.fromStrings('metric', ['TGI']),
        DG.Column.fromFloat64Array('effect', Float64Array.from([50]))]);
      await delay(50);
      expect(therapy(0), 'cell_therapy');
    } finally {
      root.dispose();
      shown?.remove();
    }
  });

  test('the answer the user gave outlives a new model and name; the reading follows the model', async () => {
    const root = Scope.root('arm cards precedence test');
    let shown: HTMLElement | undefined;
    try {
      const host = signal<string | null>(null);
      const input = root.build(() => new ArmsInput({host}));
      document.body.append(shown = input.root);
      input.value = armsFrame(['Cpd-X 5 mg/kg', 'Cpd-Y', 'Cpd-Z + cisplatin'].map((name) =>
        ({name, therapy: 'small_molecule' as const, metric: 'TGI' as const, effect: 50,
          therapySource: 'name' as const})));
      await delay(50);
      const cards = [...input.root.querySelectorAll<HTMLElement>('.pmx-arm')];
      const grey = (c: HTMLElement) => c.querySelector<HTMLElement>('[data-pmx=understood]')!;
      const therapy = (i: number) => armsOf(input.value)[i].therapy;
      // no model yet (or the atlas loading): the cautious reading, and the question
      expect(therapy(1), 'immune_agonist', 'no host: through the immune system');
      // a combination with a drug not placed: the immune default for it, and the question
      expect(therapy(2), 'immune_agonist');
      expect(grey(cards[2]).textContent!.includes('works on the tumor'), true);
      [...grey(cards[0]).querySelectorAll<HTMLElement>('.pmx-hint-link')].find((e) => e.textContent === 'directly')!
        .click();
      await delay(50);
      host.value = 'immunodeficient';
      await delay(50);
      // the same cards, read again for the new model; the answer stays the user's
      expect(input.root.querySelectorAll('.pmx-arm')[1] === cards[1], true, 'the card is not rebuilt');
      expect(therapy(1), 'small_molecule', 'read again: immunodeficient');
      expect(therapy(0), 'small_molecule');
      host.value = 'immunocompetent';
      const title = cards[0].querySelector<HTMLTextAreaElement>('.pmx-arm-title textarea')!;
      title.value = 'Cpd-X 10 mg/kg';
      title.dispatchEvent(new Event('input', {bubbles: true}));
      await delay(50);
      expect(therapy(0), 'small_molecule', 'the answer the user gave through a new model and a new name');
      expect(armsOf(input.value)[0].therapySource, 'user');
      expect(therapy(1), 'immune_agonist', 'read again: immunocompetent');
    } finally {
      root.dispose();
      shown?.remove();
    }
  });

  test('the combination found, ticked; unticked, the arm says so in the table', async () => {
    const root = Scope.root('arms input test');
    let mounted: HTMLElement | undefined;
    try {
      const input = root.build(() => new ArmsInput({}));
      // in the document: a checkbox outside it does not fire change when clicked
      document.body.append(mounted = input.root);
      input.value = armsFrame(['Cpd-X 5 mg/kg', 'anti-PD-1', 'Cpd-X + anti-PD-1'].map((name) =>
        ({name, therapy: 'small_molecule' as const, metric: 'TGI' as const, effect: 50})));
      await delay(50);
      const cards = [...input.root.querySelectorAll<HTMLElement>('.pmx-arm')];
      expect(cards.length, 3);
      const row = (c: HTMLElement) => c.querySelector<HTMLElement>('[data-pmx=combination]')!;
      const box = (c: HTMLElement) => row(c).querySelector<HTMLInputElement>('input[type=checkbox]')!;
      const shown = (c: HTMLElement) => row(c).style.display !== 'none';
      expect(shown(cards[0]) || shown(cards[1]), false, 'a single drug: no checkbox');
      expect(shown(cards[2]) && box(cards[2]).checked, true, 'the combination: ticked');
      expect(cards[2].textContent!.includes('Combination of Cpd-X 5 mg/kg and anti-PD-1'), true,
        'by their drugs, the dose with it');
      // the hint looks at the arms before, so none under the single drugs, even one the combination repeats
      const hinted = (c: HTMLElement) => [...c.querySelectorAll<HTMLElement>('.pmx-context-hint')]
        .some((e) => e.style.display !== 'none' && e.textContent!.includes('both drugs'));
      expect(hinted(cards[0]) || hinted(cards[1]), false);
      // the combination marked beyond its words: the card's border and a dot, in the arm's own colour
      const marked = (c: HTMLElement) => c.dataset.combination === 'yes' &&
        c.querySelector<HTMLElement>('[data-pmx=combination-dot]')!.style.display !== 'none';
      expect(marked(cards[2]), true, 'the combination: border and dot');
      expect(marked(cards[0]) || marked(cards[1]), false, 'a single drug: none');
      expect(cards[2].style.border.includes('2px'), true);
      box(cards[2]).click();
      await delay(50);
      expect(marked(cards[2]), false, 'unticked: no mark');
      // step by step, so a failure names the step (the page's signal engine is the server's, DG.U2)
      const engine = `u2 engine ${(DG as unknown as {U2?: {version?: string}}).U2?.version ?? '?'}`;
      expect(box(cards[2]).checked, false, `the click unticks the box (${engine})`);
      expect(input.value?.col('no_combination')?.get(2), true, `the table carries it (${engine})`);
      expect(armsOf(input.value)[2].noCombination, true);
      // (not expect(x, undefined): @datagrok-libraries/test's expected defaults to true, an explicit undefined too)
      expect(armsOf(input.value)[0].noCombination === undefined, true, 'the others as they were');
      // ticked again: marked again, with its one brief glow (a change while typing, not a redraw)
      delete cards[2].dataset.pulsed;
      box(cards[2]).click();
      await delay(50);
      const still = matchMedia('(prefers-reduced-motion: reduce)').matches;
      expect(marked(cards[2]) && (still || cards[2].dataset.pulsed === 'yes'), true, 'ticked again: marked, glowed');
    } finally {
      root.dispose();
      mounted?.remove();
    }
  });

  test('a name two arms share is told under the second arm\'s name (QA 0.1.5 night r1)', async () => {
    const root = Scope.root('arms duplicate test');
    let mounted: HTMLElement | undefined;
    try {
      const input = root.build(() => new ArmsInput({}));
      document.body.append(mounted = input.root);
      input.value = armsFrame(['Cpd-X 5 mg/kg', 'anti-PD-1', 'Cpd-X 5 mg/kg'].map((name) =>
        ({name, therapy: 'small_molecule' as const, metric: 'TGI' as const, effect: 50})));
      await delay(50);
      const titles = [...input.root.querySelectorAll<HTMLElement>('.pmx-arm-title')];
      // (a field's message shows once the user has typed in it)
      titles.forEach((t) => t.querySelector('textarea')!.dispatchEvent(new Event('input', {bubbles: true})));
      await delay(50);
      const said = (t: HTMLElement) => t.querySelector('.u2-input-error')?.textContent ?? '';
      expect(said(titles[2]), 'Arm 1 has this name too: give each arm its own name');
      expect(said(titles[0]) + said(titles[1]), '', 'the first and another: nothing');
      expect(input.validity.value !== null, true, 'the arms are still invalid');
    } finally {
      root.dispose();
      mounted?.remove();
    }
  });

  test('an arm named as the control is refused: the plan has its own, Vehicle (USER 12-02)', async () => {
    const root = Scope.root('arms control-name test');
    let mounted: HTMLElement | undefined;
    try {
      const input = root.build(() => new ArmsInput({}));
      document.body.append(mounted = input.root);
      const set = (names: string[]) => input.value = armsFrame(names.map((name) =>
        ({name, therapy: 'small_molecule' as const, metric: 'TGI' as const, effect: 50})));
      for (const name of ['Vehicle', 'Control', 'PBS']) {
        set(['Cpd-X 5 mg/kg', name]);
        await delay(50);
        expect(String(input.validity.value ?? ''), `"${name}" reads as a control, and the plan has its own ` +
          '(Vehicle): name this arm by its treatment');
      }
      // an isotype control, or an arm with a drug beside its vehicle, is not read as the control
      for (const name of ['Isotype control', 'Vehicle + anti-PD-1']) {
        set(['Cpd-X 5 mg/kg', name]);
        await delay(50);
        expect(String(input.validity.value ?? '').includes('reads as a control'), false, name);
      }
    } finally {
      root.dispose();
      mounted?.remove();
    }
  });

  test('a combination\'s expected effect follows its two drugs acting independently', async () => {
    expect(independentEffect(60, 60, 'TGI'), 84);
    expect(independentEffect(40, 40, 'TC'), 16);
    expect(independentEffect(105, 60, 'TGI'), 105, 'a regressing drug: the stronger one\'s TGI');
    const root = Scope.root('arms independence test');
    let mounted: HTMLElement | undefined;
    try {
      const input = root.build(() => new ArmsInput({}));
      document.body.append(mounted = input.root);
      input.value = armsFrame(([['Cpd-X', 60], ['anti-PD-1', 60], ['Cpd-X + anti-PD-1', 84]] as [string, number][])
        .map(([name, effect]) => ({name, therapy: 'small_molecule' as const, metric: 'TGI' as const, effect})));
      await delay(50);
      const cards = [...input.root.querySelectorAll<HTMLElement>('.pmx-arm')];
      const field = (c: HTMLElement) => c.querySelector<HTMLInputElement>('input:not([type=checkbox])')!;
      const type = (c: HTMLElement, v: number) => {
        field(c).value = String(v);
        field(c).dispatchEvent(new Event('input', {bubbles: true}));
      };
      const hint = () => cards[2].querySelector<HTMLElement>('[data-pmx=not-synergy]')!;
      const effects = () => armsOf(input.value).map((a) => a.effect).join();
      // a drug's effect changed: the combination's follows
      type(cards[0], 50);
      await delay(50);
      expect(effects(), '50,60,80', 'the default follows the drugs');
      expect(hint().style.display, 'none', 'no hint on the computed value');
      // a lower value typed: kept, with the hint; the drugs no longer move it
      type(cards[2], 70);
      await delay(50);
      expect(effects(), '50,60,70');
      expect(hint().style.display !== 'none' && hint().textContent!.includes('Below 80%'), true, 'the hint');
      type(cards[1], 40);
      await delay(50);
      expect(armsOf(input.value)[2].effect, 70, 'typed: the user\'s');
      expect(hint().style.display, 'none', 'at the independence line: no hint');
    } finally {
      root.dispose();
      mounted?.remove();
    }
  });

  test('Effects as TGI ⇄ T/C: the NCI relation, and back to the very values, the combination included', async () => {
    // V0 100, endpoint 1000: T/C = (V0 + (1 − TGI)(E − V0)) / E, engine.ts tcOfTgi (QA 0.1.3 r4: TGI 110 read
    // T/C 5, a switch back turned 30 into 78 and the combination's 80 into 75)
    expect(convertedEffect(110, 'TC', 100, 1000), 1);
    expect(convertedEffect(1, 'TGI', 100, 1000), 110);
    expect(convertedEffect(80, 'TC', 100, 1000), 28);
    expect(convertedEffect(80, 'TC', 100, 1000), Math.round(tcOfTgi(80, 1000, 100)), 'the engine\'s function');
    const root = Scope.root('effects as test');
    let mounted: HTMLElement | undefined;
    try {
      const metric = signal<'TGI' | 'TC'>('TGI');
      const input = root.build(() => new ArmsInput({metric}));
      document.body.append(mounted = input.root);
      input.value = armsFrame(([['Cpd-X', 30], ['anti-PD-1', 50], ['Cpd-Y', 75], ['Cpd-X + anti-PD-1', 80]] as
        [string, number][]).map(([name, effect]) => ({name, therapy: 'small_molecule' as const,
        metric: 'TGI' as const, effect})));
      await delay(50);
      // switched as Plan switches it: from an effect, which must not follow the cards sayAs rebuilds
      const want = signal<'TGI' | 'TC'>('TGI');
      root.effect(() => input.sayAs(want.value, 100, 1000));
      const said = () => armsOf(input.value).map((a) => `${a.metric} ${a.effect}`).join(', ');
      for (let k = 1; k <= 2; k++) {
        want.value = 'TC';
        await delay(50);
        expect(said(), 'TC 73, TC 55, TC 33, TC 28', `to T/C, round ${k}`);
        expect(metric.value, 'TC');
        want.value = 'TGI';
        await delay(50);
        expect(said(), 'TGI 30, TGI 50, TGI 75, TGI 80', `back to TGI, round ${k}`);
        expect(metric.value, 'TGI');
      }
    } finally {
      root.dispose();
      mounted?.remove();
    }
  });
});
