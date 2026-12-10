/** Options of an input that read other parameters by name — an editor (`{inputEditor: ...}`), suggestions, choices — bound
 *  as the platform binds a choices function: in the call of the function input the input node feeds when that input
 *  declares the option (a flow used as a step: its inputs carry their options), else in the flow itself (its other
 *  inputs by parameter name); rebuilt when what they read changes, never reported as an edit. Also: the editor box
 *  that stops following content growing with it, and Tag Table. Fixtures: Flow:ffTestPickerEditor and
 *  Flow:ffTestSuggestions (package-test.ts); Chembl's queries for the live suggestions and dependent choices. */

import * as DG from 'datagrok-api/dg';
import * as ui from 'datagrok-api/ui';
import {category, test, expect, before} from '@datagrok-libraries/utils/src/test';

import {registerBuiltinNodes, registerAllFunctions, ensureFuncNodeType, createNode} from '../rete/node-factory';
import {FlowEditor} from '../rete/flow-editor';
import {FlowNode} from '../rete/scheme';
import {InputValueControl} from '../rete/nodes/input-value-control';
import {PropertyPanel} from '../panel/property-panel';
import {emitScript} from '../compiler/script-emitter';
import {resizableBox, MAX_FIT_STEPS} from '../utils/input-values';
import {suggestionsFor, hostChoices, checkFuncRef} from '../utils/param-context';
import {tagTable} from '../ops/data-ops';
import {serializeFlow, deserializeFlow} from '../serialization/flow-serializer';
import {addNode, until} from './test-utils';

const EDITOR = 'Flow:ffTestPickerEditor';
const SUGGEST = 'Flow:ffTestSuggestions';
const SETTINGS = {name: 'DependentInputsTest', description: '', tags: []};

function fixturesDeployed(): boolean {
  const ok = DG.Func.find({package: 'Flow', name: 'ffTestPickerEditor'}).length > 0;
  if (!ok) console.warn('Flow: dependent-input fixtures are not on this server (publish Flow with its tests)');
  return ok;
}

/** A Chembl query by a predicate on its inputs, or null (with a warning) when Chembl isn't installed. */
function chemblQuery(pick: (q: DG.DataQuery) => boolean): DG.DataQuery | null {
  const q = (DG.Func.find({package: 'Chembl'}).filter((f) => f instanceof DG.DataQuery) as DG.DataQuery[]).find(pick);
  if (!q) console.warn('Flow: the Chembl query this test needs is not on this server; skipped');
  return q ?? null;
}

interface Canvas {flow: FlowEditor; panel: PropertyPanel; edits: string[]; dispose: () => void}

function canvas(): Canvas {
  const container = ui.div([], {style: {width: '1000px', height: '700px', position: 'absolute', left: '-10000px'}});
  document.body.appendChild(container);
  const edits: string[] = [];
  const flow = new FlowEditor(container, {onGraphEdited: (e) => {
    if (e.kind === 'params-changed') edits.push(e.nodeId);
  }});
  const panel = new PropertyPanel(flow);
  document.body.appendChild(panel.root);
  return {flow, panel, edits, dispose: () => {
    panel.root.remove();
    flow.destroy();
    container.remove();
  }};
}

/** The node's card editor, attached to the document so it lays out and builds. */
function card(node: FlowNode): HTMLElement {
  const el = (node.controls['value'] as InputValueControl).element()!;
  if (!el.isConnected) document.body.appendChild(el);
  return el;
}

const boxes = (el: HTMLElement): HTMLInputElement[] => Array.from(el.querySelectorAll('input[type="checkbox"]'));
const labels = (el: HTMLElement): string[] =>
  boxes(el).map((b) => (b.closest('label') ?? b.parentElement)?.textContent?.trim() ?? '');

async function input(flow: FlowEditor, type: string, paramName: string, props: Record<string, unknown> = {}):
  Promise<FlowNode> {
  const node = await addNode(flow, type);
  node.properties['paramName'] = paramName;
  Object.assign(node.properties, props);
  flow.rebuildValueEditor(node.id);
  return node;
}

/** Types into a typeahead's field as a user does and waits for its list. */
async function typeInto(el: HTMLElement, text: string): Promise<string[]> {
  const field = el.querySelector('input') as HTMLInputElement;
  field.value = text;
  field.dispatchEvent(new Event('input', {bubbles: true}));
  const items = (): string[] => Array.from(el.querySelectorAll('.tt-suggestion')).map((s) => s.textContent ?? '');
  await until(() => items().length > 0, 10_000);
  return items();
}

category('Flow: dependent inputs', () => {
  before(async () => {
    registerBuiltinNodes();
    registerAllFunctions();
  });

  test('an input\'s own editor reads the flow\'s other inputs by name and is rebuilt when they change', async () => {
    if (!fixturesDeployed()) return;
    const c = canvas();
    try {
      const source = await input(c.flow, 'Inputs/String Input', 'source', {nullable: true});
      source.label = 'Source list';
      const picks = await input(c.flow, 'Inputs/String List Input', 'picks', {nullable: true, inputEditor: EDITOR});
      const first = card(picks);
      expect(first.getAttribute('data-testid'), 'ff-editor-box', 'the card hosts the editor in its box');
      expect(await until(() => /Set Source list first/.test(first.textContent ?? ''), 5000), true,
        `an unset source is named, by its title (${first.textContent})`);

      source.properties['defaultValue'] = 'a, b, c';
      c.flow.notifyNodeParamsChanged(source.id);
      expect(await until(() => card(picks) !== first, 3000), true, 'a change of what it reads rebuilds it');
      const second = card(picks);
      expect(await until(() => boxes(second).length === 3, 10_000), true, 'built from the source\'s items');
      expect(JSON.stringify(labels(second)), JSON.stringify(['a', 'b', 'c']), 'in their order');
      expect(c.edits.includes(picks.id), false, 'a rebuild is no edit of the input');

      boxes(second)[1].click();
      expect(await until(() => JSON.stringify(picks.properties['defaultValue']) === '["b"]'), true,
        'a pick is the input\'s value');
      expect(c.edits.includes(picks.id), true, 'and reported as its edit');

      const editsSoFar = c.edits.length;
      source.properties['defaultValue'] = 'a, b, d';
      c.flow.notifyNodeParamsChanged(source.id);
      expect(await until(() => card(picks) !== second, 3000), true, 'rebuilt again on the next change');
      const third = card(picks);
      expect(await until(() => labels(third).includes('d'), 10_000), true, 'with the new items');
      expect(boxes(third)[labels(third).indexOf('b')].checked, true, 'the value stays picked');
      expect(c.edits.slice(editsSoFar).includes(picks.id), false, 'still no edit of the picks');

      c.flow.notifyNodeParamsChanged(picks.id);
      c.flow.refreshWiredEditors();
      expect(card(picks) === third, true, 'its own edits never rebuild it');

      const others = await input(c.flow, 'Inputs/String List Input', 'others', {nullable: true, inputEditor: EDITOR});
      const othersCard = card(others);
      boxes(third)[0].click();
      expect(await until(() => (picks.properties['defaultValue'] as string[]).length === 2), true, 'another pick');
      c.flow.refreshWiredEditors();
      expect(card(others) === othersCard, true,
        'a pick in one picker leaves another that reads the same source alone');

      c.panel.showNode(picks);
      const valueRow = (): HTMLElement => c.panel.root.querySelector('[data-param="Value"]') as HTMLElement ?? ui.div();
      expect(await until(() => boxes(valueRow()).length === 3, 10_000), true,
        `its panel shows the editor too (${labels(valueRow())})`);

      const header = emitScript(c.flow, SETTINGS, {}).split('\n').find((l) => l.includes(' picks'))!;
      expect(header.includes(`inputEditor: ${EDITOR}`), true, `the header carries it (${header})`);
      const parsed = DG.Script.create(emitScript(c.flow, SETTINGS, {}));
      expect(parsed.inputs.find((p) => p.name === 'picks')?.options?.['inputEditor'], EDITOR,
        'and the platform reads it back');
      // the platform's own `editor` option would make the value a call of the editor, with its inputs in the dialog
      expect(parsed.inputs.find((p) => p.name === 'picks')?.options?.['editor'] == null, true,
        'not as the platform\'s `editor` option');
      const call = parsed.prepare({source: 'a, b', picks: ['a', 'b']});
      expect(call.toString().includes('[object Object]'), false, `the call prints its list (${call.toString()})`);
    } finally {
      c.dispose();
    }
  });

  test('a flow used as a step: inputs wired into it get its editor, bound through the wires', async () => {
    if (!fixturesDeployed()) return;
    const c = canvas();
    try {
      // what a saved flow is to the flow that uses it: a script whose inputs carry their options
      const step = DG.Script.create('//name: ffDependentStepTest\n//language: javascript\n' +
        '//input: string source\n//input: list<string> picks {nullable: true; inputEditor: ' + EDITOR + '}\n' +
        '//output: string out\nout = source;\n');
      const func = await addNode(c.flow, ensureFuncNodeType(step));
      const project = await addNode(c.flow, 'Inputs/Property Input');
      const picks = await addNode(c.flow, 'Inputs/Property Input');
      await c.flow.addConnectionByKeys(project.id, 'value', func.id, 'source');
      await c.flow.addConnectionByKeys(picks.id, 'value', func.id, 'picks');
      expect(picks.properties['propertyType'], 'string_list', 'the input mimics the list');
      expect(picks.properties['inputEditor'], EDITOR, 'and adopts its editor');
      project.properties['paramName'] = 'renamedSource'; // bound through the wire, not by the flow input's name

      const first = card(picks);
      expect(await until(() => /Set Source first/.test(first.textContent ?? ''), 5000), true,
        'the step\'s source is unset yet');
      project.properties['defaultValue'] = 'x, y';
      c.flow.notifyNodeParamsChanged(project.id);
      expect(await until(() => boxes(card(picks)).length === 2, 10_000), true,
        'set on the input wired into the step, it builds the editor');

      const wire = c.flow.getConnections().find((w) => w.source === project.id)!;
      await c.flow.editor.removeConnection(wire.id);
      expect(await until(() => /Set Source first/.test(card(picks).textContent ?? ''), 5000), true,
        'unwired, the source is unset again');
    } finally {
      c.dispose();
    }
  });

  test('suggestions of a flow input bind its other inputs; the typeahead lists them as the user types', async () => {
    if (!fixturesDeployed()) return;
    const c = canvas();
    try {
      await input(c.flow, 'Inputs/String Input', 'prefix', {defaultValue: 'p-'});
      const text = await input(c.flow, 'Inputs/String Input', 'text', {nullable: true, suggestions: SUGGEST});
      const host = c.flow.paramHost(text.id, 'suggestions');
      expect(host.target === undefined, true, 'the flow\'s own option');
      expect(JSON.stringify(await suggestionsFor(host, SUGGEST, 'al')), JSON.stringify(['p-alpha', 'p-alpine']),
        'the typed text and the prefix input, bound by name');

      const el = card(text);
      expect(el.classList.contains('ff-suggestions-input') || el.querySelector('.ff-suggestions-input') != null, true,
        'the card edits it with a typeahead');
      expect(JSON.stringify(await typeInto(el, 'al')), JSON.stringify(['p-alpha', 'p-alpine']), 'listed on the card');
      const first = el.querySelector('.tt-suggestion') as HTMLElement;
      first.dispatchEvent(new MouseEvent('mousedown', {bubbles: true}));
      expect(await until(() => text.properties['defaultValue'] === 'p-alpha'), true, 'a pick is the value');
      expect(c.edits.includes(text.id), true, 'reported as an edit');

      c.panel.showNode(text);
      const row = c.panel.root.querySelector('.ff-suggestions-input') as HTMLElement;
      expect(row != null, true, 'the panel\'s Value is a typeahead too');
      expect((await typeInto(row, 'be')).length, 1, 'with its own list');

      const header = emitScript(c.flow, SETTINGS, {}).split('\n').find((l) => l.includes(' text'))!;
      expect(header.includes(`suggestions: ${SUGGEST}`), true, `the header carries them (${header})`);
    } finally {
      c.dispose();
    }
  });

  test('a function input\'s suggestions (a Chembl query) reach an input wired into it and the node\'s panel',
    async () => {
      const query = chemblQuery((q) => q.inputs.some((p) => String(p.options?.['suggestions'] ?? '') !== ''));
      if (!query) return;
      const param = query.inputs.find((p) => String(p.options?.['suggestions'] ?? '') !== '')!;
      const c = canvas();
      try {
        const node = await addNode(c.flow, ensureFuncNodeType(query));
        const organism = await addNode(c.flow, 'Inputs/Property Input');
        await c.flow.addConnectionByKeys(organism.id, 'value', node.id, param.name);
        expect(String(organism.properties['suggestions']), String(param.options['suggestions']), 'adopted');
        const host = c.flow.paramHost(organism.id, 'suggestions');
        expect(host.target?.node === node, true, 'evaluated in the query\'s call');
        const items = await suggestionsFor(host, '', 'Shig');
        expect(items.length > 0 && items.every((s) => /shig/i.test(s)), true, `suggested (${items.slice(0, 3)})`);
        expect((await typeInto(card(organism), 'Shig')).some((s) => /shig/i.test(s)), true, 'on the card');

        const wire = c.flow.getConnections().find((w) => w.source === organism.id)!;
        await c.flow.editor.removeConnection(wire.id);
        c.panel.showNode(node);
        const row = c.panel.root.querySelector('.ff-suggestions-input') as HTMLElement;
        expect(row != null, true, 'unwired, the query node\'s own panel suggests');
        expect((await typeInto(row, 'Shig')).some((s) => /shig/i.test(s)), true, 'the same');
      } finally {
        c.dispose();
      }
    });

  test('choices from a connection that read another input follow it (Chembl ATC levels)', async () => {
    const query = chemblQuery((q) => q.inputs.some((p) => p.name === 'level2'));
    if (!query) return;
    const c = canvas();
    try {
      const node = await addNode(c.flow, ensureFuncNodeType(query));
      const level1 = await addNode(c.flow, 'Inputs/Property Input');
      const level2 = await addNode(c.flow, 'Inputs/Property Input');
      await c.flow.addConnectionByKeys(level1.id, 'value', node.id, 'level1');
      await c.flow.addConnectionByKeys(level2.id, 'value', node.id, 'level2');
      const l1 = await hostChoices(c.flow.paramHost(level1.id, 'choices'));
      expect((l1 ?? []).length > 3, true, `level 1 from the query's connection (${l1?.slice(0, 3)})`);
      const pick = async (v: string): Promise<string[]> => {
        level1.properties['defaultValue'] = v;
        c.flow.notifyNodeParamsChanged(level1.id);
        return (await hostChoices(c.flow.paramHost(level2.id, 'choices'))) ?? [];
      };
      const nervous = await pick('NERVOUS SYSTEM');
      const other = await pick(l1!.find((x) => x !== 'NERVOUS SYSTEM')!);
      expect(nervous.length > 0 && other.length > 0, true, 'level 2 for each level 1');
      expect(JSON.stringify(nervous) !== JSON.stringify(other), true, 'and they differ: read with the level 1 set');
      const control = level2.controls['value'] as InputValueControl;
      expect(await until(() => !control.isStale(), 3000), true, 'the last change\'s rebuild lands');
      const before = card(level2);
      level1.properties['defaultValue'] = 'NERVOUS SYSTEM';
      c.flow.notifyNodeParamsChanged(level1.id);
      expect(await until(() => card(level2) !== before, 3000), true, 'the level 2 card is rebuilt');
      // a nullable level adds a blank option of its own
      const listed = (): string[] => Array.from(card(level2).querySelector('select')?.options ?? [])
        .map((o) => o.text).filter((t) => t !== '');
      expect(await until(() => JSON.stringify(listed()) === JSON.stringify(nervous), 15_000), true,
        `listing that level 1's subgroups (${listed().length} of ${nervous.length})`);
    } finally {
      c.dispose();
    }
  });

  test('suggestions and editor fields check the function they name', async () => {
    if (!fixturesDeployed()) return;
    expect(JSON.stringify(checkFuncRef('flow:fftestpickereditor', 'editor')), JSON.stringify({value: EDITOR}),
      'stored with the function\'s real name');
    expect('error' in checkFuncRef('Flow:noSuchFunction', 'suggestions'), true, 'an unknown function is refused');
    expect('error' in checkFuncRef(SUGGEST, 'editor'), true, 'an editor must return an input, not a table');
    expect(JSON.stringify(checkFuncRef('  ', 'editor')), JSON.stringify({value: ''}), 'blank clears it');
  });

  test('a Property Input keeps its own editor across reloads and drops it for another parameter', async () => {
    if (!fixturesDeployed()) return;
    const c = canvas();
    try {
      const step = DG.Script.create('//name: ffOwnOptionTest\n//language: javascript\n' +
        '//input: list<string> picks {nullable: true}\n//input: list<string> others {nullable: true}\n' +
        '//output: string out\nout = "";\n');
      const func = await addNode(c.flow, ensureFuncNodeType(step));
      const node = await addNode(c.flow, 'Inputs/Property Input');
      await c.flow.addConnectionByKeys(node.id, 'value', func.id, 'picks');
      node.properties['inputEditor'] = EDITOR;
      const wire = c.flow.getConnections().find((w) => w.source === node.id)!;
      await c.flow.editor.removeConnection(wire.id);
      await c.flow.addConnectionByKeys(node.id, 'value', func.id, 'picks');
      expect(node.properties['inputEditor'], EDITOR, 'the same parameter again (a reload): kept');
      const again = c.flow.getConnections().find((w) => w.source === node.id)!;
      await c.flow.editor.removeConnection(again.id);
      await c.flow.addConnectionByKeys(node.id, 'value', func.id, 'others');
      expect(node.properties['inputEditor'], '', 'another parameter: dropped');
    } finally {
      c.dispose();
    }
  });

  test('a Property Input feeding two functions keeps mimicking its parameter, across a reload too', async () => {
    const c = canvas();
    try {
      const query = DG.Script.create('//name: ffMimicQueryTest\n//language: javascript\n' +
        '//input: string projects {choices: ["P1", "P2"]}\n//output: string out\nout = projects;\n');
      const tagger = DG.Script.create('//name: ffMimicTagTest\n//language: javascript\n' +
        '//input: string value {nullable: true}\n//output: string out\nout = value;\n');
      const q = await addNode(c.flow, ensureFuncNodeType(query));
      const t = await addNode(c.flow, ensureFuncNodeType(tagger));
      const project = await addNode(c.flow, 'Inputs/Property Input');
      await c.flow.addConnectionByKeys(project.id, 'value', q.id, 'projects');
      await c.flow.addConnectionByKeys(project.id, 'value', t.id, 'value');
      expect(project.properties['paramName'], 'projects', 'the second wire does not rename it');
      expect(String(project.properties['choices']).includes('P1'), true, 'nor drop its choices');

      // a document whose other wire comes first, as a hand-edited or older save can have it
      const doc = serializeFlow(c.flow, {scriptName: 'x', scriptDescription: '', tags: []});
      doc.connections.reverse();
      await deserializeFlow(doc, c.flow);
      const reloaded = c.flow.getNodes().find((n) => n.dgTypeName === 'Inputs/Property Input')!;
      expect(reloaded.properties['paramName'], 'projects', 'reloaded, it is still the project');

      const wire = c.flow.getConnections().find((w) => w.source === reloaded.id && String(w.targetInput) === 'projects')!;
      await c.flow.editor.removeConnection(wire.id);
      const other = c.flow.getConnections().find((w) => w.source === reloaded.id)!;
      await c.flow.editor.removeConnection(other.id);
      await c.flow.addConnectionByKeys(reloaded.id, 'value', other.target, 'value');
      expect(reloaded.properties['paramName'], 'value', 'with the old wire gone, a new one is mimicked');
    } finally {
      c.dispose();
    }
  });

  test('an editor box fits its content once and stops following content that grows with it', async () => {
    const run = async (content: HTMLElement): Promise<{w: number; h: number; settled: boolean}> => {
      const node = createNode('Inputs/String Input')!;
      const box = resizableBox(node, content, 'ff-editor-box', 'content');
      document.body.appendChild(box);
      try {
        let last = '';
        let stableFrames = 0;
        for (let i = 0; i < 120 && stableFrames < 15; i++) {
          await new Promise((r) => requestAnimationFrame(r));
          const now = `${box.style.width}x${box.style.height}`;
          stableFrames = now === last ? stableFrames + 1 : 0;
          last = now;
        }
        return {w: parseFloat(box.style.width), h: parseFloat(box.style.height), settled: stableFrames >= 15};
      } finally {
        box.remove();
      }
    };
    const wide = await run(ui.div([], {style: {width: '700px', height: '300px'}}));
    expect(wide.settled && wide.w >= 700 && wide.w <= 720 && wide.h >= 300 && wide.h <= 320, true,
      `a fixed-size editor is fitted (${wide.w}×${wide.h})`);
    for (const width of ['calc(100% + 30px)', 'calc(100% + 30.5px)', '112%']) {
      const r = await run(ui.div([ui.div([], {style: {width, height: '40px'}})]));
      expect(r.settled && r.w < 600, true,
        `content ${width} wide does not drag the box along (${r.w}px, at most ${MAX_FIT_STEPS} growths)`);
    }
  });

  test('Tag Table sets a tag and passes the table on', async () => {
    const df = DG.DataFrame.fromCsv('id\nA\n');
    expect(tagTable(df, ' source.kind ', 'assay') === df, true, 'the same table, for the next step');
    expect(df.getTag('source.kind'), 'assay', 'tagged, the name trimmed');
    let refused = false;
    try {
      tagTable(df, '  ', 'x');
    } catch {
      refused = true;
    }
    expect(refused, true, 'a blank tag name is refused');
    expect(DG.Func.find({package: 'Flow', name: 'tagTable'}).length, 1, 'registered for the toolbox');
  });
});
