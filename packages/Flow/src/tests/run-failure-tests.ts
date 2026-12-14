/** Failed and stopped runs (#4895, #4849, #4828), flows that call themselves (#4828), steps whose function is
 *  missing (#4845), the app's address (#4829), the Save dialog's Space row and Save As (#4911), and a view
 *  brought back from its saved state (#4831). */
import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import * as ui from 'datagrok-api/ui';

import {category, test, expect, before} from '@datagrok-libraries/utils/src/test';

import {FlowEditor} from '../rete/flow-editor';
import {FlowNode} from '../rete/scheme';
import {ensureFunctionsRegistered, ensureFuncNodeType} from '../rete/node-factory';
import {ExecutionController} from '../execution/execution-controller';
import {NodeExecStatus} from '../execution/execution-state';
import {buildExecutionMeta} from '../execution/value-inspector';
import {emitScript} from '../compiler/script-emitter';
import {validateGraph} from '../compiler/validator';
import {flowScriptText} from '../serialization/flow-script-format';
import {deserializeFlow, serializeFlow} from '../serialization/flow-serializer';
import {FlowSettings, FuncFlowDocument} from '../serialization/flow-schema';
import {FlowEntityHandler} from '../entity/flow-entity-handler';
import {FuncFlowView} from '../funcflow-view';
import {PackageFunctions} from '../package';
import {makeEditor, destroyEditor, addNode, until} from './test-utils';

const SETTINGS = {name: 'RunFailureFlow', description: '', tags: []};
const FLOW_SETTINGS: FlowSettings = {scriptName: 'RunFailureFlow', scriptDescription: '', tags: ['flow']};

function fixture(name: string): string {
  const func = DG.Func.find({package: 'Flow', name})[0];
  if (!func) throw new Error(`The test fixture Flow:${name} is not registered`);
  return ensureFuncNodeType(func);
}

async function step(flow: FlowEditor, name: string, label: string, y: number,
  values: Record<string, unknown> = {}): Promise<FlowNode> {
  const node = await addNode(flow, fixture(name), 0, y);
  node.label = label;
  Object.assign(node.inputValues, values);
  return node;
}

async function output(flow: FlowEditor, paramName: string, y: number): Promise<FlowNode> {
  const node = await addNode(flow, 'Outputs/Value Output', 400, y);
  node.properties['paramName'] = paramName;
  node.label = paramName;
  return node;
}

const balloon = (text: string): HTMLElement | undefined =>
  (Array.from(document.querySelectorAll('.d4-balloon')) as HTMLElement[])
    .find((b) => (b.textContent ?? '').includes(text));

const status = (ctrl: ExecutionController, node: FlowNode): string | undefined =>
  ctrl.state.getNodeState(node.id)?.status;

/** Runs the whole flow and resolves once the run reported its end. */
async function runAll(ctrl: ExecutionController): Promise<boolean | null> {
  let ended: boolean | null = null;
  ctrl.onRunEnd = (success) => ended = success;
  ctrl.runInstrumented(SETTINGS);
  await until(() => ended !== null, 30000);
  return ended;
}

async function saveFlowScript(flow: FlowEditor, name: string): Promise<DG.Script> {
  const text = flowScriptText(flow, {...FLOW_SETTINGS, scriptName: name});
  const saved = await grok.dapi.scripts.save(DG.Script.create(text));
  return (await grok.dapi.scripts.find(saved.id))!;
}

category('Flow: run failures', () => {
  before(async () => {
    ensureFunctionsRegistered();
  });

  test('a failed step skips only the steps that depend on it', async () => {
    const e = makeEditor();
    try {
      // a shared upstream: its failing child and its other child (a sibling) are independent of each other
      const reason = await addNode(e.flow, 'Constants/String', -300, 0);
      reason.properties['value'] = 'Container failed to start';
      const fail = await step(e.flow, 'ffTestFail', 'Fail step', 0);
      await e.flow.addConnectionByKeys(reason.id, 'value', fail.id, 'reason');
      const sibling = await output(e.flow, 'sibling', -100);
      await e.flow.addConnectionByKeys(reason.id, 'value', sibling.id, 'value');
      // downstream of the failure
      const after = await step(e.flow, 'ffTestSlow', 'After the failure', 150);
      await e.flow.addConnectionByKeys(fail.id, 'result', after.id, 'ms');
      const afterOut = await output(e.flow, 'afterOut', 150);
      await e.flow.addConnectionByKeys(after.id, 'result', afterOut.id, 'value');
      // an independent branch scheduled after the failure (lower on the canvas)
      const indep = await step(e.flow, 'ffTestSlow', 'Independent', 400, {ms: 20});
      const indepOut = await output(e.flow, 'indepOut', 400);
      await e.flow.addConnectionByKeys(indep.id, 'result', indepOut.id, 'value');

      const ctrl = new ExecutionController(e.flow);
      expect(await runAll(ctrl), false, 'a run with a failed step does not succeed');
      expect(status(ctrl, fail), NodeExecStatus.errored);
      expect(status(ctrl, sibling), NodeExecStatus.completed, 'a sibling sharing the upstream still runs');
      expect(status(ctrl, indep), NodeExecStatus.completed, 'an independent branch scheduled later still runs');
      expect(status(ctrl, indepOut), NodeExecStatus.completed);
      for (const n of [after, afterOut]) {
        expect(status(ctrl, n), NodeExecStatus.skipped, `"${n.label}" depends on the failure`);
        expect(ctrl.state.getNodeState(n.id)?.skippedBy, 'Fail step', 'it names the step that failed');
        expect(n.statusText, 'Skipped — "Fail step" failed');
      }
      const summary = '"Fail step" failed — 2 steps after it were skipped';
      expect(await until(() => balloon(summary) != null, 5000), true, 'the run ends saying what failed');
      balloon(summary)?.remove();
    } finally {
      destroyEditor(e);
    }
  }, {timeout: 60000});

  test('a Breakpoint outside Debug passes a failure on, and is not blamed for one it does not follow', async () => {
    const e = makeEditor();
    try {
      const fail = await step(e.flow, 'ffTestFail', 'Fails', 0, {reason: 'boom'});
      const bp = await addNode(e.flow, 'Debug/Breakpoint', 200, 0);
      await e.flow.addConnectionByKeys(fail.id, 'result', bp.id, 'in');
      const after = await step(e.flow, 'ffTestSlow', 'Behind the breakpoint', 0);
      await e.flow.addConnectionByKeys(bp.id, 'out', after.id, 'ms');
      const indep = await step(e.flow, 'ffTestSlow', 'Elsewhere', 300, {ms: 5});
      const bp2 = await addNode(e.flow, 'Debug/Breakpoint', 200, 300);
      await e.flow.addConnectionByKeys(indep.id, 'result', bp2.id, 'in');
      const ctrl = new ExecutionController(e.flow);
      await runAll(ctrl);
      balloon('"Fails" failed')?.remove();
      expect(status(ctrl, after), NodeExecStatus.skipped, 'a step behind a breakpoint never runs on a missing value');
      expect(ctrl.state.getNodeState(after.id)?.skippedBy, 'Fails');
      expect(status(ctrl, indep), NodeExecStatus.completed);
      expect(status(ctrl, bp2) === NodeExecStatus.skipped, false, 'an independent breakpoint is not blamed');
    } finally {
      destroyEditor(e);
    }
  }, {timeout: 60000});

  test('autorun runs past a failure too, and says nothing', async () => {
    const e = makeEditor();
    try {
      const fail = await step(e.flow, 'ffTestFail', 'Autorun fail', 0, {reason: 'boom'});
      const failOut = await output(e.flow, 'failOut', 0);
      await e.flow.addConnectionByKeys(fail.id, 'result', failOut.id, 'value');
      const indep = await step(e.flow, 'ffTestSlow', 'Autorun independent', 300, {ms: 10});
      const indepOut = await output(e.flow, 'indepOut2', 300);
      await e.flow.addConnectionByKeys(indep.id, 'result', indepOut.id, 'value');
      const ctrl = new ExecutionController(e.flow);
      const balloonsBefore = document.querySelectorAll('.d4-balloon').length;
      expect(ctrl.runAutorun(new Set(e.flow.getNodes().map((n) => n.id)), SETTINGS), 'started');
      expect(await until(() => !ctrl.state.isRunning && status(ctrl, indepOut) != null, 20000), true);
      expect(status(ctrl, indepOut), NodeExecStatus.completed);
      expect(status(ctrl, failOut), NodeExecStatus.skipped);
      expect(balloon('"Autorun fail" failed') == null, true, 'no balloon for a background run');
      expect(document.querySelectorAll('.d4-balloon').length <= balloonsBefore, true);
    } finally {
      destroyEditor(e);
    }
  }, {timeout: 60000});

  test('a failure arriving as a plain string shows its text on the card, in the tooltip and the panel', async () => {
    const e = makeEditor();
    try {
      const first = 'Container 05997eb3 failed to start: Image validation failed';
      const reason = `${first}\nNo Docker image available. Build and push the image, then re-publish.`;
      const fail = await step(e.flow, 'ffTestFail', 'Chembl query', 0, {reason});
      const ctrl = new ExecutionController(e.flow);
      await runAll(ctrl);
      balloon('"Chembl query" failed')?.remove();
      const st = ctrl.state.getNodeState(fail.id)!;
      expect(st.status, NodeExecStatus.errored);
      expect(st.error, reason, 'the whole text, not just "Error"');
      expect(fail.statusText, `Error — ${first}`, 'the card shows the first sentence');
      expect(fail.statusTip, `Error: ${reason}`, 'the tooltip shows the full text');
      const meta = buildExecutionMeta(st);
      expect(meta.querySelector('.ff-exec-error-title')?.textContent, first, 'the panel leads with the headline');
      expect(meta.querySelector('.ff-exec-error-detail')?.textContent?.startsWith('No Docker image'), true,
        'and the rest below it');

      // a server's long dump stays readable: the tooltip is capped, the panel scrolls
      fail.inputValues['reason'] = 'x'.repeat(5000);
      await runAll(ctrl);
      balloon('"Chembl query" failed')?.remove();
      expect(fail.statusTip.length < 800, true, 'the tooltip is capped');
      expect(fail.statusTip.includes('Execution panel'), true, 'and says where the rest is');
      expect(fail.statusText.length <= 130, true, 'the card line stays one short line');
    } finally {
      destroyEditor(e);
    }
  }, {timeout: 60000});

  test('Stop and closing the flow end the run before its next step', async () => {
    const calls: string[] = [];
    const sub = grok.functions.onBeforeRunAction.subscribe((fc: DG.FuncCall) => {
      try {
        calls.push(fc.func.name);
      } catch {/* a call without a func */}
    });
    for (const how of ['stop', 'close'] as const) {
      const e = makeEditor();
      try {
        const slow = await step(e.flow, 'ffTestSlow', 'Slow step', 0, {ms: 1500});
        const next = await step(e.flow, 'ffTestSlow', 'Next step', 0);
        await e.flow.addConnectionByKeys(slow.id, 'result', next.id, 'ms');
        const ctrl = new ExecutionController(e.flow);
        ctrl.runInstrumented(SETTINGS);
        expect(await until(() => status(ctrl, slow) === NodeExecStatus.running, 10000), true, 'the slow step runs');
        const before = calls.length;
        let ended: boolean | null = null;
        ctrl.onRunEnd = (success) => ended = success;
        if (how === 'stop') ctrl.stop();
        else ctrl.dispose();
        if (how === 'stop') expect(ended, false, 'whoever waits on the run hears it ended');
        expect(ctrl.state.isRunning, false, `${how}: the run is over`);
        if (how === 'stop') expect(slow.statusText, 'Stopped', 'the step that was running says so');
        await new Promise((r) => setTimeout(r, 2500));
        expect(calls.slice(before).filter((n) => n === 'ffTestSlow').length, 0, `${how}: no step starts after it`);
        expect(status(ctrl, next) === NodeExecStatus.completed, false);
      } finally {
        destroyEditor(e);
      }
    }
    sub.unsubscribe();
  }, {timeout: 60000});
});

category('Flow: self-calling flows', () => {
  before(async () => {
    ensureFunctionsRegistered();
  });

  test('a flow that calls itself, directly or through another flow, is an error', async () => {
    const saved: DG.Script[] = [];
    const e = makeEditor();
    try {
      await addNode(e.flow, 'Constants/String');
      const a = await saveFlowScript(e.flow, `FFSelfA${Date.now()}`);
      saved.push(a);
      const aName = a.friendlyName || a.name;
      const self = await addNode(e.flow, ensureFuncNodeType(a), 300, 0);
      e.flow.ownerFlow = () => ({id: a.id, name: aName});
      const direct = validateGraph(e.flow).find((r) => r.severity === 'error' && r.message.includes('calls itself'));
      expect(direct?.message.includes(`"${aName}" → "${aName}"`), true, `direct: ${direct?.message}`);
      expect(direct?.nodeId, self.id, 'it points at the step');

      // B uses A as a step; A using B then calls itself through B
      await e.flow.removeNode(self.id);
      e.flow.ownerFlow = () => null;
      await addNode(e.flow, ensureFuncNodeType(a), 300, 0);
      const b = await saveFlowScript(e.flow, `FFSelfB${Date.now()}`);
      saved.push(b);
      await e.flow.clear();
      await addNode(e.flow, ensureFuncNodeType(b));
      expect(validateGraph(e.flow).some((r) => r.severity === 'error'), false, 'B alone in an unsaved flow is fine');
      e.flow.ownerFlow = () => ({id: a.id, name: aName});
      const indirect = validateGraph(e.flow).find((r) => r.message.includes('calls itself'));
      const bName = b.friendlyName || b.name;
      expect(indirect?.message.includes(`"${aName}" → "${bName}" → "${aName}"`), true,
        `indirect: ${indirect?.message}`);
    } finally {
      destroyEditor(e);
      for (const s of saved) await grok.dapi.scripts.delete(s).catch(() => {});
    }
  }, {timeout: 60000});

  test('a headless call of a flow that calls itself fails at once', async () => {
    let script: DG.Script | null = null;
    const e = makeEditor();
    try {
      await addNode(e.flow, 'Constants/String');
      script = await saveFlowScript(e.flow, `FFSelfHeadless${Date.now()}`);
      await addNode(e.flow, ensureFuncNodeType(script), 300, 0);
      script.script = flowScriptText(e.flow, {...FLOW_SETTINGS, scriptName: script.friendlyName || script.name});
      script = await grok.dapi.scripts.save(script);
      const fresh = (await grok.dapi.scripts.find(script.id))!;
      const started = Date.now();
      let error = '';
      try {
        await FlowEntityHandler.instance.run(fresh.prepare());
      } catch (x) {
        error = x instanceof Error ? x.message : String(x);
      }
      expect(error.includes('calls itself'), true, `the call fails with why (${error})`);
      expect(Date.now() - started < 5000, true, 'before running anything');
    } finally {
      destroyEditor(e);
      if (script) await grok.dapi.scripts.delete(script).catch(() => {});
    }
  }, {timeout: 60000});

  test('the editor refuses a flow as its own step', async () => {
    let script: DG.Script | null = null;
    const e = makeEditor();
    let view: FuncFlowView | null = null;
    try {
      await addNode(e.flow, 'Constants/String');
      script = await saveFlowScript(e.flow, `FFSelfStep${Date.now()}`);
      view = FuncFlowView.forScript(script);
      const probe = view as unknown as {flow?: FlowEditor; addNodeByType(t: string): Promise<FlowNode | null>};
      expect(await until(() => (probe.flow?.getNodeCount() ?? 0) === 1, 10000), true, 'the flow loaded');
      const added = await probe.addNodeByType(ensureFuncNodeType(script));
      expect(added, null, 'not added');
      expect(probe.flow!.getNodeCount(), 1);
      const warning = 'A flow can\'t be its own step';
      expect(await until(() => balloon(warning) != null, 5000), true, 'and the user is told why');
      balloon(warning)?.remove();
    } finally {
      destroyEditor(e);
      if (view) view.detach();
      if (script) await grok.dapi.scripts.delete(script).catch(() => {});
    }
  }, {timeout: 60000});
});

/** A flow of three steps whose middle one calls a function no server has. */
function missingFunctionDoc(): FuncFlowDocument {
  return {
    version: '2.0', name: 'Missing', description: '', author: '', created: '', modified: '',
    nodes: [
      {id: 'a', typeName: 'Constants/String', label: 'Text', pos: {x: 0, y: 0},
        properties: {value: 'hi'}, inputValues: {}},
      {id: 'm', typeName: 'DG Functions/Uncategorized/QaMissingFunction', label: 'Missing Function Step',
        pos: {x: 250, y: 0}, properties: {columnTables: {molecules: 'table'}}, inputValues: {threshold: 0.5}},
      {id: 'o', typeName: 'Outputs/Value Output', label: 'out', pos: {x: 500, y: 0},
        properties: {paramName: 'out'}, inputValues: {}},
      {id: 'b', typeName: 'Constants/String', label: 'Other branch', pos: {x: 0, y: 300},
        properties: {value: 'x'}, inputValues: {}},
      {id: 'bo', typeName: 'Outputs/Value Output', label: 'other', pos: {x: 500, y: 300},
        properties: {paramName: 'other'}, inputValues: {}},
    ],
    connections: [
      {id: 'c1', source: 'a', sourceOutput: 'value', target: 'm', targetInput: 'text'},
      {id: 'c2', source: 'm', sourceOutput: 'text__pt', target: 'o', targetInput: 'value'},
      {id: 'c3', source: 'b', sourceOutput: 'value', target: 'bo', targetInput: 'value'},
      {id: 'c4', source: 'b', sourceOutput: 'gone', target: 'bo', targetInput: 'value'},
    ],
    metadata: {settings: FLOW_SETTINGS},
  };
}

category('Flow: missing functions', () => {
  before(async () => {
    ensureFunctionsRegistered();
  });

  test('a step whose function is missing stays in place with its wires, and saves back as it was', async () => {
    const e = makeEditor();
    try {
      const doc = missingFunctionDoc();
      const report = await deserializeFlow(doc, e.flow);
      expect(e.flow.getNodeCount(), 5, 'no step is dropped');
      expect(e.flow.getConnectionCount(), 3, 'its wires are kept');
      expect(report.missingSteps.map((m) => `${m.label}|${m.func}`).join(), 'Missing Function Step|QaMissingFunction');
      expect(report.droppedConnections, 1, 'the wire whose port no longer exists is reported');
      const placeholder = e.flow.getNodes().find((n) => n.missingFunc != null)!;
      expect(placeholder.missingFunc, 'QaMissingFunction');
      const back = serializeFlow(e.flow, FLOW_SETTINGS).nodes.find((n) => n.label === 'Missing Function Step')!;
      expect(back.typeName, doc.nodes[1].typeName, 'the type is saved back, so installing the package restores it');
      expect(JSON.stringify(back.properties), JSON.stringify(doc.nodes[1].properties));
      expect(JSON.stringify(back.inputValues), JSON.stringify(doc.nodes[1].inputValues));
      expect(validateGraph(e.flow).some((r) => r.severity === 'warning' && r.message.includes('QaMissingFunction')),
        true, 'Check for problems names it');
      const copies = await e.flow.duplicateNodes([placeholder.id]);
      expect(copies.length === 1 && copies[0].missingFunc === 'QaMissingFunction', true,
        'Duplicate keeps a placeholder');
    } finally {
      destroyEditor(e);
    }
  });

  test('runs skip a missing step and what depends on it; a headless run fails naming it', async () => {
    const e = makeEditor();
    try {
      await deserializeFlow(missingFunctionDoc(), e.flow);
      const byLabel = (l: string): FlowNode => e.flow.getNodes().find((n) => n.label === l)!;
      const ctrl = new ExecutionController(e.flow);
      const runnable = ctrl.runnableNodes();
      expect(runnable.has(byLabel('Missing Function Step').id), false);
      expect(runnable.has(byLabel('out').id), false, 'its downstream does not run either');
      expect(runnable.has(byLabel('other').id), true, 'the other branch does');
      const clean = emitScript(e.flow, SETTINGS);
      expect(clean.includes('calls QaMissingFunction, which is not available on this server'), true,
        'the script throws at the step instead of running without it');
      let headless = '';
      try {
        await FlowEntityHandler.instance.compileToJs(missingFunctionDoc());
      } catch (x) {
        headless = x instanceof Error ? x.message : String(x);
      }
      expect(headless.includes('"Missing Function Step" calls QaMissingFunction'), true,
        `a headless run refuses before running anything (${headless})`);
    } finally {
      destroyEditor(e);
    }
  });

  test('a step whose function exists under another node type loads as that function', async () => {
    const e = makeEditor();
    try {
      const doc = missingFunctionDoc();
      doc.nodes[1] = {...doc.nodes[1], typeName: 'DG Functions/someOldRole/OpenFile', label: 'Open',
        properties: {}, inputValues: {fullPath: 'System:DemoFiles/demog.csv'}};
      // a package-less function that collided with another one is typed `:<name>`
      doc.nodes[2] = {...doc.nodes[1], id: 'o', typeName: 'DG Functions/Uncategorized/:OpenFile', label: 'Open 2'};
      doc.connections = [];
      const report = await deserializeFlow(doc, e.flow);
      expect(report.missingSteps.length, 0, JSON.stringify(report.missingSteps));
      expect(e.flow.getNodes().find((n) => n.label === 'Open 2')?.dgFunc?.name, 'OpenFile');
      const open = e.flow.getNodes().find((n) => n.label === 'Open')!;
      expect(open.missingFunc == null, true, 'not a placeholder');
      expect(open.dgFunc?.name, 'OpenFile');
    } finally {
      destroyEditor(e);
    }
  });

  test('the view warns which steps could not be loaded', async () => {
    const view = new FuncFlowView();
    try {
      await view.loadFromDoc(missingFunctionDoc());
      const text = '"Missing Function Step" could not be loaded: QaMissingFunction is not available';
      expect(await until(() => balloon(text) != null, 5000), true, 'a warning names the step and its function');
      expect((balloon(text)?.textContent ?? '').includes('1 connection could not be restored'), true);
      balloon(text)?.remove();
    } finally {
      view.detach();
    }
  }, {timeout: 30000});
});

category('Flow: app address', () => {
  before(async () => {
    ensureFunctionsRegistered();
  });

  test('the app opens the flow its address names', async () => {
    let script: DG.Script | null = null;
    const views: DG.ViewBase[] = [];
    const e = makeEditor();
    try {
      await addNode(e.flow, 'Constants/String');
      await addNode(e.flow, 'Constants/String', 0, 200);
      script = await saveFlowScript(e.flow, `FFAddress${Date.now()}`);
      const opened = await PackageFunctions.funcflowApp(`/script/${script.id}`);
      views.push(opened);
      const flow = (): FlowEditor | undefined => (opened as unknown as {flow?: FlowEditor}).flow;
      expect(await until(() => (flow()?.getNodeCount() ?? 0) === 2, 10000), true, 'the flow is on the canvas');
      expect(opened.name, script.friendlyName || script.name);
      expect(opened.path, `/script/${script.id}`, 'and the address keeps naming it');

      const blank = await PackageFunctions.funcflowApp('');
      views.push(blank);
      expect(blank instanceof FuncFlowView, true, 'no address: the start screen');
      const gone = await PackageFunctions.funcflowApp('/script/00000000-0000-0000-0000-000000000000');
      views.push(gone);
      const warning = 'The flow in this link is not available';
      expect(await until(() => balloon(warning) != null, 5000), true, 'a link to a missing flow says so');
      balloon(warning)?.remove();
    } finally {
      destroyEditor(e);
      for (const v of views) v.detach();
      if (script) await grok.dapi.scripts.delete(script).catch(() => {});
    }
  }, {timeout: 60000});
});

interface SaveProbe {
  flow: FlowEditor;
  boundScript: DG.Script | null;
  dashboardProjectId: string | null;
  outputViews: {setValue(nodeId: string, df: DG.DataFrame): void};
  saveDialog(opts?: {asNew?: boolean}): Promise<boolean>;
}

const saveFlowDialog = (): DG.Dialog | undefined => DG.Dialog.getOpenDialogs().find((d) => d.title === 'Save Flow');

category('Flow: save dialog', () => {
  before(async () => {
    ensureFunctionsRegistered();
  });

  test('Save As offers no choice of dashboard; Save of a flow that published one does', async () => {
    const view = new FuncFlowView();
    const host = ui.div([view.root],
      {style: {width: '1100px', height: '700px', position: 'absolute', left: '-10000px'}});
    document.body.appendChild(host);
    const probe = view as unknown as SaveProbe;
    try {
      expect(await until(() => probe.flow != null, 10000), true);
      const out = await addNode(probe.flow, 'Outputs/Table Output', 100, 0);
      const df = DG.DataFrame.fromColumns([DG.Column.fromInt32Array('n', new Int32Array([1, 2]))]);
      probe.outputViews.setValue(out.id, df);
      probe.dashboardProjectId = 'a-published-dashboard';
      for (const asNew of [false, true]) {
        void probe.saveDialog({asNew});
        expect(await until(() => saveFlowDialog() != null, 10000), true);
        const root = saveFlowDialog()!.root;
        const publish = root.querySelector('[name="input-Publish"]') != null ||
          (root.textContent ?? '').includes('Update the existing dashboard');
        const note = root.querySelector('[data-testid="ff-save-dash-copy-note"]');
        if (asNew) {
          expect(publish, false, 'Save As has no update-or-new choice');
          expect((note?.textContent ?? '').includes('A new dashboard is published for this copy'), true);
        } else {
          expect(publish, true, 'Save keeps the choice');
          expect(note, null);
        }
        saveFlowDialog()!.close();
        await until(() => saveFlowDialog() == null, 5000);
      }
    } finally {
      saveFlowDialog()?.close();
      view.detach();
      host.remove();
    }
  }, {timeout: 60000});

  test('the Space row names the space the flow lives in', async () => {
    const stamp = Math.floor(Math.random() * 1e6);
    let space: DG.Project | null = null;
    let script: DG.Script | null = null;
    const e = makeEditor();
    const view = new FuncFlowView();
    const probe = view as unknown as SaveProbe;
    try {
      await addNode(e.flow, 'Constants/String');
      script = await saveFlowScript(e.flow, `FFSpaceRow${stamp}`);
      space = await grok.dapi.spaces.createRootSpace(`FFSpaceRow${stamp}`);
      await grok.dapi.spaces.id(space.id).addEntity(script.id, false);
      probe.boundScript = (await grok.dapi.scripts.find(script.id))!;
      expect(await until(() => probe.flow != null, 10000), true);
      const row = (): HTMLElement => saveFlowDialog()!.root.querySelector('.ff-save-space-row') as HTMLElement;
      const value = (): string => (row().querySelector('.ff-save-space-value')?.textContent ?? '').trim();
      const link = (): string => (row().querySelector('a')?.textContent ?? '').trim();
      const clearShown = (): boolean =>
        (row().querySelector('.ff-save-space-clear') as HTMLElement).style.display !== 'none';

      void probe.saveDialog();
      expect(await until(() => saveFlowDialog() != null && value() === space!.friendlyName, 10000), true,
        `Save: the row names the space (got "${saveFlowDialog() ? value() : 'no dialog'}")`);
      expect(link(), 'Move…', 'the flow stays there unless moved');
      expect(clearShown(), false, 'nothing to clear: the flow can\'t be taken out of its space here');
      saveFlowDialog()!.close();
      await until(() => saveFlowDialog() == null, 5000);

      void probe.saveDialog({asNew: true});
      expect(await until(() => saveFlowDialog() != null && value() === space!.friendlyName, 10000), true,
        'Save As: the copy goes next to the original by default');
      expect(link(), 'Change…');
      expect(clearShown(), true, 'and can be saved as a plain script instead');
    } finally {
      saveFlowDialog()?.close();
      view.detach();
      destroyEditor(e);
      if (script) await grok.dapi.scripts.delete(script).catch(() => {});
      if (space) await grok.dapi.spaces.delete(space).catch(() => {});
    }
  }, {timeout: 60000});
});

category('Flow: view restore', () => {
  before(async () => {
    ensureFunctionsRegistered();
  });

  test('a closed flow comes back whole from its saved state, and closing twice is harmless', async () => {
    let script: DG.Script | null = null;
    const e = makeEditor();
    const views: FuncFlowView[] = [];
    try {
      await addNode(e.flow, 'Constants/String');
      await addNode(e.flow, 'Outputs/Value Output', 300, 0);
      script = await saveFlowScript(e.flow, `FFRestore${Date.now()}`);
      const first = FuncFlowView.forScript(script);
      views.push(first);
      const flowOf = (v: FuncFlowView): FlowEditor | undefined => (v as unknown as {flow?: FlowEditor}).flow;
      expect(await until(() => (flowOf(first)?.getNodeCount() ?? 0) === 2, 10000), true);
      // What the platform keeps when the view is closed, and hands to a new `flowView` on Undo.
      const state = first.saveStateMap();
      first.detach();
      first.detach();
      const second = new FuncFlowView();
      views.push(second);
      second.loadStateMap(state!);
      expect(await until(() => (flowOf(second)?.getNodeCount() ?? 0) === 2, 10000), true, 'the nodes come back');
      expect(second.name, script.friendlyName || script.name, 'bound to the same flow');
      expect(second.path, `/script/${script.id}`);
    } finally {
      destroyEditor(e);
      for (const v of views) v.detach();
      if (script) await grok.dapi.scripts.delete(script).catch(() => {});
    }
  }, {timeout: 60000});
});
