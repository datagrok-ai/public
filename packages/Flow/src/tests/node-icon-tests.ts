/** Node titles and icons: the icon each kind of step gets (platform icons for files, viewers and scripts), Open File
 *  titled with its file name alone, older titles migrated on load, and new viewer nodes arriving with their chart on
 *  the node, placed clear of the others. */
import {category, test, expect, before} from '@datagrok-libraries/utils/src/test';

import {
  registerBuiltinNodes, registerAllFunctions, createNode, createMissingStepNode, getRegisteredFuncs,
} from '../rete/node-factory';
import {FlowNode, INLINE_PREVIEW_PROP, inlinePreviewEnabled} from '../rete/scheme';
import {nodeIconSpec, nodeIconKey, buildNodeIcon, viewerIconFallback, NodeIconSpec} from '../rete/node-icons';
import {fileNameOf, isStampedFileTitle} from '../utils/naming';
import {serializeFlow, deserializeFlow} from '../serialization/flow-serializer';
import {buildCreationScriptGraph} from '../import/creation-script-importer';
import {makeEditor, destroyEditor, addNode, until} from './test-utils';

const SETTINGS = {scriptName: 'T', scriptDescription: '', tags: []};

function funcType(nqName: string): string {
  const info = getRegisteredFuncs().find((i) => i.func.nqName.toLowerCase() === nqName.toLowerCase());
  if (!info) throw new Error(`${nqName} is not registered as a node`);
  return info.nodeTypeName;
}

function funcNode(nqName: string): FlowNode {
  return createNode(funcType(nqName))!;
}

const fa = (name: string): NodeIconSpec => ({kind: 'fa', name});

function iconOf(container: HTMLElement, node: FlowNode): HTMLElement | null {
  return container.querySelector(`[data-node-id="${node.id}"] [data-testid="ff-node-icon"]`);
}

category('Flow: node icons', () => {
  before(async () => {
    registerBuiltinNodes();
    registerAllFunctions();
  });

  test('each kind of step gets the icon of what it does', async () => {
    const open = funcNode('core:OpenFile');
    expect(JSON.stringify(nodeIconSpec(open)), JSON.stringify(fa('folder-open')), 'no file yet: an open folder');
    open.inputValues['fullPath'] = 'System:DemoFiles/chem/SPGI.csv';
    expect(JSON.stringify(nodeIconSpec(open)), JSON.stringify({kind: 'file', fileName: 'SPGI.csv'}),
      'a file: the platform icon of its type');

    const viewer = createNode('Viewers/Scatter Plot')!;
    expect(JSON.stringify(nodeIconSpec(viewer)), JSON.stringify({kind: 'viewer', type: 'Scatter plot'}),
      'a viewer: the platform icon of its viewer type');

    expect(nodeIconKey(nodeIconSpec(funcNode('Flow:filterRows'))), 'fa:filter', 'Filter Rows');
    expect(nodeIconKey(nodeIconSpec(funcNode('Flow:deleteRows'))), 'fa:trash-alt', 'Delete Rows');
    expect(nodeIconKey(nodeIconSpec(funcNode('Flow:aggregate'))), 'fa:sigma', 'Aggregate');
    expect(nodeIconKey(nodeIconSpec(funcNode('Flow:expressionToColumn'))), 'fa:function', 'Expression To Column');

    const append = funcNode('core:AppendTables');
    expect(append.dgCategory, 'Combine Tables', 'the category is kept on the node');
    expect(nodeIconKey(nodeIconSpec(append)), 'fa:layer-group', 'otherwise the toolbox section icon');
    append.dgCategory = 'Cheminformatics';
    expect(nodeIconKey(nodeIconSpec(append)), 'fa:flask', 'a chemistry step');

    expect(nodeIconKey(nodeIconSpec(createNode('Inputs/Table Input')!)), 'fa:table', 'a table input');
    expect(nodeIconKey(nodeIconSpec(createNode('Inputs/Number Input')!)), 'fa:hashtag', 'a number input');
    expect(nodeIconKey(nodeIconSpec(createNode('Inputs/Sketcher Input')!)), 'file:mol',
      'a molecule input: the platform molecule glyph');
    expect(nodeIconKey(nodeIconSpec(createNode('Inputs/Helm Input')!)), 'fa:dna', 'a macromolecule input');
    expect(nodeIconKey(nodeIconSpec(createNode('Constants/Int')!)), 'fa:hashtag', 'a constant, by its type');
    expect(nodeIconKey(nodeIconSpec(createNode('Constants/String')!)), 'fa:font', 'a string constant');
    expect(nodeIconKey(nodeIconSpec(createNode('Utilities/Select Table')!)), 'fa:table', 'a utility');
    expect(nodeIconKey(nodeIconSpec(createNode('Debug/Breakpoint')!)), 'fa:pause-circle', 'a breakpoint');

    const missing = createMissingStepNode({id: 'm', typeName: 'DG Functions/Other/NoSuchPackage:noSuchFunction',
      label: 'Gone', pos: {x: 0, y: 0}, properties: {}, inputValues: {}}, []);
    expect(nodeIconKey(nodeIconSpec(missing)), 'fa:unlink', 'a step this server lacks');
  });

  test('the icon key changes with the file type, not the file', async () => {
    expect(nodeIconKey({kind: 'file', fileName: 'SPGI.csv'}), 'file:csv');
    expect(nodeIconKey({kind: 'file', fileName: 'other.CSV'}), 'file:csv', 'case-insensitive');
    expect(nodeIconKey({kind: 'file', fileName: 'aspirin.sdf'}), 'file:sdf');
  });

  test('platform renderers draw the file, viewer and fallback icons', async () => {
    const open = funcNode('core:OpenFile');
    const csv = buildNodeIcon({kind: 'file', fileName: 'SPGI.csv'}, open);
    expect(csv.classList.contains('fa-file-csv'), true, `a csv file: ${csv.className}`);
    const xlsx = buildNodeIcon({kind: 'file', fileName: 'demog.xlsx'}, open);
    expect(xlsx.classList.contains('fa-file-excel'), true, `an Excel file: ${xlsx.className}`);
    const scatter = buildNodeIcon({kind: 'viewer', type: 'Scatter plot'}, open);
    expect(scatter.classList.contains('svg-scatter-plot'), true, `the scatter plot sprite: ${scatter.className}`);

    const none = viewerIconFallback({kind: 'viewer', type: 'No such viewer'});
    expect(none.classList.contains('fa-chart-bar'), true, 'an unknown viewer falls back to a chart glyph');
    // Charts is a test dependency: its viewers declare their own icon files
    const chord = viewerIconFallback({kind: 'viewer', type: 'Chord'});
    expect(chord.style.backgroundImage.includes('chord-viewer.svg'), true,
      `a package viewer gets its declared icon: ${chord.outerHTML}`);
  });

  test('the title shows the icon, on a card and on a collapsed pill, and follows the file type', async () => {
    const e = makeEditor();
    try {
      const open = await addNode(e.flow, funcType('core:OpenFile'), 0, 0);
      open.inputValues['fullPath'] = 'System:DemoFiles/chem/SPGI.csv';
      await e.flow.updateNode(open.id);
      expect(await until(() => iconOf(e.container, open)?.dataset.icon === 'file:csv'), true, 'a csv icon');
      expect(!!iconOf(e.container, open)!.querySelector('.fa-file-csv'), true, 'drawn by the platform');

      open.inputValues['fullPath'] = 'System:DemoFiles/chem/sdf/aspirin-2d.sdf';
      await e.flow.updateNode(open.id);
      expect(await until(() => !!iconOf(e.container, open)?.querySelector('.image-icon')), true,
        'an sdf file: the molecule picture');

      open.collapsed = true;
      await e.flow.updateNode(open.id);
      expect(await until(() => !!e.container.querySelector(`.ff-node-collapsed[data-node-id="${open.id}"]`)), true,
        'collapsed');
      expect(!!iconOf(e.container, open)?.firstElementChild, true, 'a collapsed pill keeps its icon');

      // a package viewer without a platform sprite shows its own icon file, never a blank box
      const chord = await addNode(e.flow, 'Viewers/Chord', 0, 200);
      expect(await until(() => !!iconOf(e.container, chord)?.querySelector('.image-icon')), true,
        'the Chord viewer node shows the icon Charts declares');
    } finally {
      destroyEditor(e);
    }
  });

  test('Open File is titled with its file name', async () => {
    expect(fileNameOf('System:DemoFiles/chem/SPGI.csv'), 'SPGI.csv', 'a path in a folder');
    expect(fileNameOf('Home:report.xlsx'), 'report.xlsx', 'a file at a connection root');
    expect(isStampedFileTitle('Open File', 'Open File'), true, 'the function name');
    expect(isStampedFileTitle('SPGI.csv', 'Open File'), true, 'a file name');
    expect(isStampedFileTitle('Open File: SPGI.csv', 'Open File'), true, 'the older stamp');
    expect(isStampedFileTitle('Leads', 'Open File'), false, 'a title the user typed');

    const g = buildCreationScriptGraph('T = OpenFile("System:AppData/x.csv")');
    const open = g.nodes.find((n) => n.dgFunc?.name === 'OpenFile')!;
    expect(open.label, 'x.csv', 'a creation script import titles it the same way');
  });

  test('a flow saved with "Open File: <file>" titles loads with the file name', async () => {
    const e = makeEditor();
    const e2 = makeEditor();
    try {
      const add = async (label: string, path: string, y: number): Promise<void> => {
        const n = await addNode(e.flow, funcType('core:OpenFile'), 0, y);
        n.label = label;
        n.inputValues['fullPath'] = path;
      };
      await add('Open File: SPGI.csv', 'System:DemoFiles/chem/SPGI.csv', 0);
      await add('Open File: old.csv', 'System:DemoFiles/demog.csv', 120);
      await add('Leads', 'System:DemoFiles/cars.csv', 240);
      await deserializeFlow(serializeFlow(e.flow, SETTINGS), e2.flow);
      const labels = e2.flow.getNodes().map((n) => n.label).sort();
      expect(labels.join(' | '), ['Leads', 'Open File: old.csv', 'SPGI.csv'].sort().join(' | '),
        'the stamp that names its own file is shortened; anything else is kept');
    } finally {
      destroyEditor(e2);
      destroyEditor(e);
    }
  });

  test('a new viewer node shows its chart; a loaded or duplicated one keeps what it had', async () => {
    const e = makeEditor();
    const e2 = makeEditor();
    try {
      const on = await addNode(e.flow, 'Viewers/Grid', 0, 0);
      expect(inlinePreviewEnabled(on), true, 'a grid added to the canvas has its in-node preview');
      const off = await addNode(e.flow, 'Viewers/Histogram', 400, 0);
      await e.flow.setInlinePreview(off.id, false);
      const [copy] = await e.flow.duplicateNodes([off.id]);
      expect(inlinePreviewEnabled(copy), false, 'a duplicate keeps the preview off');

      const doc = serializeFlow(e.flow, SETTINGS);
      // a flow saved before previews were on by default: its viewers carry no preview key
      doc.nodes.push({...doc.nodes.find((n) => n.typeName === 'Viewers/Histogram')!, id: 'legacy',
        properties: {viewerType: 'Bar chart', viewerLook: {}, viewerOptionSpecs: []}, typeName: 'Viewers/Bar Chart'});
      await deserializeFlow(doc, e2.flow);
      const byType = (t: string): FlowNode[] => e2.flow.getNodes().filter((n) => n.dgTypeName === t);
      expect(inlinePreviewEnabled(byType('Viewers/Grid')[0]), true, 'saved on, loads on');
      expect(byType('Viewers/Histogram').every((n) => !inlinePreviewEnabled(n)), true, 'saved off, loads off');
      expect(inlinePreviewEnabled(byType('Viewers/Bar Chart')[0]), false, 'an older flow\'s viewer stays off');
      expect(byType('Viewers/Bar Chart')[0].properties[INLINE_PREVIEW_PROP] === undefined, true, 'and gains no key');
    } finally {
      destroyEditor(e2);
      destroyEditor(e);
    }
  });

  test('a viewer added at the center lands clear of the nodes already there', async () => {
    const e = makeEditor();
    try {
      // A gap that fits a plain card but not a viewer with its chart: a node at the center, one to its right, one
      // 400 below. Sized as a plain card, the viewer would go into the gap and cover the lower node.
      const r = e.container.getBoundingClientRect();
      const c = e.flow.screenToCanvas(r.left + r.width / 2, r.top + r.height / 2);
      const nodes = [
        await addNode(e.flow, 'Inputs/Table Input', c.x, c.y),
        await addNode(e.flow, 'Inputs/Number Input', c.x + 260, c.y),
        await addNode(e.flow, 'Inputs/String Input', c.x, c.y + 400),
      ];
      expect(await until(() => nodes.every((n) => !!e.container.querySelector(`.ff-node[data-node-id="${n.id}"]`))),
        true, 'the cards rendered');
      const viewer = createNode('Viewers/Scatter Plot')!;
      await e.flow.addNodeAtCenter(viewer);
      nodes.push(viewer);
      expect(await until(() => !!e.container.querySelector(`[data-node-id="${viewer.id}"] .ff-node-inline-preview`)),
        true, 'the viewer rendered with its chart box');
      const rects = nodes.map((n) => (e.container.querySelector(`.ff-node[data-node-id="${n.id}"]`) as HTMLElement)
        .getBoundingClientRect());
      const v = rects[rects.length - 1];
      for (let i = 0; i < rects.length - 1; i++) {
        const o = rects[i];
        expect(v.left < o.right && o.left < v.right && v.top < o.bottom && o.top < v.bottom, false,
          `the viewer covers ${nodes[i].label}`);
      }
    } finally {
      destroyEditor(e);
    }
  });

  test('on a narrow canvas a new viewer goes beside the step already there, and nothing pans', async () => {
    const e = makeEditor();
    try {
      // the Flow view at 800×500 with the toolbox open, at 65%, one step at the canvas' top-left: room for two
      // steps side by side, not for a whole ring step to the right (the container also holds the Outputs strip)
      e.container.style.width = '500px';
      e.container.style.height = '420px';
      const file = await addNode(e.flow, 'Inputs/Table Input', 0, 0);
      expect(await until(() => !!e.container.querySelector(`.ff-node[data-node-id="${file.id}"]`)), true, 'rendered');
      await e.flow.area.area.zoom(0.65);
      await e.flow.area.area.translate(16, 40);
      const before = {...e.flow.area.area.transform};
      const viewer = createNode('Viewers/Scatter Plot')!;
      await e.flow.addNodeAtCenter(viewer);
      await new Promise((r) => requestAnimationFrame(() => r(null)));
      const after = e.flow.area.area.transform;
      expect(after.x === before.x && after.y === before.y, true,
        `the canvas did not pan (${before.x},${before.y} → ${after.x},${after.y})`);
      expect(viewer.pos.x > file.pos.x, true, 'the viewer is to the right of the step');
      expect(await until(() => !!e.container.querySelector(`.ff-node[data-node-id="${viewer.id}"]`)), true,
        'the viewer rendered');
      const c = e.container.getBoundingClientRect();
      const v = (e.container.querySelector(`.ff-node[data-node-id="${viewer.id}"]`) as HTMLElement)
        .getBoundingClientRect();
      const f = (e.container.querySelector(`.ff-node[data-node-id="${file.id}"]`) as HTMLElement)
        .getBoundingClientRect();
      expect(f.left >= c.left && v.right <= c.right, true, 'both steps are in view');
      expect(v.left >= f.right, true, 'they do not overlap');
    } finally {
      destroyEditor(e);
    }
  });
});
