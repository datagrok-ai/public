/* Flow's own names. The app is a canvas of steps (Rete nodes) with the step catalog in the shell's Toolbox and a
   preview panel under the canvas; none of it is u2, so the nouns below map onto the test ids and classes the
   package stamps (`src/utils/test-ids.ts`, `src/rete/node-component.tsx`). Platform names (toolbox, context panel,
   tree node …) stay the library's: a file of the Files tab is a `"demog.csv" tree node`. */
import {context, kind} from '@datagrok-libraries/bdd';

export const app = context('Flow app', {selector: '[data-testid="ff-view"]'});

/* A step on the canvas by its title ("demog.csv" flow node, "Scatter Plot" flow node); its parts are the title-bar
   controls, the one-line status under the title and the in-node preview with its resize grip. */
kind('flow node', {
  aliases: ['flow step'],
  selector: '.ff-node[data-testid="ff-node"]',
  match: ['label'],
  labelSelector: '.ff-node-title-text',
  parts: {
    'title': '.ff-node-title-text',
    'status line': '.ff-node-infoline',
    'preview toggle': '[data-testid="ff-node-preview-toggle"]',
    'preview': '[data-testid="ff-node-preview"]',
    'preview grip': '[data-testid="ff-node-preview-grip"]',
    'caret': '[data-testid="ff-node-caret"]',
  },
  description: 'a step on the Flow canvas by its title; its title, status line, preview toggle (⊟/⊞), in-node ' +
    'preview, preview grip and caret',
});

/* The box a step's in-node preview is drawn in ("Scatter Plot" step chart): it is mounted over the canvas, outside
   the card (`FlowEditor.syncInlinePreview`), and named after its step; its grip resizes it. */
kind('step chart', {
  selector: '[data-testid="ff-node-preview-portal"]',
  match: ['aria'],
  parts: {grip: '[data-testid="ff-node-preview-grip"]'},
  description: 'the live viewer (or widget) a step shows on the canvas, by the step\'s title; its resize grip',
});

/* A step's input or output row by the label beside its dot ("Table", "Result"); a wire is drawn from the dot. */
kind('flow input', {
  selector: '.ff-socket-row-input',
  match: ['label'],
  labelSelector: '.ff-socket-label',
  parts: {dot: '.ff-socket'},
  description: 'an input row of a Flow step by its label; its dot is where a wire ends',
});
kind('flow output', {
  selector: '.ff-socket-row-output',
  match: ['label'],
  labelSelector: '.ff-socket-label',
  parts: {dot: '.ff-socket'},
  description: 'an output row of a Flow step by its label; its dot is where a wire starts',
});

/* An entry of the step catalog in the Toolbox ("Add New Column" catalog item, "Scatter Plot" catalog item). */
kind('catalog item', {
  selector: '.funcflow-func-item',
  match: ['label'],
  labelSelector: '.funcflow-item-label',
  description: 'a function, viewer or built-in step in Flow\'s catalog, double-clicked or dragged onto the canvas',
});

app.element('canvas', {selector: '[data-testid="ff-canvas"]', description: 'the Flow canvas'});
app.element('catalog search', {selector: '[data-testid="ff-browser-search"]',
  aliases: ['step search'], description: 'the search box above Flow\'s catalog in the Toolbox'});
app.element('Files tab', {selector: '[data-testid="ff-browser-tab-files"]',
  description: 'the Files tab of Flow\'s catalog: the data connections and their files'});
app.element('Run button', {selector: '[data-testid="ff-ribbon-run"]', description: 'Run in the Flow ribbon (▷)'});
app.element('wire', {selector: '[data-testid="ff-connection"]', description: 'a wire between two Flow steps'});
app.element('preview panel', {selector: '[data-testid="ff-output-panel"]',
  description: 'the panel under the canvas that shows the clicked step\'s result'});
app.element('start panel', {selector: '[data-testid="ff-start-overlay"]',
  description: 'the "Start a flow" panel an empty canvas shows'});
