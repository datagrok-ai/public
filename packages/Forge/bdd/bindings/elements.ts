/* Forge's own names. Platform names (toolbox, context panel, grid …) are reserved; the inputs, buttons, dialogs and
   viewers of the Train view resolve from the platform's kinds ("Target input", "Save button", "grid viewer in
   "Performance" results panel"). What is here has no platform kind: Forge's collapsible groups, the panels of the
   results, the lines of the table pane, and a few elements with a stable class. The Train view publishes its
   readiness on `results area` (aria-busy / aria-invalid, ARCHITECTURE.md "Automation surface"). */
import {element, kind} from '@datagrok-libraries/bdd';

/* A collapsible group of the Train view or the Apply dialog ("Data group", "Columns group"): aria-expanded on its
   header, aria-invalid on its summary (`collapsible-group.ts`). */
kind('group', {
  aliases: ['collapsible group'],
  selector: '.forge-group',
  match: ['label'],
  labelSelector: '.forge-group-header label',
  parts: {header: '.forge-group-header', summary: '.forge-group-summary', body: '.forge-group-body'},
  description: 'a Forge collapsible group by its caption',
});

/* A panel of the results by its title ("Performance" results panel, "Runs" results panel). */
kind('results panel', {
  selector: '.forge-results-panel, .forge-runs',
  match: ['label'],
  labelSelector: ':scope > .forge-results-title',
  parts: {title: ':scope > .forge-results-title'},
  description: 'a panel of the Train or Evaluation view\'s results by its title',
});

/* The ROC Curve panel's title carries the AUC ("ROC Curve (AUC = 0.906)"), which the kind's whole-title match does not
   read as "ROC Curve". */
element('ROC Curve panel', {selector: '.forge-results-panel:has(> .forge-results-title:has-text("ROC Curve"))',
  description: 'the ROC Curve panel of the results, whatever AUC its title shows'});
element('results area', {selector: '.forge-train-results',
  description: 'the results of the Train view: aria-busy while it checks, trains or shows, aria-invalid for a problem'});
element('train form', {selector: '.forge-train-form', description: 'the inputs of the Train view'});
element('form splitter', {selector: '.ui-split-h:has(.forge-train-form) > .ui-split-h-divider',
  description: 'the divider between the inputs and the results of the Train view'});
element('seed copy icon', {selector: '.forge-results-metrics i[aria-label="Copy the seed"]',
  description: 'the copy icon after the seed in the Performance panel'});
/* LIB-PROMOTE: the "Select columns..." dialog's Search box is a bare input with no host or label; its grid reports
   only the rows it draws, so a column below them is searched for first. */
element('column search', {selector: 'input.d4-search-input[placeholder="Search"]',
  description: 'the Search box of the "Select columns..." dialog'});
element('tags box', {selector: 'input.d4-tags-selector-input',
  description: 'the text box of the Tags input, where a tag is typed and confirmed with Enter'});
/* LIB-PROMOTE: the platform's tags input shows a chip per tag in a container of its own; there is no kind for them. */
element('tag chips', {selector: '.d4-tags-selector-tags-container > *',
  description: 'the chips of a Tags input, one per tag'});

/* The cards of the Train view's Trained models group (`model-cards.ts`): the current training's first, then the pinned
   ones; both kinds may show the same method, so they are told apart by their place, not by the title. */
const CARD_PARTS = {title: '.forge-card-title', best: '.forge-card-best', settings: '.forge-card-settings-table',
  metric: '.forge-card-metric', value: '.forge-card-value', status: '.forge-card-status', pin: '.forge-card-pin',
  unpin: '.forge-card-unpin'};
element('current trained model card', {selector: '.forge-card.forge-card-current', parts: CARD_PARTS,
  description: 'the card of the training the Train view shows, first in Trained models'});
element('pinned trained model card', {selector: '.forge-card:not(.forge-card-current)', aliases: ['pinned trained model cards'],
  parts: CARD_PARTS, description: 'a card pinned to Trained models (its unpin icon), shown while it fits the form\'s data'});

element('model catalog', {selector: '.forge-app',
  description: 'the Models view (/models): the catalog toolbar, Applicable to and its cards, list or table'});

element('catalog search', {selector: '.forge-catalog .d4-search-bar input',
  description: 'the search box of the Models view: text over the name, target, method and task, #words over the tags'});

/* The catalog's items by the model's name: a card in the cards mode (the default), a line in the list mode
   (`gallery.ts`); the table mode is the platform grid. `d4-current` marks the current and the selected ones. */
kind('catalog card', {
  selector: '.forge-catalog .grok-gallery-grid > .grok-gallery-grid-item-wrapper',
  match: ['label'],
  labelSelector: '.grok-gallery-grid-item-title',
  description: 'the card of a model in the Models view, by its name',
});
kind('catalog line', {
  selector: '.forge-catalog .grok-gallery-grid > label.d4-link-label',
  match: ['text'],
  description: 'the line of a model in the list mode of the Models view, by its name',
});

/* LIB-PROMOTE: a line of the table pane Models (`table-models-panel.ts`) has the shape of the built-in Models
   pane's rows (`d4-entity-markup-row`): the run icon, the name as a link, the menu arrow of `ui.contextActions`. */
kind('model line', {
  selector: '.forge-model-line',
  match: ['label'],
  labelSelector: '.forge-model-name',
  parts: {'run icon': '.svg-model-run', name: '.forge-model-name', 'menu arrow': '.grok-context-arrow-down'},
  description: 'a model\'s line in the table pane Models by the model\'s name; its run icon, name and menu arrow',
});

/* LIB-PROMOTE: every entity's Details (and a package's Sharing) pane, and a model's tooltip, is a ui.tableFromMap, a
   <table> of caption and value rows; the library's "table row" kind has no value part. */
kind('detail', {
  aliases: ['detail row'],
  selector: '.d4-info-table tr',
  match: ['label'],
  labelSelector: ':scope > td:first-child',
  parts: {value: ':scope > td:last-child'},
  description: 'a row of a key-value table of the context panel or a tooltip (Details, Sharing, a model\'s tooltip) by ' +
    'its caption; its value part',
});