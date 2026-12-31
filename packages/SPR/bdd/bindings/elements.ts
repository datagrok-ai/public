import {element} from '@datagrok-libraries/bdd';

element('workspace view', {selector: '.grok-view',
  description: 'the view the shell shows: where a file dragged from disk is dropped'});
element('kinetics state', {selector: '[name="kinetics-state"]',
  description: 'the kinetics ribbon\'s text on a sensorgram view: fitting, the fit summary, what is missing'});
element('Fit Kinetics button', {selector: '[name="button-Fit-Kinetics"]',
  description: 'the ribbon button that opens the Fit Kinetics dialog (Re-fit once a layout made the fit stale)'});
element('Cycles grid', {selector: '[name="spr-cycles-grid"]',
  description: 'the Kinetics view\'s per-cycle table, docked under the per-analyte one: every injection with its sensorgram'});
element('empty workspace', {selector: '.layout-workarea',
  description: 'the shell\'s work area with no view open: where a file dragged from disk is dropped'});
