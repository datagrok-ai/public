import {element} from '@datagrok-libraries/bdd';

element('all cycles checkbox', {selector: '[data-u2-name="fitKinetics"] .u2-multi-choice-summary input[type="checkbox"]',
  description: 'the checkbox over the Fit Kinetics dialog\'s cycle list ("8 of 8"): all of them in the fit, or none'});
