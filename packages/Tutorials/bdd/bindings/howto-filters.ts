/* Nouns and a gesture the Select and filter how-to clips need and the library does not name. The hierarchical filter
   card draws a tree, not a grid, so it reports no hit areas: its rows are DOM nodes, named here by the value they
   show, with the parts a person clicks (the label keeps that branch alone, the box beside it toggles the branch,
   the triangle opens the next level). A row is found among the visible ones, so "Caucasian" is the one under
   the branch that was opened. */
import type {Page} from '@playwright/test';
import {kind, When} from '@datagrok-libraries/bdd';
import {type ElementRef, viewers} from '@datagrok-libraries/bdd/runtime';

kind('hierarchy node', {
  aliases: ['hierarchy row'],
  selector: '[name="viewer-Filters"] .d4-tree-view-node:has(> .d4-hierarchical-filter-caption-label)',
  match: ['label'],
  labelSelector: '.d4-hierarchical-filter-caption-value',
  parts: {
    label: ':scope > .d4-hierarchical-filter-caption-label',
    checkbox: ':scope > .d4-hierarchical-filter-checkbox-container',
    twistie: ':scope > .d4-tree-view-tri',
  },
  description: 'a row of a hierarchical filter card by the value it shows ("F" hierarchy node): its label keeps that ' +
    'branch alone, its checkbox toggles the branch, its twistie opens the next level',
});

/** A histogram draws its range handles only while the pointer is over its canvas. A point above a short bar shows
 * them without that bar's tooltip and without lighting the bar's rows in the other viewers, which a hover on the
 * bar itself would do. */
export const hoverAboveBar = When('user hovers over the empty space above the {string} area of {widget}',
  async (page: Page, area: string, target: ElementRef) => {
    const bar = await viewers.hitArea(page, target, area);
    const view = await viewers.hitArea(page, target, 'view', true);
    const top = Math.max(view.y + 4, Math.min(view.y + 12, bar.y - 8));
    await page.mouse.move(bar.x + bar.width / 2, top, {steps: 4});
    await viewers.settle(page, target);
  }, {tier: 'ui', description: 'the pointer over the plot, above the bar the area names (lit: the plot\'s view): a ' +
    'histogram shows its range handles, no bar\'s tooltip'});
