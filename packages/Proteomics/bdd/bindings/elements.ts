/* The names Proteomics' features use. Platform names (toolbox, grid, filter panel, ...) are
   reserved. */
import {element} from '@datagrok-libraries/bdd';

element('main menu icon', {selector: '[name="Menu"]',
  description: 'the sidebar icon that opens the main menu, where the Proteomics importers live with no table open'});
element('Proteomics group of the main menu', {selector: '.d4-menu-popup [name="div-Proteomics"]',
  description: 'the Proteomics entry of the open main menu; its items arrive with the package\'s functions'});
element('volcano viewer', {selector: '[name="viewer-Scatter-plot"]',
  description: 'the volcano: the scatter plot an import or Visualize | Volcano Plot docks on the protein table'});
