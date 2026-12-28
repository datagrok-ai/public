import {element} from '@datagrok-libraries/bdd';

element('layout ribbon', {selector: '.d4-ribbon [data-spr-layout-ribbon]',
  description: 'the ribbon panel of an X100 sensorgram view: the layout attached (or that there is none) and the button that picks one'});
// a phrase matches a tree node whatever its case, and a stand that once had the package under the name SPR
// keeps that folder's files beside the current Spr; an attribute selector tells the two apart
element('SPR app data folder', {
  selector: '[role="treeitem"]:not(.d4-tree-view-group)[name="tree-Files---App-Data---Spr"], .d4-tree-view-node[name="tree-Files---App-Data---Spr"]',
  description: 'the package\'s own folder in the Browse tree, under Files > App Data'});
