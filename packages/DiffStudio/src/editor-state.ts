// Editor states of Diff Studio - built-in models and templates, their titles, paths, links and icons

import * as ui from 'datagrok-api/ui';

import {TEMPLATES} from './templates';
import {USE_CASES} from './use-cases';
import {TITLE, LINK, PATH, MODEL_ICON} from './ui-constants';
import {_package} from './package';

/** State of IVP code editor */
export enum EDITOR_STATE {
  EMPTY = 'empty',
  BASIC_TEMPLATE = 'basic',
  ADVANCED_TEMPLATE = 'advanced',
  FROM_FILE = 'from-file',
  EXTENDED_TEMPLATE = 'extended',
  CHEM_REACT = 'chem-react',
  ROBERT = 'robertson',
  FERM = 'fermentation',
  PK = 'pk',
  PKPD = 'pk-pd',
  ACID_PROD = 'ga-production',
  NIMOTUZUMAB = 'nimotuzumab',
  BIOREACTOR = 'bioreactor',
  POLLUTION = 'pollution',
  LOTKA_VOLT = 'lotka-volterra',
};

/** Build rich tooltip for a model (icon + name + description) matching hub cards */
export function buildModelTooltip(name: string, description: string, iconUrl: string): HTMLElement {
  const tooltipIcon = ui.iconImage('diff-studio', iconUrl);
  tooltipIcon.classList.add('diff-studio-hub-tooltip-icon');
  const tooltipName = ui.label(name);
  tooltipName.classList.add('diff-studio-hub-tooltip-name');
  const tooltipHeader = ui.divH([tooltipIcon, tooltipName]);
  tooltipHeader.classList.add('diff-studio-hub-tooltip-header');
  const tooltipDesc = ui.divText(description);
  return ui.divV([tooltipHeader, tooltipDesc]);
}

/** Icon URL for a built-in model */
export function getModelIconUrl(title: TITLE): string {
  const iconFile = MODEL_ICON.get(title);
  return iconFile ? `${_package.webRoot}files/${iconFile}` : `${_package.webRoot}/package.png`;
}

/** Return path corresponding to state */
export function stateToPath(state: EDITOR_STATE): string {
  switch (state) {
  case EDITOR_STATE.FROM_FILE:
    return PATH.CUSTOM;

  case EDITOR_STATE.EMPTY:
    return '';

  case EDITOR_STATE.BASIC_TEMPLATE:
  case EDITOR_STATE.ADVANCED_TEMPLATE:
  case EDITOR_STATE.EXTENDED_TEMPLATE:
    return `/${TITLE.TEMPL}/${state}`;

  default:
    return `/${TITLE.LIBRARY}/${state}`;
  }
}

/** State-to-template/use-case map */
export const MODEL_BY_STATE = new Map<EDITOR_STATE, TEMPLATES | USE_CASES>([
  [EDITOR_STATE.BASIC_TEMPLATE, TEMPLATES.BASIC],
  [EDITOR_STATE.ADVANCED_TEMPLATE, TEMPLATES.ADVANCED],
  [EDITOR_STATE.EXTENDED_TEMPLATE, TEMPLATES.EXTENDED],
  [EDITOR_STATE.CHEM_REACT, USE_CASES.CHEM_REACT],
  [EDITOR_STATE.ROBERT, USE_CASES.ROBERTSON],
  [EDITOR_STATE.FERM, USE_CASES.FERMENTATION],
  [EDITOR_STATE.PK, USE_CASES.PK],
  [EDITOR_STATE.PKPD, USE_CASES.PK_PD],
  [EDITOR_STATE.ACID_PROD, USE_CASES.ACID_PROD],
  [EDITOR_STATE.NIMOTUZUMAB, USE_CASES.NIMOTUZUMAB],
  [EDITOR_STATE.BIOREACTOR, USE_CASES.BIOREACTOR],
  [EDITOR_STATE.POLLUTION, USE_CASES.POLLUTION],
  [EDITOR_STATE.LOTKA_VOLT, USE_CASES.LOTKA_VOLT],
]);

/** Model title-to-editor state map */
export const STATE_BY_TITLE = new Map<TITLE, EDITOR_STATE>([
  [TITLE.BASIC, EDITOR_STATE.BASIC_TEMPLATE],
  [TITLE.ADV, EDITOR_STATE.ADVANCED_TEMPLATE],
  [TITLE.EXT, EDITOR_STATE.EXTENDED_TEMPLATE],
  [TITLE.CHEM, EDITOR_STATE.CHEM_REACT],
  [TITLE.ROB, EDITOR_STATE.ROBERT],
  [TITLE.FERM, EDITOR_STATE.FERM],
  [TITLE.PK, EDITOR_STATE.PK],
  [TITLE.PKPD, EDITOR_STATE.PKPD],
  [TITLE.ACID, EDITOR_STATE.ACID_PROD],
  [TITLE.NIM, EDITOR_STATE.NIMOTUZUMAB],
  [TITLE.BIO, EDITOR_STATE.BIOREACTOR],
  [TITLE.POLL, EDITOR_STATE.POLLUTION],
  [TITLE.LV, EDITOR_STATE.LOTKA_VOLT],
]);

/** Model state-to-title map */
export const TITLE_BY_STATE = new Map();
STATE_BY_TITLE.forEach((val, key) => TITLE_BY_STATE.set(val, key));

/** Models & templates */
export const MODELS: string[] = [
  EDITOR_STATE.BASIC_TEMPLATE,
  EDITOR_STATE.ADVANCED_TEMPLATE,
  EDITOR_STATE.EXTENDED_TEMPLATE,
  EDITOR_STATE.CHEM_REACT,
  EDITOR_STATE.ROBERT,
  EDITOR_STATE.FERM,
  EDITOR_STATE.PK,
  EDITOR_STATE.PKPD,
  EDITOR_STATE.ACID_PROD,
  EDITOR_STATE.NIMOTUZUMAB,
  EDITOR_STATE.BIOREACTOR,
  EDITOR_STATE.POLLUTION,
  EDITOR_STATE.LOTKA_VOLT,
];

/** Return help link with respect to IVP editor state */
export function getLink(state: EDITOR_STATE): string {
  switch (state) {
  case EDITOR_STATE.CHEM_REACT:
    return LINK.CHEM_REACT;

  case EDITOR_STATE.ROBERT:
    return LINK.ROBERTSON;

  case EDITOR_STATE.FERM:
    return LINK.FERMENTATION;

  case EDITOR_STATE.PK:
    return LINK.PK;

  case EDITOR_STATE.PKPD:
    return LINK.PKPD;

  case EDITOR_STATE.ACID_PROD:
    return LINK.GA_PRODUCTION;

  case EDITOR_STATE.NIMOTUZUMAB:
    return LINK.NIMOTUZUMAB;

  case EDITOR_STATE.BIOREACTOR:
    return LINK.BIOREACTOR;

  case EDITOR_STATE.POLLUTION:
    return LINK.POLLUTION;

  case EDITOR_STATE.LOTKA_VOLT:
    return LINK.LOTKA_VOLT;

  case EDITOR_STATE.EXTENDED_TEMPLATE:
    return LINK.INTERFACE;

  default:
    return LINK.DIF_STUDIO_REL;
  }
} // getLink
