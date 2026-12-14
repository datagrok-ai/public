// The default Predict and Using columns of the multivariate analysis

import * as DG from 'datagrok-api/dg';

import {PREDICT_NAMES, RESULT_NAMES, TITLE} from './pls-constants';

const escaped = (text: string) => text.replace(/[.*+?^${}()|[\]\\]/g, '\\$&');

/** The names of the columns a PLS run adds: scores, components and the prediction, made unique as `name (2)` */
const PLS_OUTPUT = new RegExp(`^(${escaped(TITLE.XSCORE)}\\d+|${escaped(TITLE.YSCORE)}\\d+|` +
  `${escaped(RESULT_NAMES.PREFIX)}\\d+|.+ ${escaped(RESULT_NAMES.SUFFIX)})( \\(\\d+\\))?$`);

const normalized = (name: string) => name.toLowerCase().replace(/[^a-z0-9]+/g, ' ').trim();

/** `name` normalized as is and with camelCase split into words: `LogD_7.4` -> `logd 7 4`, `lifeExp` -> `life exp` */
function variants(name: string): string[] {
  return [normalized(name), normalized(name.replace(/([a-z])([A-Z])/g, '$1 $2'))];
}

/** The column whose name equals a dictionary entry, else contains one as whole words (`median earnings dollars`),
 * the earlier entry first; the last column when no name matches */
export function defaultPredict(cols: DG.Column[]): DG.Column {
  const names = cols.map((col) => variants(col.name));
  for (const exact of [true, false]) {
    for (const entry of PREDICT_NAMES) {
      const idx = names.findIndex((forms) => forms.some((v) => exact ? v === entry : ` ${v} `.includes(` ${entry} `)));
      if (idx >= 0)
        return cols[idx];
    }
  }
  return cols[cols.length - 1];
}

/** Predict by {@link defaultPredict} and the rest as Using, both without the outputs of an earlier PLS run */
export function defaultMvaInputs(cols: DG.Column[]): {predict: DG.Column, features: DG.Column[]} {
  const inputs = cols.filter((col) => !PLS_OUTPUT.test(col.name));
  const candidates = inputs.length > 1 ? inputs : cols;
  const predict = defaultPredict(candidates);
  return {predict, features: candidates.filter((col) => col !== predict)};
}
