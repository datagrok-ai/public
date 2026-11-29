import * as DG from 'datagrok-api/dg';
import {isSemTypeFeature} from '../preparation/semtype-feature';
import {aucOf, roundTo3} from './metrics';
import {PROXY_SKILL, TargetProxy} from './quality';

const NUMERICAL = DG.COLUMN_TYPE_FILTER.NUMERICAL_NO_DATE_TIME;
const MAX_CATEGORY_SHARE = 0.1;

/** The feature of [features] with the highest skill alone at predicting [target] on these rows, when it reaches
 * PROXY_SKILL; undefined otherwise. Features of [semTypes] are skipped. */
export function targetProxyOf(features: DG.Column[], target: DG.Column, positiveClass: string | undefined,
  semTypes: readonly string[]): TargetProxy | undefined {
  const isRegression = target.matches(NUMERICAL);
  let best: TargetProxy | undefined;
  for (const feature of features) {
    if (isSemTypeFeature(feature, semTypes))
      continue;
    const rows: number[] = [];
    for (let i = 0; i < target.length; i++) {
      if (!target.isNone(i) && !feature.isNone(i))
        rows.push(i);
    }
    if (rows.length === 0)
      continue;
    const value = skillOf(feature, target, rows, isRegression, positiveClass);
    const skill = value === undefined ? undefined : roundTo3(value);
    if (skill !== undefined && (best === undefined || skill > best.skill))
      best = {feature: feature.name, skill};
  }
  return best !== undefined && best.skill >= PROXY_SKILL ? best : undefined;
}

function skillOf(feature: DG.Column, target: DG.Column, rows: number[], isRegression: boolean,
  positiveClass: string | undefined): number | undefined {
  if (feature.matches(NUMERICAL)) {
    if (isRegression)
      return pearsonSquared(feature, target, rows);
    if (positiveClass === undefined)
      return undefined;
    const auc = aucOf(target, feature, positiveClass);
    return auc === undefined ? 0 : Math.abs(2 * auc - 1);
  }
  if (!feature.isCategorical || feature.categories.length >= rows.length * MAX_CATEGORY_SHARE)
    return undefined;
  return isRegression ? etaSquared(feature, target, rows) : categorySkill(feature, target, rows);
}

function pearsonSquared(feature: DG.Column, target: DG.Column, rows: number[]): number {
  let [sx, sy] = [0, 0];
  for (const i of rows) {
    sx += feature.getNumber(i);
    sy += target.getNumber(i);
  }
  const [mx, my] = [sx / rows.length, sy / rows.length];
  let [sxy, sxx, syy] = [0, 0, 0];
  for (const i of rows) {
    const [dx, dy] = [feature.getNumber(i) - mx, target.getNumber(i) - my];
    sxy += dx * dy;
    sxx += dx * dx;
    syy += dy * dy;
  }
  return sxx === 0 || syy === 0 ? 0 : sxy * sxy / (sxx * syy);
}

/** The share of the target's variation the feature's categories explain: 1 - within / total sum of squares. */
function etaSquared(feature: DG.Column, target: DG.Column, rows: number[]): number {
  const groups = new Map<string, {sum: number; n: number}>();
  let total = 0;
  for (const i of rows) {
    const key = String(feature.get(i));
    const group = groups.get(key) ?? {sum: 0, n: 0};
    group.sum += target.getNumber(i);
    group.n++;
    groups.set(key, group);
    total += target.getNumber(i);
  }
  const mean = total / rows.length;
  let [within, all] = [0, 0];
  for (const i of rows) {
    const y = target.getNumber(i);
    const group = groups.get(String(feature.get(i)));
    if (group !== undefined)
      within += (y - group.sum / group.n) ** 2;
    all += (y - mean) ** 2;
  }
  return all === 0 ? 0 : 1 - within / all;
}

/** The adjusted Balanced accuracy of answering each feature category's most frequent class, in-sample. */
function categorySkill(feature: DG.Column, target: DG.Column, rows: number[]): number {
  const byCategory = new Map<string, Map<string, number>>();
  const classRows = new Map<string, number>();
  for (const i of rows) {
    const [category, cls] = [String(feature.get(i)), String(target.get(i))];
    const counts = byCategory.get(category) ?? new Map<string, number>();
    counts.set(cls, (counts.get(cls) ?? 0) + 1);
    byCategory.set(category, counts);
    classRows.set(cls, (classRows.get(cls) ?? 0) + 1);
  }
  const k = classRows.size;
  if (k < 2)
    return 0;
  const correct = new Map<string, number>();
  for (const counts of byCategory.values()) {
    let [answer, most] = ['', -1];
    for (const [cls, n] of counts) {
      if (n > most)
        [answer, most] = [cls, n];
    }
    correct.set(answer, (correct.get(answer) ?? 0) + most);
  }
  let recall = 0;
  for (const [cls, n] of classRows)
    recall += (correct.get(cls) ?? 0) / n;
  return (recall / k - 1 / k) / (1 - 1 / k);
}
