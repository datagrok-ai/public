import {minOf} from '../utils/format';
import {CONTROL_GROUP} from '../data/arm-name';

/** A kind of treatment said inside parentheses: its own aside after a comma, not a second parenthesis ("immunotherapy
 *  (antibody)" reads "immunotherapy, antibody", QA dev 0.1.3). */
export const inParens = (kind: string) => kind.replace(/ \((.*)\)$/, ', $1');

/** The text of Plan's study protocol for an ethics application: the facts of the plan, already formatted where the
 *  protocol formats them (percentages, alpha, diameter), in the committee's wording. Pure: no platform imports. */
export interface EthicsFacts {
  /** one per treated arm; `effect` as the protocol writes it ('TGI 60%'), `power` a formatted percentage */
  arms: {name: string, therapy: string, effect: string, n: number | null, power: string}[];
  /** the arms that are the combination of two others (`a`, `b`), by name; none when absent */
  combinations?: {name: string, a: string, b: string}[];
  line: string;
  papers: number;
  /** the model is planned from its own history (history-models.ts), not from the atlas */
  history?: boolean;
  /** the target power, a formatted percentage */
  target: string;
  alpha: string;
  alphaPer: string;
  correction: 'bonferroni' | 'holm' | 'bh' | 'dunnett-welch' | 'dunnett' | 'none';
  nFixed: boolean;
  /** the minimum group size (MIN_GROUP) */
  minGroup: number;
  /** formatted percentages */
  preLoss: string;
  postLoss: string;
  confidence: string;
  lossRule: string;
  implant: number;
  randomise: number;
  /** null when the plan is not sized */
  nTotal: number | null;
  humane: number;
  diameter: string;
  lastDayChosen: boolean;
  end: number;
  endpoint: number;
}

/** The weight-loss humane limit a plan states, percent: Plan declares none (Monitor and Analyze take the lab's, 20 by
 *  default, as ARRIVE's item 16 says it). */
export const PLAN_WEIGHT_LIMIT = 20;

/** The protocol in its three parts: the design and sample size, the animals (losses, counts) and Reduction (with the
 *  humane endpoint and the end), for the documents that place them apart. */
export function ethicsParts(f: EthicsFacts): {design: string, animals: string, reduction: string} {
  const k = f.arms.length;
  // the distinct values written as a list ('a', 'a and b', 'a, b and c')
  const uniq = (xs: string[]) => [...new Set(xs)].join(', ').replace(/, ([^,]*)$/, ' and $1');
  const unreachable = f.arms.filter((a) => a.n === null);
  // the arms with a size are always stated, also beside one that has none
  const sized = f.arms.filter((a) => a.n !== null);
  const same = unreachable.length === 0 &&
    f.arms.every((a) => a.n === f.arms[0].n && a.power === f.arms[0].power && a.effect === f.arms[0].effect);
  const nMax = Math.max(...sized.map((a) => a.n!), 0);
  const nMin = minOf(sized.map((a) => a.n!));
  const control = k === 1 ? ` and ${nMax} controls` : ', with a control group as large as the largest treated group';
  const notReached = new Set(unreachable.map((a) => a.effect)).size;
  const request = [sized.length === 0 ? '' :
    same ? `We request ${nMax} analyzable animals per treated group${control}, which gives ${f.arms[0].power} ` +
      `power to detect ${f.arms[0].effect} at a two-sided significance level of ${f.alpha}.` :
      `We request ${sized.map((a, i) => `${a.n}${i === 0 ? ' analyzable animals' : ''} for ${a.name} ` +
        `(${a.power} power to detect ${a.effect})`).join(', ')}${control}, at a two-sided significance level of ` +
        `${f.alpha}.`,
  unreachable.length === 0 ? '' : `No group size up to 40 reaches ${f.target} power for ` +
    `${uniq(unreachable.map((a) => a.effect))}; the study is not adequately powered to detect ` +
    `${notReached > 1 ? 'them' : 'it'}.`].filter((s) => s).join(' ');
  const size = sized.length === 0 ? '' : f.nFixed ?
    ' The group size was chosen by us; the power stated above is what this size provides.' :
    ` This is the smallest group size that reaches ${f.target} power, estimated by simulating tumor growth from the ` +
    (f.history ? `${f.line} controls of the model's own history, weighed against PMX Studio's PDX reference. ` :
      `controls of ${f.papers} published ${f.line} studies. `) + (nMin > f.minGroup ?
      `Fewer animals per group would fall below ${f.target} power and risk an inconclusive study that may need to ` +
      'be repeated.' : 'We use five per group as a minimum, so that losing one animal still leaves a usable ' +
      'comparison.');
  const multiple = k < 2 ? '' : f.correction === 'none' ?
    ` Each of the ${k} comparisons is tested at α = ${f.alpha}, without correction for multiple comparisons.` :
    f.correction === 'bh' ? ` With ${k} comparisons, Benjamini-Hochberg correction is applied (it controls the ` +
      'false discovery rate; for screening many arms, not for an efficacy claim); each group is sized as for ' +
      `Bonferroni, at α = ${f.alphaPer}.` : f.correction === 'dunnett' ? ` The ${k} comparisons are made by ` +
      `Dunnett's test (one variance for every group); each group is sized at its critical value, α = ${f.alphaPer}.` :
      f.correction === 'dunnett-welch' ? ` With ${k} comparisons, Dunnett-Welch correction is applied (Dunnett's ` +
      `many-to-one adjustment, each group its own variance); each group is sized at its critical value, α = ` +
      `${f.alphaPer}.` :
      ` With ${k} comparisons, ${f.correction === 'holm' ? 'Holm' : 'Bonferroni'} correction is applied; each ` +
      `group is sized at α = ${f.alphaPer}.`;
  const arms = f.arms.map((a) => `${a.name} (${inParens(a.therapy)}, expected ${a.effect})`).join(', ');
  const effects = [...new Set(f.arms.map((a) => a.effect))];
  // (they set no group size, the plan sizes each group against the control)
  // (a combination's comparison with its two drugs, each at α and not corrected, returns here when Analyze computes
  // it: promise and calculation travel together)
  // (the control by its name, as the groups table and the calendar name it: USER 12-02)
  const p1 = `${k + 1} groups: a vehicle control (${CONTROL_GROUP}) and ${arms}; each treated group is compared with ` +
    'the control. ' +
    `${request} ` +
    (effects.length === 1 ? `[Explain why an effect of ${effects[0]} is expected or is the smallest effect of ` +
      'interest.]' : `[Explain why effects of ${uniq(effects)} are expected or are the smallest effects of ` +
      'interest.]') + `${size}${multiple}`;
  const lost = `About ${f.preLoss} of implanted animals are expected to be lost before randomization (no tumor take, ` +
    `tumor outside the volume window) and ${f.postLoss} after it (ulceration, deaths, technical failures).`;
  const animals = f.nTotal === null ? lost : `${lost} We therefore implant ${f.implant}, randomize ` +
    `${f.randomise} and expect ${f.nTotal} analyzable animals; ${f.lossRule === 'expected' ?
      'the counts cover the average loss' : `each count is enough with at least ${f.confidence} probability`}.`;
  const reduction = `Reduction: ${k === 2 ? 'one control group serves both treated groups; ' :
    k > 2 ? `one control group serves all ${k} treated groups; ` : ''}the size is ` +
    'based on the published growth of this tumor model, which avoids using animals in a pilot study for that ' +
    'purpose, and the extra animals only cover the expected losses. An animal reaches its humane endpoint when the ' +
    `tumor exceeds ${f.humane} mm³ (equivalent to a mean diameter of about ${f.diameter} cm) or it loses more ` +
    `than ${PLAN_WEIGHT_LIMIT}% of its body weight; the study ends ` +
    (f.lastDayChosen ? `on day ${f.end}, chosen.` : `when the median control reaches ${f.endpoint} mm³, expected ` +
      `around day ${f.end}.`);
  return {design: p1, animals, reduction};
}

export function ethicsText(f: EthicsFacts): string {
  const p = ethicsParts(f);
  return `${p.design}\n\n${p.animals} ${p.reduction}`;
}
