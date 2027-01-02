
import * as grok from 'datagrok-api/grok';
import * as DG from "datagrok-api/dg";
import { replaceNullsWithValues } from '../data-preparation/utils';
var { jStat } = require('jstat')

export function createContingencyTable(df: DG.DataFrame, categoriesColumn: string, groupCol: string) {
    const countDf = df.groupBy([categoriesColumn].concat([groupCol]))
        .count()
        .aggregate();

    const contingencyTable = countDf
        .groupBy([groupCol])
        .pivot(categoriesColumn)
        .first('count')
        .aggregate();

    replaceNullsWithValues(contingencyTable, 0)
    return contingencyTable;
}


/** The p-value of Pearson's chi-square test of independence of the category and the group. */
export function getPearsonChiCriterionPValue(df: DG.DataFrame, categoryCol: string, groupCol: string): number | null {
    const answered = df.clone(DG.BitSet.create(df.rowCount, (i) => !df.col(categoryCol).isNone(i) && !df.col(groupCol).isNone(i)));
    const table = createContingencyTable(answered, categoryCol, groupCol);
    // the pivot makes a column of each category and a row of each group
    const counts = table.columns.toList().filter((c) => c.name !== groupCol).map((c) => c.toList() as number[]);
    if (table.rowCount < 2 || counts.length < 2)
        return null;
    const categoryTotals = counts.map((c) => c.reduce((a, b) => a + b, 0));
    const total = categoryTotals.reduce((a, b) => a + b, 0);
    let chi = 0;
    for (let i = 0; i < table.rowCount; i++) {
        const groupTotal = counts.reduce((a, c) => a + c[i], 0);
        for (let j = 0; j < counts.length; j++) {
            const expected = groupTotal * categoryTotals[j] / total;
            chi += Math.pow(counts[j][i] - expected, 2) / expected;
        }
    }
    return chiSquareUpperTail(chi, (table.rowCount - 1) * (counts.length - 1));
}

/** The chi-square upper tail, Q(dof/2, chi/2) by its continued fraction (Numerical Recipes, gcf) where
 * 1 - cdf would round to 0: tiny p-values keep their size instead of all tying at 0. */
export function chiSquareUpperTail(chi: number, dof: number): number {
    const a = dof / 2;
    const x = chi / 2;
    if (!(x >= a + 1))
        return 1 - jStat.chisquare.cdf(chi, dof);
    const tiny = 1e-300;
    let b = x + 1 - a;
    let c = 1 / tiny;
    let d = 1 / b;
    let h = d;
    for (let i = 1; i < 500; i++) {
        const an = -i * (i - a);
        b += 2;
        d = an * d + b;
        if (Math.abs(d) < tiny)
            d = tiny;
        c = b + an / c;
        if (Math.abs(c) < tiny)
            c = tiny;
        d = 1 / d;
        const delta = d * c;
        h *= delta;
        if (Math.abs(delta - 1) < 1e-15)
            break;
    }
    return Math.exp(-x + a * Math.log(x) - jStat.gammaln(a)) * h;
}
