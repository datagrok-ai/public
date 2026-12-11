// Tests of the default Predict column of the multivariate analysis

import * as DG from 'datagrok-api/dg';

import {category, expect, expectArray, test} from '@datagrok-libraries/test/src/test';

import {defaultMvaInputs} from '../pls/predict-names';

/** The numeric columns of the demo tables, the expected Predict and Using (the other columns when not given) */
const TABLES: {name: string, columns: string[], predict: string, using?: string[]}[] = [
  {name: 'cars', columns: ['diesel', 'turbo', 'wheel.base', 'length', 'width', 'height', 'curb.weight', 'eng.size',
    'horsepower', 'peak.rpm', 'city.mpg', 'highway.mpg', 'price'], predict: 'price'},
  {name: 'SmLs09', columns: ['yield (%)', 'purity (%)', 'impurity (ppm)', 'temperature (C)', 'measurement'],
    predict: 'yield (%)'},
  {name: 'winequality', columns: ['fixed.acidity', 'volatile.acidity', 'citric.acid', 'residual.sugar', 'chlorides',
    'density', 'pH', 'sulphates', 'alcohol', 'quality'], predict: 'quality'},
  {name: 'titanic', columns: ['pclass', 'survived', 'sibsp', 'parch'], predict: 'survived'},
  {name: 'wells', columns: ['switch', 'arsenic', 'distance', 'education', 'association'], predict: 'switch'},
  {name: 'crime', columns: ['county', 'year', 'crmrte', 'prbarr', 'density', 'taxpc', 'pctmin'], predict: 'crmrte'},
  {name: 'acidiq', columns: ['dose', 'pct', 'rgr'], predict: 'rgr'},
  {name: 'demog', columns: ['AGE', 'HEIGHT', 'WEIGHT', 'STARTED'], predict: 'WEIGHT'},
  {name: 'gapminder', columns: ['year', 'lifeExp', 'pop', 'gdpPercap'], predict: 'lifeExp'},
  {name: 'life-expectancy-at-birth', columns: ['Year', 'Life expectancy at birth', 'Population'],
    predict: 'Life expectancy at birth'},
  {name: 'iris', columns: ['Sepal.Length', 'Sepal.Width', 'Petal.Length', 'Petal.Width'], predict: 'Petal.Width'},
  {name: 'TSLA', columns: ['Open', 'High', 'Low', 'Close', 'Volume', 'Adjusted'], predict: 'Close'},
  {name: 'cereal', columns: ['Calories', 'Carbohydrates', 'Fat', 'Fiber', 'Protein', 'Sodium', 'Sugar'],
    predict: 'Calories'},
  {name: 'beer', columns: ['ABV min (num)', 'ABV max (num)', 'IBUs min (num)', 'ABV', 'IBU', 'SRM', 'OG', 'FG'],
    predict: 'ABV'},
  {name: 'births', columns: ['Births'], predict: 'Births'},
  {name: 'earnings-by-state', columns: ['Median earnings (dollars)'], predict: 'Median earnings (dollars)'},
  {name: 'tennis_players', columns: ['height', 'careerPrizeMoney'], predict: 'careerPrizeMoney'},
  {name: 'dmpk', columns: ['Sol_pH7.4_uM', 'LogD_7.4', 'Papp_AB_MDCK_e-6_cm_s', 'Efflux_ratio', 'hERG_IC50_uM',
    'CYP3A4_IC50_uM'], predict: 'LogD_7.4'},
  {name: 'energy_uk', columns: ['value'], predict: 'value'},
  {name: 'covid-19-cases', columns: ['Lat', 'Lon', 'Value'], predict: 'Value'},
  {name: 'got-s1-edges', columns: ['Weight'], predict: 'Weight'},
  {name: 'word_cloud (no match: the last column)', columns: ['id', 'size'], predict: 'size'},
  {name: 'volcano (no match: the last column)', columns: ['id', 'V1', 'V2', 'V61'], predict: 'V61'},
  {name: 'demog after two PLS runs', columns: ['AGE', 'HEIGHT', 'WEIGHT', 'STARTED', 'WEIGHT (predicted)',
    'x.score.t1', 'y.score.u1', 'WEIGHT (predicted) (2)', 'x.score.t1 (2)', 'y.score.u1 (2)'], predict: 'WEIGHT',
  using: ['AGE', 'HEIGHT', 'STARTED']},
  {name: 'word_cloud after a PLS run', columns: ['id', 'size', 'size (predicted)', 'x.score.t1', 'y.score.u1'],
    predict: 'size', using: ['id']},
  {name: 'cars after computing PLS components', columns: ['length', 'width', 'price', 'PLS1', 'PLS2'],
    predict: 'price', using: ['length', 'width']},
];

const floatColumns = (names: string[]) => names.map((name) => DG.Column.fromFloat32Array(name, new Float32Array(1)));

category('Multivariate analysis: default inputs', () => {
  for (const table of TABLES) {
    test(table.name, async () => {
      const {predict, features} = defaultMvaInputs(floatColumns(table.columns));
      expect(predict.name, table.predict);
      const using = table.using ?? table.columns.filter((name) => name !== table.predict);
      expectArray(features.map((col) => col.name), using);
    });
  }
});
