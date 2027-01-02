import * as DG from 'datagrok-api/dg';
import * as grok from 'datagrok-api/grok';

import { waitUntil, category, expect, test } from '@datagrok-libraries/test/src/test';
import { openRevvityNode } from '../view-utils';
import { ComplexCondition, Operators, QueryBuilder, SimpleCondition } from '@datagrok-libraries/utils/src/query-builder/query-builder';
import { funcs } from '../package-api';
import { MOL_COL_NAME } from '../constants';
import { getLibrariesWithEntityTypes } from '../libraries';
import { getDefaultProperties } from '../properties';
import { convertComplexConditionToSignalsSearchQuery } from '../signals-search-query';
import dayjs from 'dayjs';

const ciSkip = DG.Test.isCiCd ? 'needs Revvity Signals credentials, which CI does not have' : undefined;

category('revvity signals app', () => {

  test('app initial statistics', async () => {
    const view = await funcs.revvitySignalsLinkApp();
    //check that statistics view has been created
    await waitUntil(() => view.root.getElementsByTagName('table').length > 0,
      'Initial statistics hasn\'t been loaded', 30000);
  }, {skipReason: ciSkip});

  test('open compounds|assets node', async () => {
    const node = grok.shell.browsePanel.mainTree.getOrCreateGroup('Apps').getOrCreateGroup('Chem').getOrCreateGroup('Revvity Signals');
    node.expanded = true;
    openRevvityNode(node, ['Compounds'], 'Assets', 'Compounds', 'asset');
    await waitUntil(() => grok.shell.tv?.dataFrame.rowCount === 100,
      'Compounds -> Assets node hasn\'t been loaded', 30000);
  }, {timeout: 60000, skipReason: ciSkip});

  test('open compounds|assets with pre-defined query', async () => {

    const query = {
      "logicalOperator": Operators.Logical.and,
      "conditions": [
        {
          "field": "createdAt",
          "operator": "before",
          "value": "2025-09-06T21:00:00.000Z"
        }
      ]
    }
    const node = grok.shell.browsePanel.mainTree.getOrCreateGroup('Apps').getOrCreateGroup('Chem').getOrCreateGroup('Revvity Signals');
    node.expanded = true;
    openRevvityNode(node, ['Compounds'], 'Assets', 'Compounds', 'asset', query);
    await waitUntil(() => grok.shell.tv?.dataFrame.rowCount === 100,
      'Compounds -> Assets node with pre-defined query hasn\'t been loaded', 30000);
  }, {timeout: 60000, skipReason: ciSkip});
});


category('revvity signals functions', () => {

  test('searchEntities', async () => {
    const query = {
      "query": {
        "$match": {
          "field": "type",
          "value": "batch",
          "mode": "keyword"
        }
      }
    };
    const df = await funcs.searchEntities(JSON.stringify(query), '{}', 'assetType:686ecf60e3c7095c954bd94f', 'batch');
    expect(df.rowCount > 0, true, 'Returned empty dataframe');
  }, {timeout: 60000, skipReason: ciSkip});

  test('searchEntitiesWithStructures', async () => {
    const query = {
      "query": {
        "$match": {
          "field": "type",
          "value": "asset",
          "mode": "keyword"
        }
      }
    };
    const df = await funcs.searchEntitiesWithStructures(JSON.stringify(query), '{}', 'assetType:686ecf60e3c7095c954bd94f', 'asset');
    expect(df.rowCount > 0, true, 'Returned empty dataframe');
    await waitUntil(() => !df.col(MOL_COL_NAME)!.isEmpty, 'Molecules column is not filling with values', 30000);
  }, {timeout: 60000, skipReason: ciSkip});

  test('getLibrariesWithEntityTypes', async () => {
    const libs = await getLibrariesWithEntityTypes();
    expect(libs.length > 0, true, 'Returned empty libraries list');
  }, {timeout: 60000, skipReason: ciSkip});

  test('getUsers', async () => {
    const users = JSON.parse(await funcs.getUsers());
    expect(users.length > 0, true, 'Returned empty users list');
  }, {timeout: 60000, skipReason: ciSkip});

  test('getTags', async () => {
    const tags = JSON.parse(await funcs.getTags('batch', 'assetType:686ecf60e3c7095c954bd94f'));
    expect(Object.keys(tags).length > 0, true, 'Returned empty tags list');
  }, {timeout: 60000, skipReason: ciSkip});

  test('getTerms', async () => {
    const terms = await funcs.getTermsForField('materials.Batch Chemical Name', 'batch', 'assetType:686ecf60e3c7095c954bd94f', true);
    expect(terms.length > 0, true, 'Returned empty terms list');
  }, {timeout: 60000, skipReason: ciSkip});

  test('getWidget', async () => {
    const widget: DG.Widget = await funcs.entityTreeWidget(DG.SemanticValue.fromValueType('DGS-0000009-001', 'revvity-id'));
    await waitUntil(() => widget.root.querySelector('table') != null, 'Widget hasn\'t been created', 30000);
  }, {timeout: 60000, skipReason: ciSkip});

});

category('revvity signals filters', () => {
  const mw = DG.Property.fromOptions({name: 'mw', type: DG.TYPE.FLOAT});
  const match = (...conditions: (SimpleCondition | ComplexCondition)[]): ComplexCondition =>
    ({logicalOperator: Operators.Logical.and, conditions});
  const toQuery = (condition: ComplexCondition) => JSON.stringify(convertComplexConditionToSignalsSearchQuery(condition).query);
  const fill = (qb: QueryBuilder, index: number, text: string) => {
    const input = qb.root.querySelectorAll<HTMLInputElement>('.query-builder-filter-value input')[index];
    input.value = text;
    input.dispatchEvent(new Event('input', {bubbles: true}));
  };

  test('loaded dates', async () => {
    const saved = match({field: 'createdAt', operator: Operators.BETWEEN, value: [dayjs('2026-01-02'), dayjs('2026-02-03')]});
    const qb = new QueryBuilder(getDefaultProperties());
    qb.loadCondition(saved);
    expect(toQuery(qb.condition), toQuery(saved));
  });

  test('no search while a filter is empty', async () => {
    const greater: SimpleCondition = {field: 'mw', operator: Operators.GT, value: undefined};
    const qb = new QueryBuilder([mw], match({...greater}, {...greater}));
    await waitUntil(() => qb.invalid, 'Empty filters are valid');
    fill(qb, 1, '5');
    expect(qb.invalid, true);
    fill(qb, 0, '5');
    expect(qb.invalid, false);
  });

  test('empty group', async () => {
    const filter: SimpleCondition = {field: 'mw', operator: Operators.GT, value: 5};
    const qb = new QueryBuilder([mw]);
    qb.loadCondition(match(filter, match(match())));
    expect(toQuery(qb.condition), toQuery(match(filter)));
  });

  test('numeric list', async () => {
    const qb = new QueryBuilder([mw], match({field: 'mw', operator: Operators.IN, value: []}));
    const getState = () => JSON.stringify([(qb.condition.conditions[0] as SimpleCondition).value, qb.invalid]);
    await waitUntil(() => qb.invalid, 'An empty list is valid');
    fill(qb, 0, '1, 2.5, ');
    expect(getState(), '[[1,2.5],false]');
    fill(qb, 0, '1, abc');
    expect(getState(), '[[1],true]');
  });

  test('false, 0 and blank', async () => {
    const getOperator = (value: any) => Object.keys(convertComplexConditionToSignalsSearchQuery(
      match({field: 'mw', operator: Operators.EQ, value})).query)[0];
    expect([false, 0, '', null, undefined].map(getOperator).join(), '$match,$match,$not,$not,$not');
  });
});
