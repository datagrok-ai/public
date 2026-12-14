import * as DG from 'datagrok-api/dg';
import {category, expect, test} from '@datagrok-libraries/test/src/test';
import {curveImageUrl} from '../cards/curves';

const SEMTYPE = 'curve-id';
const TEMPLATE = 'https://images.example.com/curves/{id}.png?size=100';
const SETTINGS = {curveSemType: SEMTYPE, curveImageUrl: TEMPLATE};

/** A one-cell column holding `value`, of the curve semantic type unless `semType` says otherwise. */
function column(value: string, semType: string = SEMTYPE): DG.Column {
  const col = DG.Column.fromList(DG.COLUMN_TYPE.STRING, 'IC50 Curve ID', [value]);
  col.semType = semType;
  return col;
}

category('Curves', () => {
  test('a value of a column of the curve semantic type: the URL template with the value, URL-encoded', async () => {
    expect(curveImageUrl(column('451655509'), 0, SETTINGS),
      'https://images.example.com/curves/451655509.png?size=100');
    expect(curveImageUrl(column(' run 7/a&b '), 0, SETTINGS),
      'https://images.example.com/curves/run%207%2Fa%26b.png?size=100', 'trimmed and encoded');
    expect(curveImageUrl(column('42'), 0, {...SETTINGS, curveImageUrl: 'https://x.example/{id}/{id}'}),
      'https://x.example/42/42', 'every {id}');
  });

  test('no image for another column, an empty value, no semantic type or no URL', async () => {
    expect(curveImageUrl(column('1', DG.SEMTYPE.MOLECULE), 0, SETTINGS), null);
    expect(curveImageUrl(column('   '), 0, SETTINGS), null);
    expect(curveImageUrl(column('1'), 0, {...SETTINGS, curveSemType: ''}), null);
    expect(curveImageUrl(column('1'), 0, {...SETTINGS, curveImageUrl: ''}), null);
  });
});
