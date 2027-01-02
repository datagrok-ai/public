import {category, expect, test} from '@datagrok-libraries/test/src/test';


category('Examples', () => {
  test('Success', async () => {
    expect(1, 1);
  });

  test('Fail', () => {
    throw 'Exception';
  });

  test('Skipped', async () => {
    expect(1 === 1, false);
  }, {skipReason: 'TASK-ID'});
});
