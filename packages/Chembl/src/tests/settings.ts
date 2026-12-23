import {category, expectObject, test} from '@datagrok-libraries/test/src/test';

import {DATABASES, DEMO_SERVER, OWN, target} from '../settings';

category('Settings', () => {
  const [chembl, unichem] = DATABASES;

  test('the demo database', async () => {
    expectObject(target(chembl, {chemblSource: DEMO_SERVER, chemblServer: 'ignored', chemblDb: 'ignored'})!,
      {server: DEMO_SERVER, port: 54325, db: 'chembl'});
    expectObject(target(unichem, {unichemSource: DEMO_SERVER})!, {server: DEMO_SERVER, port: 54326, db: 'unichem'});
  });

  test('an own database', async () => {
    expectObject(target(chembl, {chemblSource: OWN, chemblServer: '${Chembl<DockerContainer>}', chemblDb: 'chembl'})!,
      {server: '${Chembl<DockerContainer>}', port: null, db: 'chembl'});
    expectObject(target(chembl, {chemblSource: OWN, chemblServer: ' pg.example.com:5433 ', chemblDb: ' chembl_37 '})!,
      {server: 'pg.example.com', port: 5433, db: 'chembl_37'});
    if (target(unichem, {unichemSource: OWN, unichemServer: '', unichemDb: 'unichem'}) !== null)
      throw new Error('an own database with no server leaves the connection as it is');
  });
});
