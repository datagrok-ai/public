import * as DG from 'datagrok-api/dg';
import {category, test, expect} from '@datagrok-libraries/test/src/test';

// [test] sdlc-affected-tests, never merged
category('SDLC probe', () => {
  test('served js-api has the probe', async () => {
    expect((DG as any).SDLC_PROBE, 'sdlc-probe-4852');
  });

  test('deliberate failure', async () => {
    throw new Error('deliberate failure: the Package tests check must turn red');
  });
});
