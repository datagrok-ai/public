import {category, test, expect} from '@datagrok-libraries/test/src/test';
import {ensureContainerRunning} from '@datagrok-libraries/test/src/test-container-utils';
import {ensureContainerRunning as ensureContainerRunningUtils} from '@datagrok-libraries/utils/src/test-container-utils';

const MISSING_CONTAINER = 'name = "libtests-no-such-container"';

async function errorOf(run: () => Promise<any>): Promise<any> {
  try {
    await run();
  } catch (e) {
    return e;
  }
  return null;
}

category('Utils: ensureContainerRunning', () => {
  test('missing container fails with a clear error', async () => {
    const err = await errorOf(() => ensureContainerRunning(MISSING_CONTAINER, 1000));
    expect(err instanceof TypeError, false, `got ${err}`);
    expect(err?.message, `Container ${MISSING_CONTAINER} is not deployed on this server`);
  });

  test('missing container fails with a clear error (utils)', async () => {
    const err = await errorOf(() => ensureContainerRunningUtils(MISSING_CONTAINER, 1000));
    expect(err instanceof TypeError, false, `got ${err}`);
    expect(err?.message, `Container ${MISSING_CONTAINER} is not deployed on this server`);
  });
});
