import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';

import {_package} from '../package';

export function handleError(err: any): void {
  const errMsg: string = err instanceof Error ? err.message : err.toString();
  const stack: string | undefined = err instanceof Error ? err.stack : undefined;
  grok.shell.error(errMsg);
  _package.logger.error(err.message, undefined, stack);
}

export async function awaitDemoRendered(demoName: string, waits: Promise<void>[]): Promise<void> {
  await Promise.all(waits.map((wait) => wait.catch((err: any) => {
    // testEvent() rejects with the bare string 'timeout'; a late paint is logged: the demo is already on screen
    if (err !== 'timeout') throw err;
    _package.logger.warning(`${demoName}: rendering did not complete in time, the demo continues.`);
  })));
}
