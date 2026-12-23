// imported first by package.ts and free of u2, which fails as it loads on a platform without its engine, leaving the
// user an empty viewer and no word why
import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';

const ENGINE = [1, 2];

const [major, minor] = (DG.U2?.version ?? '').split('.').map(Number);
if (!(major > ENGINE[0] || major === ENGINE[0] && minor >= ENGINE[1]))
  grok.shell.error('The Datagrid needs Datagrok 1.28.0 or later');
