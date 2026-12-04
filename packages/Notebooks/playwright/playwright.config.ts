import {defineConfig} from '@playwright/test';
import {baseConfig} from '@datagrok-libraries/test/src/playwright/base-config';

// Notebooks package-owned E2E suite. General config lives in the shared base; only run-dir
// specifics belong here.
export default defineConfig({
  ...baseConfig,
  testDir: '.',
  // Most specs convert or run notebooks in the one Jupyter container, which times out under parallel load.
  workers: 1,
});
