/* ---
sub_features_covered: [notebooks.entity.environment, notebooks.meta.render-tooltip, notebooks.meta.render-details]
--- */
// Notebook edge invariants reachable from the JS layer, on a notebook the spec seeds itself:
//   - Scenario 4 (render-details/tooltip): DG.ObjectHandler.forEntity(notebook) renders the card with
//     the notebook name, and the tooltip (NotebookMeta.renderTooltip -> renderDetails) with Created
//     and Modified.
//   - Scenario 3 (entity.environment): the getter/setter round-trips in-memory; the setter mirrors
//     into both metadata.kernelspec.name and .display_name (notebook.dart). Nothing is saved.
import {test, expect} from '@playwright/test';
import {loginToDatagrok, specTestOptions, softStep, stepErrors} from '@datagrok-libraries/test/src/playwright/spec-login';

declare const grok: any;
declare const DG: any;

test.use(specTestOptions);

test('Notebooks — Edge Cases (render-details via ObjectHandler, environment round-trip)', async ({page}) => {
  test.setTimeout(120_000);
  stepErrors.length = 0;

  await loginToDatagrok(page);
  await page.evaluate(() => {
    document.body.classList.add('selenium');
    grok.shell.windows.simpleMode = true;
    grok.shell.closeAll();
  });

  let seededId = null as string | null;

  try {
    await softStep('Setup: seed a notebook via CmdNewNotebook', async () => {
      seededId = await page.evaluate(async () => {
        const prevId = grok.shell.o?.id;
        await (window as any).DG.Func.find({name: 'CmdNewNotebook'})[0].apply();
        for (let i = 0; i < 80; i++) {
          const id = grok.shell.o?.id;
          if (id && id !== prevId)
            return id as string;
          await new Promise((r) => setTimeout(r, 250));
        }
        throw new Error('CmdNewNotebook did not make a new notebook current within 20 s');
      });
    });

    await softStep('Scenario 4: the Notebook ObjectHandler renders the card name and the Created / Modified details', async () => {
      const rendered = await page.evaluate(async (id) => {
        const ent: any = await grok.dapi.notebooks.find(id);
        const handler: any = DG.ObjectHandler.forEntity(ent);
        const card: any = handler.renderCard(ent);
        const tooltip: any = handler.renderTooltip(ent);
        return {
          name: ent.friendlyName as string,
          card: ((card?.root ?? card) as HTMLElement).textContent ?? '',
          tooltip: ((tooltip?.root ?? tooltip) as HTMLElement).textContent ?? '',
        };
      }, seededId);
      expect(rendered.name.length, 'the seeded notebook has a name').toBeGreaterThan(0);
      expect(rendered.card).toContain(rendered.name);
      expect(rendered.tooltip).toContain('Created');
      expect(rendered.tooltip).toContain('Modified');
    });

    await softStep('Scenario 3: Notebook.environment getter/setter mirrors into metadata.kernelspec', async () => {
      const result = await page.evaluate(async (id) => {
        const ent: any = await grok.dapi.notebooks.find(id);
        const envBefore = ent.environment;
        const probe = `automator-env-${Date.now()}`;
        ent.environment = probe;
        const ks = ent.notebook?.metadata?.kernelspec ?? null;
        return {envBefore, envAfter: ent.environment, probe, kernelspecName: ks?.name ?? null, kernelspecDisplayName: ks?.display_name ?? null};
      }, seededId);
      expect(result.envBefore, 'a new notebook defaults to the python3 kernel').toBe('python3');
      expect(result.envAfter, 'environment getter reflects the setter value').toBe(result.probe);
      expect(result.kernelspecName, 'setter writes metadata.kernelspec.name').toBe(result.probe);
      expect(result.kernelspecDisplayName, 'setter writes metadata.kernelspec.display_name').toBe(result.probe);
    });
  }
  finally {
    const left = await page.evaluate(async (id) => {
      grok.shell.closeAll();
      if (!id)
        return null;
      const nb = await grok.dapi.notebooks.find(id);
      if (nb)
        await grok.dapi.notebooks.delete(nb);
      return (await grok.dapi.notebooks.find(id))?.id ?? null;
    }, seededId);
    expect(left, 'the seeded notebook after cleanup').toBeNull();
  }

  if (stepErrors.length > 0) {
    const summary = stepErrors.map((e) => `  - ${e.step}: ${e.error}`).join('\n');
    throw new Error(`${stepErrors.length} step(s) failed:\n${summary}`);
  }
});
