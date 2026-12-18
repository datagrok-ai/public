import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import {category, test, expect, waitUntil, uiSettled} from '@datagrok-libraries/test/src/test';

category('ApiSamples', async () => {
  test('dummy', async () => {
    expect(1 == 1, true);
  })

  test('skipped dummy', async () => {
    expect(1 == 1, false);
  }, {skipReason: 'TASK-ID'})

  test('table-input: the blank table reaches onValueChanged as null', async () => {
    const scripts = await grok.dapi.scripts.filter('package.shortName = "ApiSamples"').list();
    const script = scripts.find((s) => s.friendlyName === 'table-input')!;
    const tablesBefore = grok.shell.tables;
    let view: DG.ViewBase | undefined;
    grok.shell.clearLastError();
    try {
      await script.apply();
      view = Array.from(grok.shell.views).find((v) => v.name === 'tableInput')!;
      const select = view.root.querySelector('select.ui-input-editor') as HTMLSelectElement;
      select.value = '';
      select.dispatchEvent(new Event('input'));
      await waitUntil(() => Array.from(document.querySelectorAll('.d4-balloon.info'))
        .some((b) => b.textContent?.includes('No table selected')), 'no balloon for the blank table');
      expect(await grok.shell.lastError ?? '', '');
    }
    finally {
      view?.close();
      for (const t of grok.shell.tables.filter((t: DG.DataFrame) => !tablesBefore.includes(t)))
        grok.shell.closeTable(t);
    }
  });
  test('markup-eeg: the markup viewer shows the fetched svg', async () => {
    const scripts = await grok.dapi.scripts.filter('package.shortName = "ApiSamples"').list();
    const script = scripts.find((s) => s.friendlyName === 'markup-eeg')!;
    const tablesBefore = grok.shell.tables;
    let view: DG.TableView | undefined;
    grok.shell.clearLastError();
    try {
      await script.apply();
      view = grok.shell.tv;
      const markup = Array.from(view.viewers).find((v) => v.type === DG.VIEWER.MARKUP)!;
      await uiSettled('markup-eeg');
      const content = markup.props.content;
      expect(typeof content, 'string');
      expect(content.includes('<svg'), true);
      expect(await grok.shell.lastError ?? '', '');
    }
    finally {
      view?.close();
      for (const t of grok.shell.tables.filter((t: DG.DataFrame) => !tablesBefore.includes(t)))
        grok.shell.closeTable(t);
    }
  });
})
