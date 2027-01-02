import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import {category, expect, test, waitUntil, waitUntilAsync} from '@datagrok-libraries/test/src/test';
import {ActiveFiles} from '@datagrok-libraries/utils/src/settings/active-files-base';

class TestFiles extends ActiveFiles {
  constructor(path: string) {super(path, 'LibTestsActiveFiles', '.json');}
}

category('Utils: ActiveFiles', () => {
  test('ADD asks before it replaces a file', async () => {
    const dir = `System:AppData/LibTests/active-files-${DG.Utils.randomString(8)}`;
    const openFile = DG.Utils.openFile;
    const dialogs = () => DG.Dialog.getOpenDialogs().filter((d) => d.root.textContent!.includes('already exists'));
    const content = () => grok.dapi.files.readAsText(`${dir}/a.json`);
    try {
      await grok.dapi.files.createDirectory(dir);
      await grok.dapi.files.writeAsText(`${dir}/a.json`, 'old');
      const form = await new TestFiles(dir).getForm();
      const answer = async (button: string) => {
        let added: unknown;
        DG.Utils.openFile = ({open}) => {added = open(new File(['new'], 'a.json'));};
        Array.from(form.querySelectorAll('button')).find((b) => b.textContent === 'ADD')!.click();
        await waitUntil(() => dialogs().length === 1, 'no question');
        dialogs()[0].getButton(button).click();
        await added;
      };
      await answer('CANCEL');
      expect(await content(), 'old');
      await answer('OK');
      await waitUntilAsync(async () => await content() === 'new', 'not replaced');
      expect(form.querySelectorAll('input').length, 1);
    }
    finally {
      DG.Utils.openFile = openFile;
      dialogs().forEach((d) => d.close());
      await grok.dapi.files.delete(dir);
    }
  });
});
