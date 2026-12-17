import {category, expect, test} from '@datagrok-libraries/test/src/test';
import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';

category('Docking', () => {
  const nodeSkip = typeof process !== 'undefined' ? 'NodeJS environment' : undefined;

  test('corner sticking, insets and auto-opacity', async () => {
    const tv = grok.shell.addTableView(grok.data.demo.demog(20));
    try {
      const dm = tv.dockManager;
      expect(dm.autoStickToCorners, true);
      expect(dm.autoOpacity, false);
      expect(JSON.stringify(dm.stickInsets), JSON.stringify({left: 0, top: 24, right: 16, bottom: 16}));

      dm.stickInsets = {left: 5, top: 6, right: 7, bottom: 8};
      expect(JSON.stringify(dm.stickInsets), JSON.stringify({left: 5, top: 6, right: 7, bottom: 8}));
      dm.autoStickToCorners = false;
      expect(dm.autoStickToCorners, false);

      dm.dock(ui.divText('floating'), DG.DOCK_TYPE.RIGHT).container.float();
      dm.autoOpacity = true;
      expect(dm.autoOpacity, true);
      expect(document.querySelectorAll('.dialog-floating.dialog-auto-opacity').length > 0, true);
      expect(JSON.parse(dm.saveState())['autoOpacity'], true);
    }
    finally {
      tv.close();
    }
  }, {skipReason: nodeSkip});
});
