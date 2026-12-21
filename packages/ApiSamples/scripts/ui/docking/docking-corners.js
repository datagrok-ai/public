// A floating window dragged near a corner of the view sticks there

const view = grok.shell.addTableView(grok.data.demo.demog());
const dm = view.dockManager;

dm.autoStickToCorners = true;                               // on by default
dm.stickInsets = {left: 0, top: 24, right: 16, bottom: 16};  // a table view's default
dm.autoOpacity = true;                                      // half-transparent while the mouse is outside

dm.dock(ui.divText('Drag me into a corner'), DG.DOCK_TYPE.RIGHT, null, 'Floating').container.float();
