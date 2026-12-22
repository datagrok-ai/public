import * as DG from 'datagrok-api/dg';
import {category, expect, test} from '@datagrok-libraries/test/src/test';

category('Notebook view', () => {
  async function createView(): Promise<DG.ViewBase> {
    const funcs = DG.Func.find({package: 'Notebooks'});
    const viewFunc = funcs.find((f) => f.outputs[0]?.propertyType === DG.TYPE.VIEW);
    expect(viewFunc != null, true, `no view function among ${funcs.map((f) => f.name).join(', ')}`);
    // no params: the view does not start rendering (and the Jupyter container) on its own
    return await viewFunc!.apply({params: null, path: ''});
  }

  test('Missing notebook', async () => {
    const view = await createView();
    const notebookView = view as any;
    notebookView.id = crypto.randomUUID();
    let error: any = null;
    try {
      // a given html skips the conversion, so this reaches the notebook lookup without the container
      await notebookView.buildHtml('<html></html>');
    } catch (e) {
      error = e;
    } finally {
      view.close();
    }
    expect(`${error?.message}`.includes('does not exist, or you do not have access to it'), true,
      `error: ${error?.message ?? error}`);
  });

  test('Kernel socket opens on the proxy CONNECTED message', async () => {
    const view = await createView();
    const settings = (view.constructor as any).getSettings();
    view.close();
    // the browser socket the proxy hands out: open as soon as the proxy accepts it, before it dials the container
    const socket: any = new EventTarget();
    socket.sent = [];
    socket.send = (m: any) => socket.sent.push(m);
    const receive = (data: string) => {
      const event = new MessageEvent('message', {data});
      socket.dispatchEvent(event);
      socket.onmessage?.(event);
    };
    // a new data source on every access: stand in on its class
    const containers = Object.getPrototypeOf(grok.dapi.docker.dockerContainers);
    const webSocketProxySync = containers.webSocketProxySync;
    containers.webSocketProxySync = () => socket;
    try {
      const ws = new settings.WebSocket('ws://localhost/notebook/api/kernels/k/channels');
      const received: string[] = [];
      let sentWhenOpened: any[] | null = null;
      ws.onmessage = (e: MessageEvent) => received.push(e.data);
      ws.onopen = () => sentWhenOpened = [...socket.sent];
      ws.send('queued');
      socket.onopen?.(new Event('open'));
      expect(sentWhenOpened, null, 'the socket opened before the proxy reached the container');
      receive('CONNECTED');
      expect(JSON.stringify(sentWhenOpened), JSON.stringify(['queued']), 'queued messages are sent before the socket opens');
      expect(received.length, 0, 'CONNECTED reached the kernel connection');
    } finally {
      containers.webSocketProxySync = webSocketProxySync;
    }
  });
});
