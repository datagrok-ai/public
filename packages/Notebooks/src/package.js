import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import '../css/notebooks.css';

import {PageConfig} from '@jupyterlab/coreutils';
import {CommandRegistry} from '@lumino/commands';
import {Widget} from '@lumino/widgets';
import {ServerConnection, ServiceManager} from '@jupyterlab/services';
import {MathJaxTypesetter} from '@jupyterlab/mathjax2';
import {
  CellTypeSwitcher,
  NotebookActions,
  NotebookModelFactory,
  NotebookPanel,
  NotebookWidgetFactory,
} from '@jupyterlab/notebook';
import {Completer, CompleterModel, CompletionHandler, KernelConnector} from '@jupyterlab/completer';
import {editorServices} from '@jupyterlab/codemirror';
import {DocumentManager} from '@jupyterlab/docmanager';
import {DocumentRegistry} from '@jupyterlab/docregistry';
import {RenderedHTML, RenderMimeRegistry, standardRendererFactories as initialFactories} from '@jupyterlab/rendermime';
import {SetupCommands} from './commands';
import {editNotebook, setupEnvironment, getAuthToken, getApiRoot} from './utils';

export const _package = new DG.Package();

let jupyterStyles = null;

const jupyterStylesUrl = () => `${_package.webRoot}dist/styles/jupyter-styles.css`;

function loadJupyterStyles() {
  jupyterStyles ??= new Promise((resolve, reject) => {
    const link = document.createElement('link');
    link.rel = 'stylesheet';
    link.href = jupyterStylesUrl();
    link.onload = resolve;
    link.onerror = () => {
      link.remove();
      jupyterStyles = null;
      reject(new Error('Failed to load the notebook editor styles'));
    };
    document.head.append(link);
  });
  return jupyterStyles;
}

// Widget.attach refuses a host outside the page, where a hidden view's root is.
function attachWidget(widget, host) {
  widget.processMessage(Widget.Msg.BeforeAttach);
  host.append(widget.node);
  widget.processMessage(Widget.Msg.AfterAttach);
}

// Scripts in an HTML output get a window of their own: in the page they would share Datagrok's globals.
class IsolatedHtml extends RenderedHTML {
  render(model) {
    const html = String(model.data[this.mimeType]);
    if (!model.trusted || !/<script/i.test(html))
      return super.render(model);
    const iframe = document.createElement('iframe');
    iframe.className = 'notebooks-output-frame';
    iframe.srcdoc = `<link rel="stylesheet" href="${jupyterStylesUrl()}">` +
      `<body class="notebooks-editor" style="margin: 0"><div class="jp-RenderedHTMLCommon">${html}</div></body>`;
    iframe.onload = () => {
      const body = iframe.contentDocument.body;
      new ResizeObserver(() => iframe.style.height = `${body.offsetHeight}px`).observe(body);
    };
    this.node.replaceChildren(iframe);
    return Promise.resolve();
  }
}

// CSS in cell outputs would restyle all of Datagrok: it is scoped to the editor.
function scopeOutputStyles(container) {
  const prefix = '@scope (.notebooks-editor)';
  // Parsed first: a stray brace in the text would close the scope early.
  const scope = (css) => {
    const sheet = new CSSStyleSheet();
    sheet.replaceSync(css.replace(/:root\b/g, ':scope'));
    return `${prefix} {${[...sheet.cssRules].map((rule) => rule.cssText).join('')}}`;
  };
  new MutationObserver(() => {
    for (const style of container.querySelectorAll('style')) {
      if (!style.textContent.startsWith(prefix))
        style.textContent = scope(style.textContent);
    }
    for (const link of container.querySelectorAll('link[rel~=stylesheet]')) {
      const style = document.createElement('style');
      link.replaceWith(style);
      grok.dapi.fetchProxy(link.href).then(async (response) => {
        if (response.ok) {
          style.textContent = scope((await response.text()).replace(/url\((['"]?)([^'")]+)/g,
            (_, quote, url) => `url(${quote}${new URL(url, link.href)}`));
        }
      });
    }
  }).observe(container, {childList: true, subtree: true});
}

function suppressIframePointerEventsDuringDrag(view, iframe) {
  view._dragObserver?.disconnect();
  const updatePointerEvents = () => {
    iframe.style.pointerEvents = document.body.classList.contains('disable-selection') ? 'none' : '';
  };
  const observer = new MutationObserver(updatePointerEvents);
  observer.observe(document.body, {attributes: true, attributeFilter: ['class']});
  view._dragObserver = observer;
  updatePointerEvents();
}

class NotebookView extends DG.ViewBase {
  constructor(params, path) {
    super(params, path);

    this.TYPE = 'Notebook';
    this.PATH = '/notebook';

    this.openAsHtmlIcon = ui.bigButton('HTML', () => {
      this.htmlMode();
    }, 'Open as HTML');
    this.openAsHtmlIcon.classList.add('notebooks-action-button');
    this.editIcon = ui.bigButton('EDIT', () => {
      this.editMode();
    }, 'Edit notebook');
    this.editIcon.classList.add('notebooks-action-button');

    this.html = '';
    this.saveAsComboPopup = ui.comboPopup(ui.iconFA('arrow-to-bottom', () => {
    }, 'Download'), ['As HTML', 'As PDF'], (item) => {
      if (item === 'As HTML') {
        const a = document.createElement('a');
        a.download = `${this.name}.html`;
        a.href = URL.createObjectURL(new Blob([this.html], {type: 'text/plain'})).toString();
        a.click();
      } else {
        const w = window.open('', '', 'height=650,width=900,top=100,left=150');
        const d = w['document'];
        d['body']['innerHTML'] = this.html;
        d['title'] = this.name;
        w.print();
      }
    });

    if (params !== null) {
      this.id = 'id' in params ? params['id'] :
        ((path !== null && path !== undefined) ? path.replace(`${this.PATH}/`, '') :
          null);

      const edit = 'edit' in params ? params['edit'] : false;
      const html = 'html' in params ? params['html'] : null;

      if (edit)
        this.editMode();
      else
        this.htmlMode(html);
    }
  }

  async render(build) {
    this.nbContext = null;
    this.subs.splice(0).forEach((sub) => sub.unsubscribe());
    ui.empty(this.root);
    try {
      ui.setUpdateIndicator(this.root, true, 'Starting Jupyter Notebook, this can take a minute...');
      await ensureContainer();
      ui.setUpdateIndicator(this.root, true, 'Loading notebook...');
      await build();
    } catch (e) {
      ui.empty(this.root);
      this.root.appendChild(ui.divV([
        ui.divText(`Failed to open the notebook: ${e?.message ?? e}`),
        ui.button('Retry', () => this.render(build)),
      ], 'notebooks-error'));
    } finally {
      ui.setUpdateIndicator(this.root, false);
    }
  }

  get type() {
    return this.TYPE;
  };

  get helpUrl() {
    return '/help/compute/jupyter-notebook.md';
  }

  get path() {
    return `${this.PATH}/${this.id}`;
  };

  get name() {
    return (this.notebook !== null && this.notebook !== undefined) ? this.notebook.friendlyName : 'Notebook';
  };

  set name(s) {
    super.name = s;
  }

  get entity() {
    return (this.notebook !== null && this.notebook !== undefined) ? this.notebook.d : null;
  }

  set entity(e) {
    super.entity = e;
  }

  get unsavedWork() {
    if (!this.nbContext?.model.dirty)
      return null;
    return {
      changes: ['Edited the notebook'],
      saveLink: 'save the notebook',
      save: async () => {
        await this.nbContext.save();
        return true;
      },
    };
  }

  getIcon() {
    const img = document.createElement('img');
    img.src = '/images/entities/jupyter.png';
    img.height = 18;
    img.width = 18;
    return img;
  };

  saveStateMap() {
    return {'id': this.id};
  }

  loadStateMap(stateMap) {
    this.open(stateMap['id']);
  }

  handlePath(path) {
    this.open(path.replace(`${this.PATH}/`, ''));
  }

  acceptsPath(path) {
    return path.startsWith(this.PATH);
  }

  open(id) {
    this.id = id;
    this.htmlMode(null);
  }

  async initNotebook() {
    this.notebook = await grok.dapi.notebooks.find(this.id);
    this.name = this.notebook.friendlyName;
  }

  htmlMode(html = null) {
    return this.render(() => this.buildHtml(html));
  }

  async buildHtml(html) {
    this.html = html;
    await this.initNotebook();
    if (this.html === null)
      this.html = await toHtml(this.notebook);
    const iframe = document.createElement('iframe');
    const blob = new Blob([this.html.replace(/\u00a0/g, ' ')], {type: 'text/html'});
    iframe.src = URL.createObjectURL(blob);
    iframe.classList.add('grok-notebook-view-iframe');
    const sheet = new CSSStyleSheet();
    sheet.replaceSync('.grok-notebook-view-iframe {width: 100%; height:100%; border: none;display: flex;flex-grow: 1;}');

    const container = ui.div(null, 'grok-notebook-view-container');
    const shadowRoot = container.attachShadow({'mode': 'open'});
    shadowRoot.appendChild(iframe);
    shadowRoot.adoptedStyleSheets = [sheet];
    const view = ui.div([container], 'd4-root,d4-flex-col');
    this.setRibbonPanels([[this.saveAsComboPopup, this.editIcon]], true);
    this.editIcon.parentNode.parentNode.style.flexShrink = '0';
    this.root.appendChild(view);
    suppressIframePointerEventsDuringDrag(this, iframe);
  }

  async getEnvironmentsInput() {
    // TODO: Deprecate 'default' tricks after default environment implementation
    this.envs = [DG.ScriptEnvironment.create('default')];
    this.envs.push(...(await grok.dapi.environments.list()));
    let selected = this.envs.filter((e) => e.name === this.notebook.name);
    selected = (selected.length === 0) ? this.envs[0].name : selected[0].name;
    const environmentInput = ui.input.choice('Environment:', {value: selected, items: this.envs.map((e) => e.name)});
    environmentInput.onChanged.subscribe(async (value) => {
      const environment = this.envs.filter((e) => e.name === value)[0];
      if (this.notebook.environment === 'python3' && environment.name === 'default')
        return;
      if (this.notebook.environment !== environment.name) {
        this.notebook = await grok.dapi.notebooks.find(this.notebook.id);
        this.notebook.environment = environment.name;
        if (environment.name !== 'default') {
          ui.setUpdateIndicator(this.root, true);
          await setupEnvironment(environment, CONTAINER_ID);
          ui.setUpdateIndicator(this.root, false);
        }
        this.editMode();
      }
    });
    return environmentInput;
  }

  editMode() {
    return this.render(() => this.buildEditor());
  }

  async buildEditor() {
    await this.initNotebook();

    this.subs.push(grok.events.onEvent('d4-entity-edited').subscribe((e) => {
      if (this.notebook !== undefined && this.notebook !== null && e.id === this.notebook.id)
        this.name = e.friendlyName;
    }));

    await loadJupyterStyles();
    const notebookPath = await editNotebook(this.notebook, CONTAINER_ID);
    const manager = new ServiceManager({serverSettings: NotebookView.getSettings()});
    await manager.ready;

    const renderMime = new RenderMimeRegistry({
      initialFactories: [...initialFactories,
        {safe: true, mimeTypes: ['text/html'], defaultRank: 50, createRenderer: (options) => new IsolatedHtml(options)}],
      latexTypesetter: new MathJaxTypesetter({
        url: PageConfig.getOption('mathjaxUrl'),
        config: PageConfig.getOption('mathjaxConfig'),
      }),
    });

    const opener = {
      open: (_) => {
      },
    };
    const docRegistry = new DocumentRegistry();
    const docManager = new DocumentManager({registry: docRegistry, manager, opener});
    docManager.autosave = false;
    const mFactory = new NotebookModelFactory({});
    const editorFactory = editorServices.factoryService.newInlineEditor;
    const contentFactory = new NotebookPanel.ContentFactory({editorFactory});

    const wFactory = new NotebookWidgetFactory({
      name: 'Notebook',
      modelName: 'notebook',
      fileTypes: ['notebook'],
      defaultFor: ['notebook'],
      preferKernel: true,
      canStartKernel: true,
      rendermime: renderMime,
      contentFactory,
      mimeTypeService: editorServices.mimeTypeService,
    });
    docRegistry.addModelFactory(mFactory);
    docRegistry.addWidgetFactory(wFactory);

    const nbWidget = docManager.open(notebookPath);
    this.nbContext = nbWidget.context;

    const editor = nbWidget.content.activeCell && nbWidget.content.activeCell.editor;
    const model = new CompleterModel();
    const completer = new Completer({editor, model});
    const sessionContext = nbWidget.context.sessionContext;
    const connector = new KernelConnector({session: sessionContext.session});
    const handler = new CompletionHandler({completer, connector});

    void sessionContext.ready.then(() => {
      handler.connector = new KernelConnector({session: sessionContext.session});
      NotebookActions.runAll(nbWidget.content, nbWidget.context.sessionContext).then();
    });

    const commands = new CommandRegistry();
    const container = ui.div([], 'notebooks-editor');
    container.addEventListener('keydown', (event) => commands.processKeydownEvent(event), true);
    // Keeps Datagrok's shortcuts (Ctrl+Z) off keys typed in the editor; the search box handles its keys on document.
    container.addEventListener('keydown', (event) => {
      if (!event.target.closest('.jp-DocumentSearch-overlay'))
        event.stopPropagation();
    });
    scopeOutputStyles(container);
    this.root.appendChild(container);
    attachWidget(nbWidget, container);
    attachWidget(completer, container);
    // The completer listens on document.
    this.subs.push({unsubscribe: () => completer.processMessage(Widget.Msg.BeforeDetach)});
    // JupyterLab cancels the browser's menu in a cell for its own, which is not here.
    for (const type of ['contextmenu', 'mousedown'])
      nbWidget.content.node.removeEventListener(type, nbWidget.content, true);
    // Editors drawn in a hidden tab stay empty until refreshed.
    this.subs.push(ui.onSizeChanged(container).subscribe(() => {
      for (const cell of nbWidget.content.widgets)
        cell.editorWidget.update();
    }));

    handler.editor = editor;
    nbWidget.content.activeCellChanged.connect((sender, cell) => {
      handler.editor = cell !== null && cell !== undefined ? cell.editor : null;
    });

    completer.hide();


    // if (this.environmentInput === undefined)
    //   this.environmentInput = await this.getEnvironmentsInput();

    const confirmRestart = (andThen, onRestarted) => ui.dialog({title: `Restart Kernel${andThen}`})
      .add(ui.divText(`Do you want to restart the current kernel${andThen}? All variables will be lost.`))
      .onOK(() => sessionContext.restartKernel().then(onRestarted))
      .show();

    // A click on the ribbon takes the focus out of the notebook.
    const cellAction = (icon, action, tooltip) => ui.iconFA(icon, () => {
      action(nbWidget.content);
      nbWidget.content.activate();
    }, tooltip);

    this.setRibbonPanels([
      [
        this.openAsHtmlIcon,
        ui.iconFA('file-export', () => {
          grok.shell.addView(DG.ScriptView.create(DG.Script.create(this.notebookToCode(nbWidget.content))));
        }, 'Open as script'),
      ],
      [
        ui.iconFA('save', () => {
          nbWidget.context.save();
        }, 'Save notebook'),
        cellAction('plus', NotebookActions.insertBelow, 'Insert a cell below'),
        cellAction('cut', NotebookActions.cut, 'Cut cell'),
        cellAction('copy', NotebookActions.copy, 'Copy cell'),
        cellAction('paste', NotebookActions.paste, 'Paste cell'),
        cellAction('play', (notebook) => NotebookActions.runAndAdvance(notebook, sessionContext), 'Run cell'),
        ui.iconFA('stop', () => sessionContext.session?.kernel?.interrupt(), 'Interrupt Kernel'),
        ui.iconFA('redo', () => confirmRestart('', () => grok.shell.info('Kernel restarted')), 'Restart'),
        ui.iconFA('forward', () => confirmRestart(' and run all cells',
          () => NotebookActions.runAll(nbWidget.content, nbWidget.context.sessionContext)), 'Run all'),
        new CellTypeSwitcher(nbWidget.content).node,
      ],
      // [this.environmentInput.root],
    ], true);
    nbWidget.toolbar.hide();
    this.openAsHtmlIcon.parentNode.parentNode.style.flexShrink = '0';

    this.root.classList.add('grok-notebook-view');

    SetupCommands(commands, nbWidget, handler);
  }

  notebookToCode(jnb) {
    const inputRegex = /^\s*(\w+)\s*=\s*api\.tables\.download/;
    const outputRegex = /^\s*(\w+)\s*=\s*api\.tables\.upload\(/;
    const {name, friendlyName, description} = this.notebook;
    const script = [
      `#name: ${name}\n`,
      `#friendlyName: ${friendlyName}\n`,
      `#description: ${description}\n`,
      '#language: python\n',
      '#tags: notebook\n',
    ];
    const inputs = [];
    const outputs = [];
    const body = ['\n'];
    jnb.widgets.forEach((cell) => {
      const text = cell.model.value.text;
      if (cell.model.type === 'markdown' || cell.model.type === 'raw') {
        const lines = text.split('\n');
        for (let n = 0; n < lines.length; n++)
          lines[n] = `#${lines[n]}\n`;
        body.push(...lines);
        body.push('\n');
      } else if (cell.model.type === 'code') {
        const lines = text.split('\n').filter((l) => !l.startsWith('%'));
        for (const line of lines) {
          let match = inputRegex.exec(line);
          if (match !== null)
            inputs.push(`#input: dataframe ${match[1]}\n`);
          match = outputRegex.exec(line);
          if (match !== null)
            outputs.push(`#output: dataframe ${match[1]}\n`);
        }
        body.push(lines.join('\n'));
        body.push('\n\n');
      }
    });
    if (inputs.length > 0) script.push(...inputs);
    if (outputs.length > 0) script.push(...outputs);
    script.push(...body);
    return script.join('');
  }

  static getSettings() {
    const _settings = {
      baseUrl: 'http://localhost:8080/notebook', // host will be removed, needed only to extract path and use it in proxy request to container
      mathjaxUrl: 'https://cdnjs.cloudflare.com/ajax/libs/mathjax/2.7.5/MathJax.js',
      mathjaxConfig: 'TeX-AMS_CHTML-full,Safe',
    };

    for (const key in _settings) PageConfig.setOption(key, _settings[key]);

    const settings = ServerConnection.defaultSettings;

    settings.fetch = async (info, _) => {
      const url = new URL(info.url);
      const path = url.pathname + url.search;
      const params = {method: info.method, headers: info.headers};
      if (info.body && info.body instanceof ReadableStream) {
        const reader = info.body.getReader();
        const chunks = [];
        let totalLength = 0;

        while (true) {
          const {done, value} = await reader.read();
          if (done) break;

          chunks.push(value);
          totalLength += value.length;
        }
        const bodyBuffer = new Uint8Array(totalLength);
        let offset = 0;
        for (const chunk of chunks) {
          bodyBuffer.set(chunk, offset);
          offset += chunk.length;
        }

        params.body = bodyBuffer.buffer;
      }
      return await grok.dapi.docker.dockerContainers.fetchProxy(CONTAINER_ID, path, params);
    };

    settings.WebSocket = DockerWebSocket;

    settings.baseUrl = PageConfig.getBaseUrl();
    settings.wsUrl = PageConfig.getWsUrl();
    settings.token = PageConfig.getToken();

    return settings;
  }
}

function createDockerWebSocket(url, _) {
  const uri = new URL(url);
  return grok.dapi.docker.dockerContainers.webSocketProxySync(CONTAINER_ID, uri.pathname + uri.search);
}

const DockerWebSocket = new Proxy(createDockerWebSocket, {
  construct(target, args) {
    const ws = target(...args);
    let connected = false;
    const buffer = [];
    return new Proxy(ws, {
      set(target, prop, value) {
        if (prop === 'onmessage') {
          target[prop] = function(event) {
            if (event.data === 'CONNECTED') {
              connected = true;
              if (buffer.length !== 0) {
                for (const m of buffer)
                  ws.send(m);
                buffer.length = 0;
              }
              return;
            }
            if (typeof event.data === 'string')
              event = new MessageEvent(event.type, {data: scrubToken(event.data)});
            value(event);
          };
        } else
          target[prop] = value;

        return true;
      },

      get(target, prop) {
        if (prop === 'send') {
          return new Proxy(target[prop], {
            apply: (sendMethod, thisArg, argumentsList) => {
              if (typeof argumentsList[0] === 'string')
                argumentsList[0] = fillPlaceholders(argumentsList[0]);
              if (!connected)
                buffer.push(argumentsList[0]);
              else
                return Reflect.apply(sendMethod, target, argumentsList);
            },
          });
        } else if (prop === 'close') {
          // Intercept close method to ensure correct context
          return function(...args) {
            console.log('Calling WebSocket close...');
            return Reflect.apply(target[prop], target, args); // Call close on the actual WebSocket
          };
        } else
          return Reflect.get(target, prop);
      },
    });
  },
});

let CONTAINER_ID;
let SESSION_TOKEN;
let API_URL;
let containerStart = null;

// The container is on demand and stops when idle, so only an in-flight start is shared.
function ensureContainer() {
  return containerStart ??= startContainer().finally(() => containerStart = null);
}

async function startContainer() {
  await grok.dapi.docker.dockerContainers.run(CONTAINER_ID, true);
  // nginx in the container answers before Jupyter does
  for (let attempt = 0; attempt < 60; attempt++) {
    const response = await grok.dapi.docker.dockerContainers.fetchProxy(CONTAINER_ID, '/notebook/api');
    if (response.ok)
      return;
    await new Promise((resolve) => setTimeout(resolve, 1000));
  }
  throw new Error('Jupyter Notebook did not respond after the container start');
}

function fillPlaceholders(code) {
  return code.replace(/@USER_API_KEY/g, `'${SESSION_TOKEN}'`).replace(/@DATAGROK_API_URL/g, `'${API_URL}'`);
}

function scrubToken(text) {
  return text.replaceAll(`'${SESSION_TOKEN}'`, '@USER_API_KEY')
    .replaceAll(SESSION_TOKEN.replace('Bearer ', ''), '@USER_API_KEY');
}

async function toHtml(notebook) {
  const arrayBuffer = await convertNotebook(JSON.stringify(notebook.notebook));
  return new TextDecoder('utf-8').decode(arrayBuffer);
}

//tags: init
export async function initContainer() {
  const container = await grok.dapi.docker.dockerContainers.filter('Notebooks-jupyter-notebook').first();
  CONTAINER_ID = container.id;
  SESSION_TOKEN = getAuthToken();
  API_URL = getApiRoot();
}

//name: Notebook
//description: Creates a Notebook View
//input: map params
//input: string path
//tags: view
//output: view result
export function notebookView(params = null, path = '') {
  return new NotebookView(params, path);
}

//name: convertNotebook
//description: Converts notebook file content into specified format
//input: string notebook
//input: string format
//input: bool execute
//output: blob result
export async function convertNotebook(notebook, format = 'html', execute = false) {
  await ensureContainer();
  if (execute)
    notebook = fillPlaceholders(notebook);
  const response = await grok.dapi.docker.dockerContainers.fetchProxy(CONTAINER_ID, `/notebook/helper/notebooks/convert?format=${format}&execute=${execute}`,
    {method: 'POST', body: new TextEncoder().encode(notebook)});
  if (response.status > 201)
    throw response.statusText;
  if (execute && format === 'html')
    return new TextEncoder().encode(scrubToken(await response.text())).buffer;
  return response.arrayBuffer();
}
