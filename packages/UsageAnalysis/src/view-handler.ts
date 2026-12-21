import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';

import {UaView} from './tabs/ua';
import {UaToolbox, UaViewState} from './ua-toolbox';
import {EventsView} from './tabs/events';
import {PackagesView} from './tabs/packages';
import {FunctionsView} from './tabs/functions';
import {OverviewView} from './tabs/overview';
import {LogView} from './tabs/log';
import {SystemActivityView} from './tabs/system-activity';
import {AiUsageView} from './tabs/ai-usage';
import {ErrorsView} from './tabs/errors';
import {ProjectsView} from "./tabs/projects";
import {ClicksView} from './tabs/clicks';
import {VulnerabilitiesView} from './tabs/vulnerabilities';
import {StressView} from './tabs/stress-tests';

export class ViewHandler {
  public static UA_NAME = 'Usage Analysis';
  private static noPackagesTabs = ['Projects', 'Stress', 'Vulnerabilities', 'System Activity', 'AI Usage'];
  private urlParams: Map<string, string> = new Map<string, string>();
  public view: DG.MultiView;
  private toolbox?: UaToolbox;
  private pendingState?: UaViewState;
  /** The buttons that switch a tab between its sub-views, by tab name and route. */
  private routButtons: {[tab: string]: {[rout: string]: HTMLButtonElement}} = {};

  constructor() {
    this.view = new DG.MultiView({viewFactories: {}});
    this.view.name = ViewHandler.UA_NAME;
    this.view.box = true;
    this.view.saveStateMap = () => this.saveState();
    this.view.loadStateMap = (state: object) => this.restore(state as UaViewState);
  }

  /** While a restore is under way, saving keeps the state it restores. */
  saveState(): UaViewState | null {
    if (this.pendingState)
      return this.pendingState;
    if (!this.toolbox)
      return null;
    const v = this.getCurrentView();
    return {tab: v.name, rout: v.rout ?? null, filters: this.toolbox.getState()};
  }

  private restore(state: UaViewState): void {
    this.loadState(state).catch((e) => grok.shell.error(`Cannot restore Usage Analysis: ${e instanceof Error ? e.message : e}`));
  }

  private async loadState(state: UaViewState): Promise<void> {
    this.pendingState = state;
    if (!this.toolbox)
      return;
    try {
      if (state.filters)
        this.toolbox.setState(state.filters);
      if (state.tab && this.view.tabs.getPane(state.tab))
        this.changeTab(state.tab);
      if (state.filters)
        this.toolbox.applyFilter();
      const v = this.getCurrentView();
      await v.viewersReady;
      if (state.rout && this.getCurrentView() === v && v.rout !== state.rout)
        this.routButtons[v.name]?.[state.rout]?.click();
    } finally {
      if (this.pendingState === state)
        this.pendingState = undefined;
    }
  }

  async init(date?: string, groups?: string, packages?: string, tags?: string, categories?: string, projects?: string, path?: string): Promise<void> {
    try {
      await this.build(date, groups, packages, tags, categories, projects, path);
    } catch (e) {
      this.pendingState = undefined;
      throw e;
    }
  }

  private async build(date?: string, groups?: string, packages?: string, tags?: string, categories?: string, projects?: string, path?: string): Promise<void> {
    const toolboxPromise = UaToolbox.construct(this);
    const viewClasses: (typeof UaView)[] = [OverviewView, PackagesView, FunctionsView, EventsView, ClicksView, LogView,
      SystemActivityView, AiUsageView, ErrorsView, ProjectsView, StressView, VulnerabilitiesView];
    const views: UaView[] = [];
    for (let i = 0; i < viewClasses.length; i++) {
      const currentView = new viewClasses[i]();
      views.push(currentView);
      this.view.addView(currentView.name, () => {
        currentView.viewersReady = currentView.tryToInitViewers(path);
        return currentView;
      }, false);
    }
    // the tab headers work at once, the toolbox and the tab handler below come seconds later
    const startTab = this.view.tabs.currentPane?.name;

    let urlTab = 'Overview';

    if (path != undefined && path.length > 1) {
      const segments = path.split('/').filter((s) => s != '');
      const urlView = segments.length > 0 ? views.find((v) => ViewHandler.urlName(v) === segments[0].toLowerCase()) : undefined;
      if (urlView) {
        urlTab = urlView.name;
        urlView.rout = urlView.routs.find((r) => r.toLowerCase() === `/${segments[1]?.toLowerCase()}`) ?? urlView.rout;
      }
    }

    const indicatorTimer = setTimeout(() => ui.setUpdateIndicator(this.view.root, true, 'Loading...'), 200);
    const toolbox = await toolboxPromise;
    clearTimeout(indicatorTimer);
    ui.setUpdateIndicator(this.view.root, false);
    for (const view of views)
      view.setToolbox(toolbox);
    this.view.toolbox = toolbox.rootAccordion.root;

    toolbox.toggleCategoriesInput(urlTab == 'Packages');
    toolbox.toggleTagsInput(urlTab == 'Functions');
    toolbox.toggleProjectsInput(urlTab == 'Projects');
    toolbox.togglePackagesInput(!ViewHandler.noPackagesTabs.includes(urlTab));
    toolbox.toggleGroupsInput(!['Stress', 'Vulnerabilities'].includes(urlTab));

    const paramsHaveDate = date != undefined;
    const paramsHaveUsers = groups != undefined;
    const paramsHavePackages = packages != undefined;
    const paramsHaveTags = tags != undefined;
    const paramsHavePackagesCategories = categories != undefined;
    const paramsHaveProjects = projects != undefined;
    if (paramsHaveDate || paramsHaveUsers || paramsHavePackages || paramsHavePackagesCategories || paramsHaveProjects) {
      if (paramsHaveDate)
        toolbox.setDate(date!);
      if (paramsHaveUsers)
        toolbox.setGroups(groups!);
      if (paramsHavePackages)
        toolbox.setPackages(packages!);
      if (paramsHaveTags)
        toolbox.setTags(tags!);
      if (paramsHavePackagesCategories)
        toolbox.setPackagesCategories(categories!);
      if (paramsHaveProjects)
        toolbox.setProjects(projects!);
      toolbox.applyFilter();
    }
    let helpShown = false;
    const puButton = ui.bigButton('Usage', () => {
      const v = this.getCurrentView();
      v.switchRout();
      this.updatePath();
      v.viewers[1].root.style.display = 'none';
      v.viewers[0].root.style.display = 'flex';
      this.syncRoutButtons(v);
    });
    const piButton = ui.bigButton('Installation time', () => {
      const v = this.getCurrentView();
      v.switchRout();
      this.updatePath();
      v.viewers[0].root.style.display = 'none';
      v.viewers[1].root.style.display = 'flex';
      this.syncRoutButtons(v);
    });
    puButton.disabled = true;
    this.routButtons['Packages'] = {'/Usage': puButton, '/InstallationTime': piButton};
    const pButtons = ui.divH([puButton, piButton], 'ua-packages-buttons');
    pButtons.style.display = 'none';
    toolbox.filters.root.before(pButtons);

    const fuButton = ui.bigButton('Usage', () => {
      const v = this.getCurrentView() as FunctionsView;
      v.switchRout();
      this.updatePath();
      v.functionsExecTime.style.display = 'none';
      v.viewers[0].root.style.display = 'flex';
      this.syncRoutButtons(v);
    });
    const feButton = ui.bigButton('Execution time', () => {
      const v = this.getCurrentView() as FunctionsView;
      v.switchRout();
      this.updatePath();
      v.viewers[0].root.style.display = 'none';
      v.functionsExecTime.style.display = 'flex';
      this.syncRoutButtons(v);
    });
    fuButton.disabled = true;
    this.routButtons['Functions'] = {'/Usage': fuButton, '/ExecutionTime': feButton};
    this.syncRoutButtons(views.find((v) => v.name === urlTab)!);
    const fButtons = ui.divH([fuButton, feButton], 'ua-packages-buttons');
    fButtons.style.display = 'none';
    toolbox.filters.root.before(fButtons);

    const onTabChanged = () => {
      const view = this.view.currentView;
      toolbox.toggleCategoriesInput(view.name === 'Packages');
      toolbox.toggleTagsInput(view.name === 'Functions');
      toolbox.toggleProjectsInput(view.name == 'Projects');
      toolbox.togglePackagesInput(!ViewHandler.noPackagesTabs.includes(view.name));
      toolbox.toggleGroupsInput(!['Stress', 'Vulnerabilities'].includes(view.name));
      // ViewHandler.UA.path = ViewHandler.UA.path.replace(/(UsageAnalysis\/)([a-zA-Z/]+)/, '$1' + view.name);
      this.updatePath();
      if (view instanceof UaView) {
        for (const viewer of view.viewers) {
          if (!viewer.activated) {
            viewer.activated = true;
            viewer.reloadViewer();
          }
        }
      }
      if (!helpShown) {
        if (this.view.currentView instanceof PackagesView || this.view.currentView instanceof FunctionsView) {
          grok.shell.windows.showToolbox = true;
          grok.shell.windows.showContextPanel = true;
          const info = ui.divText(`To learn more about an event, click the corresponding point.\
          To select multiple points, use CTRL + Click or SHIFT + Mouse Drag. Once you've made your selection,\
          see the detailed information on the Context Panel`);
          info.classList.add('ua-hint');
          grok.shell.o = info;
        }
        helpShown = true;
      }

      if (view.name === 'Packages')
        pButtons.style.display = 'flex';
      else
        pButtons.style.display = 'none';
      if (view.name === 'Functions')
        fButtons.style.display = 'flex';
      else
        fButtons.style.display = 'none';
    };
    this.view.tabs.onTabChanged.subscribe(onTabChanged);
    // a tab picked while the toolbox was being built stays, and gets its toolbox; otherwise the address' tab
    const currentTab = this.view.tabs.currentPane?.name;
    if (startTab != null && currentTab != null && currentTab !== startTab)
      onTabChanged();
    else
      this.changeTab(urlTab);
    this.toolbox = toolbox;
    if (this.pendingState)
      this.restore(this.pendingState);
  }

  static urlName(view: DG.ViewBase): string {
    return view.name.replace(/\s/g, '').toLowerCase();
  }

  /** The tab's view once its viewers exist; a tab never opened builds them now. */
  public async getView(name: string): Promise<UaView> {
    const v = this.view.getView(name) as UaView;
    await v.viewersReady;
    return v;
  }

  public getCurrentView(): UaView {
    return this.view.currentView as UaView;
  }

  private syncRoutButtons(v: UaView): void {
    for (const [rout, button] of Object.entries(this.routButtons[v.name] ?? {}))
      button.disabled = v.rout === rout;
  }

  public changeTab(name: string) {
    this.view.tabs.currentPane = this.view.tabs.getPane(name);
  }

  setUrlParam(key: string, value: string, saveDuringChangingView: boolean = false) {
    const isCurrent = grok.shell.v?.root === this.view.root;
    const urlParams = new URLSearchParams(isCurrent ? window.location.search : this.view.path.split('?')[1] ?? '');
    urlParams.set(key, value);

    const params: string[] = [];

    for (const keyAndValue of urlParams.entries())
      params.push(encodeURI(keyAndValue.join('=')));

    if (saveDuringChangingView)
      this.urlParams.set(key, value);

    this.view.path = `${this.tabPath()}?${params.join('&')}`.toLowerCase();
  }

   updatePath(): void {
    const s = this.view.path.split('?');
    const params = s.length === 2 ? s[1] : null;
     this.view.path = `${this.tabPath()}${params ? '?' + params : ''}`.toLowerCase();
  }

  private tabPath(): string {
    const v = this.getCurrentView();
    return `/${ViewHandler.urlName(v)}${v.rout ?? ''}`;
  }
}
