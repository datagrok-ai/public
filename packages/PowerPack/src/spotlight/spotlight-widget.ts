import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import * as ui from 'datagrok-api/ui';
import dayjs from 'dayjs';
import {queries} from '../package-api';
import {_package} from '../package';
import {LearningWidget} from '../widgets/learning-widget';
import {WorkspaceTab} from './workspace-tab';
import {hasHandler, isSpotlightEntity} from './entity-kinds';
import {clearWorkspacePreview} from './preview-host';
import {openDefaultTabOnce, spotlightTabContent, spotlightTabFunctions} from './package-tabs';


enum SpotlightTabNames {
  ACTION_REQUIRED = 'Action required',
  SHARED_WITH_ME = 'Shared with me',
  RECENT = 'Recent',
}

export class SpotlightWidget extends DG.Widget {
  get type(): string { return 'SpotlightWidget'; }

  static RECENT_TIME_DAYS = 2;
  static ACTIVITY_INITIAL_DAYS = 7;
  static SPOTLIGHT_ITEMS_LENGTH = 8;

  static sharedEntityRegex: RegExp = /<span>#{x\.([a-f0-9-]+)\.".*?"}<\/span>/g;
  keywordsToIgnore: string[] = ['"data"', '"data w/', '"fitted data"', '"reduced data"', '"reduceddata"', '"sizingparams"', '"primaryfilter', '"trimmed data"', '"input data from imported file"', '"dataanalysisdf', '"clean data"'/*, 'Ran <span>#{x.'*/];
  tipsOfTheDay: string[] = [
    'To sort the data, double-click a column header.',
    'To load a CSV or Excel file as a table, drag and drop it into Datagrok.',
    'To see statistics of a column, hover over its name.',
    'To select multiple columns, hold Shift and click several column headers.',
    'To search across all values in a table, use Ctrl+F.',
    'To resize columns, drag the separator in the header.',
    'To save and restore your favorite viewer arrangements, use Layouts.',
    'To create calculated columns with formulas, use “Add New Column”.',
    'To see context actions for a column, right-click it.',
    'To quickly explore relationships between numeric columns, try the “Correlation Plot”.',
  ];
  availableDemosOfTheDay: DG.Func[] = DG.Func.find({meta: {'demoPath': null}});
  tutorialsOfTheDay: string[] = ['Grid Customization', 'Viewers', 'Scatter Plot', 'Embedded Viewers', 'Filters', 'Dashboards',
    'Multivariate Analysis', 'Scripting', 'R-Groups Analysis', 'Activity Cliffs', 'Similarity and Diversity Search',
    'Substructure Search and Filtering', 'Data Connectors', 'Data Aggregation', 'Calculated Columns', 'Differential equations',
    'Sensitivity analysis', 'Parameter optimization'];
  cutoffDate: dayjs.Dayjs = dayjs().subtract(SpotlightWidget.RECENT_TIME_DAYS, 'day');

  favoritesEvents: DG.LogEvent[] = [];

  recentNotifications: DG.UserNotification[] = [];
  recentUserActivity: DG.LogEvent[] = [];

  sharedNotifications: DG.UserNotification[] = [];
  sharedUsers: DG.User[] = [];
  sharedWithMe: DG.Entity[] = [];
  sharedEntityTimes: (dayjs.Dayjs | null)[] = [];
  recentEntities: DG.Entity[] = [];
  recentEntityTimes: (dayjs.Dayjs | null)[] = [];

  // Started in the constructor, so they run in parallel with UI setup
  sqlPromise: Promise<DG.DataFrame | undefined>;
  sharedSqlPromise: Promise<DG.DataFrame | undefined>;
  notificationsPromise: Promise<DG.UserNotification[]>;

  tabControl?: DG.TabControl;
  spotlightRoot?: HTMLElement;
  favoritesListRoot?: HTMLElement;
  notificationsListRoot?: HTMLElement;
  activityListRoot?: HTMLElement;
  markedReadIds = new Set<string>();

  actionRequiredRoot?: HTMLDivElement | null = null;
  sharedWithMeRoot?: HTMLDivElement | null = null;
  spacesRoot?: HTMLDivElement | null = null;
  recentItemsRoot?: HTMLDivElement | null = null;
  subwidgetsAdded: Map<string, HTMLDivElement | null | undefined> = new Map<string, HTMLDivElement>();
  subwidgetsAmount: number = 0;
  reportAmount?: number = 0;

  constructor() {
    super(ui.panel([], 'power-pack-activity-widget-content'));
    console.time('ActivityDashboardWidget.total');
    const userId = DG.User.current().id;
    this.sqlPromise = queries.mostRecentEntities(userId);
    this.sharedSqlPromise = queries.recentlySharedWithMe(userId);
    const notificationsDataSource: DG.NotificationsDataSource = grok.dapi.users.notifications.forCurrentUser()
      .by(SpotlightWidget.SPOTLIGHT_ITEMS_LENGTH).order('createdAt', true) as DG.NotificationsDataSource;
    this.notificationsPromise = notificationsDataSource.list({pageSize: 20});
    this.buildTabbedUI();
  }


  async buildTabbedUI(): Promise<void> {
    const tabs: {[key: string]: (() => HTMLElement)} = {
      'Workspace': () => new WorkspaceTab(this).build(),
      'Spotlight': () => ui.wait(async () => await this.getSpotlightTab()),
      'Favorites': () => ui.wait(async () => await this.getFavoritesTab()),
      'Notifications': () => ui.wait(async () => await this.getNotificationsTab()),
      'My Activity': () => ui.wait(async () => await this.getActivityTab()),
      'Learn': () => new LearningWidget().root,
    };
    const packageTabs = spotlightTabFunctions().filter((f) => !(f.friendlyName in tabs));
    for (const func of packageTabs)
      tabs[func.friendlyName] = () => ui.wait(async () => spotlightTabContent(func));

    this.tabControl = ui.tabControl(tabs, {vertical: true, key: 'spotlight-widget'});
    openDefaultTabOnce(this.tabControl, packageTabs);
    this.subs.push(this.tabControl.onTabChanged.subscribe((tabPane: DG.TabPane) => {
      this.cleanLists();
      clearWorkspacePreview();
      this.updateContentOverflow(tabPane);
      for (const id of Array.from(this.markedReadIds)) {
        for (const el of Array.from(tabPane.content.querySelectorAll(`[data-notification-id="${id}"]`))) {
          el.classList.remove('grok-notification-unread');
          el.querySelector('.grok-notification-mark-read')?.remove();
        }
      }
    }));
    this.updateContentOverflow(this.tabControl.currentPane);
    const notifPane = this.tabControl.panes.find((p) => p.name === 'Notifications');
    if (notifPane) {
      this.notificationsPromise.then((notifications) => {
        const unreadCount = notifications.filter((n) => !n.isRead && !this.markedReadIds.has(n.id)).length;
        if (unreadCount > 0) {
          const badge = ui.span([unreadCount.toString()]);
          badge.classList.add('pp-notification-badge');
          notifPane.header.style.position = 'relative';
          notifPane.header.appendChild(badge);
        }
      });
    }

    this.tabControl.root.style.height = 'auto';
    this.tabControl.root.style.width = '100%';

    this.root.appendChild(this.tabControl.root);
    if (_package.settings?.['showTipOfTheDay'] !== false)
      this.root.appendChild(await this.createRandomizedTipOfTheDay());
    // TODO: uncomment when JS API 1.27/1.26.5 is released
    // this.subs.push((grok.events.onCurrentObjectChanged.subscribe((args) => {
    //   const trigger = args.args.trigger;
    //   if (this.root.contains(trigger))
    //     grok.shell.windows.context.visible = true;
    // })));
  }

  updateContentOverflow(tabPane: DG.TabPane): void {
    tabPane.content.parentElement?.classList.toggle('power-pack-overflow-hidden', tabPane.name === 'Learn');
  }

  async getDemosOfTheDay(): Promise<string[]> {
    const demoAppHierarchyFunc = DG.Func.find({name: 'getDemoAppHierarchy'})[0];
    if (demoAppHierarchyFunc == null)
      return [];
    const demoAppHierarchy = await demoAppHierarchyFunc.apply();
    if (demoAppHierarchy == null || demoAppHierarchy.length === 0)
      return [];
    const parsedHierarchy = JSON.parse(demoAppHierarchy);
    const flattenDemoHierarchy = (node: any, path: string[] = []) => {
      const currentPath = [...path, node.name];
      if (!node.children || node.children.length === 0)
        return [currentPath.join(' | ')]; // full path "Category | Subcategory | Demo"
      return node.children.flatMap((child: any) => flattenDemoHierarchy(child, currentPath));
    };
    return parsedHierarchy.children.flatMap((child: any) => flattenDemoHierarchy(child));
  }

  async createRandomizedTipOfTheDay(): Promise<HTMLElement> {
    // Mon-Fri pick their own tips; Sat/Sun re-use Friday's. Same tip for all users on the same day.
    const TIP_TYPE_BY_DAY = ['demo', 'tip', 'tutorial', 'tip', 'demo'] as const; // Mon..Fri
    const hash = (s: string) => {
      let h = 0;
      for (let i = 0; i < s.length; i++)
        h = ((h << 5) - h + s.charCodeAt(i)) | 0;
      return Math.abs(h);
    };

    const today = dayjs();
    const dow = today.day();
    const isoDow = dow === 0 ? 7 : dow;
    const anchor = today.subtract(Math.max(0, isoDow - 5), 'day') // Sat/Sun → Friday
    const tipType = TIP_TYPE_BY_DAY[Math.min(isoDow, 5) - 1];
    const seed = anchor.format('YYYY-MM-DD');
    const pick = <T>(arr: T[]): T | '' => arr.length ? arr[hash(seed) % arr.length] : '';

    const randomizedTips = [...this.tipsOfTheDay, ...this.availableDemosOfTheDay, ...this.tutorialsOfTheDay];
    let randomTip: DG.Func | string;
    if (tipType === 'demo') {
      let demos: (string | DG.Func)[] = await this.getDemosOfTheDay();
      if (demos.length === 0)
        demos = this.availableDemosOfTheDay;
      randomTip = pick(demos);
      if (!(randomTip instanceof DG.Func)) {
        const demoFunc = DG.Func.find({meta: {'demoPath': randomTip}})[0];
        randomTip = demoFunc ?? pick(this.availableDemosOfTheDay);
      }
    }
    else
      randomTip = pick(tipType === 'tip' ? this.tipsOfTheDay : this.tutorialsOfTheDay);

    let tipIdx = 0;
    const demoApp = DG.Func.find({meta: {role: DG.FUNC_TYPES.APP}, package: 'Tutorials', name: 'demoApp'})[0];
    const tutorialsApp = DG.Func.find({meta: {role: DG.FUNC_TYPES.APP}, package: 'Tutorials', name: 'trackOverview'})[0];

    const createTip = (newRandomTip: DG.Func | string) => {
      const tip = ui.divText('', 'power-pack-activity-widget-spotlight-tip');
      const tipText = ui.span([`💡 ${newRandomTip instanceof DG.Func ? 'Demo' : this.tutorialsOfTheDay.includes(newRandomTip) ?
        'Tutorial' : 'Tip'} of the day: ${newRandomTip instanceof DG.Func || this.tutorialsOfTheDay.includes(newRandomTip) ? '' : newRandomTip}`]);
      tip.appendChild(tipText);
      let link: HTMLAnchorElement;
      if (newRandomTip instanceof DG.Func && demoApp) {
        const path = newRandomTip.options[DG.FUNC_OPTIONS.DEMO_PATH] as string;
        const pathArray = path.split('|').map((s) => s.trim());
        const actualPath = pathArray.map((s) => s.replaceAll(' ', '-')).join('/');
        link = SpotlightWidget.viewLink(pathArray[pathArray.length - 1], async () => await demoApp.apply({path: `/${actualPath}`}), newRandomTip.description);
        tip.appendChild(link);
      }
      else if (!(newRandomTip instanceof DG.Func) && this.tutorialsOfTheDay.includes(newRandomTip) && tutorialsApp) {
        link = SpotlightWidget.viewLink(newRandomTip, () => this.openTutorials());
        tip.appendChild(link);
      }
      const updateTip = () => {
        tipIdx++;
        const newRandomTip = randomizedTips[Math.floor(Math.random() * randomizedTips.length)];
        const newTip = createTip(newRandomTip);
        tip.replaceWith(newTip);
      };

      const nextTipIcon = ui.iconFA('chevron-right', updateTip, 'Next tip');
      nextTipIcon.classList.add('tip-next');
      tip.prepend(nextTipIcon);
      return tip;
    };
    return createTip(randomTip);
  }

  /// Populates sharedWithMe from notifications and SQL share events (aligned parallel arrays).
  async initNotificationData(): Promise<void> {
    console.time('ActivityDashboardWidget.notifications');
    const notifications = await this.notificationsPromise;
    console.timeEnd('ActivityDashboardWidget.notifications');

    this.recentNotifications = notifications
      .filter((n) => !n.isRead || n.createdAt?.isAfter(this.cutoffDate))
      .sort((a, b) => b.createdAt?.diff(a.createdAt) ?? 0);
    const sharedCandidates = this.recentNotifications.filter((n) => n.text.startsWith('<span>#') &&
      n.text.includes('</span> shared') && n.text.includes(': <span>')).slice(0, SpotlightWidget.SPOTLIGHT_ITEMS_LENGTH);
    const parsedCandidates: {notification: DG.UserNotification; userId: string; entityId: string}[] = [];
    for (const n of sharedCandidates) {
      SpotlightWidget.sharedEntityRegex.lastIndex = 0;
      const matches = [...n.text.matchAll(SpotlightWidget.sharedEntityRegex)];
      if (matches.length > 1)
        parsedCandidates.push({notification: n, userId: matches[0][1], entityId: matches[1][1]});
    }

    const notifIds = new Set<string>(parsedCandidates.flatMap((c) => [c.userId, c.entityId]));

    // Collect SQL-only IDs (covers silent shares / no-notification shares)
    let timeByIdMap = new Map<string, number>();
    let sqlOnlyIds: string[] = [];
    try {
      const sharedDf = await this.sharedSqlPromise;
      const sIdCol = sharedDf?.col('id');
      const sTimeCol = sharedDf?.col('shared_time');
      if (sIdCol && sTimeCol) {
        for (let i = 0; i < sIdCol.length; i++) {
          const id = sIdCol.get(i);
          const time = sTimeCol.get(i);
          if (id && time)
            timeByIdMap.set(id, time);
        }
        const remaining = SpotlightWidget.SPOTLIGHT_ITEMS_LENGTH - parsedCandidates.length;
        sqlOnlyIds = [...timeByIdMap.keys()].filter((id) => !notifIds.has(id)).slice(0, Math.max(0, remaining));
      }
    }
    catch (e) {
      console.warn('ActivityDashboardWidget: failed to fetch shared entities via SQL', e);
    }

    // Single batched getEntities call for both notification + SQL IDs
    const allIds = Array.from(new Set<string>([...notifIds, ...sqlOnlyIds]));
    console.time('ActivityDashboardWidget.getSharedEntities');
    const allEntities: DG.Entity[] = allIds.length > 0 ? await grok.dapi.getEntities(allIds) : [];
    console.timeEnd('ActivityDashboardWidget.getSharedEntities');

    const byIdMap = new Map(allEntities.filter((e) => e != null).map((e) => [e.id, e]));

    // Build notification-based shared items
    this.sharedNotifications = [];
    this.sharedUsers = [];
    this.sharedWithMe = [];
    this.sharedEntityTimes = [];
    for (const c of parsedCandidates) {
      const user = byIdMap.get(c.userId);
      const ent = byIdMap.get(c.entityId);
      if (!(user instanceof DG.User) || !hasHandler(ent) || ent instanceof DG.User)
        continue;
      this.sharedNotifications.push(c.notification);
      this.sharedUsers.push(user);
      this.sharedWithMe.push(ent);
      this.sharedEntityTimes.push(c.notification.createdAt ? dayjs(c.notification.createdAt.toDate()) : null);
    }

    // Update timestamps for existing items if SQL has a more recent time
    for (let j = 0; j < this.sharedWithMe.length; j++) {
      const sqlTime = timeByIdMap.get(this.sharedWithMe[j].id);
      if (sqlTime) {
        const sqlDayjs = dayjs(sqlTime);
        if (!this.sharedEntityTimes[j] || sqlDayjs.isAfter(this.sharedEntityTimes[j]!))
          this.sharedEntityTimes[j] = sqlDayjs;
      }
    }

    // Add SQL-only entities not already found via notifications
    const existingIds = new Set(this.sharedWithMe.map((e) => e.id));
    for (const id of sqlOnlyIds) {
      const ent = byIdMap.get(id);
      if (!ent || existingIds.has(id) || !isSpotlightEntity(ent))
        continue;
      this.sharedWithMe.push(ent);
      this.sharedNotifications.push(null as any);
      this.sharedUsers.push(null as any);
      const t = timeByIdMap.get(ent.id);
      this.sharedEntityTimes.push(t ? dayjs(t) : null);
    }
  }

  async initRecentData(): Promise<void> {
    console.time('ActivityDashboardWidget.recent');
    const mostRecentEntitiesDf = await this.sqlPromise;

    const ids: string[] = [];
    const timestampMap = new Map<string, dayjs.Dayjs>();
    const idCol = mostRecentEntitiesDf?.col('id');
    const timeCol = mostRecentEntitiesDf?.col('last_event_time');
    if (idCol && timeCol) {
      for (let i = 0; i < idCol.length; i++) {
        const id = idCol.get(i);
        const time = timeCol.get(i);
        if (id && time) {
          ids.push(id);
          timestampMap.set(id, dayjs(time));
        }
      }
    }

    const cappedIds = ids.slice(0, 3 * SpotlightWidget.SPOTLIGHT_ITEMS_LENGTH);
    const entities = cappedIds.length > 0 ? await grok.dapi.getEntities(cappedIds) : [];

    this.recentEntities.length = 0;
    this.recentEntityTimes.length = 0;
    for (const ent of entities) {
      if (!isSpotlightEntity(ent))
        continue;
      this.recentEntities.push(ent);
      this.recentEntityTimes.push(timestampMap.get(ent.id) ?? null);
      if (this.recentEntities.length >= SpotlightWidget.SPOTLIGHT_ITEMS_LENGTH)
        break;
    }

    console.timeEnd('ActivityDashboardWidget.recent');
  }

  async getSpotlightTab(): Promise<HTMLElement> {
    // Start recent data loading in parallel with notification data
    const recentDataPromise = this.initRecentData();
    await this.initNotificationData();

    const createSection = (title: SpotlightTabNames, items: DG.Entity[] | DG.UserNotification[], icon: HTMLElement) => {
      let usedItems: DG.Entity[] | DG.UserNotification[] = [];
      if (title === SpotlightTabNames.ACTION_REQUIRED) {
        const reportNotifications = (items as DG.UserNotification[])
          .filter((item) => item.text.toLowerCase().includes('you were assigned'));
        this.reportAmount = reportNotifications.length;
        let reportPresent = false;
        if (this.reportAmount > 0) {
          for (let i = 0; i < items.length; i++) {
            const item = items[i] as DG.UserNotification;
            if (item.text.toLowerCase().includes('you were assigned')) {
              if (!reportPresent) {
                usedItems.push(item as (DG.UserNotification & DG.Entity));
                reportPresent = true;
              }
            } else
              usedItems.push(item as (DG.UserNotification & DG.Entity));
          }
        }
      } else
        usedItems = items;
      const itemsToShow = usedItems.slice(0, SpotlightWidget.SPOTLIGHT_ITEMS_LENGTH);
      const list = ui.list(itemsToShow);
      list.classList.add('power-pack-activity-widget-subwidget-list-content');
      for (let i = 0; i < itemsToShow.length; i++) {
        const item = itemsToShow[i];
        const listChild = list.children[i];
        const sharedNotification = this.sharedNotifications[i];
        if (item instanceof DG.Notebook || item instanceof DG.Model || item instanceof DG.ViewLayout) {
          const parentElem = listChild.firstChild;
          const iconToPaste = item instanceof DG.Notebook ? ui.iconImage('notebook', '/images/entities/jupyter.png') :
            item instanceof DG.Model ? ui.iconSvg('model') : ui.iconSvg('view-layout');
          if (parentElem && parentElem.firstChild)
            parentElem.insertBefore(iconToPaste, parentElem.firstChild);
        } else if (item instanceof DG.UserNotification) {
          (listChild as HTMLElement).dataset.notificationId = item.id;
          this.openReportInContextPanel(listChild as HTMLElement);
          if (!item.isRead && !this.markedReadIds.has(item.id)) {
            this.markReadOnClick(listChild as HTMLElement, item);
          }
          if (item.createdAt) {
            const timestamp = ui.time.shortTimestamp(item.createdAt);
            timestamp.style.top = '3px';
            listChild.prepend(timestamp);
            const timeChild = listChild.querySelector('.d4-time');
            if (timeChild)
              timeChild.remove();
          }
        }

        if (title === SpotlightTabNames.SHARED_WITH_ME) {
          const sharedTime = this.sharedEntityTimes[i];
          const notificationIsLatest = sharedNotification?.text &&
            (!sharedTime || !sharedNotification.createdAt || !sharedTime.isAfter(sharedNotification.createdAt.toDate()));
          if (notificationIsLatest) {
            const icon = ui.iconFA('clock');
            ui.tooltip.bind(icon, () => {
              const user = this.sharedUsers[i];
              const entity = this.sharedWithMe[i];
              const inputText = ui.span([]);
              const entityTypeName = entity instanceof DG.Project ? 'project' : entity instanceof DG.DataQuery ? 'query' :
                entity instanceof DG.DataJob ? 'job' : entity instanceof DG.Script ? 'script' :
                entity instanceof DG.Notebook ? 'notebook' : entity instanceof DG.Model ? 'model' :
                entity instanceof DG.ViewLayout ? 'layout' : entity.entityType?.toLowerCase() ?? 'entity';
              inputText.innerHTML = sharedNotification.text.replace(/ shared a \w+:/, ` shared a ${entityTypeName}:`);
              const userPicture = user.picture as HTMLElement;
              const entityPicture = item instanceof DG.Project ? ui.iconSvg('project') : item instanceof DG.Notebook ? ui.iconImage('notebook', '/images/entities/jupyter.png') :
                item instanceof DG.Model ? ui.iconSvg('model') : ui.iconSvg('view-layout');
              //@ts-ignore
              return this.replaceMarkupSpans(inputText, [userPicture, entityPicture], [user.friendlyName, entity.friendlyName], sharedNotification.createdAt);
            });
            icon.style.top = '3px';
            listChild.prepend(icon);
          }
          else if (sharedTime) {
            const timestamp = ui.time.shortTimestamp(sharedTime);
            timestamp.style.top = '3px';
            listChild.prepend(timestamp);
          }
        }
        else if (title === SpotlightTabNames.RECENT) {
          const time = this.recentEntityTimes[i];
          if (time) {
            const timestamp = ui.time.shortTimestamp(time);
            timestamp.style.top = '3px';
            listChild.prepend(timestamp);
          }
        }
      }
      this.subwidgetsAmount++;
      return ui.divV([ui.h3(ui.span([icon, ui.span([` ${title}`])]), 'power-pack-activity-widget-spotlight-column-header'),
        list], title === SpotlightTabNames.ACTION_REQUIRED ? 'power-pack-activity-widget-spotlight-column-action-required' : 'power-pack-activity-widget-spotlight-column');
    };

    let root = ui.divH([], 'power-pack-activity-widget-spotlight-root');

    if (!(DG.User.current().joined > dayjs().subtract(5, 'day'))) {
      const actionRequired = this.recentNotifications.filter((n) => {
        if (n.isRead || this.markedReadIds.has(n.id))
          return false;
        const text = n.text.toLowerCase();
        return text.includes('you were assigned') || text.includes('requested a membership');
      });
      this.actionRequiredRoot = actionRequired.length > 0 ? createSection(SpotlightTabNames.ACTION_REQUIRED, actionRequired, ui.iconFA('exclamation-circle')) : null;
      if (this.actionRequiredRoot)
        root.appendChild(this.actionRequiredRoot!);
      this.subwidgetsAdded.set(SpotlightTabNames.ACTION_REQUIRED, this.actionRequiredRoot);

      this.sharedWithMeRoot = this.sharedWithMe.length > 0 ? createSection(SpotlightTabNames.SHARED_WITH_ME, this.sharedWithMe, ui.iconFA('inbox')) : null;
      if (this.sharedWithMeRoot)
        root.appendChild(this.sharedWithMeRoot!);
      this.subwidgetsAdded.set(SpotlightTabNames.SHARED_WITH_ME, this.sharedWithMeRoot);

      this.spacesRoot = null;
      if (this.spacesRoot)
        root.appendChild(this.spacesRoot!);
      // this.subwidgetsAdded.set(SpotlightTabNames.SPACES, this.spacesRoot);

      root.appendChild(ui.wait(async () => {
        await recentDataPromise;
        this.recentItemsRoot = this.recentEntities.length > 0
          ? createSection(SpotlightTabNames.RECENT, this.recentEntities, ui.iconFA('history'))
          : null;
        this.subwidgetsAdded.set(SpotlightTabNames.RECENT, this.recentItemsRoot);
        console.timeEnd('ActivityDashboardWidget.total');
        // nothing recent is left (the entities were deleted) and nothing else is listed: the tab shows what a new
        // user gets rather than a blank page
        if (!this.recentItemsRoot && !this.actionRequiredRoot && !this.sharedWithMeRoot)
          return await this.getNewUserInfoColumns();
        return this.recentItemsRoot ?? ui.div([]);
      }));
    }

    if (root.children.length === 0)
      root = await this.getNewUserInfoColumns();

    const additionalFuncs = DG.Func.find({meta: {'activityWidgetHeader': null}});
    for (const func of additionalFuncs) {
      const subWidget: DG.Widget = await func.apply();
      subWidget.root.classList.add('power-pack-activity-widget-subwidget-list-content');
      const customHeader = subWidget.root.querySelector('.power-pack-activity-widget-custom-header');
      if (customHeader)
        customHeader.remove();
      const headerContent = customHeader ?? ui.span([ui.span([func.options['activityWidgetHeader'] ?? ''])]);
      const rootToAppend = ui.divV([ui.h3(headerContent, 'power-pack-activity-widget-spotlight-column-header'),
        subWidget.root], 'power-pack-activity-widget-spotlight-column');
      root.appendChild(rootToAppend);
    }

    setTimeout(() => this.cleanLists(), 500);
    return root;
  }

  async getNewUserInfoColumns(): Promise<HTMLDivElement> {
    const root = ui.divH([], 'power-pack-activity-widget-spotlight-root');
    const tutorialsApp = DG.Func.find({meta: {role: DG.FUNC_TYPES.APP}, package: 'Tutorials', name: 'trackOverview'})[0];
    const demoApp = DG.Func.find({meta: {role: DG.FUNC_TYPES.APP}, package: 'Tutorials', name: 'demoApp'})[0];
    if (!tutorialsApp || !demoApp)
      return root;
    const appHandler = DG.ObjectHandler.forEntity(demoApp);

    const createLinkWithIcon = (text: string, target: () => void, appFunc: DG.Func) => {
      const link = SpotlightWidget.viewLink('', target);
      const appElement = appHandler?.renderTooltip(DG.toDart(appFunc)).firstChild as HTMLElement;
      if (appElement) {
        const appElementLabel = appElement.querySelector('label');
        if (appElementLabel)
          appElementLabel.textContent = text;
        link.appendChild(appElement);
      }
      return link;
    };

    const getDemoDashboardName = (demo: DG.Func) => {
      const path = demo.options[DG.FUNC_OPTIONS.DEMO_PATH] as string;
      const pathArray = path.split('|').map((s) => s.trim());
      return pathArray[pathArray.length - 1];
    };

    const sortDemoDashboards = (items: DG.Func[], priorities: string[]): DG.Entity[] => {
      const getPriority = (item: DG.Func) => {
        for (let i = 0; i < priorities.length; i++)
          if (getDemoDashboardName(item).toLowerCase().includes(priorities[i].toLowerCase()))
            return i;
        return priorities.length;
      };
      return items.map((item, index) => ({item, index})).sort((a, b) => {
        const pa = getPriority(a.item);
        const pb = getPriority(b.item);
        if (pa !== pb)
          return pa - pb;
        return a.index - b.index;
      }).map((obj) => obj.item);
    };

    const gettingStartedList = ui.list([
      createLinkWithIcon('Data Access', () => this.openTutorials('access'), tutorialsApp),
      createLinkWithIcon('Data Transformation', () => this.openTutorials('Datatransformation'), tutorialsApp),
      createLinkWithIcon('Exploratory Data Analysis', () => this.openTutorials('eda'), tutorialsApp),
      createLinkWithIcon('Cheminformatics', () => this.openTutorials('chem'), tutorialsApp),
      createLinkWithIcon('Explore more Tutorials', () => this.openTutorials(), tutorialsApp),
    ]);
    gettingStartedList.classList.add('power-pack-activity-widget-subwidget-list-content', 'power-pack-activity-widget-getting-started-subwidget-list-content');
    const gettingStartedRoot = ui.divV([ui.h3(ui.span([ui.iconFA('rocket'), ui.span([' Interactive Tutorials'])]), 'power-pack-activity-widget-spotlight-column-header'),
      gettingStartedList], 'power-pack-activity-widget-spotlight-getting-started-column');

    const tryDemoAppsList = ui.list([
      createLinkWithIcon('Scatter Plot', async () => await demoApp.apply({path: '/Visualization/General/Scatter-Plot'}), demoApp),
      createLinkWithIcon('Files', async () => await demoApp.apply({path: '/Data-Access/Files'}), demoApp),
      createLinkWithIcon('Matched Molecular Pairs', async () => await demoApp.apply({path: '/Cheminformatics/Matched-Molecular-Pairs'}), demoApp),
      createLinkWithIcon('Trellis Plot', async () => await demoApp.apply({path: '/Visualization/Data-Separation/Trellis-Plot'}), demoApp),
      createLinkWithIcon('Curve Fitting', async () => await demoApp.apply({path: '/Curves/Curve-Fitting'}), demoApp),
    ]);
    tryDemoAppsList.classList.add('power-pack-activity-widget-subwidget-list-content', 'power-pack-activity-widget-getting-started-subwidget-list-content');
    const tryDemoAppsRoot = ui.divV([ui.h3(ui.span([ui.iconFA('play-circle'), ui.span([' Demo Apps'])]), 'power-pack-activity-widget-spotlight-column-header'),
      tryDemoAppsList], 'power-pack-activity-widget-spotlight-getting-started-column');
    root.append(gettingStartedRoot, tryDemoAppsRoot);

    const dashboardsToShow: HTMLElement[] = [];
    let medChemDashboard: DG.Project | undefined | null = null;
    const medChemDashboardId = grok.userSettings.getValue('activity-dashboard-storage', 'medChemDashboardId');
    if (!medChemDashboardId) {
      const demoProjects = await grok.dapi.projects.filter('#demo').list();
      medChemDashboard = demoProjects.find((p) => p.name.toLowerCase().includes('medchem'));
      if (medChemDashboard)
        grok.userSettings.put('activity-dashboard-storage', {'medChemDashboardId': medChemDashboard.id});
    }
    else
      medChemDashboard = await grok.dapi.projects.find(medChemDashboardId);

    const otherDemoDashboards = DG.Func.find({meta: {'isDemoDashboard': 'true'}});
    const sortedDemoDashboards = sortDemoDashboards(otherDemoDashboards, ['peptide sar', 'sequence space', 'r-group analysis', 'molecule activity cliffs']);
    const demoDashboards: DG.Entity[] = [...(medChemDashboard ? [medChemDashboard] : []), ...sortedDemoDashboards];
    for (let i = 0; i < Math.min(5, demoDashboards.length); i++) {
      const demo = demoDashboards[i] instanceof DG.Project ? demoDashboards[i] as DG.Project : demoDashboards[i] as DG.Func;
      const link = demo instanceof DG.Project ? ui.link('', () => demo.open()) : ui.link('', async () => await demo.apply());
      link.append(ui.iconSvg('project'), ui.span([demo instanceof DG.Project ? demo.friendlyName : getDemoDashboardName(demo)]));
      dashboardsToShow.push(ui.span([link], 'd4-link-label'));
    }
    if (dashboardsToShow.length > 0) {
      const dashboardList = ui.list(dashboardsToShow);
      dashboardList.classList.add('power-pack-activity-widget-subwidget-list-content', 'power-pack-activity-widget-getting-started-subwidget-list-content');
      const dashboardsRoot = ui.divV([ui.h3(ui.span([ui.iconFA('table'), ui.span([' Demo Datasets'])]), 'power-pack-activity-widget-spotlight-column-header'),
        dashboardList], 'power-pack-activity-widget-spotlight-getting-started-column');
      root.append(dashboardsRoot);
    }
    return root;
  }

  /** A link that opens a view. A view's root makes its view current on click, and the browser runs the opening's
   * promise callbacks before the click bubbles up there, so the click must not reach Home's root. */
  static viewLink(text: string, open: () => void, tooltip?: string): HTMLAnchorElement {
    const link = ui.link(text, open, tooltip);
    link.addEventListener('click', (e) => e.stopPropagation());
    return link;
  }

  /** Tutorials on master returns its view without opening it, released versions dock their panel and return nothing;
   * `track` is the track's name in the app's URL. */
  async openTutorials(track?: string): Promise<void> {
    const app = DG.Func.find({meta: {role: DG.FUNC_TYPES.APP}, package: 'Tutorials', name: 'trackOverview'})[0];
    const view = await app.apply(track ? {path: track} : {});
    if (view)
      grok.shell.addView(view);
  }

  replaceMarkupSpans(container: HTMLElement, replacements: HTMLElement[], names: string[], time: dayjs.Dayjs): HTMLElement {
    const result = ui.span([], 'd4-markup');
    let replacementIndex = 0;
    for (let i = 0; i < container.childNodes.length; i++) {
      const node = container.childNodes[i];
      if (node instanceof HTMLSpanElement && node.textContent?.trim()?.startsWith('#{x')) {
        if (replacementIndex < replacements.length) {
          const span = ui.span([ui.span([
            ui.span([replacements[replacementIndex], ui.label(names[replacementIndex])], replacementIndex === 0 ? 'grok-markup-user' : ''),
          ], 'd4-link-label')]);
          result.appendChild(span);
          replacementIndex++;
        }
      } else {
        if (node instanceof Text && node.textContent === '.' && time)
          node.textContent = ` ${ui.time.timeSpan(time).textContent}`;
        result.appendChild(node);
      }
    }
    return result;
  }

  async getFavoritesTab(): Promise<HTMLElement> {
    console.time('ActivityDashboardWidget.buildFavoritesTab');
    const root = ui.div([], 'power-pack-activity-widget-favorites-tab');
    const favorites = grok.shell.favorites;
    if (favorites.length === 0)
      return ui.divText('No favorites found.', 'pp-empty-message');

    const eventFetches = await Promise.all(favorites.map((entity) =>
      grok.dapi.log.where({entityId: entity.id,
        start: this.cutoffDate})
        .list()));
    this.favoritesEvents = (this.removeUnnecessaryEntities(eventFetches.flat()) as DG.LogEvent[])
      .sort((a, b) => b.eventTime?.diff(a.eventTime) ?? 0);

    if (this.favoritesEvents.length === 0)
      return ui.divText('No recent activity on your favorites.', 'pp-empty-message');
    this.favoritesListRoot = ui.list(this.favoritesEvents);
    root.appendChild(this.favoritesListRoot);
    this.cleanLists();
    console.timeEnd('ActivityDashboardWidget.buildFavoritesTab');
    return root;
  }

  /** cleanList re-parents the rendered notification, dropping the Dart renderer's own click handler. */
  markReadOnClick(row: HTMLElement, item: DG.UserNotification): void {
    row.classList.add('grok-notification-unread');
    row.addEventListener('click', () => {
      this.markedReadIds.add(item.id);
      row.classList.remove('grok-notification-unread');
      this.refreshUnreadCountUI();
      grok.dapi.users.notifications.markAsRead(item.id);
    }, {once: true, capture: true});
  }

  /** An alert's "Details" link points at the Reports app, which is slow to open; show just the report instead. */
  openReportInContextPanel(row: HTMLElement): void {
    row.addEventListener('click', async (e) => {
      const reportNumber = (e.target as HTMLElement).closest('a')?.href.match(/\/apps\/usage\/reports\/(\d+)/)?.[1];
      if (!reportNumber)
        return;
      e.preventDefault();
      e.stopPropagation();
      const reports = await grok.dapi.reports.getReports(parseInt(reportNumber));
      if (reports.rowCount === 0)
        return;
      grok.shell.windows.showContextPanel = true;
      grok.shell.o = await grok.dapi.reports.find(reports.get('id', 0));
    }, {capture: true});
  }

  refreshUnreadCountUI(): void {
    const unreadCount = this.recentNotifications.filter((n) => !n.isRead && !this.markedReadIds.has(n.id)).length;
    const badge = this.root.querySelector('.pp-notification-badge');
    if (badge) {
      if (unreadCount <= 0)
        badge.remove();
      else
        badge.textContent = unreadCount.toString();
    }
    const header = this.root.querySelector('.pp-notifications-header');
    if (header) {
      if (unreadCount <= 0)
        header.remove();
      else {
        const countEl = header.querySelector('.pp-notifications-unread-count');
        if (countEl)
          countEl.textContent = `${unreadCount} unread`;
      }
    }
  }

  async getNotificationsTab(): Promise<HTMLElement> {
    console.time('ActivityDashboardWidget.buildNotificationsTab');
    if (this.recentNotifications.length === 0)
      await this.initNotificationData();
    const root = ui.div([], 'power-pack-activity-widget-notifications-tab');
    if (this.recentNotifications.length === 0)
      return ui.divText('No recent notifications.', 'pp-empty-message');

    this.notificationsListRoot = ui.list(this.recentNotifications);
    for (let i = 0; i < this.notificationsListRoot.children.length; i++) {
      const child = this.notificationsListRoot.children[i];
      const item = this.recentNotifications[i];
      (child as HTMLElement).dataset.notificationId = item.id;
      this.openReportInContextPanel(child as HTMLElement);
      if (!item.isRead && !this.markedReadIds.has(item.id)) {
        this.markReadOnClick(child as HTMLElement, item);
      }
      if (item.createdAt) {
        const timestamp = ui.time.shortTimestamp(item.createdAt);
        timestamp.style.top = '5px';
        child.prepend(timestamp);
        const timeChild = child.querySelector('.d4-time');
        if (timeChild)
          timeChild.remove();
      }
    }
    const unreadCount = this.recentNotifications.filter((n) => !n.isRead && !this.markedReadIds.has(n.id)).length;
    if (unreadCount > 0) {
      const header = ui.div([], 'pp-notifications-header');
      const countEl = ui.span([`${unreadCount} unread`], 'pp-notifications-unread-count');
      const separator = ui.span(['·'], 'pp-notifications-separator');
      const markAllLink = ui.link('Mark all as read', async () => {
        await grok.dapi.users.notifications.markAllAsRead();
        header.remove();
        this.root.querySelector('.pp-notification-badge')?.remove();
        this.root.querySelectorAll('.grok-notification-unread').forEach((el) =>
          el.classList.remove('grok-notification-unread'));
      });
      markAllLink.classList.add('pp-mark-all-read');
      header.append(countEl, separator, markAllLink);
      root.appendChild(header);
    }
    root.appendChild(this.notificationsListRoot);
    this.cleanLists();
    console.timeEnd('ActivityDashboardWidget.buildNotificationsTab');
    return root;
  }

  async getActivityTab(): Promise<HTMLElement> {
    console.time('ActivityDashboardWidget.buildActivityTab');
    const recentUserActivityDataSource: DG.ActivityDataSource = grok.dapi.log.activity
      .where({userId: DG.User.current().id, start: this.cutoffDate});
    const recentActivity = await recentUserActivityDataSource.list();
    this.recentUserActivity = (this.removeUnnecessaryEntities(recentActivity
      .filter((a) => a.eventTime?.isAfter(this.cutoffDate))) as DG.LogEvent[])
      .sort((a, b) => b.eventTime?.diff(a.eventTime) ?? 0);

    const root = ui.div([], 'power-pack-activity-widget-activity-tab');
    if (this.recentUserActivity.length === 0)
      return ui.divText('No recent user activity.', 'pp-empty-message');
    this.activityListRoot = ui.list(this.recentUserActivity);
    root.appendChild(this.activityListRoot);
    this.cleanLists();
    console.timeEnd('ActivityDashboardWidget.buildActivityTab');
    return root;
  }

  cleanLists(): void {
    if (this.favoritesListRoot && this.favoritesListRoot.children.length > 0)
      this.cleanList(this.favoritesListRoot);
    if (this.notificationsListRoot && this.notificationsListRoot.children.length > 0)
      this.cleanList(this.notificationsListRoot, false);
    if (this.activityListRoot && this.activityListRoot.children.length > 0)
      this.cleanList(this.activityListRoot);
    if (this.actionRequiredRoot && this.actionRequiredRoot.children.length > 0 && this.actionRequiredRoot.lastElementChild) {
      const list = this.actionRequiredRoot.lastElementChild;
      for (let i = 0; i < list.children.length; i++) {
        const listChild = list.children[i];
        const text = listChild.textContent?.toLowerCase();
        if (text && /you were assigned\s+report\s?#/.test(text) && listChild.querySelector('.d4-markup label')) {
          const label = listChild.querySelector('.d4-markup label')!;
          const reportsText = `${this.reportAmount} ${this.reportAmount && this.reportAmount > 1 ? 'reports' : 'report'}`;
          label.textContent = '';
          const link = ui.link(reportsText, async () => {
            const view = await grok.functions.eval('UsageAnalysis:reportsApp()');
            grok.shell.addView(view);
            setTimeout(() => grok.shell.v = view, 100);
          }, 'Open in Reports');
          label.appendChild(link);
        }
      }
    }
  }

  cleanList(list: HTMLElement, aggregateUnique: boolean = true): HTMLElement {
    const uniqueEvents: Map<string, number> = new Map<string, number>();
    for (let i = 0; i < list.children.length; i++) {
      const child = list.children[i];
      const text = child.textContent;
      if (aggregateUnique && text) {
        if (uniqueEvents.has(text)) {
          uniqueEvents.set(text, uniqueEvents.get(text)! + 1);
          child.remove();
          continue;
        }
        else
          uniqueEvents.set(text, 1);
      }
      const div = (child as HTMLElement).querySelector('div');
      if (div) {
        if (div.parentElement && div.children.length > 0)
          div.parentElement.insertBefore(ui.span(Array.from(div.children)), div);
        div.remove();
      }
      child.classList.add('power-pack-activity-widget-row');
    }
    for (let i = 0; i < list.children.length; i++) {
      const child = list.children[i];
      const text = child.textContent;
      if (!text)
        continue;
      if (uniqueEvents.has(text) && !text.endsWith(' times') && uniqueEvents.get(text)! > 1)
        child.querySelector('span.d4-markup')?.appendChild(ui.span([` ${uniqueEvents.get(text)} times`]));
    }
    return list;
  }

  removeUnnecessaryEntities(list: Array<DG.LogEvent | DG.UserNotification>): Array<DG.LogEvent | DG.UserNotification> {
    return list.filter((item) => {
      const text = item instanceof DG.LogEvent ? item.description?.toLowerCase() : item.text?.toLowerCase();
      return !this.keywordsToIgnore.some((keyword) => text?.includes(keyword));
    });
  }
}
