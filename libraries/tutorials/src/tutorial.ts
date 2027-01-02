import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import $ from 'cash-dom';
import {from, fromEvent, interval, merge, Observable, Subject, Subscription, timer} from 'rxjs';
import {filter, first, map, startWith, switchMap} from 'rxjs/operators';
import {Track} from './track';
import {awardBadge} from './utils/badges-utils';
import {Shortcuts} from './shortcuts';


/** What a step can point a hint at: an element, or a function that resolves one every time the
 * hint repositions. Pass a function whenever the target is rebuilt while the step is up — a ribbon
 * item, a re-rendered toolbar — or the highlight is left behind on the replaced node. */
export type HintTarget = HTMLElement | (() => HTMLElement | null);


/** Thrown by a step of a closed tutorial; the tutorial's run swallows it. */
export class TutorialClosedError extends Error {
  constructor(name: string) {
    super(`Tutorial "${name}" was closed`);
    this.name = 'TutorialClosedError';
  }
}


/** A base class for tutorials */
export abstract class Tutorial extends DG.Widget {
  get type(): string {
    return 'Tutorial';
  }

  abstract get name(): string;
  abstract get description(): string;
  abstract get icon(): string;
  abstract get steps(): number;

  track: Track | null = null;
  prerequisites: TutorialPrerequisites = {};
  demoTable: string = 'demog.csv';
  currentSection: HTMLElement | undefined;
  // manualMode: boolean = false;
  private _t: DG.DataFrame | null = null;

  get t(): DG.DataFrame | null {
    return this._t;
  }

  set t(df: DG.DataFrame | null) {
    this._t = df;
  }

  static readonly APP_PATH = '/apps/Tutorials/Tutorials';
  static readonly APP_TITLE = 'Tutorials';
  static readonly VIEW_CLASS = 'tutorials-view';

  get path(): string {
    const removeSpaces = (s: string) => s.replaceAll(' ', '');
    return `${Tutorial.APP_PATH}/${removeSpaces(this.track!.name)}/${removeSpaces(this.name)}`;
  }

  get url(): string {
    return window.location.origin + this.path;
  }

  private _setViewPath(): void {
    const v = grok.shell.v;
    if (this._t && v instanceof DG.TableView && v.dataFrame?.name === this._t.name)
      v.path = this.path;
  }

  imageUrl: string = '';
  nextLink: HTMLAnchorElement = ui.link('next',
    '',
    'Go to the next tutorial', {
      classes: 'grok-tutorial-next',
      style: {display: 'none'},
    });
  mainHeader: HTMLDivElement = ui.div([], 'tutorials-main-header');
  header: HTMLHeadingElement = ui.h1('');
  headerDiv: HTMLDivElement = ui.divH([], 'tutorials-root-header');
  subheader: HTMLHeadingElement = ui.h3('');
  activity: HTMLDivElement = ui.div([], 'tutorials-root-description');
  status: boolean = false;
  closed: boolean = false;
  private currentRun: Promise<void> | null = null;
  completed: boolean = false;
  activeHints: HTMLElement[] = [];
  progressDiv: HTMLDivElement = ui.divV([], 'tutorials-root-progress');
  progress: HTMLProgressElement = ui.element('progress');
  progressSteps: HTMLDivElement = ui.divText('');
  private barTitle: HTMLDivElement = ui.divText('', 'tutorials-bar-title');
  private barSection: HTMLDivElement = ui.divText('', 'tutorials-bar-section');
  private barRing: HTMLDivElement = ui.div([], 'tutorials-bar-ring');
  private barCount: HTMLSpanElement = ui.span([], 'tutorials-bar-count');
  private barInstruction: HTMLElement = ui.element('b');
  private barDescription: HTMLElement = ui.div([], 'tutorials-root-description');
  private barStep: HTMLDivElement = ui.divV([this.barInstruction, this.barDescription],
    'tutorials-bar-step grok-tutorial-step-description');
  private allStepsIcon: HTMLElement = ui.iconFAB('list', () => this.showAllSteps(!this.allStepsShown), 'All steps');
  private barActions: HTMLDivElement = ui.divH([this._closeButton()]);
  private bar: HTMLDivElement = ui.div(ui.div([
    ui.divV([
      ui.divH([this.barTitle, ui.iconFAB('link', () => this._copyLink(), 'Copy the tutorial link')]),
      this.barSection,
      ui.divH([this.barRing, this.barCount, this.allStepsIcon]),
    ], 'tutorials-bar-meta'),
    this.barStep,
    this.barActions,
  ], 'tutorials-bar-row'), 'tutorials-bar');
  private appPane: HTMLElement | null = null;

  static DATA_STORAGE_KEY: string = 'tutorials';
  static SKIP_DELAY_MS: number = 30000;
  // docked once: docking the bar again to fit a step takes the keyboard focus from the view
  private static readonly BAR_HEIGHT: number = 90;
  private static readonly STEPS_WIDTH: number = 260;
  static SERVICES: {[service: string]: string} = {
    'jupyter': 'Jupyter',
    'grokCompute': 'GrokCompute',
    'grokConnect': 'Grok Connect',
    'h2o': 'H2O',
  };

  async updateStatus(): Promise<void> {
    const info = await grok.userSettings.getValue(Tutorial.DATA_STORAGE_KEY, this.name);
    let neededStatus = info;
    if (info !== null && info !== undefined) {
      try {
        const parsedInfo = JSON.parse(info);
        neededStatus = parsedInfo.isCompleted;
      } catch {

      } finally {
        this.status = !!neededStatus;
      }
    }
  }

  constructor() {
    super(ui.div([], 'tutorials-track'));
    this.updateStatus();
    this.progress.max = 0;
    this.progress.value = 0;
    this.mainHeader.append(this.headerDiv, this.progressDiv);
    this.root.append(this.mainHeader);
    this.root.append(this.subheader);
    this.root.append(this.activity);
    this.root.append(this.nextLink);
  }

  protected abstract _run(): Promise<void>;

  updateProgress(track: any) {
    const trackRoot = $(Tutorial.views().map((v) => v.root)).find(`.tutorials-track[data-name ='${track?.name}']`);
    const root = trackRoot.find(`.tutorials-card[data-name='${this.name}']`);
    root.find('.tutorials-card-status').show();
    root.attr('data-status', 'done');
    root.find('.tutorials-card-title').css('color', 'var(--grey-4)');
    root.find('.tutorials-card-description').css('color', 'var(--grey-4)');
    root.find('.ui-image').css('mix-blend-mode', 'luminosity').css('opacity', '0.7');
    trackRoot
      .find('progress')
      .prop('value', (100/track.tutorials.length*(track.completed)).toFixed());
    const progressNodes = trackRoot.children('.tutorials-track-details').children();
    progressNodes.first().text(trackRoot.find('progress').prop('value')+'% complete');
    progressNodes.last().text(String(track.completed+' / '+track.tutorials.length));
  }

  showToolbox(): void {
    grok.shell.windows.showToolbox = false;
    grok.shell.windows.showToolbox = true;
  }

  showBrowse(): void {
    grok.shell.windows.showBrowse = false;
    grok.shell.windows.showBrowse = true;
  }

  /** Shared by the copies of the library that the packages bundle. */
  private static get active(): Tutorial | null {return (window as any).grokActiveTutorial ?? null;}
  private static set active(t: Tutorial | null) {(window as any).grokActiveTutorial = t;}

  static closeActive(): void {
    const t = Tutorial.active;
    if (t != null && (t.appPane != null || t.root.isConnected || (t.currentRun != null && !t.closed)))
      t.close();
  }

  async start(): Promise<void> {
    if (Tutorial.active !== this)
      Tutorial.closeActive();
    Tutorial.active = this;
    while (this.currentRun != null) {
      this.closed = true;
      this.onClose.next();
      this._closeAll();
      await this.currentRun.catch(() => {});
      this.clearRoot();
    }
    const run: Promise<void> = this._start().finally(() => {
      if (this.currentRun === run)
        this.currentRun = null;
    });
    this.currentRun = run;
    await run;
  }

  private async _start(): Promise<void> {
    this.closed = false;
    this._addHeader();

    const tutorials = this.track?.tutorials;
    if (!tutorials) {
      console.error('The launched tutorial is not bound to any track.');
      return;
    }

    this._enterBarMode();
    if (this.prerequisites.packages && Array.isArray(this.prerequisites.packages) &&
      this.prerequisites.packages.length > 0) {
      const missingPackages = this.prerequisites.packages.filter((p) => DG.Func.find({package: p}).length === 0);
      if (missingPackages.length) {
        grok.shell.error(`Please install package${missingPackages.length === 1 ? '' : 's'} ${
          missingPackages.join(', ')} to start the tutorial`);
        this.close();
        return;
      }
    }

    // a tutorial of another package is in the track as its substitute
    const id = tutorials.findIndex((t) => t.name === this.name);
    try {
      const required = Object.keys(Tutorial.SERVICES)
        .filter((s) => this.prerequisites[s as keyof TutorialPrerequisites] === true);
      if (required.length > 0) {
        const services = await grok.dapi.admin.getServiceInfos();
        for (const service of required) {
          if (this.closed || !await this.checkService(Tutorial.SERVICES[service], services))
            return;
        }
      }

      if (this.demoTable) {
        const table = await grok.data.getDemoTable(this.demoTable);
        if (this.closed)
          return;
        this._t = table;
        grok.shell.addTableView(table);
        this._setViewPath();
      }

      await this._run();
      await this._cleanup();
    } catch (error) {
      // a closed tutorial ends here: its steps throw TutorialClosedError
      if (!this.closed) {
        this.showFailure(error);
        return;
      }
    }

    if (this.closed) {
      // the body may have opened its table after the close
      this._closeTable();
      return;
    }

    this.endSection();

    this.title('Congratulations!');
    let desc = 'You have successfully completed this tutorial';
    const badge = awardBadge(this.name);
    if (badge)
      desc += `<br>and earned a badge ${badge.icon}!`;
    this.describe(desc);

    this.completed = true;
    this.progress.value = this.steps;
    this._showProgress();
    const dataToSave = JSON.stringify({date: new Date().toUTCString(), isCompleted: true});
    grok.userSettings.add(Tutorial.DATA_STORAGE_KEY, this.name, dataToSave);
    grok.events.fireCustomEvent('tutorial-completed', {tutorial: this.name, track: this.track?.name});
    const statusMap = await this.track?.updateStatus();
    if (this.closed)
      return;

    this.barInstruction.innerHTML = desc.replace('<br>', ' ');
    this.barDescription.textContent = '';
    const finish = (this.appPane ? this.barDescription : this.root);
    if (statusMap && Object.values(statusMap).every((v) => v)) {
      finish.append(ui.divH([
        ui.divText(this.track?.name + ' is complete!'),
        ui.bigButton('Complete', ()=>{
          this.updateProgress(this.track);
          this._exitBarMode();
          this._closeAll();
          this.clearRoot();
          Tutorial.showView();
        }),
      ], {style: {alignItems: 'center'}}));
    } else if (statusMap) {
      // Find the first uncompleted tutorial in the track. Give preference to the first tutorial
      // after the current one, if there are uncompleted tutorials both before and after it.
      let nextId: number | null = null;
      for (const [tutorialId, completed] of Object.entries(statusMap)) {
        const numId = +tutorialId;
        if (!completed) {
          if (nextId === null)
            nextId = numId;
          else {
            if (nextId < id && id < numId) {
              nextId = numId;
              break;
            }
          }
        }
      }
      if (nextId === null) {
        console.error('Corrupted status map.');
        nextId = id + 1;
      }
      const nextTutorial = tutorials[nextId];
      finish.append(ui.divH([
        ui.divText(`Next "${nextTutorial.name}"`),
        ui.bigButton('Start', () => {
          this.updateProgress(this.track);
          nextTutorial.appPane = this._leaveBar();
          this.clearRoot();
          nextTutorial.appPane?.replaceChildren(nextTutorial.root);
          nextTutorial.clearRoot();
          nextTutorial.start();
        }),
        ui.button('Cancel', () => {
          this.updateProgress(this.track);
          this._exitBarMode();
          this._closeAll();
          this.clearRoot();
          Tutorial.showView();
        }),
      ], {style: {alignItems: 'center'}}));
    }
  }

  async checkService(name: string, services?: DG.ServiceInfo[]): Promise<boolean> {
    if (!services)
      services = await grok.dapi.admin.getServiceInfos();
    const service = services.find((si) => si.name === name);
    const serviceAvailable = service == null ? false : service.enabled && service.status === 'Running';
    if (!serviceAvailable) {
      grok.shell.error(`Service "${name}" not available. Please try running this tutorial later`);
      this.close();
    }
    return serviceAvailable;
  }

  close(): void {
    if (this.completed)
      this.updateProgress(this.track);
    this._exitBarMode();
    this.clearRoot();
    this.closed = true;
    this.onClose.next();
    this._closeAll();
    Tutorial.showView();
  }

  /** Brings the Tutorials view forward, if it is open. */
  static showView(): void {
    const view = Tutorial.views()[0];
    if (view)
      grok.shell.v = view;
  }

  /** The open Tutorials views; a view not shown is out of the document. */
  private static views(): DG.ViewBase[] {
    return Array.from(grok.shell.views).filter((v) => v.root.classList.contains(Tutorial.VIEW_CLASS));
  }

  _addHeader(): void {
    this.progressDiv.append(this.progress);
    this.progress.max = this.steps;
    for (const el of [this.progress, this.barRing]) {
      el.setAttribute('role', 'progressbar');
      el.setAttribute('aria-label', 'Tutorial progress');
    }
    this._showProgress();

    this.progressSteps = ui.divText(`Step: ${this.currentStep} of ${this.steps}`);
    this.progressDiv.append(this.progressSteps);

    // const manualMode = ui.button(ui.iconFA('forward'), () => {
    //   this.manualMode = !this.manualMode;
    //   $(manualMode.firstChild).toggleClass('fal fas');
    // }, 'Self-paced mode');
    // if (this.manualMode)
    //   $(manualMode.firstChild).toggleClass('fal fas');
    const closeTutorial = this._closeButton();

    // manualMode.style.minWidth = '30px';
    closeTutorial.style.minWidth = '30px';
    this.header.textContent = this.barTitle.textContent = this.name;
    this.headerDiv.append(ui.divH([this.header, ui.button(ui.iconFA('link'), () => this._copyLink(),
      'Copy the tutorial link')], {style: {alignItems: 'center'}}));
    // this.headerDiv.append(ui.div([manualMode, closeTutorial]));
    this.headerDiv.append(closeTutorial);
  }

  private _closeButton(): HTMLButtonElement {
    return ui.button(ui.iconFA('times-circle'), () => this.close(), 'Close');
  }

  private _copyLink(): void {
    navigator.clipboard.writeText(this.url);
    grok.shell.info('Link copied to clipboard');
  }

  /** A tutorial runs in the bar when its root is in a `.tutorials-root` pane (docked or not), which
   * then shows all its steps on demand. */
  private _enterBarMode(): void {
    const dm = grok.shell.dockManager;
    if (this.appPane == null) {
      this.appPane = this.root.closest<HTMLElement>('.tutorials-root');
      if (this.appPane == null)
        return;
      if (dm.findNode(this.appPane) != null)
        dm.close(this.appPane);
    }
    this.mainHeader.remove();
    if (dm.findNode(this.bar) == null)
      dm.dock(this.bar, DG.DOCK_TYPE.TOP, null, Tutorial.APP_TITLE, Tutorial.BAR_HEIGHT / dm.element.clientHeight);
  }

  private _leaveBar(): HTMLElement | null {
    const pane = this.appPane;
    if (pane == null)
      return null;
    this.appPane = null;
    grok.shell.dockManager.close(this.bar);
    this.root.prepend(this.mainHeader);
    return pane;
  }

  private _exitBarMode(): void {
    // without a bar the steps themselves may be docked
    grok.shell.dockManager.close(this.appPane ?? this.root);
    this._leaveBar();
  }

  private get allStepsShown(): boolean {
    return this.appPane != null && grok.shell.dockManager.findNode(this.appPane) != null;
  }

  /** Shows or hides all steps while the tutorial runs in the bar. */
  showAllSteps(show: boolean): void {
    const pane = this.appPane;
    if (pane == null || show === this.allStepsShown)
      return;
    const dm = grok.shell.dockManager;
    if (!show) {
      dm.close(pane);
      return;
    }
    // docked next to the bar's sibling, the pane goes under the bar
    const bar = dm.findNode(this.bar)!;
    const rest = Array.from(bar.parent.children).find((n) => !n.container.containerElement.contains(this.bar))!;
    dm.dock(pane, DG.DOCK_TYPE.LEFT, rest, Tutorial.APP_TITLE, Tutorial.STEPS_WIDTH / dm.element.clientWidth);
    this.root.querySelector('[aria-current="step"]')?.scrollIntoView({block: 'nearest'});
  }

  title(text: string, startSection: boolean = false): void {
    this.barSection.textContent = text;
    const h3 = ui.h3(text);
    if (this.currentSection) {
      if (startSection) {
        this.endSection();
        this.currentSection = ui.div(ui.divH([h3], 'tutorials-section-header'));
        this.activity.append(this.currentSection);
      } else
        this.currentSection.append(h3);
    } else if (startSection) {
      this.currentSection = ui.div(ui.divH([h3], 'tutorials-section-header'));
      this.activity.append(this.currentSection);
    } else
      this.activity.append(h3);
  }

  private renderShortcuts(): void {
    for (const root of [this.root, this.bar])
      Shortcuts.render(root, () => this.renderShortcuts());
  }

  describe(text: string): void {
    const div = ui.div();
    div.innerHTML = text;
    if (this.currentSection)
      this.currentSection.append(div);
    else
      this.activity.append(div);
    this.renderShortcuts();
    div.scrollIntoView();
  }

  endSection() {
    if (!this.currentSection) return;
    this.currentSection.classList.add('tutorials-done-section');
    const chevron = ui.iconFA('chevron-left');
    chevron.classList.add('tutorials-chevron');
    const s = this.currentSection;
    s.children[0].append(chevron);
    $(chevron).on('click', () => {
      $(chevron).toggleClass('tutorials-chevron-expanded');
      $(s).toggleClass('tutorials-done-section tutorials-done-section-expanded');
    });
    this.currentSection = undefined;
  }

  _placeHints(hint: HintTarget | HintTarget[]) {
    for (const h of Array.isArray(hint) ? hint : [hint]) {
      if (h == null)
        continue;
      // a function target lets the blob follow a rebuilt element (a ribbon item), instead of being
      // left on the node that was replaced
      this.activeHints.push(ui.hints.addHintIndicator(h, false));
    }
  }

  _setHintVisibility(hints: HTMLElement[], visibility: boolean) {
    hints.forEach((hint) => {
      if (hint != null)
        hint.style.visibility = visibility ? 'visible' : 'hidden';
    });
  }

  _removeHints(hint: HTMLElement | HTMLElement[]) {
    if (hint instanceof HTMLElement)
      ui.hints.remove(hint);
    else if (Array.isArray(hint)) {
      hint.forEach((h) => {
        if (h != null)
          ui.hints.remove(h);
      });
    }
  }

  /** Shows a step and waits for it. Throws TutorialClosedError once the tutorial is closed, so release in a
   * `finally` what the body holds across a step. */
  async action(instructions: string, completed: Observable<any> | Promise<void>,
    hint: HintTarget | HintTarget[] | null = null, description: string = '',
    skip?: (() => unknown) | null): Promise<void> {
    if (this.closed)
      throw new TutorialClosedError(this.name);

    this._setViewPath();
    this.activeHints.length = 0;
    if (hint != null)
      this._placeHints(hint);

    const view = grok.shell.v;
    const hints = Array.from(document.getElementsByClassName('ui-hint-blob')) as HTMLElement[];
    const sub = grok.events.onCurrentViewChanged.subscribe(() => {
      if (hint)
        this._setHintVisibility(hints, grok.shell.v === view);
    });

    const instructionDiv = ui.divText(instructions, 'grok-tutorial-entry-instruction');
    const descriptionDiv = ui.divText('', {classes: 'grok-tutorial-step-description', style: {
      margin: '0px 0px 0px 15px',
    }});
    const chevron = ui.iconFA('chevron-left');
    chevron.classList.add('tutorials-chevron');
    const instructionIndicator = ui.div([], 'grok-tutorial-entry-indicator');
    const entry = ui.divH([
      instructionIndicator,
      instructionDiv,
    ], 'grok-tutorial-entry');
    const step = this.currentStep;
    entry.setAttribute('role', 'checkbox');
    entry.setAttribute('aria-label', instructions);
    entry.setAttribute('aria-checked', 'false');
    entry.setAttribute('aria-current', 'step');
    entry.dataset.step = `${step}`;
    descriptionDiv.innerHTML = description;
    this.barInstruction.textContent = instructions;
    this.barDescription.innerHTML = description;

    if (this.currentSection) {
      this.currentSection.append(entry);
      this.currentSection.append(descriptionDiv);
    } else {
      this.activity.append(entry);
      this.activity.append(descriptionDiv);
    }
    this.renderShortcuts();
    if (this.appPane)
      $(descriptionDiv).hide();
    (this.appPane ? entry : descriptionDiv).scrollIntoView();

    const skipped = new Subject<void>();
    let stepDone = false;
    let skipTimer: ReturnType<typeof setTimeout> | undefined;
    const showSkipLater = () => {
      if (!stepDone) {
        skipTimer = setTimeout(() => this.appPane ? this.barActions.prepend(skipIcon!) : entry.append(skipIcon!),
          Tutorial.SKIP_DELAY_MS);
      }
    };
    const skipIcon = skip === null ? null : ui.iconFAB('step-forward', async () => {
      skipIcon!.remove();
      try {
        await skip?.();
        if (!skip || Tutorial.apiSkips.has(skip)) {
          skipped.next();
          return;
        }
      } catch (e) {
        console.error('Tutorial step could not be performed on skip', this.name, e);
      }
      showSkipLater();
    }, 'Stuck? Click to skip this step');
    if (skipIcon)
      showSkipLater();

    const succeeded = await this.firstEvent(merge(completed instanceof Promise ? from(completed) : completed, skipped));
    stepDone = true;
    clearTimeout(skipTimer);
    skipIcon?.remove();
    if (this.closed) {
      sub.unsubscribe();
      throw new TutorialClosedError(this.name);
    }

    entry.removeAttribute('aria-current');
    if (succeeded) {
      instructionDiv.classList.add('grok-tutorial-entry-success');
      instructionIndicator.classList.add('grok-tutorial-entry-indicator-success');
      entry.setAttribute('aria-checked', 'true');
      grok.events.fireCustomEvent('tutorial-step-completed',
        {tutorial: this.name, step: step, instruction: instructions});
    } else
      entry.setAttribute('aria-invalid', 'true');

    if (hint != null)
      this._removeHints(this.activeHints);
    sub.unsubscribe();
    if (!succeeded)
      throw new Error(`Step "${instructions}" could not complete`);

    // if (this.manualMode && manual !== false) {
    //   const nextStepIcon = ui.iconFA('forward', undefined, 'Next step');
    //   nextStepIcon.className = 'grok-icon fas fa-forward tutorials-next-step';
    //   entry.append(nextStepIcon);
    //   await this.firstEvent(fromEvent(nextStepIcon, 'click'));
    //   nextStepIcon.remove();
    // }

    $(descriptionDiv).hide();
    if (description.length != 0)
      entry.append(chevron);

    $(chevron).on('click', () => {
      $(chevron).toggleClass('tutorials-chevron-expanded');
      $(descriptionDiv).toggle();
    });
    ui.tooltip.bind(entry, () => descriptionDiv.innerHTML);

    this.progress.value++;
    this.progressSteps.innerHTML = '';
    this.progressSteps.append(`Step: ${this.currentStep} of ${this.steps}`);
    this._showProgress();
  }

  private get currentStep(): number {
    return Math.min(this.progress.value + 1, this.steps);
  }

  _showProgress(): void {
    const done = Math.min(this.progress.value, this.steps);
    for (const el of [this.progress, this.barRing]) {
      el.setAttribute('aria-valuenow', `${done}`);
      el.setAttribute('aria-valuemax', `${this.steps}`);
    }
    this.barRing.style.setProperty('--tutorials-progress', `${100 * done / this.steps}%`);
    this.barRing.classList.toggle('tutorials-bar-ring-done', this.completed);
    this.barCount.textContent = `${this.completed ? '' : 'Step '}${this.currentStep}/${this.steps}`;
  }

  clearRoot(): void {
    this.completed = false;
    this.progress.value = 0;
    this._showProgress();
    this.barSection.textContent = this.barInstruction.textContent = this.barDescription.textContent = '';
    $(this.headerDiv).empty();
    $(this.progressDiv).empty();
    $(this.root).children().not(this.mainHeader).empty();
    this.currentSection = undefined;
  }

  private showFailure(error: any): void {
    const details = `Tutorial "${this.name}" failed at step ${this.currentStep}: ${error?.stack ?? error}`;
    const restart = ui.bigButton('Restart', () => {
      this._closeAll();
      this.clearRoot();
      this.start();
    });
    const copy = ui.button([ui.iconFA('copy'), 'Copy details'], () => navigator.clipboard.writeText(details));
    const title = ui.element('b');
    title.textContent = 'This tutorial can\'t continue';
    (this.currentSection ?? this.activity).append(ui.divV([
      title,
      ui.divText('Something went wrong. Restart to try again, or copy the details for support.'),
      ui.divH([restart, copy]),
    ], 'tutorials-failure'));
    this.showAllSteps(true);
    this.root.querySelector('.tutorials-failure')?.scrollIntoView({block: 'nearest'});
  }

  /** Resolves true when the step's event came, false when its stream failed (the step could not
   * complete, and is shown so), and does not settle as a success when the tutorial is closed. */
  firstEvent(eventStream: Observable<any>): Promise<boolean> {
    return new Promise<boolean>((resolve, reject) => {
      const closeSub = this.onClose.subscribe(() => {
        eventSub?.unsubscribe();
        closeSub.unsubscribe();
        this._removeHints(this.activeHints);
        // eslint-disable-next-line
        reject();
      });
      const eventSub: Subscription = eventStream.pipe(first()).subscribe({
        next: () => (closeSub.unsubscribe(), resolve(true)),
        error: (e) => (console.error('Tutorial step could not complete', this.name, e), closeSub.unsubscribe(),
        resolve(false)),
      });
    }).catch((_) => (console.log('Closing tutorial', this.name), false));
  }

  /** Removes what the tutorial created on the server; runs when the tutorial finishes and when it is closed. */
  protected async cleanup(): Promise<void> {}

  /** Closes all visual components that were added when working on tutorial, e.g., table views. */
  _closeAll(): void {
    this._cleanup();
    this._closeTable();
  }

  /** What is left on the server is no reason to fail the tutorial. */
  private async _cleanup(): Promise<void> {
    try {
      await this.cleanup();
    } catch (e) {
      console.error('Tutorial cleanup failed', this.name, e);
    }
  }

  private _closeTable(): void {
    // TODO: Take into account dialogs and other views
    if (this.t)
      grok.shell.closeTable(this.t);
  }

  _onClose: Subject<void> = new Subject();
  get onClose() {return this._onClose;}

  private getElement(element: HTMLElement, selector: string,
    filter: ((idx: number, el: Element) => boolean) | null = null): EleLoose | null {
    const nodes = $(element).find(selector);
    return (filter ? nodes.filter(filter) : nodes)[0] ?? null;
  }

  /** Polls [get] every 100 ms until it returns something, for up to [timeoutMs]; null when it never
   * does. Steps wait on this for a control the platform builds a moment after its host appears —
   * they used to be preceded by a fixed sleep for it, or to give up and skip themselves, which
   * shifts every step number after them. */
  static async waitFor<T>(get: () => T | null | undefined, timeoutMs = 10000): Promise<T | null> {
    for (let waited = 0; waited < timeoutMs; waited += 100) {
      const found = get();
      if (found != null)
        return found;
      await new Promise((resolve) => setTimeout(resolve, 100));
    }
    return null;
  }

  static setInputValue(editor: HTMLInputElement | HTMLSelectElement, value: string): void {
    editor.value = value;
    editor.dispatchEvent(new Event('input', {bubbles: true}));
    editor.dispatchEvent(new Event('change', {bubbles: true}));
  }

  private awaitElement(element: HTMLElement, selector: string,
    filter: ((idx: number, el: Element) => boolean) | null = null, timeoutMs = 10000): Promise<EleLoose | null> {
    return Tutorial.waitFor(() => this.getElement(element, selector, filter), timeoutMs);
  }

  protected get menuRoot(): HTMLElement {
    return grok.shell.v.ribbonMenu.root;
  }

  private static apiSkips = new WeakSet<() => unknown>();

  static apiSkip(perform: () => unknown): () => unknown {
    Tutorial.apiSkips.add(perform);
    return perform;
  }

  static setCodeEditorText(root: HTMLElement, text: string): void {
    const cm5 = ($(root).find('.CodeMirror')[0] as any)?.CodeMirror;
    if (cm5 != null) {
      cm5.setValue(text);
      return;
    }
    const view = Tutorial.codeMirrorView(root);
    view?.dispatch({changes: {from: 0, to: view.state.doc.length, insert: text}});
  }

  static codeMirrorView(root: HTMLElement): any {
    const content: any = root.querySelector('.cm-content');
    const link = content?.cmTile ?? content?.cmView;
    return link?.view ?? link?.rootView?.view ?? null;
  }

  static clickCell(grid: DG.Grid, column: string, row: number): void {
    const cell = grid.cell(column, row).bounds;
    const rect = grid.overlay.getBoundingClientRect();
    const init = {bubbles: true, clientX: rect.left + cell.midX, clientY: rect.top + cell.midY};
    for (const type of ['mousedown', 'mouseup', 'click'])
      grid.overlay.dispatchEvent(new MouseEvent(type, init));
  }

  static async runContextMenu(target: HTMLElement, label: string): Promise<void> {
    const rect = target.getBoundingClientRect();
    target.dispatchEvent(new MouseEvent('contextmenu', {bubbles: true, cancelable: true, button: 2,
      clientX: rect.left + rect.width / 2, clientY: rect.top + rect.height / 2}));
    const item = await Tutorial.waitFor(() => $('.d4-menu-popup').last().find('.d4-menu-item-label')
      .filter((_, el) => el.textContent?.trim().toLowerCase() === label.toLowerCase())
      .closest('.d4-menu-item')[0] ?? null);
    item!.click();
  }

  protected getMenuItem(name: string, horizontalMenu?: boolean): HTMLElement | null {
    return this.getElement(this.menuRoot, `div.d4-menu-item.d4-menu-group${horizontalMenu ? '.d4-menu-item-horz' : ''}`,
      (idx, el) => Array.from(el.children).some((c) => c.textContent?.toLowerCase() === name.toLowerCase()));
  }

  protected getSidebarHints(paneName: string, commandName: string): HTMLElement[] {
    const pane = grok.shell.sidebar.getPane(paneName);
    const command = this.getElement(pane.content, `div.d4-toggle-button[data-view=${commandName}]`) ??
      this.getElement(pane.content, 'div.d4-toggle-button',
        (idx, el) => el.textContent?.toLowerCase() === commandName.toLowerCase())!;
    return [pane.header, command];
  }

  /** Prompts the user to open a viewer of the specified type and returns it. */
  protected async openPlot(name: string, check: (viewer: DG.Viewer) => boolean,
    description: string = ''): Promise<DG.Viewer> {
    // TODO: Expand toolbox / accordion API coverage
    const getViewerIcon = (el: HTMLElement) => {
      const selector = name == 'filters' ? 'i.fa-filter' : `i.svg-${name.replace(' ', '-')}`;
      return this.getElement(el, selector);
    };
    const view = grok.shell.v as DG.View;
    let viewer: DG.Viewer;

    await this.action(`Open ${name}`,
      grok.events.onViewerAdded.pipe(filter((data: DG.EventData) => {
        const found = check(data.args.viewer);
        if (found)
          viewer = data.args.viewer;

        return found;
      })),
      view.type === 'TableView' ? getViewerIcon((<DG.TableView>view).toolboxPage.accordion.root) : null,
      description,
      () => grok.shell.tv.addViewer(Object.values(DG.VIEWER).find((v) => v.toLowerCase() === name) ?? name),
    );

    return viewer!;
  }

  /** Prompts the user to put the specified value into a dialog input. */
  protected async dlgInputAction(dlg: DG.Dialog, instructions: string, caption: string,
    value: string, description: string = '', historyHint: boolean = false, count: number = 0): Promise<void> {
    // a dialog builds its inputs a moment after it opens; callers used to sleep for this
    const inp = await Tutorial.waitFor(() =>
      dlg.inputs.filter((input: DG.InputBase) => input.caption.toLowerCase() == caption.toLowerCase())[count]);
    if (inp == null) {
      console.error('Tutorial step skipped: no dialog input', this.name, caption, count);
      return;
    }
    await this.action(instructions,
      new Observable((subscriber: any) => {
        if (inp.stringValue === value) subscriber.next(inp.stringValue);
        const sub = inp.onChanged.subscribe(() => {
          if (inp.stringValue === value) subscriber.next(inp.stringValue);
        });
        sub.add(dlg.onClose.subscribe(() => subscriber.error(new Error(`Dialog "${dlg.title}" was closed too early`))));
        return sub;
      }),
      historyHint ? this.getElement(dlg.root, 'i.fa-history.d4-command-bar-icon') : inp.root,
      description,
      () => {inp.stringValue = value;},
    );
  }

  /** A helper method to access text inputs in a view. */
  protected async textInpAction(root: HTMLElement, instructions: string,
    caption: string, value: string, description: string = ''): Promise<void> {
    const inputRoot = await this.awaitElement(root, 'div.ui-input-root', (idx, inp) =>
      $(inp).find('label.ui-label.ui-input-label')[0]?.textContent?.toLowerCase() === caption.toLowerCase());
    if (inputRoot == null) {
      console.error('Tutorial step skipped: no text input', this.name, caption);
      return;
    }
    const input = this.getElement(inputRoot, 'input.ui-input-editor') as HTMLInputElement;
    const source = fromEvent(input, 'input').pipe(startWith(null), map((_) => input.value),
      filter((val) => val === value));
    await this.action(instructions, source, inputRoot, description, () => Tutorial.setInputValue(input, value));
  }

  /** A helper method to access choice inputs in a view. */
  protected async choiceInputAction(root: HTMLElement, instructions: string,
    caption: string, value: string, description: string = '') {
    const inputRoot = await this.awaitElement(root, 'div.ui-input-root', (idx, inp) =>
      $(inp).find('.ui-input-label span')[0]?.innerText === caption && $(inp).find('select').length > 0);
    const select = inputRoot == null ? null : this.getElement(inputRoot, 'select') as HTMLSelectElement;
    if (select == null) {
      console.error('Tutorial step skipped: no choice input', this.name, caption);
      return;
    }
    const source = fromEvent(select, 'change');
    await this.action(instructions, select.value === value ?
      new Promise<void>((resolve) => resolve()) :
      source.pipe(map((_) => select.value), filter((v: string) => v === value)),
    inputRoot, description, () => Tutorial.setInputValue(select, value));
  };

  private async prepareColumnInpAction(root: HTMLElement, instructions: string, caption: string, columnName: string,
    description: string, inputSelector: string, valueSelector: string, intervalPeriod: number = 1000): Promise<void> {
    const columnInput = await this.awaitElement(root, inputSelector, (idx, inp) =>
      this.getElement(inp as HTMLElement, 'label.ui-label.ui-input-label')?.textContent === caption);
    if (columnInput == null) {
      console.error('Tutorial step skipped: no column input', this.name, caption);
      return;
    }
    const source = timer(0, intervalPeriod).pipe(
      map((_) => this.getElement(columnInput, valueSelector)?.textContent),
      filter((value) => value === columnName));
    return this.action(instructions, source, columnInput, description);
  }

  /** Prompts the user to choose a particular column in a column input with the specified caption. */
  protected async columnInpAction(root: HTMLElement, instructions: string,
    caption: string, columnName: string, description: string = '') {
    return this.prepareColumnInpAction(root, instructions, caption, columnName, description,
      'div.ui-input-root.ui-input-column', 'div.d4-column-selector-column');
  };

  /** Prompts the user to choose particular columns in a column input with the specified caption.
   * Column names should be given in the following format: `(3) AGE, HEIGHT, WEIGHT`. */
  protected async columnsInpAction(root: HTMLElement, instructions: string,
    caption: string, columnNames: string, description: string = '') {
    return this.prepareColumnInpAction(root, instructions, caption, columnNames, description,
      'div.ui-input-root.ui-input-columns', 'div.ui-input-editor > div.ui-input-column-names');
  };

  protected async buttonClickAction(root: HTMLElement, instructions: string,
    caption: string, description: string = '') {
    const btn = await this.awaitElement(root, 'button.ui-btn',
      (idx, btn) => btn.textContent?.toLowerCase() === caption.toLowerCase());
    if (btn == null) {
      console.error('Tutorial step skipped: no button', this.name, caption);
      return;
    }
    const source = fromEvent(btn, 'click');
    await this.action(instructions, source, btn, description, () => btn.click());
  };

  /** Emits when the dialog closes after OK; fails when it is closed any other way: the next steps need its result. */
  protected static dialogConfirmed(dialog: DG.Dialog): Observable<void> {
    return new Observable<void>((subscriber) => {
      let confirmed = false;
      const sub = dialog.onBeforeOK.subscribe(() => confirmed = true);
      // still open after that: the dialog did not accept it
      sub.add(dialog.onAfterOK.subscribe(() => setTimeout(() => confirmed = false)));
      sub.add(dialog.onClose.subscribe(() => confirmed ? subscriber.next() :
        subscriber.error(new Error(`Dialog "${dialog.title}" was closed without OK`))));
      return sub;
    });
  }

  protected async dialogOkAction(dialog: DG.Dialog, instructions: string = 'Click "OK"',
    description: string = ''): Promise<void> {
    await this.action(instructions, Tutorial.dialogConfirmed(dialog), dialog.getButton('OK'), description,
      () => dialog.getButton('OK').click());
  }

  /** Prompts the user to open a view of the specified type, waits for it to open and returns it. */
  protected async openViewByType(instructions: string, type: string,
    hint: HintTarget | HintTarget[] | null = null, description: string = '',
    skip?: () => unknown): Promise<DG.View> {
    let view: DG.View;

    // If the view was opened earlier, we find it and wait until it becomes current.
    for (const v of grok.shell.views) {
      if (v.type === type)
        view = v;
    }
    if (grok.shell.v?.type === type)
      view = grok.shell.v as DG.View;

    await this.action(instructions, view! == null ?
      grok.events.onViewAdded.pipe(filter((v) => {
        if (v.type === type) {
          view = v;
          return true;
        }
        return false;
      })) : grok.shell.v?.type === type ?
        new Promise<void>((resolve, _) => resolve()) :
        grok.events.onCurrentViewChanged.pipe(filter((_) => {
          if (grok.shell.v?.type !== type)
            return false;
          view = grok.shell.v as DG.View;
          return true;
        })),
    hint, description, skip ?? (view! == null ? null : () => {grok.shell.v = view;}));

    return view!;
  }

  /** Prompts the user to open a dialog with the specified title, waits for it to open and returns it. */
  protected async openDialog(instructions: string, title: string,
    hint: HintTarget | HintTarget[] | null = null, description: string = '',
    skip?: () => unknown): Promise<DG.Dialog> {
    let dialog: DG.Dialog;

    await this.action(instructions, grok.events.onDialogShown.pipe(filter((dlg) => {
      if (dlg.title === title) {
        dialog = dlg;
        return true;
      }
      return false;
    })), hint, description, skip ?? null);

    return dialog!;
  }

  /** Prompts the user to open the "Add New Column" dialog, waits for it to open and returns it. */
  protected async openAddNCDialog(instructions: string = 'Open the "Add New Column" dialog',
    description: string = ''): Promise<DG.Dialog> {
    const addNCIcon = $('div.d4-ribbon-item').has('i.svg-add-new-column')[0];
    return await this.openDialog(instructions, 'Add New Column', addNCIcon, description,
      () => $(addNCIcon).find('i.svg-add-new-column')[0]!.click());
  }

  /** Prompts the user to select a menu item in the context menu. */
  protected async contextMenuAction(instructions: string, label: string,
    hint: HintTarget | HintTarget[] | null = null, description: string = '',
    skip?: HTMLElement | (() => unknown)): Promise<void> {
    const commandClick = grok.events.onContextMenu.pipe(switchMap((data) => data.args.menu.onContextMenuItemClick),
      filter((mi) => (new DG.Menu(mi)).toString().toLowerCase() === label.toLowerCase()));
    await this.action(instructions, commandClick, hint, description, skip instanceof HTMLElement ?
      () => Tutorial.runContextMenu(skip, label) : skip && Tutorial.apiSkip(skip));
  }
}

type EleLoose = HTMLElement & Element & Node;

export interface TutorialPrerequisites {
  packages?: string[],
  jupyter?: boolean,
  grokCompute?: boolean,
  grokConnect?: boolean,
  h2o?: boolean,
}
