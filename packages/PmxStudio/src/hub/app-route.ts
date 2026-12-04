// package.ts only delegates here: every entry point (URL, deep link, Files, Browse) is routed in this file.
import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import * as ui from 'datagrok-api/ui';

import {openPlanFile, planView} from '../plan/plan-view';
import {analyzeView} from '../analyze/analyze-view';
import {monitorView, openStudyFile} from '../monitor/monitor-view';
import {hubView} from './hub-view';
import {openAndShow, openRow, quietContextPanel, routeOpen} from './stages';
import {LinkedRow, domainStorageOn, linkedRow, rowsOf, list} from './store';
import {STAGE_WORDS, plainError, modal} from '../utils/ui';
import {whenText} from '../utils/format';
import {openFileText} from '../data/reimport';

/** A plan or study file opened, from Files (double-click) or its preview's button alike: with domain storage on,
 *  brought in and its row opened; off, opened from the file. */
export function openFile(kind: 'plan' | 'study', content: string): Promise<DG.DataFrame[]> {
  quietContextPanel();
  // brought in, its saved one opened, or the user asked (reimport.ts)
  if (domainStorageOn())
    return openFileText(kind, content).then(() => []);
  return kind === 'plan' ? openPlanFile(content) : openStudyFile(content);
}

/** The row a deep link opens: the one it names, or, when several the user can see have its study ID, the one they
 *  pick (null: none picked). */
function chosenRow(kind: 'plan' | 'study', rows: LinkedRow[]): Promise<string | null> {
  if (rows.length === 1)
    return Promise.resolve(rows[0].id);
  return new Promise((resolve) => {
    let picked: string | null = null;
    const d = modal('which-row', `More than one ${kind} has this ID`);
    if (!d)
      return resolve(null);
    d.add(ui.divText('Open which one?'));
    for (const r of rows) {
      // (the time too: two rows saved the same day read the same otherwise)
      const when = r.updated ? whenText(new Date(r.updated)) : '';
      d.add(ui.link([r.name || '(no name)', r.owner, STAGE_WORDS[r.stage - 1], when]
        .filter((x) => x).join(' · '), () => {
        picked = r.id;
        d.close();
      }));
    }
    d.onClose.subscribe(() => resolve(picked));
    d.show();
  });
}

/** Once the platform's loading screen is gone (it covers a toast or a dialog shown before the app returns).
 *  ponytail: the loading screen read by its class; at most 15 s (a renamed class waits no more). */
async function afterLoading(): Promise<void> {
  for (let k = 0; k < 75; k++) {
    const pre = document.querySelector('.grok-preloader');
    if (!(pre instanceof HTMLElement) || !pre.offsetParent)
      break;
    await new Promise((r) => setTimeout(r, 200));
  }
}

/** A link's record that could not be opened, said once the page shows (a deleted one: in the trash), and kept until
 *  read: the stage opens as it is (QA 0.1.3 round 3 chaos 14, a blank Analyze and no word). */
const linkFailed = (e: any, kind: string) => void afterLoading().then(() =>
  grok.shell.error(plainError(e, `The ${kind} in the link could not be opened.`), {autoHide: false}));

/** The app opened at `path` (the platform's: /plan opens Plan, /analyze Analyze, anything else the home). */
export async function openApp(path?: string): Promise<DG.ViewBase | null> {
  quietContextPanel();
  // run again with a page of the app open (Back, Forward, a link, the app opened again): that page takes the
  // address; no view answered, the platform docks none
  if (await routeOpen(path))
    return null;
  // a deep link to a saved record (domain storage): /monitor?study=<id>, /plan?plan=<id>
  const linked = linkedRow();
  const stage = path?.replace(/^\//, '') ?? '';
  // (a reload of Analyze opens the study in Analyze again)
  const inAnalyze = stage.startsWith('analyze');
  // (and of Plan showing a study's plan, plan?study=, Plan with it again: not the study's Monitor or Analyze)
  const inPlan = stage.startsWith('plan');
  if (linked) {
    // (one gone since, or no longer shared: said, and the stage opens as it is)
    const rows = await rowsOf(linked.kind, linked.id).catch((e) => {
      linkFailed(e, linked.kind);
      return [];
    });
    if (rows.length === 1) {
      try {
        return await openRow(linked.kind, rows[0].id, inAnalyze, false, inPlan);
      } catch (e) {
        linkFailed(e, linked.kind);
      }
    }
    // several: the Overview opens, then asks which one (the platform's loading screen covers any dialog shown
    // before the app returns)
    if (rows.length > 1) {
      void (async () => {
        await afterLoading();
        const id = await chosenRow(linked.kind, rows);
        if (id)
          await openAndShow(linked.kind, id, inAnalyze, false, inPlan);
      })().catch((e) => grok.shell.error(plainError(e, `The ${linked.kind} could not be opened.`)));
      return hubView();
    }
  }
  return inAnalyze ? analyzeView() : stage.startsWith('monitor') ? monitorView() :
    stage.startsWith('plan') ? planView() : hubView();
}

/** With domain storage on: the user's plans and studies under the app in Browse, each opening where it stands. */
export async function fillAppTree(treeNode: DG.TreeViewGroup): Promise<void> {
  if (!domainStorageOn())
    return;
  treeNode.items.length = 0;
  const entries = await list().catch(() => []);
  for (const [caption, kind] of [['Plans', 'plan'], ['Studies', 'study']] as const) {
    const group = treeNode.group(caption);
    for (const e of entries.filter((x) => x.row.kind === kind)) {
      group.item(e.id ? `${e.name} (${e.id})` : e.name).onSelected.subscribe(() =>
        void openAndShow(kind, e.row.id).catch((err) =>
          grok.shell.error(plainError(err, `The ${kind} could not be opened.`))));
    }
  }
}
