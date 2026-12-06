// Replace / Keep both is decided in store.ts reimportFile; this file only brings the file in and opens it.
import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';

import {newRowNote, reimportFile} from '../hub/store';
import {StudyView, parseStudy, studyViewOf} from './study-file';
import {openAndShow} from '../hub/stages';
import {modal, okNamed, showCentred} from '../utils/ui';
import {esc} from './sheet';

/** The one question of a plan or study file whose ID is saved with other content: Keep both (the default), Replace
 *  (only when `canReplace`), or Cancel (null). */
function askReimport(kind: 'plan' | 'study', code: string, canReplace: boolean):
  Promise<'keep' | 'replace' | null> {
  return new Promise((resolve) => {
    const d = modal(`reimport-${kind}`, `${kind === 'plan' ? 'Plan' : 'Study'} already saved`);
    if (!d)
      return resolve(null);
    d.add(ui.divText(canReplace ? `${code} is already saved. Replace it, or keep both?` :
      `${code} is already saved, and only its owner can change it. Keep both?`)).onOK(() => resolve('keep'));
    okNamed(d, 'Keep both');
    if (canReplace) {
      d.addButton('Replace', () => {
        resolve('replace');
        d.close();
      });
    }
    // (closed any other way: nothing done; a promise answers once, so after OK or Replace this changes nothing)
    d.onClose.subscribe(() => resolve(null));
    showCentred(d);
  });
}

/** Opens a plan or study file's text with domain storage on (see the top of the file); `stage`: the view a study is
 *  opened in (the Open dialog's), else the one it was exported from. */
export async function openFileText(kind: 'plan' | 'study', text: string, stage?: StudyView): Promise<void> {
  const view = kind === 'study' ? stage ?? studyViewOf(parseStudy(text)) : undefined;
  const r = await reimportFile(kind, text, (code, canReplace) => askReimport(kind, code, canReplace));
  if (!r)
    return;
  if (r.how === 'kept')
    grok.shell.info(esc(newRowNote(kind, r, undefined, true)));
  else if (r.how === 'replaced')
    grok.shell.info(`${esc(r.code ?? '')} replaced with the file.`);
  // (a file with no ID, brought in as before)
  else if (r.copyOf || r.renumbered)
    grok.shell.info(esc(newRowNote(kind, r)));
  await openAndShow(kind, r.saved.id, view === 'analyze', view === 'monitor');
}
