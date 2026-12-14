import {Dialog, Form, ReadonlySignal, statusLine} from '@datagrok-libraries/u2';
import '../../css/proteomics.css';

export interface U2DialogContent {
  form: Form;
  /** Answering `false` keeps the dialog open; a promise keeps it open and busy until it settles. */
  onOK: () => unknown;
  /** Elements shown above the form. */
  lead?: (HTMLElement | string)[];
  /** What keeps OK disabled, shown above the buttons; `null` once the dialog can finish. */
  problem?: ReadonlySignal<string | null>;
}

/** Shows a u2 dialog whose content `build` makes: `lead` elements above `form`, then `onOK` on OK.
 * `build` runs owned by the dialog, so the inputs, signals and effects it makes are freed when the
 * dialog closes; u2 refuses inputs built with no owner. */
export function showU2Dialog(title: string, name: string, build: () => U2DialogContent): Dialog {
  const dialog = new Dialog(title, {name});
  const {form, onOK, lead, problem} = dialog.build(build);
  for (const el of lead ?? [])
    dialog.add(el);
  dialog.add(form);
  if (problem) {
    dialog.add(() => statusLine(problem));
    dialog.okDisabled(problem);
  }
  return dialog.onOK(onOK).show();
}
