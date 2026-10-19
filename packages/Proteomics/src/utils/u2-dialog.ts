import {Dialog, Form, ReadonlySignal, statusLine} from '@datagrok-libraries/u2';
import '../../css/proteomics.css';

export interface U2DialogOptions {
  /** Elements shown above the form. */
  lead?: (HTMLElement | string)[];
  /** What keeps OK disabled, shown above the buttons; `null` once the dialog can finish. */
  problem?: ReadonlySignal<string | null>;
}

/** Shows a u2 dialog: `lead` elements above `form`, then `onOK` on OK. Answering `false` keeps
 * it open; a promise keeps it open and busy until it settles. Closing disposes the form and
 * its inputs. */
export function showU2Dialog(
  title: string, name: string, form: Form, onOK: () => unknown, options: U2DialogOptions = {},
): Dialog {
  const dialog = new Dialog(title, {name});
  for (const el of options.lead ?? [])
    dialog.add(el);
  dialog.add(form);
  const problem = options.problem;
  if (problem) {
    dialog.add(() => statusLine(problem));
    dialog.okDisabled(problem);
  }
  return dialog.onOK(onOK).show();
}
