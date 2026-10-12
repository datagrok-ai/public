import {Dialog, Form, ReadonlySignal, computed} from '@datagrok-libraries/u2';
import '@datagrok-libraries/u2/css/tokens.css';
import '@datagrok-libraries/u2/css/elements.css';
import '@datagrok-libraries/u2/css/inputs.css';
import '@datagrok-libraries/u2/css/number.css';
import '@datagrok-libraries/u2/css/choice.css';
import '@datagrok-libraries/u2/css/buttons.css';
import '@datagrok-libraries/u2/css/form.css';
import '@datagrok-libraries/u2/css/dialog.css';
import '@datagrok-libraries/u2/css/date.css';
import '../../css/proteomics.css';

export interface U2DialogOptions {
  /** Elements shown above the form. */
  lead?: (HTMLElement | string)[];
  /** What keeps OK disabled, shown above the buttons; `null` once the dialog can finish. */
  problem?: ReadonlySignal<string | null>;
}

/** Shows a u2 dialog: `lead` elements above `form`, then `onOK` on OK (answering `false`
 * keeps it open). The dialog takes ownership of the form and its inputs, which are created
 * before it and so belong to no scope, and disposes them all once it closes by any route —
 * OK, Cancel, the cross, Escape — since a u2 Dialog's close() disposes nothing. */
export function showU2Dialog(
  title: string, name: string, form: Form, onOK: () => unknown, options: U2DialogOptions = {},
): Dialog {
  const dialog = new Dialog(title, {name});
  for (const el of options.lead ?? [])
    dialog.add(el);
  dialog.add(form);
  for (const input of form.inputs)
    dialog.own(() => input.dispose());
  dialog.own(() => form.dispose());

  const problem = options.problem;
  if (problem) {
    const reason = document.createElement('div');
    reason.className = 'proteomics-dialog-problem';
    dialog.effect(() => reason.textContent = problem.value ?? '');
    dialog.add(reason);
    dialog.okEnabled(computed(() => problem.value === null));
  }

  let opened = false;
  dialog.effect(() => {
    if (dialog.isOpen.value)
      opened = true;
    else if (opened)
      setTimeout(() => dialog.dispose());
  });
  return dialog.onCancel(() => {}).onOK(onOK).show();
}
