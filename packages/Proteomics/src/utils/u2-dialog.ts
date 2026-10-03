import {Dialog, Form} from '@datagrok-libraries/u2';
import '@datagrok-libraries/u2/css/tokens.css';
import '@datagrok-libraries/u2/css/elements.css';
import '@datagrok-libraries/u2/css/inputs.css';
import '@datagrok-libraries/u2/css/number.css';
import '@datagrok-libraries/u2/css/choice.css';
import '@datagrok-libraries/u2/css/buttons.css';
import '@datagrok-libraries/u2/css/form.css';
import '@datagrok-libraries/u2/css/dialog.css';
import '@datagrok-libraries/u2/css/date.css';

/** Shows a u2 dialog: `lead` elements above `form`, then `onOK` on OK (answering `false`
 * keeps it open). A u2 Dialog's close() does not dispose what it hosts, so the form and the
 * dialog are disposed here once it closes by any route — OK, Cancel, the cross, Escape. */
export function showU2Dialog(
  title: string, name: string, form: Form, onOK: () => unknown,
  lead: (HTMLElement | string)[] = [],
): Dialog {
  const dialog = new Dialog(title, {name});
  for (const el of lead)
    dialog.add(el);
  dialog.add(form);
  let opened = false;
  dialog.effect(() => {
    if (dialog.isOpen.value)
      opened = true;
    else if (opened)
      setTimeout(() => {form.dispose(); dialog.dispose();});
  });
  return dialog.onCancel(() => {}).onOK(onOK).show();
}
