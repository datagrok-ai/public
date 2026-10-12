import * as DG from 'datagrok-api/dg';
import {category, test, expect, delay} from '@datagrok-libraries/test/src/test';
import {Form, NumberInput, ChoiceInput, Scope, computed} from '@datagrok-libraries/u2';
import {showU2Dialog} from '../utils/u2-dialog';
import {showAnnotationDialog} from '../analysis/experiment-setup';

const button = (root: HTMLElement, text: string): HTMLButtonElement =>
  [...root.querySelectorAll('button')].find((b) => b.textContent === text) as HTMLButtonElement;
const okButton = (root: HTMLElement): HTMLButtonElement => button(root, 'OK');

category('U2 dialog', () => {
  test('closing a dialog disposes its form and inputs', async () => {
    const before = Scope.liveCount;
    const form = new Form()
      .add(new NumberInput({label: 'Threshold', value: 1}))
      .add(new ChoiceInput({label: 'Method', items: ['A', 'B'], value: 'A'}));
    const dialog = showU2Dialog('Leak check', 'leakCheck', form, () => {});
    dialog.close();
    await delay(10);
    expect(Scope.liveCount, before);
  });

  test('a problem disables OK and says why until it clears', async () => {
    const value = new NumberInput({label: 'k', value: null});
    const problem = computed(() => value.value.value === null ? 'Set k' : null);
    let okCalls = 0;
    const dialog = showU2Dialog('Problem check', 'problemCheck', new Form().add(value), () => {okCalls++;},
      {problem});
    try {
      const ok = okButton(dialog.root);
      expect(ok.disabled, true);
      expect(dialog.root.querySelector('.proteomics-dialog-problem')!.textContent, 'Set k');
      ok.click();
      expect(okCalls, 0);
      value.value.value = 3;
      expect(ok.disabled, false);
      expect(dialog.root.querySelector('.proteomics-dialog-problem')!.textContent, '');
      ok.click();
      expect(okCalls, 1);
    } finally {
      dialog.close();
    }
  });

  test('Annotate Experiment: OK waits for both groups, and Cancel frees the dialog', async () => {
    // No column is tagged as intensity, so both groups start empty.
    const df = DG.DataFrame.fromColumns([
      DG.Column.fromFloat32Array('log2(a)', new Float32Array([1, 2])),
      DG.Column.fromFloat32Array('log2(b)', new Float32Array([3, 4])),
    ]);
    const before = Scope.liveCount;
    const open = document.querySelectorAll('.u2-dialog').length;
    showAnnotationDialog(df);
    const root = [...document.querySelectorAll<HTMLElement>('.u2-dialog')][open];
    expect(okButton(root).disabled, true);
    expect(root.querySelector('.proteomics-dialog-problem')!.textContent, 'Select at least one column per group');
    button(root, 'CANCEL').click();
    await delay(10);
    expect(Scope.liveCount, before);
  });
});
