import * as DG from 'datagrok-api/dg';
import {category, test, expect, delay} from '@datagrok-libraries/test/src/test';
import {Form, NumberInput, ChoiceInput, Scope, computed} from '@datagrok-libraries/u2';
import {showU2Dialog} from '../utils/u2-dialog';
import {showAnnotationDialog, setGroups} from '../analysis/experiment-setup';
import {SEMTYPE} from '../utils/proteomics-types';

const button = (root: HTMLElement, text: string): HTMLButtonElement =>
  [...root.querySelectorAll('button')].find((b) => b.textContent === text) as HTMLButtonElement;
const okButton = (root: HTMLElement): HTMLButtonElement => button(root, 'OK');

category('U2 dialog', () => {
  test('closing a dialog disposes its form and inputs', async () => {
    const before = Scope.liveCount;
    const dialog = showU2Dialog('Leak check', 'leakCheck', () => ({
      form: new Form()
        .add(new NumberInput({label: 'Threshold', value: 1}))
        .add(new ChoiceInput({label: 'Method', items: ['A', 'B'], value: 'A'})),
      onOK: () => {},
    }));
    dialog.close();
    await delay(10);
    expect(Scope.liveCount, before);
  });

  test('a problem disables OK and says why until it clears', async () => {
    let value!: NumberInput;
    let okCalls = 0;
    const dialog = showU2Dialog('Problem check', 'problemCheck', () => {
      value = new NumberInput({label: 'k', value: null});
      return {form: new Form().add(value), onOK: () => {okCalls++;},
        problem: computed(() => value.value === null ? 'Set k' : null)};
    });
    try {
      const ok = okButton(dialog.root);
      expect(ok.disabled, true);
      expect(dialog.root.querySelector('.u2-status-line-text')!.textContent, 'Set k');
      ok.click();
      expect(okCalls, 0);
      value.value = 3;
      expect(ok.disabled, false);
      expect(dialog.root.querySelector('.u2-status-line-text')!.textContent, '');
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
    expect(root.querySelector('.u2-status-line-text')!.textContent, 'Select at least one column per group');
    button(root, 'CANCEL').click();
    await delay(10);
    expect(Scope.liveCount, before);
  });

  test('Annotate Experiment offers a Report\'s conditions, preselecting the assigned ones', async () => {
    const names = ['log2(A6_1)', 'log2(A6_2)', 'log2(V2_1)', 'log2(V2_2)', 'log2(2D_1)'];
    const df = DG.DataFrame.fromColumns(names.map((name) => {
      const col = DG.Column.fromFloat32Array(name, new Float32Array([1, 2]));
      col.semType = SEMTYPE.INTENSITY;
      return col;
    }));
    setGroups(df, {group1: {name: 'A6', columns: names.slice(0, 2)},
      group2: {name: 'mixed', columns: names.slice(2, 5)}});
    const conditionPickers = (): string[] => {
      const open = document.querySelectorAll('.u2-dialog').length;
      showAnnotationDialog(df);
      const root = [...document.querySelectorAll<HTMLElement>('.u2-dialog')][open];
      const pickers = [...root.querySelectorAll<HTMLElement>('[data-u2="choice-input"]')]
        .filter((el) => el.textContent!.includes('Condition')).map((el) => el.querySelector('select')!.value);
      button(root, 'CANCEL').click();
      return pickers;
    };
    expect(conditionPickers().length, 0);
    df.setTag('proteomics.source', 'spectronaut');
    const [group1, group2] = conditionPickers();
    expect(group1, 'A6');
    expect(group2, '');
  });
});
