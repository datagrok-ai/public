import * as DG from 'datagrok-api/dg';
import * as ui from 'datagrok-api/ui';
import {category, expect, test} from '@datagrok-libraries/test/src/test';
import {FuncCallParamsEditor} from '@datagrok-libraries/utils/src/func-call-params-editor';
import {SchemaEditor} from '@datagrok-libraries/utils/src/schema-editor';

function type(input: HTMLInputElement, text: string) {
  input.value = text;
  input.dispatchEvent(new Event('input', {bubbles: true}));
}

category('Utils: Editors', () => {
  test('FuncCallParamsEditor: the call gets what is typed', async () => {
    let x: number | null = 1;
    const input = ui.input.float('x', {value: x, onValueChanged: (value) => x = value});
    const call = {inputs: {} as {[name: string]: unknown}};
    new FuncCallParamsEditor(call as DG.FuncCall, {
      inner: {getEditor: () => ui.div([input.root]), getParams: () => ({x})},
      map: (params) => params,
      isValid: () => true,
    });
    type(input.input as HTMLInputElement, '5');
    expect(call.inputs.x, 5);
  });

  test('SchemaEditor: a property is added to an empty schema', async () => {
    const editor = new SchemaEditor({properties: []});
    editor.root.querySelector<HTMLElement>('.grok-icon')!.click();
    expect(editor.properties.length, 1);
    expect(editor.root.querySelectorAll('tr').length, 1);
  });
});
