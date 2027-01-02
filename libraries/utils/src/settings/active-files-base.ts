import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';

import wu from 'wu';

export type FilesSettings = {
  excluded: string[],
  explicit: string[]
}

export class ActiveFiles {
  private settings?: FilesSettings;

  protected constructor(
    public readonly path: string,
    public readonly userStorageName: string,
    /**file extension to filter files in file open dialog*/ public readonly ext: string = '.csv',
    protected readonly options?: { onValueChanged: (value: string[]) => void }
  ) {
    if ('/' !== this.path[this.path.length - 1]) this.path += '/';
    if ('.' !== this.ext[0]) this.ext = '.' + this.ext;
  }

  async getUserSettings(): Promise<FilesSettings> {
    if (this.settings)
      return this.settings;

    const resStr: string | undefined = grok.userSettings.getValue(this.userStorageName, 'Settings');
    const res = resStr ? JSON.parse(resStr) : {excluded: [], explicit: []};

    res.explicit = res.explicit instanceof Array ? res.explicit : [];
    res.excluded = res.excluded instanceof Array ? res.excluded : [];

    return this.settings = res;
  }

  setUserSettings(value: FilesSettings) {
    this.settings = value;
    grok.userSettings.add(this.userStorageName, 'Settings', JSON.stringify(value));
  }

  protected async getAllAvailable(): Promise<string[]> {
    const list = await grok.dapi.files.list(this.path);
    const paths = list.map((fileInfo) => {
      return fileInfo.fullPath.replace(`${this.path}`, '');
    });

    return paths;
  }

  public async getActive(): Promise<string[]> {
    const settings = await this.getUserSettings();
    if (settings.explicit.length > 0)
      return settings.explicit;

    return (await this.getAllAvailable()).filter((available) => !settings.excluded.includes(available));
  }

  public setActive(value: string[]): void {
    const valueSet = new Set(value);
    for (const [file, input] of this.inputs!.entries()) {
      input.value = valueSet.has(file);
    }
  }

  protected createInput(available: string, isChecked: boolean): DG.InputBase<boolean> {
    const cb = ui.input.bool(available, {
      value: isChecked,
      onValueChanged: (value) => this.updateSelectionStatus(available, value)
    }) as DG.InputBase<boolean>;
    cb.addOptions(ui.button(ui.iconFA('trash'), () => {
      const remDialog = ui.dialog({title: 'Warning'}).add(ui.divText(`Delete file '${available}'?`)).onOK(() => {
        this.availableRemove(available, cb); //async
      });

      remDialog.show();
    }, `Delete ${available}`));

    return cb;
  }

  protected async getInputs(): Promise<DG.InputBase<boolean>[]> {
    this.inputs = new Map<string, DG.InputBase<boolean>>();
    const all = await this.getAllAvailable();
    const active = await this.getActive();
    const inputs: DG.InputBase<boolean>[] = new Array<DG.InputBase<boolean>>(all.length);

    for (let i = 0; i < all.length; i++) {
      const isChecked = active.includes(all[i]);
      inputs[i] = this.createInput(all[i], isChecked);
      this.inputs.set(all[i], inputs[i]);
    }

    this.fireOnValueChanged();
    return inputs;
  }

  public async getForm(): Promise<HTMLDivElement> {
    const inputs = await this.getInputs();
    const inputsDiv = ui.divV(inputs);
    const formDiv = ui.divV([
      inputsDiv,
      ui.button('ADD', () => DG.Utils.openFile({
        accept: this.ext,
        open: (file) => this.addFile(file, inputsDiv),
      }))
    ]);

    return formDiv;
  }

  protected inputs: Map<string, DG.InputBase<boolean>> | null = null;

  protected fireOnValueChanged(): void {
    this.options?.onValueChanged(
      wu(this.inputs!.entries()).filter(([_, i]) => i.value).map(([a, _]) => a).toArray());
  }

  private async updateSelectionStatus(available: string, newIsChecked: boolean): Promise<void> {
    const settings = await this.getUserSettings();
    const oldIsChecked = !settings.excluded.includes(available);
    if (oldIsChecked === newIsChecked)
      return;

    if (newIsChecked) {
      const index = settings.excluded.indexOf(available);
      if (index > -1)
        settings.excluded.splice(index, 1);
    } else
      settings.excluded.push(available);
    this.fireOnValueChanged();

    this.setUserSettings(settings);
  }

  private async availableRemove(available: string, input: DG.InputBase<boolean>): Promise<void> {
    try {
      await grok.dapi.files.delete(this.path + available);
    }
    catch (e: any) {
      const left = await this.getAllAvailable().catch(() => [available]);
      if (left.includes(available)) {
        grok.shell.error(`Failed to delete '${available}': ${e?.message ?? e}`);
        return;
      }
    }
    input.root.remove();
    this.inputs!.delete(available);
    this.fireOnValueChanged();
    const settings = await this.getUserSettings();
    const index = settings.excluded.indexOf(available);
    if (index > -1)
      settings.excluded.splice(index, 1);
    this.setUserSettings(settings);
    grok.shell.info(`File ${available} successfully deleted`);
  }

  private confirmReplace(name: string): Promise<boolean> {
    return new Promise((resolve) => {
      const dialog = ui.dialog({title: 'Warning'})
        .add(ui.divText(`File '${name}' already exists. Replace it?`))
        .onOK(() => resolve(true));
      dialog.onClose.subscribe(() => resolve(false));
      dialog.show();
    });
  }

  private async addFile(file: File, inputsDiv: HTMLElement): Promise<void> {
    let name = file.name;
    try {
      const available = await this.getAllAvailable();
      const existing = available.find((f) => f === name) ??
        available.find((f) => f.toLowerCase() === name.toLowerCase());
      if (existing && !await this.confirmReplace(existing))
        return;
      name = existing ?? name;
      await grok.dapi.files.write(this.path + name, new Uint8Array(await file.arrayBuffer()));
    }
    catch (e: any) {
      grok.shell.error(`Failed to add '${name}': ${e?.message ?? e}`);
      return;
    }
    const existingInput = this.inputs!.get(name);
    if (existingInput)
      existingInput.value = true;
    else {
      const input = this.createInput(name, true);
      inputsDiv.append(input.root);
      this.inputs!.set(name, input);
      await this.updateSelectionStatus(name, true);
    }
    this.fireOnValueChanged();
  }
}
