/* eslint-disable max-len */
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';

import {Subscription} from 'rxjs';
import {
  PropertyDesirability, NumericalDesirability, CategoricalDesirability, DesirabilityMode, MpoScale, QualifierPolicy,
  setDesirabilityScale, createDefaultCategorical, createDefaultNumerical, isNumerical, qualifierPolicy,
} from '../mpo';
import {MpoDesirabilityLineEditor} from '../editors/mpo-line-editor';
import {MpoCategoricalEditor} from '../editors/mpo-categorical-editor';

const DESIRABILITY_MODES: DesirabilityMode[] = [DesirabilityMode.Freeform, DesirabilityMode.Gaussian, DesirabilityMode.Sigmoid];
const PROPERTY_TYPES = ['numerical', 'categorical'] as const;
const QUALIFIER_POLICIES: Record<string, QualifierPolicy> = {
  'Least favorable value': QualifierPolicy.Worst,
  'Limit value': QualifierPolicy.Limit,
  'Most favorable value': QualifierPolicy.Best,
};

type DesirabilityPatch = Partial<NumericalDesirability> | Partial<CategoricalDesirability>;

type ParamConfig = {
  key: 'min' | 'max' | 'mean' | 'sigma' | 'x0' | 'k';
  label: string;
  fallback: () => number;
  transform?: (v: number) => number;
};

function sectionHeader(text: string): HTMLElement {
  return ui.divText(text, 'statistics-mpo-section-header');
}

export class DesirabilityModeDialog {
  constructor(
    private propertyName: string,
    private prop: PropertyDesirability,
    private onUpdate: (patch: DesirabilityPatch) => void,
    private onTypeChanged?: (newProp: PropertyDesirability) => void,
    private mappedCol?: DG.Column | null,
  ) {}

  private liveType?: string;

  /** Edits reach the live property only while the dialog edits its type; a type switch is applied on OK. */
  private update(patch: DesirabilityPatch): void {
    if (this.prop.functionType === this.liveType)
      this.onUpdate(patch);
  }

  private static strategyToLabel(strategy?: string): string {
    switch (strategy) {
    case 'default': return 'Use default score';
    case 'skip': return 'Skip property';
    default: return 'Exclude row';
    }
  }

  private buildDefaultScoreInput(prop: PropertyDesirability): HTMLElement {
    const mv = prop.missingValues;
    const scoreInput = ui.input.float('Default score', {value: mv?.strategy === 'default' ? mv.score : 0, min: 0, max: 1, format: '#0.000',
      onValueChanged: (v) => {
        prop.missingValues = {strategy: 'default', score: v};
        this.update({missingValues: prop.missingValues});
      },
    });
    scoreInput.root.style.display = mv?.strategy === 'default' ? '' : 'none';

    const choiceInput = ui.input.choice('If missing', {
      items: ['Exclude row', 'Use default score', 'Skip property'],
      value: DesirabilityModeDialog.strategyToLabel(mv?.strategy),
      onValueChanged: (v) => {
        const use = v === 'Use default score';
        if (v === 'Skip property')
          prop.missingValues = {strategy: 'skip'};
        else if (use)
          prop.missingValues = {strategy: 'default', score: scoreInput.value ?? 0};
        else
          prop.missingValues = {strategy: 'exclude'};
        scoreInput.root.style.display = use ? '' : 'none';
        this.update({missingValues: prop.missingValues});
      },
    });
    choiceInput.setTooltip(
      'How to handle missing values:<br>' +
      '• <b>Exclude row</b> — leave the row\'s MPO score empty<br>' +
      '• <b>Use default score</b> — use a fixed fallback desirability value<br>' +
      '• <b>Skip property</b> — calculate the score from the remaining properties',
    );
    scoreInput.setTooltip('Desirability score (0–1) to use as fallback.');
    return ui.form([choiceInput, scoreInput]);
  }

  private buildQualifierInput(prop: NumericalDesirability): HTMLElement {
    const labels = Object.keys(QUALIFIER_POLICIES);
    const input = ui.input.choice('Score as', {
      items: labels,
      value: labels.find((l) => QUALIFIER_POLICIES[l] === qualifierPolicy(prop)),
      nullable: false,
      onValueChanged: (v) => {
        prop.qualifiers = QUALIFIER_POLICIES[v!];
        this.update({qualifiers: prop.qualifiers});
      },
    });
    input.setTooltip(
      'How a value such as <b>&lt;30</b> is scored when the values it allows have different desirabilities:<br>' +
      '• <b>Least favorable value</b> — the lowest desirability it allows<br>' +
      '• <b>Limit value</b> — the desirability of 30, as if the value were exact<br>' +
      '• <b>Most favorable value</b> — the highest desirability it allows<br>' +
      'A value on a flat part of the curve has one desirability and scores the same with each option.',
    );
    return ui.form([input]);
  }

  show(): void {
    const live = this.prop;
    const original = structuredClone(live);
    this.liveType = live.functionType;

    const dialog = ui.dialog({
      title: this.propertyName,
    });
    dialog.root.classList.add('statistics-mpo-desirability-dialog');

    const contentPanel = ui.divV([]);
    const cached: Record<string, PropertyDesirability> = {[original.functionType]: structuredClone(original)};
    const subs: Subscription[] = [];

    let modeInputRoot: HTMLElement | undefined;

    const typeInput = ui.input.choice('Type', {items: [...PROPERTY_TYPES], value: this.prop.functionType, onValueChanged: (v) => {
      if (v === this.prop.functionType)
        return;

      cached[this.prop.functionType] = structuredClone(this.prop);

      if (cached[v])
        this.prop = structuredClone(cached[v]);
      else if (v === 'categorical') {
        const cats = this.mappedCol?.isCategorical ?
          this.mappedCol.categories.map((c: string) => ({name: c, desirability: 1})) : undefined;
        this.prop = createDefaultCategorical(original.weight, cats);
      } else
        this.prop = createDefaultNumerical(original.weight);

      buildContent();
    }});

    const buildNumericalContent = () => {
      const prop = this.prop as NumericalDesirability;
      prop.mode ??= DesirabilityMode.Freeform;

      const previewEditor = new MpoDesirabilityLineEditor(prop, 355, 103);
      subs.push(new Subscription(() => previewEditor.destroy()));
      if (this.mappedCol?.isNumerical)
        previewEditor.setColumn(this.mappedCol);

      const materializeParams = () => {
        if (prop.mode === DesirabilityMode.Gaussian) {
          prop.mean ??= previewEditor.getDefaultMean();
          prop.sigma ??= previewEditor.getDefaultSigma();
          this.update({mean: prop.mean, sigma: prop.sigma});
        } else if (prop.mode === DesirabilityMode.Sigmoid) {
          prop.x0 ??= previewEditor.getDefaultX0();
          prop.k ??= previewEditor.getDefaultK();
          this.update({x0: prop.x0, k: prop.k});
        }
      };

      const modeInput = ui.input.choice('Mode', {items: DESIRABILITY_MODES, value: prop.mode, onValueChanged: (v) => {
        prop.mode = v as DesirabilityMode;
        materializeParams();
        this.update({mode: prop.mode});
        updateParams();
        previewEditor.redrawAll(false);
      }});

      const configs: ParamConfig[] = [
        {key: 'min', label: 'Min', fallback: () => previewEditor.getMinX()},
        {key: 'max', label: 'Max', fallback: () => previewEditor.getMaxX()},
        {key: 'mean', label: 'Mean', fallback: () => previewEditor.getDefaultMean()},
        {key: 'sigma', label: 'Sigma', fallback: () => previewEditor.getDefaultSigma(), transform: (v) => Math.max(0.01, v)},
        {key: 'x0', label: 'x0', fallback: () => previewEditor.getDefaultX0()},
        {key: 'k', label: 'k', fallback: () => previewEditor.getDefaultK(), transform: (v) => Math.max(0.1, v)},
      ];

      const inputs = new Map<string, DG.InputBase>();
      for (const cfg of configs) {
        inputs.set(cfg.key, ui.input.float(cfg.label, {value: prop[cfg.key] ?? cfg.fallback(), format: '#0.000', onValueChanged: (v) => {
          const value = cfg.transform ? cfg.transform(v ?? cfg.fallback()) : (v ?? cfg.fallback());
          prop[cfg.key] = value;
          const patch: Partial<NumericalDesirability> = {[cfg.key]: value};
          if (cfg.key === 'min' || cfg.key === 'max') {
            prop.rangeUserSet = true;
            patch.rangeUserSet = true;
          }
          this.update(patch);
          previewEditor.redrawAll(false);
        }}));
      }

      const syncInputs = () => {
        for (const cfg of configs) {
          const inp = inputs.get(cfg.key)!;
          inp.notify = false;
          inp.value = prop[cfg.key] ?? cfg.fallback();
          inp.notify = true;
        }
      };

      inputs.get('min')!.setTooltip('Minimum property value');
      inputs.get('max')!.setTooltip('Maximum property value');

      const paramForm = ui.form([
        inputs.get('min')!, inputs.get('max')!,
        inputs.get('mean')!, inputs.get('sigma')!,
        inputs.get('x0')!, inputs.get('k')!,
      ]);
      paramForm.classList.add('statistics-mpo-param-grid');

      const updateParams = () => {
        inputs.get('mean')!.root.classList.toggle('statistics-mpo-hidden', prop.mode !== DesirabilityMode.Gaussian);
        inputs.get('sigma')!.root.classList.toggle('statistics-mpo-hidden', prop.mode !== DesirabilityMode.Gaussian);
        inputs.get('x0')!.root.classList.toggle('statistics-mpo-hidden', prop.mode !== DesirabilityMode.Sigmoid);
        inputs.get('k')!.root.classList.toggle('statistics-mpo-hidden', prop.mode !== DesirabilityMode.Sigmoid);
      };

      updateParams();
      materializeParams();

      previewEditor.onParamsChanged = (p) => {
        Object.assign(prop, p);
        syncInputs();
        this.update(p);
      };

      subs.push(previewEditor.onChanged.subscribe((line) => {
        prop.line = line;
        if (prop.mode === DesirabilityMode.Freeform)
          this.update({line});
      }));

      const updateScaleLabels = () => {
        inputs.get('sigma')!.caption = prop.scale === MpoScale.Log ? 'Sigma (dec)' : 'Sigma';
        inputs.get('k')!.caption = prop.scale === MpoScale.Log ? 'k (per dec)' : 'k';
      };
      updateScaleLabels();

      const noPositives = !!this.mappedCol?.isNumerical && this.mappedCol.max <= 0;

      const curveToggle = (content: string | HTMLElement, active: boolean, tooltipMsg: string, onToggle: (on: boolean) => void) => {
        const btn = ui.div(content, 'statistics-mpo-curve-btn');
        btn.classList.toggle('statistics-mpo-toggle-on', active);
        btn.onclick = () => {
          const on = !btn.classList.contains('statistics-mpo-toggle-on');
          btn.classList.toggle('statistics-mpo-toggle-on', on);
          onToggle(on);
        };
        ui.tooltip.bind(btn, tooltipMsg);
        return btn;
      };

      const toolbar: HTMLElement[] = [];
      if (!noPositives) {
        toolbar.push(curveToggle('log₁₀', prop.scale === MpoScale.Log,
          'Log₁₀ axis — for values spanning orders of magnitude',
          (on) => {
            setDesirabilityScale(prop, on);
            const patch: Partial<NumericalDesirability> =
              {min: prop.min, max: prop.max, scale: prop.scale, sigma: prop.sigma, k: prop.k};
            updateScaleLabels();
            this.update(patch);
            previewEditor.redrawAll(false);
            syncInputs();
          }));
      }
      toolbar.push(curveToggle(ui.iconFA('arrows-alt-v'), !!prop.inverted,
        'Invert desirability (d → 1 − d)',
        (on) => {
          prop.inverted = on;
          this.update({inverted: on});
          previewEditor.redrawAll(false);
        }));

      modeInputRoot = modeInput.root;
      previewEditor.root.classList.add('statistics-mpo-plot');
      contentPanel.append(ui.divH([previewEditor.root, ui.divV(toolbar)], 'statistics-mpo-plot-wrap'),
        sectionHeader('PARAMETERS'), paramForm);
    };

    const buildCategoricalContent = () => {
      const prop = this.prop as CategoricalDesirability;
      const catEditor = new MpoCategoricalEditor(prop, true, true);
      if (this.mappedCol?.isCategorical)
        catEditor.setChoices([...this.mappedCol.categories]);
      subs.push(catEditor.onChanged.subscribe(() => this.update(this.prop)));
      contentPanel.append(sectionHeader('CATEGORIES'), catEditor.root);
    };

    const dispose = () => {
      for (const s of subs)
        s.unsubscribe();
      subs.length = 0;
    };

    const buildContent = () => {
      dispose();
      ui.empty(contentPanel);
      modeInputRoot = undefined;

      if (isNumerical(this.prop))
        buildNumericalContent();
      else
        buildCategoricalContent();

      const headerItems: HTMLElement[] = [];
      if (!this.mappedCol)
        headerItems.push(typeInput.root);
      if (modeInputRoot)
        headerItems.push(modeInputRoot);
      if (headerItems.length > 0)
        contentPanel.prepend(ui.divH(headerItems, 'statistics-mpo-dialog-header-row'));

      contentPanel.append(sectionHeader('MISSING VALUES'), this.buildDefaultScoreInput(this.prop));
      if (isNumerical(this.prop) && this.mappedCol?.type === DG.COLUMN_TYPE.QNUM)
        contentPanel.append(sectionHeader('VALUES WITH < OR >'), this.buildQualifierInput(this.prop));
    };

    const replaceLive = (next: PropertyDesirability) => {
      for (const key of Object.keys(live)) {
        if (!(key in next))
          Reflect.deleteProperty(live, key);
      }
      this.update(next);
    };

    buildContent();

    dialog.add(contentPanel);

    dialog.onOK(() => {
      dispose();
      if (this.prop.functionType !== original.functionType)
        this.onTypeChanged?.(this.prop);
      else
        replaceLive(this.prop);
      dialog.close();
    });

    dialog.onCancel(() => {
      dispose();
      this.prop = original;
      replaceLive(original);
      dialog.close();
    });

    dialog.show();
  }
}
