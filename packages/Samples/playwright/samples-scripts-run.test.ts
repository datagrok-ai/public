/* ---
sub_features_covered: [samples.scripts.run, scripting.r, scripting.python, scripting.julia, scripting.octave, scripting.nodejs, scripting.pyodide, scripting.javascript, scripting.grok]
--- */
// Runs every script the Samples package ships, the way its header describes it: a dataframe input
// gets the script's #sample table from System:DemoFiles, a column input the first column of that
// table its {columns: ...} filter allows (each input its own column), a column list every such
// column, a scalar its default. INPUTS below gives what a header cannot say. A run must finish
// without an error and fill every output. A server-side language runs in the stand's Scripting-<language>
// container, or, on a stack that runs its kernels outside the container manager, wherever a one-line
// probe of the language answers; a stopped or broken container, or a probe that fails, skips the script.
import {test, expect, Page} from '@playwright/test';
import {loginToDatagrok, specTestOptions} from '@datagrok-libraries/test/src/playwright/spec-login';

test.use(specTestOptions);

// The scripts the Samples package ships (packages/Samples/scripts), as the server names them.
const SCRIPTS = [
  'ACF', 'ANOVA', 'ARIMAForecasting', 'BMI', 'BSA', 'Cars', 'CellImagingSegmentation', 'ColumnStats',
  'ColumnSummary', 'ContourPlot', 'DatawigTest', 'EXIF', 'FinancialChart', 'FittingDRC', 'FunctionInput',
  'GlomEnvTest', 'GlomEnvTestGlobal', 'GlomEnvTestInplace', 'IIRFilter', 'ImageClassification', 'InputChoice',
  'JSDup', 'JuliaDup', 'KNNR', 'KSTest', 'KilogramsToPounds', 'LDA', 'LMER', 'LinearRegression', 'ListPackages',
  'MANOVA', 'MarkupButtonDemo', 'MarkupDemo', 'MissingValues', 'OctaveScript2', 'PCAR', 'PLS',
  'PredictiveModelSVM', 'PythonDup', 'PythonLibs', 'RDup', 'RenvSpellingExample', 'ScalogramPython', 'ScalogramR',
  'ScatterPlotJulia', 'ScatterPlotPython', 'ScatterPlotR', 'ScottishHillsContourPlot', 'ScottishHillsDemo',
  'ScottishHillsRidgePlot', 'SentimentClassification', 'Spectrogram', 'SurfacePlot', 'TTestJulia', 'TTestPython',
  'TTestR', 'TernaryPlot', 'TimeSeriesDecomposition', 'Ulmo', 'UserInput', 'ValidateEmail',
];

// What a header cannot say. A string value of a dataframe input is a file in System:DemoFiles, of a
// column input the column's name; `file:` is a file in System:DemoFiles; `user:` the session's user.
const INPUTS: {[script: string]: {[input: string]: any}} = {
  BMI: {height: 1.8, weight: 75},
  BSA: {height: 180, weight: 75},
  Cars: {model: 'Mazda RX4', mpg: 21, cyl: 6, disp: 160, hp: 110, drat: 3.9, wt: 2.62, qsec: 16.46},
  CellImagingSegmentation: {file: 'file:images/cells/cells1.jpeg'},
  EXIF: {file: 'file:images/cats/cat1.jpg'},
  ImageClassification: {file: 'file:images/cats/cat1.jpg'},
  FunctionInput: {orders: 'cars.csv'},
  JSDup: {s: 'abc'}, JuliaDup: {s: 'abc'}, PythonDup: {s: 'abc'}, RDup: {s: 'abc'},
  ValidateEmail: {email: 'not-an-email'},
  UserInput: {u: 'user:'},
  KilogramsToPounds: {x: 'cell:cars.csv:price:0'},
  ColumnSummary: {table: 'cars.csv'},
  MarkupButtonDemo: {table: 'cars.csv'},
  MarkupDemo: {col: 'cars.csv:price'},
  ScatterPlotJulia: {t: 'cars.csv'}, ScatterPlotPython: {t: 'cars.csv'},
  ScatterPlotR: {t: 'cars.csv', xColumnName: 'horsepower', yColumnName: 'price', colorColumnName: 'city.mpg'},
  KNNR: {columns: ['AGE', 'HEIGHT', 'WEIGHT']},
  LDA: {predict: 'quality', features: ['alcohol', 'pH', 'density']},
  LMER: {predict: 'quality', random: 'type', features: ['alcohol', 'pH']},
  PLS: {predict: 'price', features: ['horsepower', 'city.mpg', 'eng.size']},
  PCAR: {columns: ['wheel.base', 'length', 'width', 'height']},
  PredictiveModelSVM: {datasetPredict: 'demog.csv', dataset: 'demog.csv', predict: 'CONTROL', columns: ['AGE', 'HEIGHT', 'WEIGHT']},
  ScalogramPython: {signal: 'EcgWaveform'}, ScalogramR: {signal: 'EcgWaveform'}, Spectrogram: {signal: 'EcgWaveform'},
  IIRFilter: {signal: 'EcgWaveform'},
  ACF: {columns: ['Open', 'Close']},
  ContourPlot: {columns: ['V1', 'V2', 'V3']},
};

// A markup panel's output reaches the panel, not the call.
const NO_OUTPUT_VALUE = ['UserInput'];

// These build a conda environment on their first run on a stand, which takes minutes.
const BUILDS_ENVIRONMENT = ['DatawigTest', 'GlomEnvTest', 'GlomEnvTestGlobal', 'GlomEnvTestInplace', 'Ulmo'];

// These run in the browser; every other language runs on the server.
const IN_BROWSER = ['javascript', 'grok', 'pyodide'];

// A one-line script per server language, for a stand without a Scripting-<language> container entity.
const PROBE: {[language: string]: string} = {r: 'x <- 1', python: 'x = 1', octave: 'x = 1;', julia: 'x = 1', nodejs: 'x = 1;'};

type Outcome = {error?: string, noContainer?: string, bound?: {[k: string]: string}, outputs?: {[k: string]: string}, ms?: number};

async function runScript(page: Page, name: string, given: {[k: string]: any}): Promise<Outcome> {
  return page.evaluate(async ({name, given, inBrowser, probes}) => {
    const grok = (window as any).grok;
    const DG = (window as any).DG;
    const found = (await grok.dapi.scripts.filter('package.shortName = "Samples"').list({pageSize: 500})).filter((s: any) => s.name === name);
    if (found.length !== 1)
      return {error: `expected one script Samples:${name} on the server, found ${found.length}`};
    const script = await grok.dapi.scripts.find(found[0].id);
    if (!inBrowser.includes(script.language)) {
      const container = `scripting-${script.language}`;
      const c = (await grok.dapi.docker.dockerContainers.list()).find((x: any) => (x.friendlyName ?? '').toLowerCase() === container);
      if (c && ['stopped by user', 'error'].includes(String(c.status)))
        return {noContainer: `${script.language}: ${c.friendlyName} is ${c.status}`};
      if (!c) {
        const lang = script.language;
        const c0 = lang === 'nodejs' ? '//' : '#';
        const probe = DG.Script.create(`${c0}name: SamplesProbe\n${c0}language: ${lang}\n${c0}output: int x\n${probes[lang] ?? ''}`);
        // a cold Julia kernel takes about three minutes to answer
        const answer = await Promise.race([probe.apply().then((x: any) => x === 1 ? 'ok' : `answered ${x}`, (e: any) => String(e?.message ?? e)),
          new Promise((r) => setTimeout(() => r('no answer in 240 s'), 240_000))]);
        if (answer !== 'ok')
          return {noContainer: `${lang}: no ${container} container, and a one-line ${lang} script gave: ${String(answer).slice(0, 200)}`};
      }
    }
    const tables: {[file: string]: any} = {};
    const table = async (file: string) => tables[file] ??= await grok.dapi.files.readCsv(`System:DemoFiles/${file}`);
    const fits = (col: any, filter: string | undefined) => {
      const t = col.type;
      switch ((filter ?? '').toLowerCase()) {
      case 'numerical': return ['int', 'double', 'bigint', 'qnum'].includes(t);
      case 'categorical': return t === 'string' || t === 'bool';
      case 'datetime': return t === 'datetime';
      case 'text': return t === 'string';
      default: return true;
      }
    };
    const call = script.prepare();
    const used = new Set<string>();
    let df: any = null;
    const bound: {[k: string]: string} = {};
    try {
      for (const p of script.inputs) {
        const v = given[p.name];
        const filter = p.options?.columns;
        if (p.propertyType === 'dataframe') {
          df = await table(v ?? script.sample);
          call.inputs[p.name] = df;
          bound[p.name] = `${v ?? script.sample} (${df.rowCount} rows)`;
        }
        else if (p.propertyType === 'column') {
          const [file, colName] = typeof v === 'string' && v.includes(':') ? v.split(':') : [null, v];
          const source = file ? await table(file) : df;
          const col = colName ? source.col(colName) : source.columns.toList().find((c: any) => fits(c, filter) && !used.has(c.name));
          if (!col)
            throw new Error(`no column for ${p.name} (${filter ?? 'any'}): ${source.columns.names().join(', ')}`);
          used.add(col.name);
          call.inputs[p.name] = col;
          bound[p.name] = col.name;
        }
        else if (p.propertyType === 'column_list') {
          const cols = (v ?? df.columns.toList().filter((c: any) => fits(c, filter)).map((c: any) => c.name).slice(0, 4))
            .map((n: string) => df.col(n));
          if (cols.length === 0 || cols.some((c: any) => !c))
            throw new Error(`no columns for ${p.name}: ${df.columns.names().join(', ')}`);
          call.inputs[p.name] = cols;
          bound[p.name] = cols.map((c: any) => c.name).join(',');
        }
        else if (typeof v === 'string' && v.startsWith('file:')) {
          const path = v.slice(5);
          const dir = path.slice(0, path.lastIndexOf('/'));
          const file = (await grok.dapi.files.list(`System:DemoFiles/${dir}`)).find((f: any) => f.fileName === path.slice(dir.length + 1));
          if (!file)
            throw new Error(`no file System:DemoFiles/${path}`);
          call.inputs[p.name] = file;
          bound[p.name] = path;
        }
        else if (v === 'user:') {
          call.inputs[p.name] = grok.shell.user;
          bound[p.name] = grok.shell.user.login;
        }
        else if (typeof v === 'string' && v.startsWith('cell:')) {
          const [, file, colName, row] = v.split(':');
          call.inputs[p.name] = (await table(file)).cell(Number(row), colName);
          bound[p.name] = v;
        }
        else if (v !== undefined) {
          call.inputs[p.name] = v;
          bound[p.name] = String(v);
        }
        else if (p.defaultValue != null || p.options?.default != null) {
          const value = p.defaultValue ?? JSON.parse(p.options.default);
          call.inputs[p.name] = value;
          bound[p.name] = String(value);
        }
      }
    }
    catch (e: any) {
      return {error: `binding: ${e?.message ?? e}`, bound};
    }
    const t0 = Date.now();
    try {
      await call.call();
    }
    catch (e: any) {
      return {error: String(e?.message ?? e).slice(0, 1500), bound, ms: Date.now() - t0};
    }
    const outputs: {[k: string]: string} = {};
    for (const p of script.outputs) {
      const v = call.outputs[p.name];
      outputs[p.name] = v == null || v === '' ? 'EMPTY' :
        v.rowCount !== undefined ? `${v.rowCount} rows` : typeof v === 'object' ? 'object' : String(v).slice(0, 40);
    }
    return {bound, outputs, ms: Date.now() - t0};
  }, {name, given, inBrowser: IN_BROWSER, probes: PROBE});
}

test('Samples / Scripts: the server holds exactly the sample scripts this spec runs', async ({page}) => {
  await loginToDatagrok(page);
  const names: string[] = await page.evaluate(async () =>
    (await (window as any).grok.dapi.scripts.filter('package.shortName = "Samples"').list({pageSize: 500})).map((s: any) => s.name).sort());
  expect(names, 'a new or removed sample script needs a line in SCRIPTS').toEqual([...SCRIPTS].sort());
});

// Scripts that fail on every stand (dev, release, local) for a filed reason; a passing run reports itself, so the line goes once the issue is fixed.
const KNOWN_FAILURES: {[script: string]: string} = {
  ANOVA: 'https://github.com/datagrok-ai/core/issues/1955',
  MANOVA: 'https://github.com/datagrok-ai/core/issues/1955',
  PCAR: 'https://github.com/datagrok-ai/core/issues/1955',
  GlomEnvTestGlobal: 'https://github.com/datagrok-ai/core/issues/1953',
  ScatterPlotJulia: 'https://github.com/datagrok-ai/core/issues/1952',
  SentimentClassification: 'https://github.com/datagrok-ai/public/issues/4744',
  PredictiveModelSVM: 'https://github.com/datagrok-ai/public/issues/4745',
  ScalogramPython: 'https://github.com/datagrok-ai/public/issues/4746',
  Ulmo: 'https://github.com/datagrok-ai/public/issues/4746',
  DatawigTest: 'https://github.com/datagrok-ai/public/issues/4746',
};

for (const name of SCRIPTS) {
  test(`Samples / Scripts: ${name} runs and fills every output`, async ({page}) => {
    // A cold R, Python or Julia container takes minutes to answer its first call.
    test.setTimeout(BUILDS_ENVIRONMENT.includes(name) ? 900_000 : 420_000);
    if (KNOWN_FAILURES[name]) {
      test.info().annotations.push({type: 'issue', description: KNOWN_FAILURES[name]});
      test.fail(true, KNOWN_FAILURES[name]);
    }
    await loginToDatagrok(page);
    const outcome = await runScript(page, name, INPUTS[name] ?? {});
    console.log(`${name}: ${JSON.stringify(outcome)}`);
    test.skip(outcome.noContainer !== undefined, `the stand cannot run ${outcome.noContainer}`);
    expect(outcome.error, `${name} with ${JSON.stringify(outcome.bound)}`).toBeUndefined();
    const empty = NO_OUTPUT_VALUE.includes(name) ? [] : Object.entries(outcome.outputs!).filter(([, v]) => v === 'EMPTY' || v === '0 rows').map(([k]) => k);
    expect(empty, `${name}: outputs left empty`).toEqual([]);
  });
}
