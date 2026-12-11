# Compute2

Compute2 is a [package](https://datagrok.ai/help/develop/develop#packages) for the
[Datagrok](https://datagrok.ai) platform that provides the modeling UI and workflow
execution framework. It powers the [Compute](https://datagrok.ai/help/compute/)
capabilities of the platform, including rich function editors, multi-step workflow
pipelines, and the Model Hub.

Compute2 requires Datagrok platform 1.28.0 or later. The platform doesn't check this when it
installs a package, so don't install this version on an older one.

## Features

### Rich Function View (RFV)

The primary editor for executing individual Datagrok functions with a full-featured UI:

- Input form with validation and consistency checking
- Multi-tab output visualization for scalars and dataframes
- Run history browser with comparison support
- Sensitivity analysis
- Fitting and optimization (including formula-based fitting)
- Help panel with function documentation
- Export to Excel with custom formatting

### Tree Wizard (Workflows)

A visual editor for building and executing sequential and parallel workflow pipelines:

- Tree navigation with step status indicators
- Support for static, sequential, and parallel pipelines
- Drag-and-drop step reordering
- Dynamic step addition and removal
- Input/output linking between steps with validation
- Metadata handlers for dynamic configuration
- Subtree execution and consistency management
- Full workflow export to ZIP with Excel sheets
- Buttons-based navigation mode

### Model Hub

An application for browsing and launching computational models, accessible from the
Compute menu in the platform ribbon.

### Custom Function Views

Extensible base class (`CustomFunctionView`) for building custom UIs for function
execution beyond what the default RFV provides.

### Parameter fitting from code

`Compute2:FitParameters` fits the inputs of any Datagrok function to target outputs without
opening the fitting view. Other packages call it through `grok.functions.call`:

```typescript
const points = await grok.functions.call('Compute2:FitParameters', {
  func: 'MyPackage:MyModel',                         // or a DG.Func
  variedInputs: {k: {min: 0.01, max: 2}, ka: {min: 0.1, max: 10}},
  targets: {
    concentration: observedDf,                       // a dataframe output
    auc: 120,                                        // a scalar output
  },
  fixedInputs: {doses: dosesDf, volume: 5},          // optional: values of the inputs that do not change
  method: 'Nelder-Mead',                             // optional
  settings: {maxIter: 200},                          // optional
  loss: 'RMSE',                                      // optional
  samplesCount: 5,                                   // optional
});
// points: [{inputs: {k: 0.42, ka: 3.1}, loss: 0.003, iterations: 87,
//           iterationLimitReached: false, outputs: {concentration: df, auc: 119.8}}, ...], best first
```

| Argument | Meaning |
|----------|---------|
| `func` | The function to fit, or its name: `Package:Name`, or a name only one function has |
| `variedInputs` | `{min, max}` by input name. Only `double` inputs can be varied |
| `targets` | By output name. A scalar output takes a number. A dataframe output takes a dataframe or the name of an open table, whose first column is the argument (for example time) and whose other columns are compared to the output columns of the same names, or `{table, argument, columns}` to name the argument and the compared columns. Compared columns must be numeric and exist in the output table, else every start fails |
| `fixedInputs` | Input values by name. A dataframe input takes a dataframe or the name of an open table. An input that is neither fixed nor varied takes its default value; an input without one must be given here (`null` is allowed) |
| `method` | `Nelder-Mead`, `Particle swarm`, `L-BFGS-B`, `L-BFGS`, `Gradient descent` or `Adam`. Default: the `method` of the function's `meta.fittingSettings`, else Nelder-Mead |
| `settings` | Method settings by name. A missing one comes from `meta.fittingSettings`, then from the method default |
| `loss` | `RMSE` (default) or `MAD` |
| `samplesCount` | Number of start points. Default: the `samplesCount` of `meta.fittingSettings`, else 1 |

The result has one point per start, sorted by loss: the values of the varied inputs, the loss,
the number of iterations, `iterationLimitReached` (the start stopped at `maxIter`, so it may not
have converged: raise `maxIter` or try another method; `false` does not prove convergence, since a
method also stops when it cannot improve further) and all outputs of the function at the point. Rows of a target table are matched to the rows of the output table
by the argument column. A start that fails is left out; when every start fails, the call fails
with the reason of the first one. With early stopping on in `meta.fittingSettings`, the
optimization can end before every start has run, and the result has fewer points.

Settings of the methods:

| Method | Settings |
|--------|----------|
| Nelder-Mead | `tolerance`, `maxIter`, `nonZeroParam`, `initialScale`, `scaleReflaction`, `scaleExpansion`, `scaleContraction` |
| Particle swarm | `maxIter`, `tolerance`, `swarmSize`, `inertia`, `cognitive`, `social`, `noImprovementLimit` |
| L-BFGS-B, L-BFGS | `maxIter`, `tolerance`, `gradTolerance`, `historySize`, `finiteDiffStep` |
| Gradient descent | `maxIter`, `tolerance`, `learningRate`, `momentum`, `finiteDiffStep` |
| Adam | `maxIter`, `tolerance`, `learningRate`, `beta1`, `beta2`, `finiteDiffStep` |

Wrong arguments (an unknown input, output or setting, a range with `min >= max`, a target table
without the argument column or with a non-numeric compared column) are rejected before the
optimization starts, with a message naming the problem and the valid choices: the inputs, the
outputs that can be fitted, the table columns, the open tables or the method settings.

`Compute2:DescribeFitting(func)` tells what can be fitted before the call: the `double` inputs
with their defaults and limits, the other inputs (a `null` default means the input must be given
in `fixedInputs`), the outputs and whether each can be fitted, the default method and number of
starts, the settings of every method with the values used when they are not given, and the
function's `meta.fittingSettings` as is (it may also turn on early stopping).

## Technology

Built with Vue 3 (Composition API), RxJS for reactive state management, and Tailwind CSS
for styling. Uses the `@datagrok-libraries/compute-utils` library for workflow computation
and history management.

## Demo Scripts

The package includes server-side demo scripts in `scripts/`:

- **ObjectCooling2** - Newton's law of cooling simulation with sensitivity analysis and fitting metadata
- **LongScript** - Long-running script simulation with multiple outputs
- **SimpleInputs** - Basic input type demonstration

## Package Structure

```
Compute2/
  src/
    package.ts              # Entry point, function and editor registration
    apps/                   # Standalone Vue applications (RFV, TreeWizard, History)
    components/             # Reusable Vue components
      RFV/                  # Rich Function View components
      TreeWizard/           # Workflow tree navigation
      PipelineView/         # Pipeline flow visualization
      History/              # Run history browser
      Inspector/            # Developer debug tool
      Logger/               # Real-time log viewer
    composables/            # Vue 3 composition utilities
    test/                   # Test utilities
  scripts/                  # Server-side demo scripts (JS)
  files/                    # Static assets (icons)
  webpack.config.js
  package.json
```

## Build

`public/` is one pnpm workspace (see `packages/BUILD.MD`). Run `grok setup` once at the repository root.

```bash
grok build                 # This package and the libraries it depends on, in order, cached
grok build --typecheck     # Build and type-check
pnpm run lint              # ESLint check
```

## See also

- [Compute documentation](https://datagrok.ai/help/compute/)
- [Datagrok JavaScript API](https://datagrok.ai/help/develop/packages/js-api)
- [Packages](https://datagrok.ai/help/develop/#packages)
