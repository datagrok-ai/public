const path = require('path');
const postcss = require('postcss');
const {bundler, rspack, loaders} = require('@datagrok/build-config');

const STYLES = 'styles/jupyter-styles.css';
const DATAGROK_OWNED = /Font Awesome 5 Brands|@keyframes fadeIn\b/;
const SCOPE_ROOT = /^(:root|html|body)$|^(?=\.jp-(Dialog|dragImage(-singlePrompt|-multipleBack)?)(?![\w-]))/;

const scopeJupyterCss = (compiler) => compiler.hooks.thisCompilation.tap('ScopeJupyterCss', (compilation) =>
  compilation.hooks.processAssets.tap('ScopeJupyterCss', () => {
    const css = postcss.parse(compilation.getAsset(STYLES).source.source());
    const scope = postcss.atRule({name: 'scope', params: '(.notebooks-editor, .jp-Dialog, .jp-dragImage, .jp-dragImage-multipleBack)'});
    css.walkAtRules(/^(font-face|keyframes)$/, (rule) => {
      if (DATAGROK_OWNED.test(rule.toString()))
        rule.remove();
    });
    css.walkRules((rule) => {
      rule.selectors = rule.selectors.map((s) => s.replace(SCOPE_ROOT, ':scope')
        .replace(/^((:root|html|body)\S*) /, '$1 :scope '));
    });
    scope.append(css.nodes.filter(({name}) => !/^(charset|font-face|(-webkit-)?keyframes)$/.test(name)));
    css.append(scope);
    compilation.updateAsset(STYLES, new rspack.sources.RawSource(css.toString()));
  }));

module.exports = bundler({
  mode: 'production',
  css: false,
  entry: {
    package: './src/package.js',
    test: {filename: 'package-test.js', library: {type: 'var', name: 'notebooks_test'}, import: './src/package-test.ts'},
    jupyterStyles: [
      '@jupyterlab/application/style/index.css',
      '@jupyterlab/codemirror/style/index.css',
      '@jupyterlab/completer/style/index.css',
      '@jupyterlab/documentsearch/style/index.css',
      '@jupyterlab/notebook/style/index.css',
      './css/application-base.css',
      './css/theme-light-extension-index.css',
      './css/ui-components-base.css',
    ],
  },
  // @jupyterlab/codemirror needs its own CodeMirror 5; the platform global is not there when the package loads
  externals: {codemirror: false},
  resolve: {
    alias: {
      // marked v4 (security override) has no default export; @jupyterlab/rendermime@2.x expects one.
      'marked$': path.resolve(__dirname, 'src/marked-shim.js'),
      'marked-esm$': path.join(path.dirname(require.resolve('marked/package.json')), 'lib', 'marked.esm.js'),
    },
  },
  rules: [
    {test: /notebooks\.css$/, use: [loaders.style, loaders.css], type: 'javascript/auto'},
    {test: /\.css$/, exclude: /notebooks\.css$/, use: [rspack.CssExtractRspackPlugin.loader, loaders.css], type: 'javascript/auto'},
    {test: /\.html$/, type: 'asset/resource'},
    {test: /\.md$/, type: 'asset/source'},
    {test: /\.js\.map$/, type: 'asset/resource'},
    {test: /\.svg(\?v=\d+\.\d+\.\d+)?$/, issuer: /\.css$/, type: 'asset/inline'},
    {test: /\.(png|jpg|gif|ttf|woff|woff2|eot)(\?v=[0-9]\.[0-9]\.[0-9])?$/, type: 'asset', parser: {dataUrlCondition: {maxSize: 10000}}},
  ],
  module: {rules: [{test: /\.svg$/, issuer: /\.[jt]sx?$/, type: 'asset/source'}]},
  plugins: [
    new rspack.CssExtractRspackPlugin({filename: STYLES}),
    scopeJupyterCss,
    new rspack.DefinePlugin({process: {env: {}, argv: []}}),
  ],
});
