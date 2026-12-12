const {bundler} = require('@datagrok/build-config');

module.exports = bundler({
  // pptxgenjs imports Node's fs and https on a branch it takes only under Node: empty stand-ins in the browser
  externals: {'node:fs': '{}', 'node:https': '{}'},
});
