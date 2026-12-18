const {bundler, rspack} = require('@datagrok/build-config');

// three-globe and its geometry dependencies prefer a window.THREE present when the bundle loads. The core
// 3D scatter plot sets it to three r91, whose objects break the bundled three's renderer.
module.exports = bundler({plugins: [new rspack.DefinePlugin({'window.THREE': 'undefined'})]});
