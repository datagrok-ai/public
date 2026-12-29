const {bundler} = require('@datagrok/build-config');

// src/crux/binding_wasm_bg.wasm (the Crux binding module) is fetched from dist/ at runtime.
module.exports = bundler({emit: ['./src/crux/binding_wasm_bg.wasm']});
