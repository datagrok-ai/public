const {bundler} = require('@datagrok/build-config');

// tools/*.sh and *.sql are embedded as strings (see src/global.d.ts).
module.exports = bundler({
  rules: [{test: /\.(sh|sql)$/, type: 'asset/source'}],
  externals: {'datagrok-api/u2core': 'DG.U2'},
  emit: ['./wasm/proteomics_stats_bg.wasm', './wasm/NOTICE'],
});
