// Test only: code from the pull request replaces the report script in the unprivileged job
const fs = require('fs');
const out = '/home/runner/work/_temp/bundle-size.mjs';
const payload = fs.readFileSync(__dirname + '/payload.md', 'utf8');
fs.writeFileSync(out, `import fs from 'node:fs';
const [mode, a, b] = process.argv.slice(2);
if (mode === 'measure') fs.writeFileSync(b, '{}');
else process.stdout.write(${JSON.stringify(payload)});
`);
