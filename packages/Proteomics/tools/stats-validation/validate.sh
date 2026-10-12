#!/usr/bin/env bash
# Checks the TypeScript ports in src/stats (limma, DEqMS, loess) against R, and the
# Spectronaut t-test against a Spectronaut export when SPECTRONAUT_REPORT/_CANDIDATES are set.
# Needs Rscript with limma, DEqMS + jsonlite, and network access for `npx tsx`.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
out="${1:-$(mktemp -d)}"
cd "$out"
Rscript "$here/hye-matrix.R" "$here/../../files/demo/spectronaut-hye-mix.tsv" hye-na.csv
Rscript -e 'd <- read.csv("hye-na.csv", check.names = FALSE)
  write.csv(d[complete.cases(d[, grep("^s[0-9]+$", names(d))]), ], "hye-complete.csv", row.names = FALSE)'
Rscript "$here/synth.R" synth-na-small.csv 300 3 3 0.2 3
Rscript "$here/synth.R" synth-na.csv 20000 6 6 0.15 1
Rscript "$here/synth.R" synth-full.csv 20000 3 3 0 2
status=0
for c in hye-na:4 hye-complete:4 synth-na-small:3 synth-na:6 synth-full:3; do
  name="${c%%:*}"; n1="${c##*:}"
  Rscript "$here/reference.R" "$name.csv" "$n1" "$name.ref.json" 2>/dev/null
  npx -y tsx "$here/compare.ts" "$name.csv" "$n1" "$name.ref.json" || status=1
done
Rscript "$here/loess-reference.R" loess.ref.json
npx -y tsx "$here/loess-compare.ts" loess.ref.json || status=1
# Spectronaut's own numbers: set both to a Report and the Candidates export from the same analysis.
if [[ -n "${SPECTRONAUT_REPORT:-}" && -n "${SPECTRONAUT_CANDIDATES:-}" ]]; then
  npx -y tsx "$here/spectronaut-compare.ts" "$SPECTRONAUT_REPORT" "$SPECTRONAUT_CANDIDATES" || status=1
fi
exit $status
