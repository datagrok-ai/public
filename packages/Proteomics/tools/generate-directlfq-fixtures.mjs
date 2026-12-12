#!/usr/bin/env node
/*
 * Generates the directLFQ import fixtures, small SYNTHETIC precursor-level reports:
 *   files/demo/directlfq-spectronaut-precursor.tsv  (Spectronaut, directLFQ's spectronaut_precursor)
 *   files/demo/directlfq-diann-precursor.tsv        (DIA-NN, directLFQ's diann_precursors)
 * 30 proteins x 6 runs (Ctrl 1-3, Treat 1-3), 4 precursors each; P0-P2 are 4x up in Treat. Every
 * run has its own loading factor, which directLFQ's normalization removes. The Spectronaut file
 * adds a decoy protein and a precursor not used for quantification, the DIA-NN file a protein
 * group failing Lib.PG.Q.Value: none of them may reach the protein table.
 *
 * Run:  node tools/generate-directlfq-fixtures.mjs
 */

import fs from 'node:fs';
import path from 'node:path';
import {fileURLToPath} from 'node:url';

const demo = path.join(path.dirname(fileURLToPath(import.meta.url)), '..', 'files', 'demo');
let seed = 4242;
const rnd = () => (seed = (seed * 16807) % 2147483647) / 2147483647;

const runs = [];
for (const cond of ['Ctrl', 'Treat'])
  for (let rep = 1; rep <= 3; rep++) runs.push({cond, rep, label: `${cond.toLowerCase()}_run${rep}`, load: 0.7 + 0.6 * rnd()});
const proteins = Array.from({length: 30}, (_, p) => ({id: `P${p};Q${p}`, gene: `GENE${p}`, abundance: 1e5 * Math.exp(3 * rnd())}));

const quantity = (p, k, run) =>
  (proteins[p].abundance * (p < 3 && run.cond === 'Treat' ? 4 : 1) * run.load * (1 + k) * (0.95 + 0.1 * rnd())).toFixed(1);

const sn = ['R.Label\tR.Condition\tR.Replicate\tPG.ProteinGroups\tPG.Genes\tPG.Organisms\tFG.Id\tFG.Quantity\tEG.IsDecoy\tEG.UsedForPeptideQuantity'];
const dn = ['Run\tProtein.Group\tGenes\tPrecursor.Id\tPrecursor.Quantity\tLib.PG.Q.Value'];
for (const run of runs) {
  proteins.forEach((prot, p) => {
    for (let k = 0; k < 4; k++) {
      const q = quantity(p, k, run);
      sn.push(`${run.label}\t${run.cond}\t${run.rep}\t${prot.id}\t${prot.gene}\tHomo sapiens\t_PEPTIDE${p}K${k}_.2\t${q}\tFalse\tTrue`);
      dn.push(`${run.label}\t${prot.id}\t${prot.gene}\tPEPTIDE${p}K${k}2\t${q}\t0.001`);
    }
  });
  sn.push(`${run.label}\t${run.cond}\t${run.rep}\tDECOY1\tDECOYGENE\tHomo sapiens\t_DECOYPEP_.2\t50000.0\tTrue\tTrue`);
  sn.push(`${run.label}\t${run.cond}\t${run.rep}\tUNUSED1\tUNUSEDGENE\tHomo sapiens\t_UNUSEDPEP_.2\t50000.0\tFalse\tFalse`);
  dn.push(`${run.label}\tLOWCONF1\tLOWGENE\tLOWPEP2\t50000.0\t0.5`);
}
fs.writeFileSync(path.join(demo, 'directlfq-spectronaut-precursor.tsv'), sn.join('\n') + '\n');
fs.writeFileSync(path.join(demo, 'directlfq-diann-precursor.tsv'), dn.join('\n') + '\n');
