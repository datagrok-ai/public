"""Writes candidates-3-comparisons.tsv: a Spectronaut Candidates export with three comparisons
against one denominator, 40 proteins each, and an exact number of significant proteins per
comparison and direction (|log2FC| >= 1 and Qvalue <= 0.05, the parser's defaults):

  Drug A / Vehicle   8 up, 4 down
  Drug B / Vehicle   2 up, 9 down
  Drug C / Vehicle   5 up, 5 down

On the raw p-value (Pvalue <= 0.05) each comparison gains 7 up — Drug A 19, Drug B 18 and Drug C
17 significant — because the big-fold-change up rows have a low p-value but a high q-value.

Every other row misses one of the two cutoffs (large fold change with a high q-value, or a low
q-value with a small fold change), so a threshold off by one rule changes the counts. Gene
symbols are ordinary ones, so the import makes no Ensembl lookup.

Run from this directory: python3 make-candidates.py
"""

GENES = [
  'ACTB', 'ALDOA', 'ANXA2', 'ATP5F1A', 'CALM1', 'CANX', 'CAPZB', 'CCT2', 'CFL1', 'CKB',
  'CLTC', 'DDX5', 'EEF1A1', 'EEF2', 'ENO1', 'FLNA', 'GAPDH', 'HNRNPA1', 'HSP90AA1', 'HSPA8',
  'HSPD1', 'LDHA', 'MYH9', 'NPM1', 'P4HB', 'PARK7', 'PFN1', 'PGK1', 'PKM', 'PPIA',
  'PRDX1', 'RPLP0', 'SPTAN1', 'TALDO1', 'TPI1', 'TUBA1B', 'TUBB', 'VCL', 'VIM', 'YWHAZ',
]
ACCESSIONS = [
  'P60709', 'P04075', 'P07355', 'P25705', 'P0DP23', 'P27824', 'P47756', 'P78371', 'P23528', 'P12277',
  'Q00610', 'P17844', 'P68104', 'P13639', 'P06733', 'P21333', 'P04406', 'P09651', 'P07900', 'P11142',
  'P10809', 'P00338', 'P35579', 'P06748', 'P07237', 'Q99497', 'P07737', 'P00558', 'P14618', 'P62937',
  'Q06830', 'P05388', 'Q13813', 'P37837', 'P60174', 'P68363', 'P07437', 'P18206', 'P08670', 'P63104',
]
COMPARISONS = [('Drug A', 8, 4), ('Drug B', 2, 9), ('Drug C', 5, 5)]
DENOMINATOR = 'Vehicle'

HEADER = [
  'Valid', 'Comparison (group1/group2)', 'Condition Numerator', 'Condition Denominator', '# of Ratios',
  'Group', 'AVG Group Quantity Numerator', 'AVG Group Quantity Denominator', 'AVG Log2 Ratio',
  'Absolute AVG Log2 Ratio', '% Change', 'Ratio', 'Pvalue', 'Qvalue', 'ProteinGroups', 'Genes',
  'UniProtIds', 'Organisms',
]


def rows_for(numerator, n_up, n_down, shift):
  out = []
  for i in range(len(GENES)):
    k = (i + shift) % len(GENES)
    if i < n_up:
      fc, q = 1.5 + 0.1 * i, 0.001 * (i + 1)
    elif i < n_up + n_down:
      fc, q = -1.5 - 0.1 * (i - n_up), 0.002 * (i - n_up + 1)
    elif i % 2 == 0:
      fc, q = (2.0 if i % 4 == 0 else -2.0), 0.2 + 0.01 * i      # big fold change, not significant
    else:
      fc, q = 0.1 * ((i % 7) - 3), 0.0005 * (i % 5 + 1)        # significant q, small fold change
    # The big-fold-change rows that go up pass on the raw p-value though not on the q-value,
    # so switching the significance metric to P-value changes the counts.
    p = 0.01 if fc == 2.0 else q / 4
    ratio = 2 ** fc
    den = 1000.0
    out.append([
      'True', f'{numerator} / {DENOMINATOR}', numerator, DENOMINATOR, '3', ACCESSIONS[k],
      f'{den * ratio:.4f}', f'{den:.4f}', f'{fc:.6f}', f'{abs(fc):.6f}', f'{(ratio - 1) * 100:.4f}',
      f'{ratio:.6f}', f'{p:.6e}', f'{q:.6e}', ACCESSIONS[k], GENES[k], ACCESSIONS[k], 'Homo sapiens',
    ])
  return out


lines = ['\t'.join(HEADER)]
for n, (numerator, up, down) in enumerate(COMPARISONS):
  lines += ['\t'.join(r) for r in rows_for(numerator, up, down, shift=7 * n)]
with open('candidates-3-comparisons.tsv', 'w', newline='\n') as f:
  f.write('\n'.join(lines) + '\n')
