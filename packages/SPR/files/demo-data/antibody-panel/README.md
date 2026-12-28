# Antibody panel — synthetic Biacore T200 demo data

**These data are SYNTHETIC.** Nothing here was measured on an instrument. `Antibody_Panel_T200.txt`
is written by `generate.py` from a kinetic model plus pseudo-random noise, in the tab-delimited,
CRLF, ISO-8859-1 layout of a Biacore T200 curve export (paired `_X`/`_Y` columns, one pair per
cycle, time aligned so the injection starts at 0 s). The antibody names are fictional.

## Regenerating

```
python3 generate.py            # rewrites Antibody_Panel_T200.txt and truth.json in this folder
python3 generate.py <folder>   # writes them somewhere else
```

Python 3 standard library only, fixed seed, so the output is byte-for-byte reproducible.
`truth.json` records the parameters the file was built from, the artifact cycle, and the expected
story for each antibody.

## The run

One antigen, five antibodies (mAb-01 to mAb-05), six cycles each: a 0 nM buffer blank followed by
6.25, 12.5, 25, 50 and 100 nM. Cycles are numbered 1 to 30 in order. Each cycle samples at 1 Hz
from -60 s to 780 s: 60 s of baseline, a 180 s association, a 600 s dissociation. Every cycle
carries about 0.2 RU of noise, a small bulk refractive-index step over the injection, and the same
slow settling drift, which the blank of each antibody removes (the plugin subtracts blanks by
default).

## What each antibody demonstrates

| Antibody | Cycles | Truth | What the plugin shows |
|---|---|---|---|
| mAb-01 | 1-6 | ka 4.0e5, kd 4.0e-4, KD 1.0 nM | Clean, strong 1:1 binder. Status `ok`. |
| mAb-02 | 7-12 | ka 3.0e5, kd 6.0e-3, KD 20 nM | Clean 1:1 binder, faster off-rate. Status `ok`. |
| mAb-03 | 13-18 | ka 2.5e5, kd 8.0e-4, KD 3.2 nM | True 1:1, but cycle 17 (50 nM) carries an air bubble in the association and a baseline shift after it. The default fit is `poor_fit`. Leave cycle 17 out in the Fit Kinetics dialog and the fit returns to `ok` with KD near the truth. |
| mAb-04 | 19-24 | two sites: KD 2.0 nM and KD 60 nM | A genuine two-phase binder. 1:1 Langmuir is `poor_fit`; the Heterogeneous ligand model in the Fit Kinetics dialog describes it and reports both KD1 and KD2. |
| mAb-05 | 25-30 | no binding | Bulk steps only. Reported as `no_binding`, with ka, kd and KD left empty. |

The Heterogeneous ligand model is meant for mAb-04 alone: fitted with it, the single-site
antibodies report `failed` ("fit 1:1 instead"), which is the expected answer for them.

The only product named here is the Biacore T200, the instrument whose export format the file imitates.
