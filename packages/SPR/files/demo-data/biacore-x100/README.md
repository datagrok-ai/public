# Biacore X100 runs — synthetic demo data

**These data are SYNTHETIC.** Nothing here was measured on an instrument. `generate.py` writes both
runs and their layout workbooks from a kinetic model plus pseudo-random noise, in the form of a
Biacore X100 curve export saved as CSV (paired `_X`/`_Y` columns, one pair per cycle, CR line ends,
1 Hz, time from the start of the cycle). The ligand and compound names are fictional.

## Regenerating

```
python3 generate.py            # rewrites the runs, the layouts and truth.json in this folder
python3 generate.py <folder>   # writes them somewhere else
```

Python 3 standard library only, fixed seed, so the output is byte-for-byte reproducible.
`truth.json` records the injections, the regeneration and the kinetics the runs were built from.

## The runs

| File | Layout | Run |
|---|---|---|
| `FC2-1_MCK.csv` | `MCK_layout.xlsx` | Multi-cycle: a startup cycle, then 26 cycles with one 180 s injection each (0 to 640 nM) |
| `FC2-1_SCK.csv` | `SCK_layout.xlsx` | Single-cycle: 21 cycles with five 180 s injections each (0.04 to 10.24 µM), buffer and compound rounds in turn |

Every cycle captures its ligand (about 2700 to 4200 RU), lets the surface settle, injects, and
regenerates back to the bare chip. Flow spikes mark the valve switches in all cycles, buffer ones too.

| Ligand | Run | Truth | What the plugin shows |
|---|---|---|---|
| Apt-101, Apt-101.2 | MCK | KD 10 nM (ka 1.5e6, kd 0.015) | Two replicate series that agree, KD about 9 nM: the surface lost after the injection speeds up the off-rate a little |
| Ctrl-01 | MCK | no binding | `no_binding`; its concentrated cycles end below the baseline |
| Apt-201 | SCK | KD 200 nM (ka 4.0e4, kd 0.008) | Three replicate cycles, one Rmax |
| Apt-202 | SCK | KD 300 nM (ka 2.0e4, kd 0.006) | Three replicate cycles, one Rmax |
| Ctrl-02 | SCK | no binding | The same solvent step at every injection, over a drifting surface: `no_binding` |
