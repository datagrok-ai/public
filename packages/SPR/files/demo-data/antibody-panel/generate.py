#!/usr/bin/env python3
"""Regenerates the SYNTHETIC antibody panel: Antibody_Panel_T200.txt and truth.json.

Python 3 standard library only, fixed seed, so the output is always the same:
    python3 generate.py [output folder]
"""
import json
import math
import random
import sys
from pathlib import Path

SEED = 20240611
T_START, T_ASSOC, T_END, DT = -60.0, 180.0, 780.0, 1.0  # s; the injection starts at 0
CONCENTRATIONS_NM = [0, 6.25, 12.5, 25, 50, 100]        # buffer blank, then a 2-fold series
NOISE_RU = 0.2
BULK_RU = 2.0           # refractive-index step of every injection, blanks included
BULK_PER_NM = 0.004     # and what the antibody's formulation buffer adds to it
DRIFT_RU, DRIFT_TAU = 4.0, 500.0  # the captured antigen settling, the same in every cycle

# Each binder is one or two independent 1:1 sites: ka 1/(M s), kd 1/s, Rmax RU.
ANTIBODIES = {
    'mAb-01': dict(sites=[(4.0e5, 4.0e-4, 110.0)], story='Clean, strong 1:1 binder; 1:1 Langmuir fits it, status ok, KD about 1 nM.'),
    'mAb-02': dict(sites=[(3.0e5, 6.0e-3, 95.0)], story='Clean 1:1 binder with a faster off-rate; status ok, KD about 19 nM, t-half about 2 min.'),
    'mAb-03': dict(sites=[(2.5e5, 8.0e-4, 100.0)],
                   story='True 1:1 binder; the artifact cycle distorts the default fit (poor_fit, KD about 3.6 nM). '
                         'Exclude that one cycle in Fit Kinetics: status ok, KD back to about 3.1 nM (truth 3.2 nM).'),
    'mAb-04': dict(sites=[(5.0e5, 3.0e-2, 85.0), (1.0e5, 2.0e-4, 55.0)],
                   story='Two classes of binding site: 1:1 Langmuir is poor_fit (residual about 6.8 %). '
                         'Heterogeneous ligand describes it: residual about 0.3 %, KD1 and KD2 near the two truths.'),
    'mAb-05': dict(sites=[], story='Non-binder: only bulk steps, so the fit reports no_binding and leaves ka, kd and KD empty.'),
}
ARTIFACT = dict(analyte='mAb-03', concentration=50, bubble_start=95.0, bubble_end=135.0, bubble_ru=25.0,
                shift_start=200.0, shift_seconds=15.0, shift_ru=-45.0)


def site(t, conc_m, ka, kd, rmax):
    """1:1 Langmuir response at t, the injection running from 0 to T_ASSOC."""
    if t <= 0 or conc_m == 0:
        return 0.0
    kobs = ka * conc_m + kd
    at = lambda s: rmax * ka * conc_m / kobs * (1 - math.exp(-kobs * s))
    return at(t) if t <= T_ASSOC else at(T_ASSOC) * math.exp(-kd * (t - T_ASSOC))


def artifact(t):
    """An air bubble crossing the flow cell in the association, then a step down of the baseline."""
    a = ARTIFACT
    y = 0.0
    if a['bubble_start'] < t < a['bubble_end']:
        y += a['bubble_ru'] * math.sin(math.pi * (t - a['bubble_start']) / (a['bubble_end'] - a['bubble_start']))
    if t > a['shift_start']:
        y += a['shift_ru'] * min(1.0, (t - a['shift_start']) / a['shift_seconds'])
    return y


def main(out):
    rng = random.Random(SEED)
    n = int((T_END - T_START) / DT) + 1
    cycles = []
    for analyte, spec in ANTIBODIES.items():
        for conc in CONCENTRATIONS_NM:
            cycle = len(cycles) + 1
            capture = rng.gauss(1.0, 0.01)  # the antigen level varies a little from cycle to cycle
            bulk = BULK_RU + BULK_PER_NM * conc + rng.gauss(0, 0.05)
            offset = rng.gauss(0, 0.3)
            bad = analyte == ARTIFACT['analyte'] and conc == ARTIFACT['concentration']
            if bad:
                ARTIFACT['cycle'] = cycle
            samples = []
            for i in range(n):
                t = T_START + i * DT
                y = offset + DRIFT_RU * math.exp(-(t - T_START) / DRIFT_TAU) + rng.gauss(0, NOISE_RU)
                y += capture * sum(site(t, conc * 1e-9, *s) for s in spec['sites'])
                if 0 < t <= T_ASSOC:
                    y += bulk
                if bad:
                    y += artifact(t)
                samples.append((t, y))
            cycles.append((cycle, analyte, conc, samples))

    header = '\t'.join(f'Cycle: {c}  {a}  {conc:g} nM_{axis}' for c, a, conc, _ in cycles for axis in 'XY')
    rows = ['\t'.join(f'{s[i][0]:g}\t{s[i][1]:.4g}' for *_, s in cycles) for i in range(n)]
    (out / 'Antibody_Panel_T200.txt').write_bytes(('\r\n'.join([header, *rows]) + '\r\n').encode('latin-1'))

    truth = dict(
        synthetic=True, seed=SEED, units=dict(ka='1/(M*s)', kd='1/s', KD='nM', Rmax='RU'),
        injection=dict(start_s=0, end_s=T_ASSOC, data_end_s=T_END), concentrations_nM=CONCENTRATIONS_NM,
        noise_RU=NOISE_RU, artifact=ARTIFACT,
        analytes={a: dict(cycles=[c for c, b, *_ in cycles if b == a],
                          sites=[dict(ka=ka, kd=kd, KD=round(kd / ka * 1e9, 4), Rmax=r) for ka, kd, r in s['sites']],
                          story=s['story']) for a, s in ANTIBODIES.items()})
    (out / 'truth.json').write_text(json.dumps(truth, indent=2) + '\n')


if __name__ == '__main__':
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent)
