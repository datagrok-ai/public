#!/usr/bin/env python3
"""Synthetic Biacore X100 demo data: a multi-cycle (MCK) and a single-cycle (SCK) run with their layouts.

Nothing here was measured. Every cycle is the sum of what an X100 capture run shows: the capture of a
ligand, the captured surface settling, flow spikes at the valve switches, bulk refractive-index steps,
1:1 binding, a surface loss that grows with the analyte bound, the regeneration, and noise.
Standard library only, fixed seed: the output is reproducible byte for byte.
"""
import json
import math
import random
import sys
import zipfile
from pathlib import Path
from xml.sax.saxutils import escape

SEED = 20261228
NOISE_RU = 0.12
BASE_RU = 72.0       # the bare chip, before the capture and after the regeneration
CAPTURE_START, CAPTURE_END = 90, 175
SPIKE_RU = 5.0       # flow spikes, the same in every cycle

MCK = dict(
    file='FC2-1_MCK.csv', layout='MCK_layout.xlsx', length=1390, injections=[(330, 510)], regeneration=1040,
    washes=[700], top_M=640e-9,
    # numbered as an instrument numbers a run with other cycles in between; the first is the startup cycle
    cycles=[1, *range(15, 21), *range(27, 34), *range(47, 60)],
    series=['Apt-101', 'Ctrl-01', 'Apt-101.2', 'Ctrl-01'],
    concentrations_nM={'Apt-101': [0, 160, 40, 10, 2.5, 0.5], 'Apt-101.2': [0, 160, 40, 10, 2.5, 0.5],
                       'Ctrl-01': [0, 640, 160, 40, 10, 2.5, 0.5]})
SCK = dict(
    file='FC2-1_SCK.csv', layout='SCK_layout.xlsx', length=3300,
    injections=[(400 + 360 * k, 580 + 360 * k) for k in range(5)], regeneration=3100, washes=[2350, 2800],
    top_M=10.24e-6, cycles=list(range(1, 22)), series=['Apt-201', 'Apt-202', 'Ctrl-02'],
    rounds=7,  # buffer and compound in turn
    concentrations_uM=[0.04, 0.16, 0.64, 2.56, 10.24])

# capture: RU captured; drift: RU the surface settles by, over tau s; loss: RU the surface loses after an
# injection at saturation; bulk: RU of refractive-index step at the run's highest concentration; solvent: RU of
# step at every compound injection, whatever its concentration (a buffer mismatch);
# wander: how much the drift varies from cycle to cycle, which a blank cannot take away
LIGANDS = {
    'Apt-101': dict(ka=1.5e6, kd=0.015, rmax=34, capture=3150, drift=38, tau=170, loss=3, bulk=0.5, solvent=0),
    'Apt-101.2': dict(ka=1.5e6, kd=0.015, rmax=33, capture=3120, drift=33, tau=170, loss=3, bulk=0.5, solvent=0),
    'Ctrl-01': dict(ka=0, kd=0, rmax=0, capture=2740, drift=60, tau=210, loss=7, bulk=2, solvent=0),
    'Apt-201': dict(ka=4.0e4, kd=0.008, rmax=36, capture=2700, drift=-55, tau=1400, loss=0, bulk=0.5, solvent=0),
    'Apt-202': dict(ka=2.0e4, kd=0.006, rmax=30, capture=4150, drift=-70, tau=1400, loss=0, bulk=0.5, solvent=0),
    'Ctrl-02': dict(ka=0, kd=0, rmax=0, capture=3700, drift=80, tau=700, loss=0, bulk=0, solvent=2,
                    wander=0.03),
}
LOSS_HALF_M = 60e-9      # the concentration that costs half the loss
LOSS_TAU_S = 80


def binding(ligand, injections, concs, length):
    """1:1 response at each second, each injection starting from what the last one left."""
    ka, kd, rmax = ligand['ka'], ligand['kd'], ligand['rmax']
    out, r = [0.0] * (length + 1), 0.0
    if not rmax:
        return out
    for t in range(1, length + 1):
        c = next((c for (s, e), c in zip(injections, concs) if s < t <= e), 0.0)
        kobs = ka * c + kd
        req = rmax * ka * c / kobs
        r = req + (r - req) * math.exp(-kobs)
        out[t] = r
    return out


def cycle(rng, run, name, concs):
    """One cycle at 1 Hz from 1 s; `concs` in M, one per injection."""
    lig = LIGANDS[name]
    length = run['length'] + rng.randint(-1, 1)
    capture = lig['capture'] * rng.gauss(1, 0.008)
    base = BASE_RU + rng.gauss(0, 1)
    drift = lig['drift'] * rng.gauss(1, lig.get('wander', 0.002))
    bound = binding(lig, run['injections'], concs, length)
    spikes = [t for inj in run['injections'] for t in inj] + run['washes']
    out = []
    for t in range(1, length + 1):
        y = base + rng.gauss(0, NOISE_RU)
        if CAPTURE_START < t <= run['regeneration']:
            y += capture * (1 - math.exp(-(t - CAPTURE_START) / 22)) if t <= CAPTURE_END else \
                capture * (1 - math.exp(-(CAPTURE_END - CAPTURE_START) / 22))
            y += drift * (1 - math.exp(-max(0, t - CAPTURE_END) / lig['tau']))
            y += bound[t]
            for (start, end), c in zip(run['injections'], concs):
                if start < t <= end:
                    y += lig['bulk'] * c / run['top_M'] + (lig['solvent'] if c else 0)
                if t > end:
                    y -= lig['loss'] * c / (c + LOSS_HALF_M) * (1 - math.exp(-(t - end) / LOSS_TAU_S))
            for s in spikes:
                if s < t <= s + 2:
                    y += SPIKE_RU * (1 if t == s + 1 else -0.6)
        elif t > run['regeneration']:
            y -= 10 * math.exp(-(t - run['regeneration']) / 25)
        out.append(y)
    return out


def write_csv(path, numbers, cycles):
    """An X100 curve export saved as CSV by Excel for Mac: X/Y pairs, CR line ends, short cycles left blank."""
    rows = [','.join(f'Cycle={n}_Fc=2-1_{axis}' for n in numbers for axis in 'XY')]
    for i in range(max(map(len, cycles))):
        rows.append(','.join(f'{i + 1},{c[i]:.3f}' if i < len(c) else ',' for c in cycles))
    path.write_bytes(('\r'.join(rows) + '\r').encode('latin-1'))


def write_xlsx(path, rows):
    """A one-sheet workbook. A cell is None, a number, a string, or (formula, its value)."""
    strings = sorted({v for r in rows for v in r if isinstance(v, str)})

    def cell(v, ref):
        if v is None:
            return ''
        if isinstance(v, str):
            return f'<c r="{ref}" t="s"><v>{strings.index(v)}</v></c>'
        if isinstance(v, tuple):
            return f'<c r="{ref}"><f>{v[0]}</f><v>{v[1]!r}</v></c>'
        return f'<c r="{ref}"><v>{v!r}</v></c>'

    sheet = ''.join(f'<row r="{i}">' + ''.join(cell(v, f'{"ABCDEFG"[j]}{i}') for j, v in enumerate(r)) + '</row>'
                    for i, r in enumerate(rows, 1))
    main, rel = 'http://schemas.openxmlformats.org/spreadsheetml/2006/main', \
        'http://schemas.openxmlformats.org/officeDocument/2006/relationships'
    pkg, mime = 'http://schemas.openxmlformats.org/package/2006', \
        'application/vnd.openxmlformats-officedocument.spreadsheetml'
    parts = {
        '[Content_Types].xml': f'<Types xmlns="{pkg}/content-types"><Default Extension="rels" '
        'ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
        '<Default Extension="xml" ContentType="application/xml"/>'
        f'<Override PartName="/xl/workbook.xml" ContentType="{mime}.sheet.main+xml"/>'
        f'<Override PartName="/xl/worksheets/sheet1.xml" ContentType="{mime}.worksheet+xml"/>'
        f'<Override PartName="/xl/sharedStrings.xml" ContentType="{mime}.sharedStrings+xml"/></Types>',
        '_rels/.rels': f'<Relationships xmlns="{pkg}/relationships"><Relationship Id="rId1" '
        f'Type="{rel}/officeDocument" Target="xl/workbook.xml"/></Relationships>',
        'xl/workbook.xml': f'<workbook xmlns="{main}" xmlns:r="{rel}"><sheets>'
        '<sheet name="Sheet1" sheetId="1" r:id="rId1"/></sheets></workbook>',
        'xl/_rels/workbook.xml.rels': f'<Relationships xmlns="{pkg}/relationships"><Relationship Id="rId1" '
        f'Type="{rel}/worksheet" Target="worksheets/sheet1.xml"/><Relationship Id="rId2" '
        f'Type="{rel}/sharedStrings" Target="sharedStrings.xml"/></Relationships>',
        'xl/worksheets/sheet1.xml': f'<worksheet xmlns="{main}"><sheetData>{sheet}</sheetData></worksheet>',
        'xl/sharedStrings.xml': f'<sst xmlns="{main}" count="{len(strings)}" uniqueCount="{len(strings)}">'
        + ''.join(f'<si><t>{escape(s)}</t></si>' for s in strings) + '</sst>',
    }
    with zipfile.ZipFile(path, 'w') as z:
        for name, xml in parts.items():
            info = zipfile.ZipInfo(name, (1980, 1, 1, 0, 0, 0))  # no clock in the bytes
            z.writestr(info, '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n' + xml)


def main(out):
    rng = random.Random(SEED)

    plan = [(name, c) for name in MCK['series'] for c in MCK['concentrations_nM'][name]]
    cycles = [cycle(rng, {**MCK, 'regeneration': 310, 'length': 535}, 'Apt-101', [0.0])]
    cycles += [cycle(rng, MCK, name, [c * 1e-9]) for name, c in plan]
    write_csv(out / MCK['file'], MCK['cycles'], cycles)
    write_xlsx(out / MCK['layout'], [(name, 'Compound A' if c else 'Buffer', None, c) for name, c in plan])

    rows = [('SCK',), ('Capture 1', 'Sample 1'),
            ('Capture solution', 'Solution', *(f'Conc ({k + 1}) (µM)' for k in range(5)))]
    cycles, concs = [], SCK['concentrations_uM']
    for r in range(SCK['rounds']):
        for name in SCK['series']:
            row = len(rows) + 1
            cycles.append(cycle(rng, SCK, name, [c * 1e-6 * (r % 2) for c in concs]))
            # the dilution series is typed as formulas, as people do
            rows.append((name, 'Compound B', *((f'{"DEFG"[k]}{row}/4', concs[k]) for k in range(4)), concs[4])
                        if r % 2 else (name, 'Buffer', 0, 0, 0, 0, 0))
    write_csv(out / SCK['file'], SCK['cycles'], cycles)
    write_xlsx(out / SCK['layout'], rows)

    truth = dict(
        synthetic=True, seed=SEED, units=dict(ka='1/(M*s)', kd='1/s', KD='nM', Rmax='RU', time='s'), noise_RU=NOISE_RU,
        runs={run['file']: dict(layout=run['layout'], injections=run['injections'], regeneration=run['regeneration'])
              for run in (MCK, SCK)},
        ligands={n: dict(ka=v['ka'], kd=v['kd'], KD=round(v['kd'] / v['ka'] * 1e9, 3), Rmax=v['rmax'])
                 if v['rmax'] else 'no binding' for n, v in LIGANDS.items()})
    (out / 'truth.json').write_text(json.dumps(truth, indent=2) + '\n')


if __name__ == '__main__':
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent)
