#!/usr/bin/env python3
"""Builds files/demo/compounds.csv, the demo table of the Datagrid package.

Structures are real compounds from Datagrok's public demo file SPGI.csv (System:DemoFiles/chem/SPGI.csv on a
Datagrok server): the `Structure` molfiles (converted to SMILES here, stereo kept) and their `Core` R-group scaffolds
(the `Primary Scaffold` column). Every other value (ids, series names, projects, chemists, dates, assay results) is
invented, reproducible from SEED, and correlated with the series so colour coding shows patterns.

Run with python3 (standard library only; RDKit is not needed), from the package folder:
    python3 tools/make-demo.py --spgi <SPGI.csv> [--out <compounds.csv>]
The output defaults to files/demo/compounds.csv. The same SPGI.csv and SEED always give the same file.
"""

import argparse
import csv
import datetime
import math
import os
import random

SEED = 20261208
# The day the invented data was "taken". IC50 dates within 7 days before it are the fresh ones; a demo that wants
# freshness dots shifts every date by (today - SNAPSHOT).
SNAPSHOT = datetime.date(2026, 12, 7)

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_OUT = os.path.normpath(os.path.join(HERE, '..', 'files', 'demo', 'compounds.csv'))

# Series: the SPGI core (None = singletons, no core), how many compounds, and the series' invented profile.
# p: mean pIC50 / sd; logd: mean LogD; sol: log10 mean solubility [uM]; clint: mean Clint; herg: mean hERG pIC50;
# perm: weights Low/Medium/High; sel: log10 mean selectivity; reg: registration window; who: chemist weights.
SERIES = [
  dict(name='Triazoles', core='n1nc([*:3])n([*:2])c1[*:1]', n=90, project='Aurora',
       p=(6.3, 0.75), logd=2.7, sol=1.2, clint=45.0, herg=5.1, perm=(2, 5, 3), sel=1.1,
       reg=('2024-01-15', '2025-04-30'), who={'Elin Starkweather': 5, 'Bruno Kessling': 3, 'Ayla Moravec': 2}),
  dict(name='Aminopyrrolidines', core='CC1(N[*:1])CCN([*:2])C1', n=75, project='Borealis',
       p=(7.2, 0.65), logd=1.7, sol=1.8, clint=22.0, herg=5.4, perm=(3, 5, 2), sel=1.7,
       reg=('2024-06-01', '2025-10-31'), who={'Dario Quintel': 5, 'Signe Halvorsen': 4, 'Bruno Kessling': 1}),
  dict(name='Extended aminopyrrolidines', core='CC1(CN[*:1])CCN([*:2])C1', n=40, project='Borealis',
       p=(6.8, 0.6), logd=2.0, sol=1.7, clint=30.0, herg=5.7, perm=(2, 6, 2), sel=1.4,
       reg=('2025-01-10', '2025-12-15'), who={'Signe Halvorsen': 4, 'Kofi Ansell': 3}),
  dict(name='Branched pyrrolidines', core='C1CC(C[*:100])(N[*:1])C([*:101])N1[*:2]', n=35, project='Borealis',
       p=(7.7, 0.55), logd=2.3, sol=1.5, clint=26.0, herg=5.0, perm=(2, 4, 4), sel=2.1,
       reg=('2025-05-01', '2026-06-30'), who={'Kofi Ansell': 4, 'Dario Quintel': 2}),
  dict(name='Diazabicyclooctanes', core='C1C2CN([*:2])CC2CN1[*:1]', n=55, project='Cascade',
       p=(8.3, 0.55), logd=1.2, sol=2.15, clint=12.0, herg=4.6, perm=(1, 4, 5), sel=2.5,
       reg=('2025-09-01', '2026-11-25'), who={'Lena Vortmann': 5, 'Yuki Tanabe': 4}),
  dict(name='Hydroxypiperidines', core='OC1CN([*:2])CCC1N[*:1]', n=45, project='Cascade',
       p=(5.6, 0.55), logd=0.6, sol=2.25, clint=8.0, herg=4.4, perm=(6, 3, 1), sel=0.8,
       reg=('2024-03-01', '2025-02-28'), who={'Ayla Moravec': 4, 'Yuki Tanabe': 2}),
  dict(name='Singletons', core=None, n=20, project=None,
       p=(5.4, 0.9), logd=2.4, sol=1.4, clint=60.0, herg=5.0, perm=(3, 4, 3), sel=0.6,
       reg=('2024-01-01', '2026-11-20'), who={'Elin Starkweather': 1, 'Kofi Ansell': 1, 'Lena Vortmann': 1}),
]
PROJECTS = ['Aurora', 'Borealis', 'Cascade']
FRESH_RESULTS = 12       # IC50 results dated within the 7 days before SNAPSHOT (freshness dots)
MISSING_STRUCTURES = 3   # rows whose Structure is empty (everything else filled)
EMPTY_ID_ROWS = 1        # rows without an Id (the card header shows "-"), placed last


# ---------------------------------------------------------------- molfile V2000 -> SMILES (standard library only)

CHARGE_FIELD = {1: 3, 2: 2, 3: 1, 5: -1, 6: -2, 7: -3}
ORGANIC_VALENCES = {'B': (3,), 'C': (4,), 'N': (3, 5), 'O': (2,), 'P': (3, 5), 'S': (2, 4, 6),
                    'F': (1,), 'Cl': (1,), 'Br': (1,), 'I': (1,)}
CHARGED_VALENCE = {('N', 1): 4, ('N', -1): 2, ('O', 1): 3, ('O', -1): 1, ('C', -1): 3, ('C', 1): 3,
                   ('S', 1): 3, ('S', -1): 1}
BOND_SYMBOL = {1: '', 2: '=', 3: '#'}


class Mol:
  def __init__(self, atoms, bonds):
    self.atoms = atoms      # [{sym, x, y, chg, iso, val}]
    self.bonds = bonds      # [(a, b, order, stereo)], a is the wedge's narrow end
    self.adj = [[] for _ in atoms]
    for i, (a, b, order, _) in enumerate(bonds):
      self.adj[a].append((b, i))
      self.adj[b].append((a, i))

  def bond_sum(self, a):
    return sum(self.bonds[i][2] for _, i in self.adj[a])

  def implicit_h(self, a):
    at = self.atoms[a]
    s = self.bond_sum(a)
    if at['val']:
      return max(0, at['val'] - s)
    if at['chg']:
      target = CHARGED_VALENCE.get((at['sym'], at['chg']))
      if target is None:
        raise ValueError('no valence rule for %s%+d' % (at['sym'], at['chg']))
      return max(0, target - s)
    allowed = ORGANIC_VALENCES.get(at['sym'])
    if allowed is None:
      return 0
    for v in allowed:
      if v >= s:
        return v - s
    return 0


def parse_molfile(text):
  lines = text.replace('\r\n', '\n').split('\n')
  if 'V2000' not in lines[3]:
    raise ValueError('only V2000 molfiles are supported')
  na, nb = int(lines[3][0:3]), int(lines[3][3:6])
  atoms = []
  for line in lines[4:4 + na]:
    chg_field = int(line[36:39].strip() or 0)
    val_field = int(line[48:51].strip() or 0) if len(line) >= 51 else 0
    atoms.append(dict(sym=line[31:34].strip(), x=float(line[0:10]), y=float(line[10:20]),
                      chg=CHARGE_FIELD.get(chg_field, 0), iso=0, val=(0 if val_field == 15 else val_field)))
  bonds = []
  for line in lines[4 + na:4 + na + nb]:
    order = int(line[6:9])
    if order not in BOND_SYMBOL:
      raise ValueError('bond order %d is not supported' % order)
    bonds.append((int(line[0:3]) - 1, int(line[3:6]) - 1, order, int(line[9:12].strip() or 0)))
  props = lines[4 + na + nb:]
  if any(p.startswith('M  CHG') for p in props):
    for a in atoms:
      a['chg'] = 0
  for p in props:
    if p.startswith('M  CHG') or p.startswith('M  ISO'):
      n = int(p[6:9])
      for k in range(n):
        idx, value = int(p[9 + 8 * k:13 + 8 * k]) - 1, int(p[13 + 8 * k:17 + 8 * k])
        atoms[idx]['chg' if p.startswith('M  CHG') else 'iso'] = value
    if any(p.startswith(t) for t in ('M  RAD', 'M  RGP', 'M  ALS', 'M  STY')):
      raise ValueError('molfile property not supported: ' + p[:6])
  if any(a['sym'] in ('H', 'D', 'T', 'R#', '*', 'A', 'Q', 'L') for a in atoms):
    raise ValueError('explicit hydrogens, query atoms and R-groups are not supported')
  return Mol(atoms, bonds)


def smallest_ring_with_bond(mol, bond_index):
  a, b = mol.bonds[bond_index][0], mol.bonds[bond_index][1]
  dist = {a: 0}
  queue = [a]
  for u in queue:
    for v, i in mol.adj[u]:
      if i == bond_index or v in dist:
        continue
      dist[v] = dist[u] + 1
      if v == b:
        return dist[v] + 1
      queue.append(v)
  return 0


def has_stereo_double_bond(mol):
  """True when a double bond could carry E/Z (RDKit would read it from the 2D coordinates); such compounds are
  skipped because this converter writes no / \\ bonds."""
  for i, (a, b, order, stereo) in enumerate(mol.bonds):
    if order != 2 or stereo == 3:
      continue
    ring = smallest_ring_with_bond(mol, i)
    if 0 < ring < 8:
      continue
    if len(mol.adj[a]) >= 2 and len(mol.adj[b]) >= 2:
      return True
  return False


def _unit(dx, dy):
  n = math.hypot(dx, dy) or 1.0
  return dx / n, dy / n


def _det3(u, v, w):
  return (u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0]) +
          u[2] * (v[0] * w[1] - v[1] * w[0]))


def chirality(mol, center, order):
  """'@', '@@' or '' for `center`, its neighbours listed in SMILES order (None = the implicit H)."""
  wedge = {}
  for v, i in mol.adj[center]:
    a, b, _, stereo = mol.bonds[i]
    if a == center and stereo in (1, 6):
      wedge[v] = 1.0 if stereo == 1 else -1.0
  if not wedge or len(mol.adj[center]) < 3:
    return ''
  c = mol.atoms[center]
  vec = {}
  for v, _ in mol.adj[center]:
    ux, uy = _unit(mol.atoms[v]['x'] - c['x'], mol.atoms[v]['y'] - c['y'])
    vec[v] = (ux, uy, wedge.get(v, 0.0))
  if None in order:
    sx = sum(p[0] for p in vec.values())
    sy = sum(p[1] for p in vec.values())
    sz = sum(p[2] for p in vec.values())
    vec[None] = (-sx, -sy, -sz)
  if len(order) != 4:
    return ''
  p1, p2, p3, p4 = (vec[k] for k in order)
  d = _det3([p2[j] - p1[j] for j in range(3)], [p3[j] - p1[j] for j in range(3)],
            [p4[j] - p1[j] for j in range(3)])
  if abs(d) < 1e-3:
    raise ValueError('ambiguous wedge geometry at atom %d' % (center + 1))
  return '@' if d < 0 else '@@'


def to_smiles(mol):
  n = len(mol.atoms)
  visited = [False] * n
  parent = [-1] * n
  parent_bond = [-1] * n
  children = [[] for _ in range(n)]   # (child, bond) in visit order
  ring_open = [[] for _ in range(n)]  # (other, bond) where this atom is the ancestor
  ring_close = [[] for _ in range(n)]  # (other, bond) where this atom is the descendant
  seen_bonds = set()
  roots = []

  def dfs(root):
    stack = [(root, iter(sorted(mol.adj[root])))]
    visited[root] = True
    while stack:
      u, it = stack[-1]
      advanced = False
      for v, bi in it:
        if bi in seen_bonds:
          continue
        seen_bonds.add(bi)
        if visited[v]:
          ring_open[v].append((u, bi))
          ring_close[u].append((v, bi))
          continue
        visited[v] = True
        parent[v], parent_bond[v] = u, bi
        children[u].append((v, bi))
        stack.append((v, iter(sorted(mol.adj[v]))))
        advanced = True
        break
      if not advanced:
        stack.pop()

  for a in range(n):
    if not visited[a]:
      roots.append(a)
      dfs(a)

  digits = {}       # bond -> ring digit
  free = list(range(1, 100))
  out = []

  def ring_label(d):
    return str(d) if d < 10 else '%' + str(d)

  def atom_token(a, order):
    at = mol.atoms[a]
    h = mol.implicit_h(a)
    chiral = chirality(mol, a, order)
    if at['sym'] in ORGANIC_VALENCES and not at['chg'] and not at['iso'] and not chiral and not at['val']:
      return at['sym']
    s = '[' + (str(at['iso']) if at['iso'] else '') + at['sym'] + chiral
    if h:
      s += 'H' + (str(h) if h > 1 else '')
    if at['chg']:
      s += ('+' if at['chg'] > 0 else '-') + (str(abs(at['chg'])) if abs(at['chg']) > 1 else '')
    return s + ']'

  def write(a):
    # neighbour order as SMILES reads it: preceding atom, implicit H, ring bonds as written, branches, chain
    order = []
    if parent[a] >= 0:
      order.append(parent[a])
    if mol.implicit_h(a) == 1:
      order.append(None)
    ring_tokens = []
    for other, bi in sorted(ring_close[a], key=lambda t: digits[t[1]]):
      d = digits.pop(bi)
      ring_tokens.append(BOND_SYMBOL[mol.bonds[bi][2]] + ring_label(d))
      free.append(d)
      free.sort()
      order.append(other)
    for other, bi in ring_open[a]:
      d = free.pop(0)
      digits[bi] = d
      ring_tokens.append(BOND_SYMBOL[mol.bonds[bi][2]] + ring_label(d))
      order.append(other)
    order.extend(c for c, _ in children[a])
    out.append(atom_token(a, order))
    out.extend(ring_tokens)
    kids = children[a]
    for k, (c, bi) in enumerate(kids):
      branch = k < len(kids) - 1
      if branch:
        out.append('(')
      out.append(BOND_SYMBOL[mol.bonds[bi][2]])
      write(c)
      if branch:
        out.append(')')

  for k, r in enumerate(roots):
    if k:
      out.append('.')
    write(r)
  return ''.join(out)


def descriptors(mol):
  count = {}
  for a in mol.atoms:
    count[a['sym']] = count.get(a['sym'], 0) + 1
  heavy = len(mol.atoms)
  crude_logp = (-0.4 + 0.22 * count.get('C', 0) + 0.15 * count.get('F', 0) + 0.55 * count.get('Cl', 0) +
                0.65 * count.get('Br', 0) + 0.3 * count.get('S', 0) - 0.6 * count.get('N', 0) -
                0.5 * count.get('O', 0))
  return dict(heavy=heavy, logp=crude_logp)


# ---------------------------------------------------------------- selection of compounds from SPGI

def read_spgi(path):
  csv.field_size_limit(1 << 30)
  with open(path, newline='', encoding='utf-8') as f:
    return list(csv.DictReader(f))


def select_compounds(spgi_rows, rnd):
  """Compounds per series: real SPGI structures with the series' core, converted to SMILES; deterministic."""
  by_core = {}
  for index, r in enumerate(spgi_rows):
    by_core.setdefault(r['Core'] or None, []).append(index)
  picked = []
  seen_smiles = set()
  for s in SERIES:
    candidates = []
    for index in by_core.get(s['core'], []):
      molfile = spgi_rows[index]['Structure']
      try:
        mol = parse_molfile(molfile)
        if has_stereo_double_bond(mol) or len(mol.atoms) > 45:
          continue
        smiles = to_smiles(mol)
      except ValueError:
        continue
      if smiles in seen_smiles:
        continue
      seen_smiles.add(smiles)
      candidates.append(dict(spgi_index=index, molfile=molfile, smiles=smiles, mol=mol, series=s))
    if len(candidates) < s['n']:
      raise SystemExit('series %s: only %d usable compounds' % (s['name'], len(candidates)))
    picked.extend(rnd.sample(candidates, s['n']))
  return picked


# ---------------------------------------------------------------- invented values

def sig(value, digits=3):
  """A number with `digits` significant digits, written plainly (no exponent)."""
  if value == 0:
    return '0'
  decimals = digits - 1 - int(math.floor(math.log10(abs(value))))
  if decimals > 0:
    return '%.*f' % (decimals, round(value, decimals))
  return str(int(round(value, decimals)))


def day(text):
  return datetime.date.fromisoformat(text)


def weighted(rnd, weights):
  keys = list(weights)
  return rnd.choices(keys, weights=[weights[k] for k in keys])[0]


def invent(compounds, rnd):
  for c in compounds:
    c['desc'] = descriptors(c['mol'])
  stats = {}
  for s in SERIES:
    mine = [c['desc'] for c in compounds if c['series'] is s]
    stats[s['name']] = (sum(d['logp'] for d in mine) / len(mine), sum(d['heavy'] for d in mine) / len(mine))

  rows = []
  for c in compounds:
    s = c['series']
    mean_logp, mean_heavy = stats[s['name']]
    d = c['desc']
    row = {}
    start, end = day(s['reg'][0]), day(s['reg'][1])
    reg = start + datetime.timedelta(days=rnd.randint(0, (end - start).days))
    row['_reg'] = reg
    row['Series'] = s['name']
    row['Project'] = s['project'] or rnd.choice(PROJECTS)
    row['Chemist'] = weighted(rnd, s['who'])
    row['Primary Scaffold'] = s['core'] or ''
    row['Structure'] = c['smiles']

    logd = s['logd'] + 0.55 * (d['logp'] - mean_logp) + rnd.gauss(0, 0.35)
    logd = min(5.6, max(-1.4, logd))
    p = s['p'][0] + 0.3 * (logd - s['logd']) + 0.03 * (d['heavy'] - mean_heavy) + rnd.gauss(0, s['p'][1])

    # potency: tested unless registered too recently; qualifiers outside the assay range (1 nM .. 10 uM)
    delay = rnd.randint(6, 75)
    ic50_day = reg + datetime.timedelta(days=delay)
    tested = ic50_day <= SNAPSHOT and rnd.random() > 0.03
    row['IC50 [nM]'] = row['pIC50'] = row['IC50 Date'] = row['IC50 Curve ID'] = ''
    row['_p'] = None
    if tested:
      ic50 = 10 ** (9 - p)
      if ic50 < 1:
        text, p_shown = '<1', 9.0
      elif ic50 > 10000:
        text, p_shown = '>10000', 5.0
      else:
        text = sig(ic50)
        p_shown = 9 - math.log10(float(text))
      row['IC50 [nM]'] = text
      row['pIC50'] = '%.2f' % p_shown
      row['IC50 Date'] = ic50_day.isoformat()
      if rnd.random() > 0.04:
        row['IC50 Curve ID'] = str(rnd.randint(410000000, 489999999))
      row['_p'] = p

    # ADMET-like
    row['LogD'] = '%.2f' % logd if rnd.random() > 0.08 else ''
    sol = 10 ** (s['sol'] - 0.45 * (logd - s['logd']) + rnd.gauss(0, 0.3))
    row['Solubility [µM]'] = '' if rnd.random() < 0.06 else ('>200' if sol > 200 else '<1' if sol < 1 else sig(sol))
    clint = 10 ** (math.log10(s['clint']) + 0.25 * (logd - s['logd']) + rnd.gauss(0, 0.3))
    row['Clint [µL/min/mg]'] = '' if rnd.random() < 0.09 else '%.1f' % min(clint, 650.0)
    herg_p = s['herg'] + 0.4 * (logd - s['logd']) + rnd.gauss(0, 0.4)
    herg_um = 10 ** (6 - herg_p)
    row['hERG IC50 [µM]'] = '' if rnd.random() < 0.25 else ('>30' if herg_um > 30 else sig(herg_um, 2))
    perm_w = list(s['perm'])
    shift = 1 if logd > s['logd'] + 0.4 else -1 if logd < s['logd'] - 0.4 else 0
    if shift > 0:
      perm_w = [perm_w[0] * 0.5, perm_w[1], perm_w[2] * 1.8]
    elif shift < 0:
      perm_w = [perm_w[0] * 1.8, perm_w[1], perm_w[2] * 0.5]
    row['Permeability'] = '' if rnd.random() < 0.05 else rnd.choices(['Low', 'Medium', 'High'], weights=perm_w)[0]
    sel = 10 ** (s['sel'] + 0.35 * (p - s['p'][0]) + rnd.gauss(0, 0.35))
    row['Selectivity'] = '' if rnd.random() < 0.1 else ('%.1f' % sel if sel < 100 else '%d' % round(sel))

    # cell potency for the potent ones: biochemical IC50 shifted by permeability
    row['Cell IC50 [nM]'] = row['Cell IC50 Std Dev'] = ''
    if row['_p'] is not None and row['_p'] >= 6.3 and rnd.random() > 0.15:
      fold = {'High': 2.5, 'Medium': 6.0, 'Low': 18.0, '': 6.0}[row['Permeability']] * 10 ** rnd.gauss(0, 0.2)
      cell = 10 ** (9 - row['_p']) * fold
      row['Cell IC50 [nM]'] = sig(cell)
      if rnd.random() > 0.12:
        row['Cell IC50 Std Dev'] = sig(cell * rnd.uniform(0.08, 0.45), 2)

    rows.append(row)

  # a batch of results published in the last week, for compounds registered in the months before
  recent = [r for r in rows if r['_p'] is not None and
            SNAPSHOT - datetime.timedelta(days=240) <= r['_reg'] <= SNAPSHOT - datetime.timedelta(days=7)]
  for r in rnd.sample(recent, min(FRESH_RESULTS, len(recent))):
    r['IC50 Date'] = (SNAPSHOT - datetime.timedelta(days=rnd.randint(0, 6))).isoformat()

  # PK for the most potent tested compounds of each series (plus a few at random)
  for s in SERIES:
    mine = sorted((r for r in rows if r['Series'] == s['name'] and r['_p'] is not None), key=lambda r: -r['_p'])
    for r in mine[:max(2, len(mine) // 5)]:
      r['_pk'] = True
  for r in rows:
    r.setdefault('_pk', rnd.random() < 0.04)
    r['Species'] = r['Route'] = ''
    if r['_pk']:
      r['Species'] = rnd.choices(['Rat', 'Mouse', 'Dog'], weights=[7, 2, 1])[0]
      r['Route'] = rnd.choices(['PO', 'IV', ''], weights=[12, 7, 1])[0]
  return rows


def finish(rows, rnd):
  rows.sort(key=lambda r: (r['_reg'], r['Series'], r['Structure']))
  number = 100000 + rnd.randint(100, 900)
  for r in rows:
    number += rnd.randint(1, 37)
    r['Id'] = 'CPD-%06d' % number
    r['Registered'] = r['_reg'].isoformat()
  # newest first, as a project table lists them: the cards follow table order, so the freshest results come first
  rows.reverse()
  for r in rnd.sample(rows[30:len(rows) - EMPTY_ID_ROWS], MISSING_STRUCTURES):  # not among the first cards
    r['Structure'] = ''
  for r in rows[len(rows) - EMPTY_ID_ROWS:]:
    r['Id'] = ''
  return rows


COLUMNS = ['Id', 'Structure', 'Primary Scaffold', 'Series', 'Project', 'Chemist', 'Registered',
           'IC50 [nM]', 'pIC50', 'IC50 Date', 'IC50 Curve ID',
           'Cell IC50 [nM]', 'Cell IC50 Std Dev',
           'Solubility [µM]', 'LogD', 'Clint [µL/min/mg]', 'hERG IC50 [µM]', 'Permeability', 'Selectivity',
           'Species', 'Route']


def build(spgi_path):
  rnd = random.Random(SEED)
  compounds = select_compounds(read_spgi(spgi_path), rnd)
  return compounds, finish(invent(compounds, rnd), rnd)


def main():
  parser = argparse.ArgumentParser(description='Builds the Datagrid demo table.')
  parser.add_argument('--spgi', required=True, help="Datagrok's demo SPGI.csv")
  parser.add_argument('--out', default=DEFAULT_OUT, help='output CSV (default: %(default)s)')
  args = parser.parse_args()
  _, rows = build(args.spgi)
  os.makedirs(os.path.dirname(args.out), exist_ok=True)
  with open(args.out, 'w', newline='', encoding='utf-8') as f:
    w = csv.writer(f, lineterminator='\n')
    w.writerow(COLUMNS)
    for r in rows:
      w.writerow([r[c] for c in COLUMNS])
  print('%s: %d rows, %d bytes' % (args.out, len(rows), os.path.getsize(args.out)))


if __name__ == '__main__':
  main()
