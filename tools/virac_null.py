"""False-alarm rate of the VIRAC2 confirmation test: the same measurement as src/vet.py at random positions.

For each of N random positions 0.25-1.0 deg from a target (>= 6' from any known cluster), measure the VIRAC2
same-PM excess z at the target's PM (aperture r_ap vs 4-8' annulus) and the maximum of the aperture-minus-annulus
PM excess map over all PMs. Writes results/virac_null_<name>.csv.

  .venv/bin/python tools/virac_null.py --l 6.652 --b -1.890 --pmra -0.75 --pmdec -2.75 --name S1 --n 30
"""
import argparse, csv, os, sys
import numpy as np
from astropy.coordinates import SkyCoord
import astropy.units as u
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))
import vet
from catalogs import load_known

ap = argparse.ArgumentParser()
for k in ('l', 'b', 'pmra', 'pmdec'):
    ap.add_argument('--' + k, type=float, required=True)
ap.add_argument('--name', default='target'); ap.add_argument('--n', type=int, default=30)
ap.add_argument('--r-ap', type=float, default=2.26); ap.add_argument('--seed', type=int, default=7)
a = ap.parse_args()
rng = np.random.default_rng(a.seed)
K = load_known()
pm0 = np.array([a.pmra, a.pmdec])
out = os.path.join(os.path.dirname(__file__), '..', 'results', f'virac_null_{a.name}.csv')
rows = []
while len(rows) < a.n:
    rad, th = rng.uniform(0.25, 1.0), rng.uniform(0, 2 * np.pi)
    l, b = a.l + rad * np.cos(th) / np.cos(np.radians(a.b)), a.b + rad * np.sin(th)
    sep = np.hypot(((K['l'] - l + 180) % 360 - 180) * np.cos(np.radians(b)), K['b'] - b) * 60
    if sep.min() < 6:
        continue
    c = SkyCoord(l=l * u.deg, b=b * u.deg, frame='galactic').icrs
    try:
        v = vet.virac_cone(c.ra.deg, c.dec.deg, vet.R_OUT / 60)
    except Exception as e:
        print('skip', l, b, repr(e)[:80]); continue
    x, y = vet.offsets(v['RAJ2000'], v['DEJ2000'], c.ra.deg, c.dec.deg)
    r = np.hypot(x, y)
    sc = a.r_ap ** 2 / (vet.R_OUT ** 2 - vet.R_ANN ** 2)
    vap, vann = r < a.r_ap, (r > vet.R_ANN) & (r < vet.R_OUT)
    vin = (np.abs(v['pmRA'] - pm0[0]) < 0.75) & (np.abs(v['pmDE'] - pm0[1]) < 0.75)
    n_ap, n_bg = (vin & vap).sum(), (vin & vann).sum() * sc
    z = (n_ap - n_bg) / np.sqrt(max(n_bg, 1))
    bins = (np.arange(pm0[0] - 8, pm0[0] + 8.01, 0.5), np.arange(pm0[1] - 8, pm0[1] + 8.01, 0.5))
    zmap, _, _ = vet.pm_excess_map(v['pmRA'][vap], v['pmDE'][vap], v['pmRA'][vann], v['pmDE'][vann], sc, bins)
    rows.append(dict(l=round(l, 4), b=round(b, 4), N=int(n_ap), B=round(float(n_bg), 2), z_at_pm=round(float(z), 2),
                     zmap_max=round(float(zmap.max()), 2), min_sep_known=round(float(sep.min()), 1)))
    print(rows[-1], flush=True)
with open(out, 'w', newline='') as fh:
    w = csv.DictWriter(fh, list(rows[0])); w.writeheader(); w.writerows(rows)
zs = np.array([r['z_at_pm'] for r in rows]); zm = np.array([r['zmap_max'] for r in rows])
print(f'{a.name}: z at target PM: max {zs.max():.2f}, mean {zs.mean():.2f}, std {zs.std():.2f}; '
      f'map max over all PMs: median {np.median(zm):.2f}, max {zm.max():.2f}; n={len(rows)}')
