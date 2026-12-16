"""Completeness: inject synthetic old clusters into real pilot tiles and run the unchanged detector.

Each synthetic cluster: n giants/HB stars brighter than G=19.5 (after the same quality cuts), a projected Plummer
profile with half-number radius r_h, a bulk PM copied from a random real field star of the tile (so the cluster
sits inside the field PM distribution: the hard case), per-star PM scatter equal to the Gaia errors of real stars
of similar magnitude in the tile plus 0.1 mas/yr intrinsic dispersion, and an old-population CMD at a random
distance modulus and reddening (cmdfilter.synth_old_population). Positions avoid known clusters (6') and each other.

Writes results/injections.csv: one row per injected cluster with the best z of any detector peak within 2' and
1.5 mas/yr of the truth (0 if none), so completeness can be read off at any threshold.

  .venv/bin/python src/inject.py --tiles 28889 ... --rounds 8 --per-round 3
"""
import argparse
import csv
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
import cmdfilter  # noqa: E402
import search as S  # noqa: E402
from catalogs import load_known  # noqa: E402

OUT = os.path.join(S.ROOT, 'results', 'injections.csv')
FIELDS = ['tile', 'round', 'x', 'y', 'l', 'b', 'n', 'rh', 'feh', 'dm', 'ebr', 'pmra', 'pmdec', 'n_g195',
          'z_best', 'cmd_best', 'Q_best', 'n_peaks_round']


def make_cluster(s, rng, x, y, n, rh, feh, dm, ebr):
    g, bprp = cmdfilter.synth_old_population(n, feh, dm, ebr, S.CFG['gmax'], rng)
    if len(g) == 0:
        return None
    k = rng.integers(len(s['pmra']))
    pm0 = s['pmra'][k], s['pmdec'][k]
    # Gaia PM error vs G in this tile, from real stars: median |pm residual| proxy = use errors via a G-binned table
    u_ = rng.random(len(g))
    R = rh * np.sqrt(u_ / (1 - u_))
    R = np.minimum(R, 10 * rh)
    th = rng.uniform(0, 2 * np.pi, len(g))
    err = np.interp(g, s['_eg'], s['_ee'])
    return dict(x=x + R * np.cos(th), y=y + R * np.sin(th),
                pmra=pm0[0] + rng.normal(0, 1, len(g)) * np.hypot(err, 0.1),
                pmdec=pm0[1] + rng.normal(0, 1, len(g)) * np.hypot(err, 0.1),
                g=g, bprp=bprp, in_tile=np.ones(len(g), bool), l=np.zeros(len(g)), b=np.zeros(len(g))), pm0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--tiles', nargs='+', type=int, required=True)
    ap.add_argument('--rounds', type=int, default=8)
    ap.add_argument('--per-round', type=int, default=3)
    ap.add_argument('--seed', type=int, default=1)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    known = load_known()
    new = not os.path.exists(OUT)
    fh = open(OUT, 'a', newline='')
    w = csv.DictWriter(fh, FIELDS)
    if new:
        w.writeheader()
    for tile in a.tiles:
        d = S.fetch_tile(tile, S.CFG['gmax'])
        s, (l0, b0) = S.prepare(d, tile)
        # PM error vs G (median of the two components), for the synthetic stars
        ee = np.hypot(d['pmra_error'], d['pmdec_error']) / np.sqrt(2)
        gb = np.arange(10, 19.6, 0.5)
        idx = np.digitize(d['phot_g_mean_mag'], gb)
        s['_eg'] = gb[:-1] + 0.25
        s['_ee'] = np.array([np.nanmedian(ee[idx == i]) if (idx == i).sum() > 5 else 1.0 for i in range(1, len(gb))])
        s['_ee'] = np.where(np.isfinite(s['_ee']), s['_ee'], 1.0)
        kx = ((known['l'] - l0 + 180) % 360 - 180) * np.cos(np.radians(b0)) * 60
        ky = (known['b'] - b0) * 60
        inner = s['in_tile']
        for r in range(a.rounds):
            truths, tries = [], 0
            while len(truths) < a.per_round and tries < 500:
                tries += 1
                j = rng.integers(inner.sum())
                x, y = s['x'][inner][j], s['y'][inner][j]
                if np.min(np.hypot(kx - x, ky - y)) < 6 or any(np.hypot(t['x'] - x, t['y'] - y) < 12 for t in truths):
                    continue
                n = int(rng.choice([8, 12, 16, 20, 30, 45, 70]))
                rh = float(rng.choice([0.5, 1.0, 2.0]))
                feh = str(rng.choice(['mp', 'mr']))
                dm = float(rng.uniform(13.5, 15.5)); ebr = float(rng.uniform(0.5, 3.5))
                made = make_cluster(s, rng, x, y, n, rh, feh, dm, ebr)
                if made is None:
                    continue
                cl, pm0 = made
                truths.append(dict(x=x, y=y, n=n, rh=rh, feh=feh, dm=dm, ebr=ebr, pmra=pm0[0], pmdec=pm0[1], cl=cl))
            s2 = {k: np.concatenate([s[k]] + [t['cl'][k] for t in truths]) for k in
                  ['x', 'y', 'pmra', 'pmdec', 'g', 'bprp', 'in_tile', 'l', 'b']}
            peaks = S.diagnostics(s2, S.search_stars(s2, (l0, b0)))
            for t in truths:
                best = dict(z=0.0, cmd='', Q=np.nan)
                for p in peaks:
                    if (np.hypot(p['x'] - t['x'], p['y'] - t['y']) < 2.0 and
                            np.hypot(p['pmra'] - t['pmra'], p['pmdec'] - t['pmdec']) < 1.5 and p['z'] > best['z']):
                        best = p
                w.writerow(dict(tile=tile, round=r, x=round(t['x'], 2), y=round(t['y'], 2),
                                l=round((l0 + t['x'] / 60 / np.cos(np.radians(b0))) % 360, 4),
                                b=round(b0 + t['y'] / 60, 4), n=t['n'], rh=t['rh'], feh=t['feh'],
                                dm=round(t['dm'], 2), ebr=round(t['ebr'], 2), pmra=round(t['pmra'], 2),
                                pmdec=round(t['pmdec'], 2), n_g195=len(t['cl']['g']),
                                z_best=round(float(best['z']), 2), cmd_best=best['cmd'],
                                Q_best=round(float(best['Q']), 2) if np.isfinite(best['Q']) else '',
                                n_peaks_round=len(peaks)))
            fh.flush()
            print(f'tile {tile} round {r}: ' + ', '.join(
                f"n={t['n']} rh={t['rh']}" for t in truths), flush=True)
    fh.close()


if __name__ == '__main__':
    main()
