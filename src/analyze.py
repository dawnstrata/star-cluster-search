"""Aggregate tile results: false-alarm calibration from controls, known-cluster recovery, completeness, candidates.

  .venv/bin/python src/analyze.py            # writes results/*.csv, results/summary.json, results/*.png
"""
import csv
import glob
import json
import os
import sys

import numpy as np
from astropy.coordinates import SkyCoord
import astropy.units as u

sys.path.insert(0, os.path.dirname(__file__))
import search as S  # noqa: E402
from catalogs import load_known  # noqa: E402

RES = os.path.join(S.ROOT, 'results')
QMIN = 3.0
ZGRID = np.round(np.arange(4.5, 15.01, 0.25), 2)


def match_known(l, b, known, min_r=3.0, max_r=10.0):
    """Index list of known objects whose (catalogue radius, clipped to [3', 10']) covers (l, b)."""
    dl = ((known['l'] - l + 180) % 360 - 180) * np.cos(np.radians(b)) * 60
    db = (known['b'] - b) * 60
    sep = np.hypot(dl, db)
    rad = np.clip(np.nan_to_num(known['r'], nan=min_r), min_r, max_r)
    return np.flatnonzero(sep < rad), sep


TILES = S.TILE_DIR
VETO = None
MIN_N = 0
INJ = os.path.join(RES, 'injections.csv')


def load_tiles():
    return [json.load(open(f)) for f in sorted(glob.glob(os.path.join(TILES, '*.json')))]


def main():
    os.makedirs(RES, exist_ok=True)
    tiles = load_tiles()
    known = load_known()
    area = sum(t['area_deg2'] for t in tiles)
    rows = {'search': [], 'control': []}
    isgc = known['source'] == 'Vasiliev+Baumgardt2021'
    for t in tiles:
        for kind, key in (('search', 'peaks'), ('control', 'control')):
            for p in t[key]:
                idx, sep = match_known(p['l'], p['b'], known)
                # also "known": a catalogued GC (VB21, which has PMs) with the same PM within 30' (in the control, a cluster's PMs
                # are spread over its 30' shuffle cell and the cell edge makes peaks at that PM away from it)
                pmm = np.flatnonzero(isgc & (sep < 30) & (np.hypot(known['pmra'] - p['pmra'], known['pmdec'] - p['pmdec']) < 1.5))
                names = sorted(set(known['name'][idx])) + [f"pm~{n}" for n in sorted(set(known['name'][pmm]))]
                p2 = dict(tile=t['tile'], **{k: p.get(k) for k in
                          ['l', 'b', 'pmra', 'pmdec', 'z', 'N', 'B', 'box', 'cmd', 'n_pass', 'z_all', 'z_cmd',
                           'z_sky', 'Q', 'f_field', 'exc_all', 'g_med', 'bprp_med']})
                p2['known'] = ';'.join(names[:4])
                p2['nearest_known'] = f"{known['name'][np.argmin(sep)]} ({np.min(sep):.1f}')"
                rows[kind].append(p2)

    # optional veto of one PM cell (e.g. the Sgr A* reflex PM, where bulge giants seen through dust holes pile up and the
    # 30' shuffled control cannot cancel small-scale extinction structure); applied identically to search and control
    if VETO:
        vx, vy, vr = VETO
        for kind in rows:
            rows[kind] = [p for p in rows[kind] if np.hypot(p['pmra'] - vx, p['pmdec'] - vy) > vr]
    # optional floor on the aperture count N, applied identically to search and control: removes the 8-11-star
    # peaks in the far tails of the PM distribution, where every background estimate is ~0 and z is meaningless
    if MIN_N:
        for kind in rows:
            rows[kind] = [p for p in rows[kind] if p['N'] >= MIN_N or p['known']]
    # --- false-alarm calibration: unmatched peaks above z (and Q) in search vs control
    def count(kind, z, qmin=0):
        return sum(1 for p in rows[kind] if not p['known'] and p['z'] >= z and (p['Q'] or 0) >= qmin)
    curve = [dict(z=float(z), search=count('search', z), control=count('control', z),
                  search_q3=count('search', z, 3), control_q3=count('control', z, 3)) for z in ZGRID]
    # threshold: lowest z at which the control has <= 1 unmatched peak over the whole pilot (Q >= 3 variant too)
    z_star = next((c['z'] for c in curve if c['control'] <= 1), None)
    z_star_q = next((c['z'] for c in curve if c['control_q3'] <= 1), None)

    # --- known-cluster recovery (GCs: Harris, VB21, SIMBAD GlC; OCs: HR23 with PM)
    tile_ids = set(t['tile'] for t in tiles)
    kc = SkyCoord(l=known['l'] * u.deg, b=known['b'] * u.deg, frame='galactic').icrs
    in_area = np.isin(S.HP_T.skycoord_to_healpix(kc), list(tile_ids))
    rec = []
    seen = set()
    order = np.argsort([0 if s_ == 'Vasiliev+Baumgardt2021' else 1 for s_ in known['source']], kind='stable')
    for i in [k for k in order if in_area[k]]:
        src, typ, name = known['source'][i], known['type'][i], known['name'][i]
        is_gc = src in ('Harris2010', 'Vasiliev+Baumgardt2021') or (src == 'SIMBAD' and typ == 'GlC')
        is_hr = src == 'Hunt+Reffert2023'
        if not (is_gc or is_hr):
            continue
        kind = 'GC' if is_gc else 'HR'
        if any(k == kind and np.hypot(((known['l'][i] - sl + 180) % 360 - 180) * np.cos(np.radians(sb)),
                                      known['b'][i] - sb) * 60 < 3 for sl, sb, k in seen):
            continue  # same object from another catalogue
        seen.add((known['l'][i], known['b'][i], kind))
        best = None
        for p in rows['search']:
            dl = ((p['l'] - known['l'][i] + 180) % 360 - 180) * np.cos(np.radians(p['b'])) * 60
            sep = np.hypot(dl, (p['b'] - known['b'][i]) * 60)
            rmatch = max(3.0, min(np.nan_to_num(known['r'][i], nan=3), 6.0))
            pm_ok = (not np.isfinite(known['pmra'][i]) or
                     np.hypot(p['pmra'] - known['pmra'][i], p['pmdec'] - known['pmdec'][i]) < 1.5)
            if sep < rmatch and pm_ok and (best is None or p['z'] > best['z']):
                best = dict(p, sep=sep)
        rec.append(dict(name=name, source=src, kind='GC' if is_gc else 'HR23', type=typ,
                        l=round(known['l'][i], 3), b=round(known['b'][i], 3),
                        pmra=known['pmra'][i], pmdec=known['pmdec'][i],
                        z=round(best['z'], 2) if best else 0.0, Q=round(best['Q'], 2) if best and best['Q'] else '',
                        sep=round(best['sep'], 2) if best else '', cmd=best['cmd'] if best else ''))

    # --- injections
    inj = list(csv.DictReader(open(INJ))) if os.path.exists(INJ) else []

    def completeness(z, qmin=0):
        out = {}
        for n in sorted(set(int(r['n']) for r in inj)):
            sel = [r for r in inj if int(r['n']) == n]
            hit = [r for r in sel if float(r['z_best']) >= z and (float(r['Q_best'] or 0) >= qmin)]
            out[n] = (len(hit), len(sel))
        return out

    # --- candidates: unmatched search peaks above threshold
    # Primary selection (fixed before looking at candidates' identities): PM-concentration Q >= 3 and z above the
    # level where the shuffled-PM control has <= 1 unmatched peak with Q >= 3 over the whole pilot.
    zc = z_star_q if z_star_q is not None else ZGRID[-1]
    passq = lambda p: (p['Q'] or 0) >= QMIN
    cands = sorted([p for p in rows['search'] if not p['known'] and p['z'] >= zc and passq(p)], key=lambda p: -p['z'])
    ctrl_above = sorted([p for p in rows['control'] if not p['known'] and p['z'] >= zc - 1.0 and passq(p)],
                        key=lambda p: -p['z'])
    # second list: below threshold but notable (z >= zc - 1, Q >= 3) -- for comparison with the same control slice
    near = sorted([p for p in rows['search'] if not p['known'] and zc - 1.0 <= p['z'] < zc and passq(p)],
                  key=lambda p: -p['z'])

    def write(name, rr):
        if not rr:
            open(os.path.join(RES, name), 'w').write('')
            return
        keys = list(rr[0].keys())
        with open(os.path.join(RES, name), 'w', newline='') as fh:
            w = csv.DictWriter(fh, keys)
            w.writeheader()
            for r in rr:
                w.writerow({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()})
    write('pilot_candidates.csv', cands)
    write('pilot_control_top.csv', ctrl_above)
    write('pilot_subthreshold.csv', near)
    # alternative selection: z only (no Q cut), at the z where the control has <= 1 unmatched peak of any Q
    zz = z_star if z_star is not None else ZGRID[-1]
    cands_z = sorted([p for p in rows['search'] if not p['known'] and p['z'] >= zz], key=lambda p: -p['z'])
    ctrl_z = sorted([p for p in rows['control'] if not p['known'] and p['z'] >= zz], key=lambda p: -p['z'])
    write('pilot_candidates_zonly.csv', cands_z)
    write('pilot_control_zonly.csv', ctrl_z)
    write('known_recovery.csv', rec)
    write('fa_curve.csv', curve)

    gcs = [r for r in rec if r['kind'] == 'GC']
    hrs = [r for r in rec if r['kind'] == 'HR23']
    summ = dict(
        n_tiles=len(tiles), area_deg2=round(area, 2),
        stars_searched=int(sum(t['n_used'] for t in tiles)),
        bytes_streamed=int(sum(t['net']['bytes'] for t in tiles)),
        peaks_search=len(rows['search']), peaks_control=len(rows['control']),
        z_threshold_control_le1=z_star, z_threshold_control_le1_Q3=z_star_q,
        known_gc_in_area=len(gcs),
        known_gc_recovered_at_threshold=sum(r['z'] >= zc and (r['Q'] or 0) >= QMIN for r in gcs),
        known_gc_recovered_z6=sum(r['z'] >= 6 for r in gcs),
        hr23_in_area=len(hrs), hr23_recovered_at_threshold=sum(r['z'] >= zc and (r['Q'] or 0) >= QMIN for r in hrs),
        hr23_recovered_z6=sum(r['z'] >= 6 for r in hrs),
        n_injected=len(inj),
        completeness_at_threshold={str(k): v for k, v in completeness(zc, QMIN).items()},
        completeness_z_only={str(k): v for k, v in completeness(zc).items()},
        n_candidates=len(cands),
        zonly_threshold=z_star, zonly_n_candidates=len(cands_z), zonly_n_control=len(ctrl_z),
        zonly_known_gc_recovered=sum(r['z'] >= (z_star or 99) for r in gcs),
        zonly_completeness={str(k): v for k, v in completeness(z_star or 99).items()},
        n_control_unmatched_at_threshold=sum(1 for p in rows['control'] if not p['known'] and p['z'] >= zc and passq(p)),
        n_subthreshold_search=len(near),
        n_subthreshold_control=sum(1 for p in rows['control'] if not p['known'] and zc - 1 <= p['z'] < zc and passq(p)),
    )
    json.dump(summ, open(os.path.join(RES, 'summary.json'), 'w'), indent=1, default=float)
    print(json.dumps(summ, indent=1, default=float))
    print('\nFA curve (unmatched peaks above z): z search control | Q>=3: search control')
    for c in curve[::2]:
        print(f"{c['z']:6.2f} {c['search']:6d} {c['control']:6d} | {c['search_q3']:6d} {c['control_q3']:6d}")
    print('\nKnown GCs:')
    for r in sorted(gcs, key=lambda r: -r['z']):
        print(f"  {r['name']:20s} {r['source']:24s} l={r['l']:7.3f} b={r['b']:7.3f} z={r['z']:5.1f} Q={r['Q']} {r['cmd']}")
    print('\nTop candidates:')
    for p in cands[:30]:
        print(f"  l={p['l']:.3f} b={p['b']:.3f} pm=({p['pmra']:.2f},{p['pmdec']:.2f}) z={p['z']:.1f} N={p['N']} "
              f"B={p['B']:.1f} box={p['box']} {p['cmd']} Q={p['Q']:.1f} zsky={p['z_sky']:.1f} near {p['nearest_known']}")
    lab = []
    vt = os.path.join(RES, 'vet_targets_search.csv')
    vt = list(csv.DictReader(open(vt))) if os.path.exists(vt) else []
    for p in cands_z:
        nm = [v['name'] for v in vt if abs(float(v['l']) - p['l']) < 0.01 and abs(float(v['b']) - p['b']) < 0.01]
        lab.append(dict(p, label=nm[0] if nm else f"z={p['z']:.1f}"))
    plots(curve, inj, zc, zz, tiles, known, lab, gcs)


def plots(curve, inj, zc, zz=None, tiles=None, known=None, cands=(), gcs=()):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(17, 4.6))
    z = [c['z'] for c in curve]
    ax[0].semilogy(z, [max(c['search'], 0.5) for c in curve], 'k-', label='search (unmatched)')
    ax[0].semilogy(z, [max(c['control'], 0.5) for c in curve], 'r--', label='shuffled-PM control')
    ax[0].semilogy(z, [max(c['search_q3'], 0.5) for c in curve], 'k-', alpha=0.4, label=f'search, Q≥{QMIN:g}')
    ax[0].semilogy(z, [max(c['control_q3'], 0.5) for c in curve], 'r--', alpha=0.4, label=f'control, Q≥{QMIN:g}')
    ax[0].axvline(zc, color='gray', lw=0.8)
    ax[0].set_xlabel('peak significance z'); ax[0].set_ylabel('peaks ≥ z not matching any known cluster')
    ax[0].legend(fontsize=8); ax[0].set_title('False alarms: search vs control (0.5 = none)')
    if inj:
        ns = sorted(set(int(r['n']) for r in inj))
        sels = [('z ≥ 6 (reference only: ~900 false alarms)', lambda r: float(r['z_best']) >= 6, ':')]
        if zz is not None:
            sels.append((f'z ≥ {zz:g}', lambda r: float(r['z_best']) >= zz, '--'))
        sels.append((f'z ≥ {zc:g}, Q ≥ {QMIN:g}', lambda r: float(r['z_best']) >= zc and float(r['Q_best'] or 0) >= QMIN, '-'))
        for lab, fn, ls in sels:
            f = [np.mean([fn(r) for r in inj if int(r['n']) == n]) for n in ns]
            ax[1].plot(ns, f, 'o' + ls, label=lab)
        ax[1].set_xscale('log'); ax[1].set_xlabel('injected members with G < 19.5'); ax[1].set_ylabel('recovered fraction')
        ax[1].set_ylim(-0.03, 1.03); ax[1].legend(fontsize=8); ax[1].set_title(f'Completeness ({len(inj)} injections)')
    if tiles:
        from astropy_healpix import HEALPix
        for t in tiles:
            cb = S.HP_T.boundaries_skycoord(t['tile'], step=4).galactic
            lb = ((cb.l.deg + 180) % 360) - 180
            ax[2].fill(lb.ravel(), cb.b.deg.ravel(), fc='0.92', ec='0.6', lw=0.5)
        for r in gcs:
            ll = (r['l'] + 180) % 360 - 180
            ax[2].plot(ll, r['b'], 'o', mfc='none', mec='b', ms=9)
            ax[2].text(ll, r['b'] + 0.12, r['name'], fontsize=6, ha='center', color='b')
        for i, p in enumerate(cands):
            ll = (p['l'] + 180) % 360 - 180
            ax[2].plot(ll, p['b'], 'r*', ms=10)
            ax[2].text(ll + 0.15, p['b'] + 0.1, p.get('label', ''), fontsize=8, ha='right', color='r')
        ax[2].invert_xaxis(); ax[2].set_xlabel('l (deg)'); ax[2].set_ylabel('b (deg)'); ax[2].set_aspect('equal')
        ax[2].set_title('Pilot tiles, known GCs (blue), peaks above a threshold (red)')
    fig.tight_layout()
    fig.savefig(os.path.join(RES, 'validation.png'), dpi=120)


if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument('--tiles', default=S.TILE_DIR, help='folder of tile JSONs')
    ap.add_argument('--out', default=RES, help='output folder')
    ap.add_argument('--inj', default=None, help='injection CSV (default: <out>/injections.csv)')
    ap.add_argument('--veto-pm', default=None, help='pmra,pmdec,radius (mas/yr): drop peaks in this PM disc, e.g. -3.16,-5.59,1.0')
    ap.add_argument('--min-n', type=int, default=0, help='drop unmatched peaks with fewer than this many stars (search and control)')
    a = ap.parse_args()
    MIN_N = a.min_n
    VETO = tuple(float(x) for x in a.veto_pm.split(',')) if a.veto_pm else None
    TILES, RES = os.path.abspath(a.tiles), os.path.abspath(a.out)
    INJ = a.inj or os.path.join(RES, 'injections.csv')
    main()
