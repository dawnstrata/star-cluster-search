"""The same tile search, run on VIRAC2 near-IR astrometry (VVV/VVVX; Smith et al. 2025; VizieR II/387) to reach the
dusty plane where Gaia is blind. Detector, merging, control and diagnostics are imported unchanged from search.py.

Differences from the Gaia run:
  * data: VIRAC2 sources with Ks < 15.5, UWE < 1.5, per-component PM error < 1.5 mas/yr (absolute PMs, Gaia frame).
    No parallax cut (VIRAC2 parallaxes are ~1 mas precise at these magnitudes).
  * fetch: a fixed global grid of 0.2 deg x 0.2 deg RA/Dec boxes (VizieR box search) touching the tile and its
    one-pixel nside-256 ring (~14' margin, as for Gaia); neighbouring tiles reuse boxes from an in-memory LRU cache;
    duplicates removed by srcid; stars outside tile + ring dropped.
  * colour windows: Ks vs J-Ks. A reddened old giant branch in Ks vs J-Ks is close to vertical (~0.3-0.5 mag wide),
    so the windows are J-Ks slices 0.6 mag wide stepped by 0.3 mag from 0.6 to 4.2, plus 'noJ' for stars too red or
    faint to have a J measurement, plus 'all'.
  * the star dict reuses the Gaia key names: g := Ks, bprp := J-Ks (so the control's magnitude bins are Ks bins).

  .venv/bin/python src/search_ir.py --lrange 2 10 --brange -1.5 2.0
"""
import argparse
import json
import os
import sys
import time
from collections import OrderedDict
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from astropy.coordinates import SkyCoord
import astropy.units as u

sys.path.insert(0, os.path.dirname(__file__))
import search as S  # noqa: E402
from net import http  # noqa: E402

TILE_DIR = os.path.join(S.ROOT, 'scan', 'tiles_ir')
BOX = 0.2
KSMAX = 15.5
COLS = ['srcid', 'RAJ2000', 'DEJ2000', 'pmRA', 'e_pmRA', 'pmDE', 'e_pmDE', 'UWE', 'Jmag', 'Ksmag']
_cache = OrderedDict()
_CACHE_MAX = 350
stats_net = dict(queries=0, bytes=0)


def ir_passes():
    out = [('all', lambda s: np.ones(len(s['g']), bool)),
           ('noJ', lambda s: ~np.isfinite(s['bprp']))]
    for c in np.arange(0.9, 3.91, 0.3):
        out.append((f'jk{c:.1f}', (lambda c_: (lambda s: np.abs(s['bprp'] - c_) < 0.3))(c)))
    return out


def box_key(ra, dec):
    j = int(np.floor((dec + 90) / BOX))
    dc = -90 + (j + 0.5) * BOX
    w = BOX / np.cos(np.radians(dc))
    i = int(np.floor(ra / w))
    return j, i


def box_centre(j, i):
    dc = -90 + (j + 0.5) * BOX
    w = BOX / np.cos(np.radians(dc))
    return (i + 0.5) * w, dc


def _fetch_box(key):
    if key in _cache:
        _cache.move_to_end(key)
        return _cache[key]
    ra, dec = box_centre(*key)
    params = {'-source': 'II/387/virac2', '-c': f'{ra:.6f} {dec:+.6f}', '-c.bd': f'{BOX}', '-out': ','.join(COLS),
              '-out.max': 'unlimited', 'Ksmag': f'<{KSMAX}', 'UWE': '<1.5', 'e_pmRA': '<1.5', 'e_pmDE': '<1.5'}
    for attempt in range(6):
        url = 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv' if attempt < 4 else 'https://vizier.cds.unistra.fr/viz-bin/asu-tsv'
        try:
            txt = http('GET', url, params=params, tries=3).text
            lines = [l for l in txt.splitlines() if l and not l.startswith('#')]
            if not lines or lines[0].split('\t')[0] != 'srcid':
                # an empty box (outside VVV/VVVX) is a valid VizieR TSV reply with comments only
                if txt.lstrip().startswith('#') and not lines:
                    d = {c: np.zeros(0) for c in COLS}
                    break
                raise ValueError(txt[:80])
            rows = [l.split('\t') for l in lines[3:] if l.count('\t') == len(COLS) - 1]
            f = lambda x: float(x) if x.strip() else np.nan
            d = {c: np.array([f(r[k]) for r in rows]) for k, c in enumerate(COLS)}
            break
        except (RuntimeError, ValueError):
            time.sleep(15 * (attempt + 1))
    else:
        raise RuntimeError(f'VIRAC2 box {key} failed')
    stats_net['queries'] += 1; stats_net['bytes'] += len(txt)
    _cache[key] = d
    if len(_cache) > _CACHE_MAX:
        _cache.popitem(last=False)
    return d


def fetch_tile(tile):
    """Boxes that touch the tile or its one-pixel nside-256 ring (~14' margin, as in the Gaia run).

    Returns the dict of stars inside tile + ring (dupes removed by srcid), with in_tile = HEALPix membership."""
    inner, ring = S.tile_pixels(tile)
    allowed = set(int(p) for p in np.concatenate([inner, ring]))
    c = S.HP_Q.healpix_to_skycoord(np.array(sorted(allowed)))
    keys = set()
    for ra, dec in zip(c.ra.deg, c.dec.deg):            # each nside-256 pixel (~14') touches <= 4 boxes (12')
        for dd in (-0.12, 0, 0.12):
            for dr in (-0.12, 0, 0.12):
                keys.add(box_key((ra + dr / np.cos(np.radians(dec))) % 360, dec + dd))
    keys = sorted(keys)
    with ThreadPoolExecutor(4) as ex:
        parts = list(ex.map(_fetch_box, keys))
    d = {k: np.concatenate([p[k] for p in parts]) for k in COLS}
    _, ui = np.unique(d['srcid'], return_index=True)
    d = {k: v[ui] for k, v in d.items()}
    cc = SkyCoord(d['RAJ2000'] * u.deg, d['DEJ2000'] * u.deg)
    pix = np.asarray(S.HP_Q.skycoord_to_healpix(cc))
    keep = np.isin(pix, list(allowed))
    d = {k: v[keep] for k, v in d.items()}
    d['in_tile'] = np.isin(pix[keep], inner)
    d['_coord'] = cc[keep]
    return d, len(keys)


def prepare(d, tile):
    c = S.HP_T.healpix_to_skycoord(tile).galactic
    l0, b0 = c.l.deg, c.b.deg
    g = d['_coord'].galactic
    x = ((g.l.deg - l0 + 180) % 360 - 180) * np.cos(np.radians(b0)) * 60
    y = (g.b.deg - b0) * 60
    keep = np.isfinite(d['pmRA'])
    s = dict(x=x[keep], y=y[keep], pmra=d['pmRA'][keep], pmdec=d['pmDE'][keep], g=d['Ksmag'][keep],
             bprp=(d['Jmag'] - d['Ksmag'])[keep], in_tile=d['in_tile'][keep], l=g.l.deg[keep], b=g.b.deg[keep])
    return s, (l0, b0)


def run_tile(tile, force=False, seed=0):
    out = os.path.join(TILE_DIR, f'{tile}.json')
    if os.path.exists(out) and not force:
        return json.load(open(out))
    t0 = time.time(); b0 = dict(stats_net)
    d, nbox = fetch_tile(tile)
    t_fetch = time.time() - t0
    s, lb0 = prepare(d, tile)
    P = ir_passes()
    peaks = S.diagnostics(s, [p for p in S.search_stars(s, lb0, tile, P) if p['in_tile']], P)
    rng = np.random.default_rng(seed + tile)
    sc = S.local_shuffle(s, rng)
    ctrl = S.diagnostics(sc, [p for p in S.search_stars(sc, lb0, tile, P) if p['in_tile']], P)
    res = dict(tile=int(tile), nside=S.NSIDE_TILE, survey='VIRAC2', l=lb0[0], b=lb0[1],
               area_deg2=float(S.HP_T.pixel_area.to(u.deg ** 2).value),
               n_fetched=int(len(d['srcid'])), n_used=int(s['in_tile'].sum()), cfg=dict(S.CFG, ksmax=KSMAX, box=BOX),
               net=dict(queries=stats_net['queries'] - b0['queries'], bytes=stats_net['bytes'] - b0['bytes'], boxes=nbox),
               t_fetch=round(t_fetch, 1), t_total=round(time.time() - t0, 1),
               peaks=peaks, control=ctrl, date=time.strftime('%Y-%m-%d %H:%M'))
    os.makedirs(TILE_DIR, exist_ok=True)
    json.dump(res, open(out, 'w'), default=float)
    return res


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--lrange', nargs=2, type=float)
    ap.add_argument('--brange', nargs=2, type=float)
    ap.add_argument('--tile', type=int)
    ap.add_argument('--force', action='store_true')
    a = ap.parse_args()
    tiles = [a.tile] if a.tile is not None else S.tiles_in_box(a.lrange[0], a.lrange[1], a.brange[0], a.brange[1])
    # process in order of Galactic longitude, then latitude, so neighbouring tiles share cached boxes
    cg = S.HP_T.healpix_to_skycoord(np.array(tiles)).galactic
    tiles = [int(t) for t in np.array(tiles)[np.lexsort((cg.b.deg, np.round(cg.l.deg, 0)))]]
    print(f'{len(tiles)} tiles', flush=True)
    nfail = 0
    for i, t in enumerate(tiles):
        try:
            r = run_tile(t, force=a.force)
            zs = sorted([p['z'] for p in r['peaks']], reverse=True)[:3]
            zc = sorted([p['z'] for p in r['control']], reverse=True)[:3]
            print(f"[{i + 1}/{len(tiles)}] tile {t} l={r['l']:.2f} b={r['b']:.2f} stars={r['n_used']} boxes={r['net']['boxes']} "
                  f"peaks={len(r['peaks'])} ctrl={len(r['control'])} top={np.round(zs, 1)} ctrl_top={np.round(zc, 1)} "
                  f"t={r['t_total']}s ({r['t_fetch']}s fetch)", flush=True)
            nfail = 0
        except Exception as e:
            print(f'[{i + 1}/{len(tiles)}] tile {t} FAILED: {e!r}'[:300], flush=True)
            nfail += 1
            if nfail >= 2:
                sys.exit('two tiles failed in a row: the VizieR mirror is probably down; stopping (rerun to resume)')
