"""Tile-by-tile search for compact co-moving stellar overdensities in Gaia DR3 (streamed; nothing bulky stored).

Tiles are HEALPix nside=64 (nested, ICRS) pixels, ~0.84 deg^2. Each tile's stars are fetched as the nside=256
pixels inside it plus a one-pixel ring around it (~14' margin), by Gaia source_id range (the table's primary key,
so each query takes a few seconds and stays below ESA's 50 000-row anonymous cap). Results for each tile go to
scan/tiles/<tile>.json: peak lists for the search and for a locally-shuffled-PM control, plus bookkeeping.

Detector (per tile, per CMD pass, per sky scale):
  4-D histogram in (x, y, pmra, pmdec) with 1' sky pixels and 0.5 mas/yr PM bins
  N = counts in a sky box (2' or 4') x PM box (1.5 x 1.5 mas/yr)
  B = expected counts from a 16' x 16' sky box at the same PM (aperture excluded), scaled by area
  z = Gaussian-equivalent Poisson significance of N given B.
Peaks are local maxima of z (connected regions above threshold); peaks from all passes/scales are merged within
2.5' and 1.5 mas/yr, keeping the most significant.

Usage:
  .venv/bin/python src/search.py --lrange 1 11 --brange -4.5 -1.5          # run/resume a region
  .venv/bin/python src/search.py --tile 12345                               # one tile
"""
import argparse
import json
import os
import sys
import time
from collections import OrderedDict

import numpy as np
from scipy import ndimage, stats
from astropy.coordinates import SkyCoord
import astropy.units as u
from astropy_healpix import HEALPix

sys.path.insert(0, os.path.dirname(__file__))
import cmdfilter  # noqa: E402
from net import http  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TILE_DIR = os.path.join(ROOT, 'scan', 'tiles')
NSIDE_TILE, NSIDE_Q = 64, 256
HP_T = HEALPix(nside=NSIDE_TILE, order='nested', frame='icrs')
HP_Q = HEALPix(nside=NSIDE_Q, order='nested', frame='icrs')

CFG = dict(gmax=19.5, ruwe_max=1.4, plx_far=0.25, plx_nsig=2.0,
           sky_pix=1.0, pm_bin=0.5, sky_boxes=(2, 4), pm_box=3, bg_box=16, bg_pm_box=7, min_n=8,
           z_store=4.5, min_excess=4, merge_sky=2.5, merge_pm=1.5, shuffle_cell=30.0,
           bg_mode='box', pm_broad=13, ratio_min=20)
COLS = ['ra', 'dec', 'parallax', 'parallax_error', 'pmra', 'pmdec', 'pmra_error', 'pmdec_error',
        'phot_g_mean_mag', 'bp_rp', 'ruwe']

# ---------------------------------------------------------------- data access (in-memory LRU of nside-256 pixels)
_cache = OrderedDict()
_CACHE_MAX = 150
stats_net = dict(queries=0, bytes=0, rows=0, seconds=0.0)


def _fetch_qpix(p, gmax):
    if p in _cache:
        _cache.move_to_end(p)
        return _cache[p]
    lo = p * (4 ** (12 - 8)) * 2 ** 35
    hi = (p + 1) * (4 ** (12 - 8)) * 2 ** 35 - 1
    adql = (f"SELECT {', '.join(COLS)} FROM gaiadr3.gaia_source WHERE source_id BETWEEN {lo} AND {hi} "
            f"AND phot_g_mean_mag < {gmax} AND pmra IS NOT NULL AND ruwe < {CFG['ruwe_max']} "
            f"AND parallax - {CFG['plx_nsig']} * parallax_error < {CFG['plx_far']}")
    t0 = time.time()
    for attempt in range(6):
        try:
            r = http('POST', 'https://gea.esac.esa.int/tap-server/tap/sync',
                     data=dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=adql), timeout=(20, 120))
            txt = r.text
            if not txt.startswith('ra,dec'):
                raise ValueError(txt[:120])
            break
        except (RuntimeError, ValueError) as e:
            err = e
            time.sleep(20 * (attempt + 1))
    else:
        # fall back to the GAVO copy (same source_id scheme)
        txt = http('POST', 'https://dc.g-vo.org/tap/sync', data=dict(
            REQUEST='doQuery', LANG='ADQL', FORMAT='csv', MAXREC=1000000,
            QUERY=adql.replace('gaiadr3.gaia_source', 'gaia.dr3lite').replace(
                'bp_rp', 'phot_bp_mean_mag - phot_rp_mean_mag AS bp_rp'))).text
        if not txt.startswith('ra,dec'):
            raise RuntimeError(f'pixel {p}: ESA failed ({err!r}) and GAVO failed: {txt[:100]!r}')
    n = txt.count('\n') - 1
    if n >= 49999:
        raise RuntimeError(f'pixel {p} hit the 50k row cap; use a finer query level')
    arr = np.loadtxt(txt.splitlines()[1:], delimiter=',', ndmin=2,
                     converters={i: (lambda s: float(s) if s.strip() else np.nan) for i in range(len(COLS))}) \
        if n > 0 else np.zeros((0, len(COLS)))
    stats_net['queries'] += 1; stats_net['bytes'] += len(txt); stats_net['rows'] += n
    stats_net['seconds'] += time.time() - t0
    d = {c: arr[:, i].astype(np.float32 if c not in ('ra', 'dec') else np.float64) for i, c in enumerate(COLS)}
    _cache[p] = d
    if len(_cache) > _CACHE_MAX:
        _cache.popitem(last=False)
    return d


def tile_pixels(tile):
    inner = np.arange(tile * 16, tile * 16 + 16)
    ring = set()
    for p in inner:
        for q in HP_Q.neighbours(int(p)).ravel():
            if q >= 0 and q // 16 != tile:
                ring.add(int(q))
    return inner, np.array(sorted(ring))


def fetch_tile(tile, gmax):
    inner, ring = tile_pixels(tile)
    from concurrent.futures import ThreadPoolExecutor
    pix = [int(p) for p in np.concatenate([inner, ring])]
    with ThreadPoolExecutor(4) as ex:
        parts = list(ex.map(lambda p: _fetch_qpix(p, gmax), pix))
    d = {c: np.concatenate([p[c] for p in parts]) for c in COLS}
    d['in_tile'] = np.concatenate([np.full(len(p['ra']), True) for p in parts[:len(inner)]] +
                                  [np.full(len(p['ra']), False) for p in parts[len(inner):]])
    return d


# ---------------------------------------------------------------- preparation
def prepare(d, tile):
    c = HP_T.healpix_to_skycoord(tile).galactic
    l0, b0 = c.l.deg, c.b.deg
    g = SkyCoord(d['ra'] * u.deg, d['dec'] * u.deg).galactic
    x = ((g.l.deg - l0 + 180) % 360 - 180) * np.cos(np.radians(b0)) * 60
    y = (g.b.deg - b0) * 60
    plx_ok = ~np.isfinite(d['parallax']) | (d['parallax'] - CFG['plx_nsig'] * d['parallax_error'] < CFG['plx_far'])
    q = (np.isfinite(d['pmra']) & (np.nan_to_num(d['ruwe'], nan=9) < CFG['ruwe_max']) & plx_ok &
         (d['phot_g_mean_mag'] < CFG['gmax']))
    s = dict(x=x[q], y=y[q], pmra=d['pmra'][q].astype(float), pmdec=d['pmdec'][q].astype(float),
             g=d['phot_g_mean_mag'][q].astype(float), bprp=d['bp_rp'][q].astype(float),
             in_tile=d['in_tile'][q], l=g.l.deg[q], b=g.b.deg[q])
    return s, (l0, b0)


def local_shuffle(s, rng, cell=None):
    """Control: permute PMs among stars in the same 30'x30' sky cell and 1-mag G bin (keeps large-scale PM
    structure and the PM-magnitude relation, destroys small-scale sky-PM clumping)."""
    cell = cell or CFG['shuffle_cell']
    key = (np.floor(s['x'] / cell).astype(int) * 100003 + np.floor(s['y'] / cell).astype(int) * 101 +
           np.floor(s['g']).astype(int))
    order = np.argsort(key, kind='stable')
    ks = key[order]
    bounds = np.flatnonzero(np.diff(ks)) + 1
    perm = order.copy()
    for grp in np.split(np.arange(len(order)), bounds):
        perm[grp] = order[grp][rng.permutation(len(grp))]
    out = dict(s)
    out['pmra'] = np.empty_like(s['pmra']); out['pmdec'] = np.empty_like(s['pmdec'])
    out['pmra'][order] = s['pmra'][perm]; out['pmdec'][order] = s['pmdec'][perm]
    return out


# ---------------------------------------------------------------- detector
def _zpois(n, b):
    p = stats.poisson.sf(n - 1, np.maximum(b, 1e-3))
    return stats.norm.isf(np.clip(p, 1e-300, 0.5))


def detect(s, mask, grid, tag):
    """Return list of peaks for the stars selected by mask."""
    (x0, nx), (y0, ny), (pa0, npa), (pd0, npd) = grid
    sp, pb = CFG['sky_pix'], CFG['pm_bin']
    ix = np.floor((s['x'][mask] - x0) / sp).astype(int); iy = np.floor((s['y'][mask] - y0) / sp).astype(int)
    ia = np.floor((s['pmra'][mask] - pa0) / pb).astype(int); idd = np.floor((s['pmdec'][mask] - pd0) / pb).astype(int)
    ok = (ix >= 0) & (ix < nx) & (iy >= 0) & (iy < ny) & (ia >= 0) & (ia < npa) & (idd >= 0) & (idd < npd)
    flat = ((ix[ok] * ny + iy[ok]) * npa + ia[ok]) * npd + idd[ok]
    H = np.bincount(flat, minlength=nx * ny * npa * npd).astype(np.float32).reshape(nx, ny, npa, npd)
    pmb = CFG['pm_box']
    Hp = ndimage.uniform_filter(H, size=(1, 1, pmb, pmb), mode='constant') * pmb * pmb
    bgb, bgp = CFG['bg_box'], CFG['bg_pm_box']
    Bbox = ndimage.uniform_filter(H, size=(bgb, bgb, bgp, bgp), mode='nearest') * bgb * bgb * bgp * bgp
    if CFG.get('bg_mode', 'box') == 'ratio':
        pbr = CFG['pm_broad']
        Hbr = ndimage.uniform_filter(H, size=(1, 1, pbr, pbr), mode='constant') * pbr * pbr
        Cbox = ndimage.uniform_filter(Hp, size=(bgb, bgb, 1, 1), mode='nearest') * bgb * bgb
        Pbox = ndimage.uniform_filter(Hbr, size=(bgb, bgb, 1, 1), mode='nearest') * bgb * bgb
    peaks = []
    for sb in CFG['sky_boxes']:
        N = ndimage.uniform_filter(Hp, size=(sb, sb, 1, 1), mode='constant') * sb * sb
        N = np.rint(N)
        if CFG.get('bg_mode', 'box') == 'ratio':
            # ratio estimator: the PM-distribution shape comes from the big sky box, the normalisation from the same
            # small sky box at neighbouring PMs (a broad PM window minus the PM box itself). Extinction holes and
            # small-scale density changes raise every PM cell in the small box together, so they cancel.
            Lbr = ndimage.uniform_filter(Hbr, size=(sb, sb, 1, 1), mode='constant') * sb * sb
            C1 = Cbox - N                       # big box, same PM box, aperture excluded
            Pbr = (Pbox - Lbr) - C1             # big box, broad PM window minus PM box, aperture excluded
            B = np.maximum(Lbr - N, 0) * C1 / np.maximum(Pbr, 1)
            # low-count guard: where the neighbouring-PM normalisation rests on fewer than ratio_min stars it is
            # Poisson-noisy (often 0, giving B=0 and spurious z for N~8); fall back to the box estimate there.
            Bb = (Bbox - N) * (sb * sb * pmb * pmb) / (bgb * bgb * bgp * bgp - sb * sb * pmb * pmb)
            B = np.where(Lbr - N < CFG['ratio_min'], Bb, B)
        else:
            B = (Bbox - N) * (sb * sb * pmb * pmb) / (bgb * bgb * bgp * bgp - sb * sb * pmb * pmb)
        pre = (N >= CFG['min_n']) & (N - B >= CFG['min_excess']) & (N - B > 3 * np.sqrt(np.maximum(B, 1)))
        if not pre.any():
            continue
        idx = np.nonzero(pre)
        z = _zpois(N[idx], B[idx])
        keep = z >= CFG['z_store']
        if not keep.any():
            continue
        Z = np.zeros(N.shape, np.float32)
        Z[tuple(i[keep] for i in idx)] = z[keep]
        lab, nl = ndimage.label(Z > 0)
        for k, sl in enumerate(ndimage.find_objects(lab), start=1):
            sub = np.where(lab[sl] == k, Z[sl], 0)
            j = np.unravel_index(np.argmax(sub), sub.shape)
            ci = tuple(sl[a].start + j[a] for a in range(4))
            # box centres: uniform_filter with even size is centred half a pixel low
            off = 0.0 if sb % 2 else -0.5
            peaks.append(dict(x=x0 + (ci[0] + 0.5 + off) * sp, y=y0 + (ci[1] + 0.5 + off) * sp,
                              pmra=pa0 + (ci[2] + 0.5) * pb, pmdec=pd0 + (ci[3] + 0.5) * pb,
                              z=float(Z[ci]), N=int(N[ci]), B=float(B[ci]), box=sb, cmd=tag))
    return peaks


def make_grid(s):
    sp, pb = CFG['sky_pix'], CFG['pm_bin']
    x0, x1 = np.floor(s['x'].min()), np.ceil(s['x'].max())
    y0, y1 = np.floor(s['y'].min()), np.ceil(s['y'].max())
    pa0, pa1 = np.percentile(s['pmra'], [0.5, 99.5]); pd0, pd1 = np.percentile(s['pmdec'], [0.5, 99.5])
    pa0, pd0 = np.floor(pa0 / pb) * pb - 1, np.floor(pd0 / pb) * pb - 1
    pa1, pd1 = pa1 + 1, pd1 + 1
    return ((x0, int((x1 - x0) / sp) + 1), (y0, int((y1 - y0) / sp) + 1),
            (pa0, int((pa1 - pa0) / pb) + 1), (pd0, int((pd1 - pd0) / pb) + 1))


def merge(peaks):
    peaks = sorted(peaks, key=lambda p: -p['z'])
    out = []
    for p in peaks:
        for q in out:
            if (np.hypot(p['x'] - q['x'], p['y'] - q['y']) < CFG['merge_sky'] and
                    np.hypot(p['pmra'] - q['pmra'], p['pmdec'] - q['pmdec']) < CFG['merge_pm']):
                q['n_pass'] += 1
                if p['cmd'] != 'all':
                    q['z_cmd'] = max(q.get('z_cmd', 0), p['z'])
                else:
                    q['z_all'] = max(q.get('z_all', 0), p['z'])
                break
        else:
            p = dict(p, n_pass=1)
            p['z_cmd' if p['cmd'] != 'all' else 'z_all'] = p['z']
            out.append(p)
    return out


def gaia_passes():
    """(name, mask function of the star dict) for the Gaia old-population CMD windows; the first is 'all'."""
    return [(n, (lambda f, d_, e_: (lambda s: cmdfilter.window_mask(s['g'], s['bprp'], f, d_, e_)))(f, dm, e))
            for n, f, dm, e in cmdfilter.passes()]


def search_stars(s, lb0, tile=None, passes=None):
    grid = make_grid(s)
    peaks = []
    for name, fn in (passes or gaia_passes()):
        m = fn(s)
        if m.sum() < 50:
            continue
        peaks += detect(s, m, grid, name)
    peaks = merge(peaks)
    l0, b0 = lb0
    for p in peaks:
        p['l'] = (l0 + p['x'] / 60 / np.cos(np.radians(b0))) % 360
        p['b'] = b0 + p['y'] / 60
        if tile is not None:
            c = SkyCoord(l=p['l'] * u.deg, b=p['b'] * u.deg, frame='galactic').icrs
            p['in_tile'] = bool(HP_T.skycoord_to_healpix(c) == tile)
    return peaks


def diagnostics(s, peaks, passes=None):
    """Per peak: sky-only excess (all PMs) and the PM-concentration ratio Q.

    Q = [(N-B) in the PM box / sky excess at all PMs] / [fraction of local field stars inside the PM box].
    A dust window or any sky-only overdensity has the field's PM distribution: Q ~ 1. A co-moving cluster: Q >> 1.
    The sky excess is floored at 2 sqrt(background) so a PM clump with no sky excess is not given an infinite Q.
    """
    fns = dict(passes or gaia_passes())
    for p in peaks:
        m = fns[p['cmd']](s)
        h, H = p['box'] / 2, CFG['bg_box'] / 2
        dx, dy = np.abs(s['x'] - p['x']), np.abs(s['y'] - p['y'])
        ap = m & (dx < h) & (dy < h)
        bg = m & (dx < H) & (dy < H) & ~ap
        inpm = (np.abs(s['pmra'] - p['pmra']) < 0.75) & (np.abs(s['pmdec'] - p['pmdec']) < 0.75)
        scale = (p['box'] ** 2) / (CFG['bg_box'] ** 2 - p['box'] ** 2)
        exc_all = ap.sum() - bg.sum() * scale
        f_field = max((bg & inpm).sum(), 1) / max(bg.sum(), 1)
        p['n_ap_all'] = int(ap.sum())
        p['exc_all'] = float(exc_all)
        p['z_sky'] = float((ap.sum() - bg.sum() * scale) / np.sqrt(max(bg.sum() * scale, 1)))
        p['f_field'] = float(f_field)
        b_all = bg.sum() * scale
        p['Q'] = float((p['N'] - p['B']) / (max(exc_all, 2 * np.sqrt(max(b_all, 1))) * f_field))
        # PM centroid and robust spread of the in-aperture, in-PM-window stars
        sel = ap & (np.abs(s['pmra'] - p['pmra']) < 1.5) & (np.abs(s['pmdec'] - p['pmdec']) < 1.5)
        if sel.sum() >= 3:
            p['pmra_med'] = float(np.median(s['pmra'][sel])); p['pmdec_med'] = float(np.median(s['pmdec'][sel]))
            p['g_med'] = float(np.median(s['g'][sel])); p['bprp_med'] = float(np.nanmedian(s['bprp'][sel]))
    return peaks


def run_tile(tile, force=False, seed=0):
    out = os.path.join(TILE_DIR, f'{tile}.json')
    if os.path.exists(out) and not force:
        return json.load(open(out))
    t0 = time.time()
    b0 = dict(stats_net)
    d = fetch_tile(tile, CFG['gmax'])
    t_fetch = time.time() - t0
    s, lb0 = prepare(d, tile)
    peaks = diagnostics(s, [p for p in search_stars(s, lb0, tile) if p['in_tile']])
    rng = np.random.default_rng(seed + tile)
    sc = local_shuffle(s, rng)
    ctrl = diagnostics(sc, [p for p in search_stars(sc, lb0, tile) if p['in_tile']])
    res = dict(tile=int(tile), nside=NSIDE_TILE, l=lb0[0], b=lb0[1], area_deg2=float(HP_T.pixel_area.to(u.deg ** 2).value),
               n_fetched=int(len(d['ra'])), n_used=int(s['in_tile'].sum()), cfg=CFG,
               net=dict(queries=stats_net['queries'] - b0['queries'], bytes=stats_net['bytes'] - b0['bytes']),
               t_fetch=round(t_fetch, 1), t_total=round(time.time() - t0, 1),
               peaks=peaks, control=ctrl, date=time.strftime('%Y-%m-%d %H:%M'))
    os.makedirs(TILE_DIR, exist_ok=True)
    json.dump(res, open(out, 'w'), default=float)
    return res


def tiles_in_box(l1, l2, b1, b2):
    ll, bb = np.meshgrid(np.arange(l1, l2 + 1e-9, 0.1), np.arange(b1, b2 + 1e-9, 0.1))
    c = SkyCoord(l=ll.ravel() * u.deg, b=bb.ravel() * u.deg, frame='galactic').icrs
    t = np.unique(HP_T.skycoord_to_healpix(c))
    # keep tiles whose centre is inside the box
    cg = HP_T.healpix_to_skycoord(t).galactic
    lc = (cg.l.deg - l1 + 180) % 360 - 180 + l1
    keep = (lc >= l1) & (lc <= l2) & (cg.b.deg >= b1) & (cg.b.deg <= b2)
    return t[keep]


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--lrange', nargs=2, type=float)
    ap.add_argument('--brange', nargs=2, type=float)
    ap.add_argument('--tile', type=int)
    ap.add_argument('--force', action='store_true')
    ap.add_argument('--bg', choices=['box', 'ratio'], default='box', help='background estimator (see detect)')
    ap.add_argument('--tile-dir', default=None, help='output folder for tile JSONs (default scan/tiles)')
    a = ap.parse_args()
    CFG['bg_mode'] = a.bg
    if a.tile_dir:
        TILE_DIR = os.path.abspath(a.tile_dir)
    tiles = [a.tile] if a.tile is not None else tiles_in_box(a.lrange[0], a.lrange[1], a.brange[0], a.brange[1])
    print(f'{len(tiles)} tiles', flush=True)
    for i, t in enumerate(tiles):
        try:
            r = run_tile(int(t), force=a.force)
            zs = sorted([p['z'] for p in r['peaks']], reverse=True)[:3]
            zc = sorted([p['z'] for p in r['control']], reverse=True)[:3]
            print(f"[{i + 1}/{len(tiles)}] tile {t} l={r['l']:.2f} b={r['b']:.2f} stars={r['n_used']} "
                  f"peaks={len(r['peaks'])} ctrl={len(r['control'])} top={np.round(zs, 1)} ctrl_top={np.round(zc, 1)} "
                  f"t={r['t_total']}s", flush=True)
        except Exception as e:  # keep going; failed tiles are simply re-run next time
            print(f'[{i + 1}/{len(tiles)}] tile {t} FAILED: {e!r}'[:300], flush=True)
