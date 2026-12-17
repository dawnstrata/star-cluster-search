"""Build one compact table of every known cluster / candidate we match against: catalogs/known_clusters.csv.

Columns: name, source, type, l, b, r_arcmin (catalogue size; 0 if unknown), pmra, pmdec (NaN if unknown).
Small (a few MB). Rebuild with:  .venv/bin/python src/catalogs.py
"""
import csv
import os
import sys

import numpy as np
from astropy.coordinates import SkyCoord
import astropy.units as u

sys.path.insert(0, os.path.dirname(__file__))
from net import vizier_table  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, 'catalogs', 'known_clusters.csv')

def _fl(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return np.nan


f = lambda a: np.array([_fl(x) for x in a])

SIMBAD_TAP = ['https://simbad.cfa.harvard.edu/simbad/sim-tap/sync', 'https://simbad.cds.unistra.fr/simbad/sim-tap/sync']
CLUSTER_OTYPES = ("'Cl*'", "'GlC'", "'OpC'", "'C?*'", "'Gl?'", "'As*'", "'Cl?'", "'MGr'", "'St*'", "'..?'")


def simbad_clusters(ra, dec, rad):
    """All SIMBAD objects of cluster/association/candidate type in a cone (deg). Returns list of (name, otype, ra, dec)."""
    from net import http
    q = (f"SELECT main_id, otype, ra, dec FROM basic WHERE otype IN ({','.join(CLUSTER_OTYPES[:-1])}) AND "
         f"1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.5f}, {dec:.5f}, {rad:.4f}))")
    errs = []
    for url in SIMBAD_TAP:
        try:
            txt = http('POST', url, data=dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=q), tries=4).text
            if not txt.startswith('main_id'):
                raise ValueError(txt[:80])
            out = []
            for r in csv.reader(txt.splitlines()[1:]):
                if r[2] and r[3]:
                    out.append((r[0], r[1], float(r[2]), float(r[3])))
            return out
        except (RuntimeError, ValueError) as e:
            errs.append(repr(e)[:120])
    raise RuntimeError(f'SIMBAD failed: {errs}')


# Pilot / search regions whose SIMBAD clusters are folded into known_clusters.csv (l0, b0, radius deg)
# (lmin, lmax, bmin, bmax) boxes, queried as 1-deg cones
SIMBAD_REGIONS = [(0.0, 12.0, -6.0, 3.0), (-11.0, 0.0, -5.0, 0.0), (0.0, 12.0, 3.0, 5.0)]


def rows_harris():
    t = vizier_table('VII/202/catalog', ['ID', 'GLON', 'GLAT', 'Rh'])
    for n, l, b, rh in zip(t['ID'], f(t['GLON']), f(t['GLAT']), f(t['Rh'])):
        yield n, 'Harris2010', 'GC', l, b, np.nan_to_num(rh, nan=2.0) * 2, np.nan, np.nan


def rows_vb21():
    t = vizier_table('J/MNRAS/505/5978/tablea1', ['Name', 'RAJ2000', 'DEJ2000', 'pmRA', 'pmDE', 'Rscale'])
    c = SkyCoord(f(t['RAJ2000']) * u.deg, f(t['DEJ2000']) * u.deg).galactic
    for n, l, b, pa, pd, rs in zip(t['Name'], c.l.deg, c.b.deg, f(t['pmRA']), f(t['pmDE']), f(t['Rscale'])):
        yield n, 'Vasiliev+Baumgardt2021', 'GC', l, b, np.nan_to_num(rs, nan=2.0), pa, pd


def rows_hr23():
    t = vizier_table('J/A+A/673/A114/clusters', ['Name', 'Type', 'GLON', 'GLAT', 'rt', 'r50', 'pmRA', 'pmDE'])
    for n, ty, l, b, rt, r50, pa, pd in zip(t['Name'], t['Type'], f(t['GLON']), f(t['GLAT']), f(t['rt']),
                                            f(t['r50']), f(t['pmRA']), f(t['pmDE'])):
        yield n, 'Hunt+Reffert2023', {'o': 'OC', 'g': 'GC', 'm': 'MG', 'd': 'OC'}.get(ty, ty), l, b, \
            60 * np.nan_to_num(r50, nan=0.05), pa, pd


def rows_cg20():
    t = vizier_table('J/A+A/640/A1/table1', ['Cluster', 'GLON', 'GLAT', 'r50', 'pmRA*', 'pmDE'])
    for n, l, b, r50, pa, pd in zip(t['Cluster'], f(t['GLON']), f(t['GLAT']), f(t['r50']), f(t['pmRA*']), f(t['pmDE'])):
        yield n, 'Cantat-Gaudin+2020', 'OC', l, b, 60 * r50, pa, pd


def rows_cg22():
    t = vizier_table('J/A+A/661/A118/table1', ['Cluster', 'GLON', 'GLAT', 'pmRA', 'pmDE'])
    for n, l, b, pa, pd in zip(t['Cluster'], f(t['GLON']), f(t['GLAT']), f(t['pmRA']), f(t['pmDE'])):
        yield n, 'Castro-Ginard+2022', 'OC', l, b, 3.0, pa, pd


def rows_he():
    for src, col in [('J/ApJS/260/8', 'Cluster'), ('J/ApJS/264/8', 'CWNU'), ('J/ApJS/267/34/table1', 'Cl')]:
        try:
            t = vizier_table(src, [col, 'GLON', 'GLAT', 'pmRA', 'pmDE'])
        except RuntimeError as e:
            print('skip', src, e)
            continue
        for n, l, b, pa, pd in zip(t[col], f(t['GLON']), f(t['GLAT']), f(t['pmRA']), f(t['pmDE'])):
            yield n, 'He+' + src, 'OC', l, b, 3.0, pa, pd


def rows_bica():
    t = vizier_table('J/AJ/157/12/table3', ['GLON', 'GLAT', 'Diam-a', 'Name', 'Class1'])
    for l, b, d, n, c in zip(f(t['GLON']), f(t['GLAT']), f(t['Diam-a']), t['Name'], t['Class1']):
        yield n.split(',')[0], 'Bica+2019', c, l, b, np.nan_to_num(d, nan=2.0) / 2, np.nan, np.nan


def rows_simbad():
    seen = set()
    for l1, l2, b1, b2 in SIMBAD_REGIONS:
        for l0 in np.arange(l1 + 0.5, l2, 1.0):
            for b0 in np.arange(b1 + 0.5, b2, 1.0):
                c0 = SkyCoord(l=l0 * u.deg, b=b0 * u.deg, frame='galactic').icrs
                for n, ot, ra, dec in simbad_clusters(c0.ra.deg, c0.dec.deg, 0.75):
                    if n in seen:
                        continue
                    seen.add(n)
                    g = SkyCoord(ra * u.deg, dec * u.deg).galactic
                    yield n, 'SIMBAD', ot, g.l.deg, g.b.deg, 2.0, np.nan, np.nan


def build():
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    n = 0
    with open(OUT, 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['name', 'source', 'type', 'l', 'b', 'r_arcmin', 'pmra', 'pmdec'])
        for gen in [rows_harris, rows_vb21, rows_hr23, rows_cg20, rows_cg22, rows_he, rows_bica]:
            k = 0
            for r in gen():
                if np.isfinite(r[3]) and np.isfinite(r[4]):
                    w.writerow([r[0], r[1], r[2], f'{r[3]:.4f}', f'{r[4]:.4f}', f'{r[5]:.2f}',
                                f'{r[6]:.3f}', f'{r[7]:.3f}'])
                    k += 1
            print(f'{gen.__name__}: {k}')
            n += k
    print('total', n, '->', OUT)


SIMBAD_OUT = os.path.join(ROOT, 'catalogs', 'simbad_clusters_region.csv')


def build_simbad():
    """Separate step: SIMBAD TAP is often 'too busy'; retried with long backoff, written to its own file."""
    import time
    for attempt in range(10):
        try:
            rows = list(rows_simbad())
            break
        except RuntimeError as e:
            print('SIMBAD busy, retry in', 60 * (attempt + 1), 's:', str(e)[:100])
            time.sleep(60 * (attempt + 1))
    else:
        raise SystemExit('SIMBAD unavailable')
    with open(SIMBAD_OUT, 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['name', 'source', 'type', 'l', 'b', 'r_arcmin', 'pmra', 'pmdec'])
        for r in rows:
            w.writerow([r[0], r[1], r[2], f'{r[3]:.4f}', f'{r[4]:.4f}', f'{r[5]:.2f}', 'nan', 'nan'])
    print('SIMBAD rows', len(rows), '->', SIMBAD_OUT)


def load_known():
    rows = list(csv.DictReader(open(OUT)))
    if os.path.exists(SIMBAD_OUT):
        rows += list(csv.DictReader(open(SIMBAD_OUT)))
    return dict(name=np.array([r['name'] for r in rows]), source=np.array([r['source'] for r in rows]),
                type=np.array([r['type'] for r in rows]), l=f([r['l'] for r in rows]), b=f([r['b'] for r in rows]),
                r=f([r['r_arcmin'] for r in rows]), pmra=f([r['pmra'] for r in rows]), pmdec=f([r['pmdec'] for r in rows]))


if __name__ == '__main__':
    if 'simbad' in sys.argv[1:]:
        build_simbad()
    else:
        build()
