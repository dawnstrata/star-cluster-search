"""Robust streamed catalogue access: retries, mirror failover, no files written.

Every service used here has dropped connections during development (intermittent SSL EOF on ESA, GAVO and CDS;
ESA's sync endpoint times out after 60 s on bulge fields). So every request is retried with backoff, Gaia queries
go to ESA *async* first (no 60 s limit) and fall back to the VizieR mirror at CfA, then GAVO, then CDS.
"""
import io
import time

import numpy as np
import requests

UA = {'User-Agent': 'star-cluster-search/0.1 (research script)'}
_session = requests.Session()
_session.headers.update(UA)


def http(method, url, tries=8, **kw):
    kw.setdefault('timeout', (20, 600))
    last = None
    for i in range(tries):
        try:
            r = _session.request(method, url, **kw)
            if r.status_code >= 500 or r.status_code == 429:
                raise requests.HTTPError(f'{r.status_code} from {url}')
            return r
        except (requests.RequestException,) as e:
            last = e
            time.sleep(min(60, 3 * 2 ** i))
    raise RuntimeError(f'{method} {url} failed after {tries} tries: {last!r}'[:300])


# Gaia DR3 columns we keep (ESA names). VizieR names map onto these.
GAIA_COLS = ['ra', 'dec', 'parallax', 'parallax_error', 'pmra', 'pmdec', 'pmra_error', 'pmdec_error',
             'phot_g_mean_mag', 'bp_rp', 'ruwe']
VIZ_COLS = ['RA_ICRS', 'DE_ICRS', 'Plx', 'e_Plx', 'pmRA', 'pmDE', 'e_pmRA', 'e_pmDE', 'Gmag', 'BP-RP', 'RUWE']


def _parse_csv(text, names):
    lines = text.strip().splitlines()
    if not lines or lines[0].split(',')[:2] != names[:2]:
        raise ValueError(f'not a Gaia table: {text[:100]!r}')
    arr = np.genfromtxt(io.StringIO(text), delimiter=',', names=True, dtype=float, invalid_raise=False)
    return {c: np.atleast_1d(arr[c]) for c in names}


def _esa_async(adql):
    base = 'https://gea.esac.esa.int/tap-server/tap/async'
    r = http('POST', base, data=dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=adql, PHASE='RUN'),
             allow_redirects=False)
    job = r.headers.get('Location')
    if not job:
        raise ValueError(f'ESA async: no job URL ({r.status_code})')
    t0 = time.time()
    try:
        while True:
            ph = http('GET', job + '/phase', timeout=(20, 60)).text.strip()
            if ph in ('COMPLETED', 'ERROR', 'ABORTED'):
                break
            if time.time() - t0 > 1800:
                raise ValueError('ESA async: job exceeded 30 min')
            time.sleep(4)
        if ph != 'COMPLETED':
            raise ValueError(f'ESA async job {ph}')
        return http('GET', job + '/results/result').text
    finally:
        try:
            _session.delete(job, timeout=20)
        except requests.RequestException:
            pass


def _vizier_gaia(url, ra, dec, rad, gmax):
    params = {'-source': 'I/355/gaiadr3', '-c': f'{ra:.6f} {dec:+.6f}', '-c.rd': f'{rad:.5f}',
              '-out': ','.join(VIZ_COLS), 'Gmag': f'<{gmax}', 'pmRA': '!=', '-out.max': 'unlimited'}
    txt = http('GET', url, params=params).text
    lines = [l for l in txt.splitlines() if l and not l.startswith('#')]
    if not lines or lines[0].split('\t')[0] != 'RA_ICRS':
        raise ValueError(f'VizieR: no Gaia table: {txt[:100]!r}')
    hdr = lines[0].split('\t')
    data = [l.split('\t') for l in lines[3:] if l.count('\t') == len(hdr) - 1]
    out = {}
    for vc, gc in zip(VIZ_COLS, GAIA_COLS):
        j = hdr.index(vc)
        out[gc] = np.array([float(r[j]) if r[j].strip() else np.nan for r in data])
    return out


def gaia_cone(ra, dec, rad, gmax=19.0):
    """Gaia DR3 sources with 5/6-parameter astrometry in a cone. Returns dict of numpy arrays, and the mirror used."""
    sel = ', '.join(GAIA_COLS)
    cone = f"1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {rad:.5f}))"
    adql = lambda t: f'SELECT {sel} FROM {t} WHERE {cone} AND phot_g_mean_mag < {gmax} AND pmra IS NOT NULL'
    sources = [
        ('esa-async', lambda: _parse_csv(_esa_async(adql('gaiadr3.gaia_source')), GAIA_COLS)),
        ('vizier-cfa', lambda: _vizier_gaia('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv', ra, dec, rad, gmax)),
        ('gavo', lambda: _parse_csv(http('POST', 'https://dc.g-vo.org/tap/sync', data=dict(
            REQUEST='doQuery', LANG='ADQL', FORMAT='csv', MAXREC=20000000,
            QUERY=adql('gaia.dr3lite').replace('bp_rp', 'phot_bp_mean_mag - phot_rp_mean_mag AS bp_rp'))).text,
            GAIA_COLS)),
        ('vizier-cds', lambda: _vizier_gaia('https://vizier.cds.unistra.fr/viz-bin/asu-tsv', ra, dec, rad, gmax)),
    ]
    errs = []
    for attempt in range(2):
        for name, f in sources:
            try:
                out = f()
                if len(out['ra']) == 0:
                    raise ValueError('empty result')
                return out, name
            except (RuntimeError, ValueError, requests.RequestException) as e:
                errs.append(f'{name}: {e!r}'[:160])
        time.sleep(60)
    raise RuntimeError('Gaia query failed on every mirror: ' + ' | '.join(errs[-4:]))


def vizier_table(source, cols, ra=None, dec=None, rad=None, extra=None):
    """Small VizieR table (catalogue of clusters, or a cone) as dict of string arrays. CfA mirror first."""
    params = {'-source': source, '-out': ','.join(cols), '-out.max': 'unlimited'}
    if ra is not None:
        params.update({'-c': f'{ra:.6f} {dec:+.6f}', '-c.rd': f'{rad:.5f}'})
    params.update(extra or {})
    errs = []
    # CfA three times (it sometimes returns an empty reply under load), then CDS
    for k, url in enumerate(['https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'] * 3 + ['https://vizier.cds.unistra.fr/viz-bin/asu-tsv']):
        if k:
            time.sleep(15 * k)
        try:
            txt = http('GET', url, params=params, tries=4).text
            lines = [l for l in txt.splitlines() if l and not l.startswith('#')]
            hdr = lines[0].split('\t')
            if hdr[0] != cols[0]:
                raise ValueError(f'bad header {hdr[:3]}')
            rows = []
            for l in lines[3:]:
                if l.startswith(cols[0] + '\t'):
                    break  # next table of a multi-table resource
                if l.count('\t') == len(hdr) - 1:
                    rows.append(l.split('\t'))
            return {c: np.array([r[hdr.index(c)].strip() for r in rows]) for c in cols}
        except (RuntimeError, ValueError, IndexError) as e:
            errs.append(repr(e)[:150])
    raise RuntimeError(f'VizieR {source} failed: {errs}')
