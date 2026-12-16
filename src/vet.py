"""Second-look vetting of detections with an independent near-IR proper-motion catalogue.

For each target (candidate, control peak, or known cluster), streamed and discarded afterwards:
  Gaia DR3 8' cone:   excess of PM- (and CMD-) selected stars in the aperture over a 4-8' annulus; mean parallax of
                      the PM-selected aperture stars vs the annulus; radial profile.
  VIRAC (VVV, Smith et al. 2018; VizieR II/364) 8' cone, Ks < 15.5:
                      near-IR PM vector-point diagram of aperture minus scaled annulus. We look for a clump at the
                      same PM *offset from the field median* as Gaia found (VIRAC v1 PMs are not on Gaia's absolute
                      frame, so we compare offsets).
Run on the candidates, on the same number of top control peaks, and on known clusters, so the pass rate of the
vetting itself is measured: a test that passes control peaks as often as candidates is no test.

  .venv/bin/python src/vet.py results/pilot_candidates.csv results/vet_candidates.csv --plots
"""
import argparse
import csv
import os
import sys

import numpy as np
from astropy.coordinates import SkyCoord
import astropy.units as u

sys.path.insert(0, os.path.dirname(__file__))
import cmdfilter  # noqa: E402
import net  # noqa: E402
import search as S  # noqa: E402

PLOTS = os.path.join(S.ROOT, 'results', 'vet_plots')
R_OUT, R_ANN = 8.0, 4.0


def offsets(ra, dec, ra0, dec0):
    c0 = SkyCoord(ra0 * u.deg, dec0 * u.deg)
    dx, dy = c0.spherical_offsets_to(SkyCoord(ra * u.deg, dec * u.deg))
    return dx.to(u.arcmin).value, dy.to(u.arcmin).value


def virac_cone(ra, dec, rad_deg):
    t = net.vizier_table('II/364/virac', ['RA_ICRS', 'DE_ICRS', 'Ksmag', 'Jmag', 'pmRA', 'pmDE', 'e_pmRA', 'e_pmDE'],
                         ra=ra, dec=dec, rad=rad_deg, extra={'Ksmag': '<15.5', 'pmRA': '!='})
    f = lambda a: np.array([float(x) if x.strip() else np.nan for x in a])
    return {k: f(v) for k, v in t.items()}


def vvv_cone(ra, dec, rad_deg, ksmax=15.5):
    """VVV DR2 aperture photometry (Minniti et al. 2017; VizieR II/348). Point-like sources (mClass -1/-2)."""
    t = net.vizier_table('II/348/vvv2', ['RAJ2000', 'DEJ2000', 'Jmag3', 'Ksmag3', 'mClass'],
                         ra=ra, dec=dec, rad=rad_deg, extra={'Ksmag3': f'<{ksmax}'})
    f = lambda a: np.array([float(x) if x.strip() else np.nan for x in a])
    return {k: f(v) for k, v in t.items()}


def pm_excess_map(pa_ap, pd_ap, pa_bg, pd_bg, scale, bins):
    Ha, _, _ = np.histogram2d(pa_ap, pd_ap, bins=bins)
    Hb, _, _ = np.histogram2d(pa_bg, pd_bg, bins=bins)
    from scipy.ndimage import uniform_filter
    Ha = uniform_filter(Ha, 3, mode='constant') * 9
    Hb = uniform_filter(Hb, 3, mode='constant') * 9 * scale
    z = (Ha - Hb) / np.sqrt(np.maximum(Hb, 1))
    return z, Ha, Hb


def vet_one(t, plot=False, tag=''):
    l, b = float(t['l']), float(t['b'])
    c = SkyCoord(l=l * u.deg, b=b * u.deg, frame='galactic').icrs
    ra, dec = c.ra.deg, c.dec.deg
    pm0 = np.array([float(t['pmra']), float(t['pmdec'])])
    box = float(t.get('box') or 4)
    r_ap = box / 2 * 1.128  # equal-area circle to the detection box
    cmd = t.get('cmd') or 'all'
    feh, dm, e = {n: (f, d, ee) for n, f, d, ee in cmdfilter.passes()}.get(cmd, (None, None, None))
    out = dict(name=t.get('name', ''), l=l, b=b, pmra=pm0[0], pmdec=pm0[1], z_det=t.get('z', ''), r_ap=round(r_ap, 2))

    # ---- Gaia
    d, src = net.gaia_cone(ra, dec, R_OUT / 60, gmax=S.CFG['gmax'])
    ok = (np.nan_to_num(d['ruwe'], nan=9) < S.CFG['ruwe_max']) & \
         (d['parallax'] - S.CFG['plx_nsig'] * d['parallax_error'] < S.CFG['plx_far'])
    d = {k: v[ok] for k, v in d.items()}
    x, y = offsets(d['ra'], d['dec'], ra, dec)
    r = np.hypot(x, y)
    inpm = (np.abs(d['pmra'] - pm0[0]) < 0.75) & (np.abs(d['pmdec'] - pm0[1]) < 0.75)
    incmd = cmdfilter.window_mask(d['phot_g_mean_mag'], d['bp_rp'], feh, dm, e)
    ap, ann = r < r_ap, (r > R_ANN) & (r < R_OUT)
    sc = r_ap ** 2 / (R_OUT ** 2 - R_ANN ** 2)
    for lab, m in (('pm', inpm), ('pmcmd', inpm & incmd), ('all', np.ones_like(inpm))):
        n_ap, n_bg = (m & ap).sum(), (m & ann).sum() * sc
        out[f'gaia_{lab}_N'] = int(n_ap); out[f'gaia_{lab}_B'] = round(float(n_bg), 2)
        out[f'gaia_{lab}_z'] = round(float((n_ap - n_bg) / np.sqrt(max(n_bg, 1))), 2)
    sel = inpm & ap
    w = 1 / d['parallax_error'][sel] ** 2
    out['plx_ap'] = round(float(np.sum(w * d['parallax'][sel]) / np.sum(w)), 3) if sel.sum() else np.nan
    out['plx_ap_err'] = round(float(1 / np.sqrt(np.sum(w))), 3) if sel.sum() else np.nan
    sel_bg = inpm & ann
    wb = 1 / d['parallax_error'][sel_bg] ** 2
    out['plx_field'] = round(float(np.sum(wb * d['parallax'][sel_bg]) / np.sum(wb)), 3) if sel_bg.sum() else np.nan
    gaia_field_pm = np.array([np.median(d['pmra'][ann]), np.median(d['pmdec'][ann])])
    dpm_gaia = pm0 - gaia_field_pm
    out['gaia_dpm'] = f'{dpm_gaia[0]:+.2f},{dpm_gaia[1]:+.2f}'

    # ---- VVV DR2 near-IR star counts (dust matters ~10x less at Ks than at G: an optical dust window should show
    #      little Ks excess, a real cluster should show one)
    vv = None
    try:
        vv = vvv_cone(ra, dec, R_OUT / 60)
        ok_v = np.isin(vv['mClass'], [-1, -2]) & np.isfinite(vv['Ksmag3'])
        vv = {k: a[ok_v] for k, a in vv.items()}
        wx, wy = offsets(vv['RAJ2000'], vv['DEJ2000'], ra, dec)
        vv['r'] = np.hypot(wx, wy); vv['x'] = wx; vv['y'] = wy
        for lab, kmax in (('ks14', 14.0), ('ks155', 15.5)):
            m = vv['Ksmag3'] < kmax
            n_ap, n_bg = (m & (vv['r'] < r_ap)).sum(), (m & (vv['r'] > R_ANN) & (vv['r'] < R_OUT)).sum() * sc
            out[f'vvv_{lab}_N'] = int(n_ap); out[f'vvv_{lab}_B'] = round(float(n_bg), 1)
            out[f'vvv_{lab}_z'] = round(float((n_ap - n_bg) / np.sqrt(max(n_bg, 1))), 2)
    except Exception as ex:
        out['vvv_note'] = repr(ex)[:80]

    # ---- VIRAC (near-IR PMs; returned no rows from the CfA VizieR mirror on 2026-12-16)
    try:
        v = virac_cone(ra, dec, R_OUT / 60)
        vx, vy = offsets(v['RA_ICRS'], v['DE_ICRS'], ra, dec)
        vr = np.hypot(vx, vy)
        good = np.isfinite(v['pmRA']) & (np.hypot(v['e_pmRA'], v['e_pmDE']) < 2.0)
        vap, vann = good & (vr < r_ap), good & (vr > R_ANN) & (vr < R_OUT)
        vfield = np.array([np.median(v['pmRA'][vann]), np.median(v['pmDE'][vann])])
        bins = (np.arange(-15, 15.01, 0.5) + vfield[0], np.arange(-15, 15.01, 0.5) + vfield[1])
        z, Ha, Hb = pm_excess_map(v['pmRA'][vap], v['pmDE'][vap], v['pmRA'][vann], v['pmDE'][vann], sc, bins)
        # VIRAC excess at the Gaia-predicted offset, and the global max
        cx = np.digitize(vfield[0] + dpm_gaia[0], bins[0]) - 1
        cy = np.digitize(vfield[1] + dpm_gaia[1], bins[1]) - 1
        zpred = z[max(cx - 1, 0):cx + 2, max(cy - 1, 0):cy + 2].max() if 0 <= cx < z.shape[0] and 0 <= cy < z.shape[1] else np.nan
        imax = np.unravel_index(np.argmax(z), z.shape)
        out.update(virac_n_ap=int(vap.sum()), virac_n_ann=int(vann.sum()),
                   virac_z_at_gaia_pm=round(float(zpred), 2), virac_z_max=round(float(z.max()), 2),
                   virac_dpm_max=f'{bins[0][imax[0]] + 0.25 - vfield[0]:+.2f},{bins[1][imax[1]] + 0.25 - vfield[1]:+.2f}',
                   virac_excess_at_gaia_pm=round(float((Ha - Hb)[max(cx - 1, 0):cx + 2, max(cy - 1, 0):cy + 2].max()), 1)
                   if 0 <= cx < z.shape[0] and 0 <= cy < z.shape[1] else np.nan)
    except Exception as ex:  # VIRAC outside coverage or service failure
        v = None
        out.update(virac_n_ap=0, virac_z_at_gaia_pm=np.nan, virac_z_max=np.nan, virac_note=repr(ex)[:80])

    if plot:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 6, figsize=(24, 4))
        m = inpm & incmd
        ax[0].scatter(x[m], y[m], s=4, c='k'); ax[0].add_patch(plt.Circle((0, 0), r_ap, fill=False, ec='r'))
        ax[0].set_aspect('equal'); ax[0].set_xlim(R_OUT, -R_OUT); ax[0].set_ylim(-R_OUT, R_OUT)
        ax[0].set_title(f'Gaia PM+CMD-selected, N_ap={m[ap].sum()}'); ax[0].set_xlabel("ΔRA (')")
        ax[1].scatter(d['pmra'][ann][::3], d['pmdec'][ann][::3], s=1, c='0.7')
        ax[1].scatter(d['pmra'][ap], d['pmdec'][ap], s=5, c='r')
        ax[1].set_xlim(pm0[0] - 8, pm0[0] + 8); ax[1].set_ylim(pm0[1] - 8, pm0[1] + 8)
        ax[1].set_title('Gaia VPD: aperture (red), annulus/3 (grey)'); ax[1].set_xlabel('pmra')
        ax[2].scatter(d['bp_rp'][inpm & ann], d['phot_g_mean_mag'][inpm & ann], s=2, c='0.7')
        ax[2].scatter(d['bp_rp'][inpm & ap], d['phot_g_mean_mag'][inpm & ap], s=8, c='r')
        if feh:
            loc = cmdfilter.LOCI[feh]
            ax[2].plot(loc[:, 1] + e, loc[:, 0] + dm + cmdfilter.R_G * e, 'b-')
        ax[2].invert_yaxis(); ax[2].set_xlabel('BP-RP'); ax[2].set_title(f'Gaia CMD, PM-selected ({cmd})')
        if v is not None:
            ext = [bins[0][0] - vfield[0], bins[0][-1] - vfield[0], bins[1][0] - vfield[1], bins[1][-1] - vfield[1]]
            ax[3].imshow(z.T, origin='lower', extent=ext, cmap='RdBu_r', vmin=-5, vmax=5)
            ax[3].plot(*dpm_gaia, 'k+', ms=15)
            ax[3].set_title(f"VIRAC PM excess z (+ = Gaia offset) {out['virac_z_at_gaia_pm']}")
            ax[3].set_xlabel('Δpmra vs field'); ax[3].set_xlim(-8, 8); ax[3].set_ylim(-8, 8)
            jk = v['Jmag'] - v['Ksmag']
            ax[4].scatter(jk[vann][::3], v['Ksmag'][vann][::3], s=1, c='0.7')
            ax[4].scatter(jk[vap], v['Ksmag'][vap], s=6, c='r'); ax[4].invert_yaxis()
            ax[4].set_xlabel('J-Ks'); ax[4].set_title('VIRAC CMD, aperture (red)')
        if vv is not None and 'r' in vv:
            jk = vv['Jmag3'] - vv['Ksmag3']
            a_, n_ = vv['r'] < r_ap, (vv['r'] > R_ANN) & (vv['r'] < R_OUT)
            ax[3].scatter(vv['x'][vv['Ksmag3'] < 14], vv['y'][vv['Ksmag3'] < 14], s=1, c='k')
            ax[3].add_patch(plt.Circle((0, 0), r_ap, fill=False, ec='r')); ax[3].set_aspect('equal')
            ax[3].set_xlim(R_OUT, -R_OUT); ax[3].set_ylim(-R_OUT, R_OUT)
            ax[3].set_title(f"VVV Ks<14 map, z={out.get('vvv_ks14_z')}")
            ax[4].scatter(jk[n_][::4], vv['Ksmag3'][n_][::4], s=1, c='0.7')
            ax[4].scatter(jk[a_], vv['Ksmag3'][a_], s=5, c='r'); ax[4].invert_yaxis()
            ax[4].set_xlabel('J-Ks'); ax[4].set_title('VVV CMD: aperture (red), annulus/4')
            rr = np.arange(0, R_OUT + 0.01, 0.5)
            dens = np.histogram(vv['r'][vv['Ksmag3'] < 14], rr)[0] / (np.pi * np.diff(rr ** 2))
            ax[5].step(rr[1:], dens, 'k-', label='VVV Ks<14')
            dg = np.histogram(r[inpm & incmd], rr)[0] / (np.pi * np.diff(rr ** 2))
            ax[5].step(rr[1:], dg * dens[-6:].mean() / max(dg[-6:].mean(), 1e-3), 'r-', label='Gaia PM+CMD (scaled)')
            ax[5].set_xlabel("r (')"); ax[5].legend(fontsize=7); ax[5].set_title('radial profiles')
        fig.suptitle(f"{tag} {out['name']} l={l:.3f} b={b:.3f} pm=({pm0[0]:.2f},{pm0[1]:.2f}) z_det={t.get('z', '')}")
        fig.tight_layout()
        os.makedirs(PLOTS, exist_ok=True)
        fig.savefig(os.path.join(PLOTS, f"{tag}_l{l:.3f}_b{b:+.3f}.png"), dpi=80)
        plt.close(fig)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('infile'); ap.add_argument('outfile')
    ap.add_argument('--plots', action='store_true'); ap.add_argument('--tag', default='cand')
    ap.add_argument('--max', type=int, default=100)
    a = ap.parse_args()
    rows = list(csv.DictReader(open(a.infile)))[:a.max]
    res = []
    for t in rows:
        try:
            o = vet_one(t, plot=a.plots, tag=a.tag)
        except Exception as ex:
            o = dict(name=t.get('name', ''), l=t['l'], b=t['b'], error=repr(ex)[:150])
        print(o, flush=True)
        res.append(o)
    keys = []
    for o in res:
        keys += [k for k in o if k not in keys]
    with open(a.outfile, 'w', newline='') as fh:
        w = csv.DictWriter(fh, keys)
        w.writeheader()
        for o in res:
            w.writerow(o)


if __name__ == '__main__':
    main()
