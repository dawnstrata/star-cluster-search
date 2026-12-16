"""Second-look vetting of detections with an independent near-IR proper-motion catalogue.

For each target (candidate, control peak, or known cluster), streamed and discarded afterwards:
  Gaia DR3 8' cone:   excess of PM- (and CMD-) selected stars in the aperture over a 4-8' annulus; mean parallax of
                      the PM-selected aperture stars vs the annulus; radial profile.
  VIRAC2 (VVV/VVVX near-IR astrometry, Smith et al. 2025, MNRAS 536, 3707; VizieR II/387) 8' cone, Ks < 15.5:
                      independent instrument and epochs, PMs on the Gaia absolute frame. Excess of stars inside the
                      same 1.5 x 1.5 mas/yr PM box as the Gaia detection (aperture vs annulus), their median PM,
                      and the aperture-minus-annulus PM excess map.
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


VIRAC2_COLS = ['RAJ2000', 'DEJ2000', 'plx', 'e_plx', 'pmRA', 'e_pmRA', 'pmDE', 'e_pmDE', 'UWE', 'Jmag', 'Hmag', 'Ksmag']


def virac_cone(ra, dec, rad_deg, ksmax=15.5):
    """VIRAC2 sources with usable PMs: UWE < 1.5 and per-component PM error < 1.5 mas/yr."""
    t = net.vizier_table('II/387/virac2', VIRAC2_COLS, ra=ra, dec=dec, rad=rad_deg, extra={'Ksmag': f'<{ksmax}'})
    f = lambda a: np.array([float(x) if x.strip() else np.nan for x in a])
    v = {k: f(a) for k, a in t.items()}
    ok = (np.isfinite(v['pmRA']) & (np.nan_to_num(v['UWE'], nan=9) < 1.5) &
          (np.nan_to_num(v['e_pmRA'], nan=9) < 1.5) & (np.nan_to_num(v['e_pmDE'], nan=9) < 1.5))
    return {k: a[ok] for k, a in v.items()}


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

    # ---- VIRAC2 (near-IR PMs on the Gaia frame)
    v = None
    try:
        v = virac_cone(ra, dec, R_OUT / 60)
        vx, vy = offsets(v['RAJ2000'], v['DEJ2000'], ra, dec)
        vr = np.hypot(vx, vy)
        v['x'], v['y'], v['r'] = vx, vy, vr
        vap, vann = vr < r_ap, (vr > R_ANN) & (vr < R_OUT)
        vin = (np.abs(v['pmRA'] - pm0[0]) < 0.75) & (np.abs(v['pmDE'] - pm0[1]) < 0.75)
        n_ap, n_bg = (vin & vap).sum(), (vin & vann).sum() * sc
        out.update(virac_N=int(n_ap), virac_B=round(float(n_bg), 2),
                   virac_z=round(float((n_ap - n_bg) / np.sqrt(max(n_bg, 1))), 2),
                   virac_n_ap_all=int(vap.sum()))
        # median PM of aperture stars within 1.5 mas/yr of the Gaia PM
        near = vap & (np.abs(v['pmRA'] - pm0[0]) < 1.5) & (np.abs(v['pmDE'] - pm0[1]) < 1.5)
        if near.sum() >= 3:
            out['virac_pm_med'] = f"{np.median(v['pmRA'][near]):+.2f},{np.median(v['pmDE'][near]):+.2f}"
        bins = (np.arange(pm0[0] - 8, pm0[0] + 8.01, 0.5), np.arange(pm0[1] - 8, pm0[1] + 8.01, 0.5))
        zmap, Ha, Hb = pm_excess_map(v['pmRA'][vap], v['pmDE'][vap], v['pmRA'][vann], v['pmDE'][vann], sc, bins)
        imax = np.unravel_index(np.argmax(zmap), zmap.shape)
        out.update(virac_zmap_max=round(float(zmap.max()), 2),
                   virac_pm_at_max=f'{bins[0][imax[0]] + 0.25:+.2f},{bins[1][imax[1]] + 0.25:+.2f}')
    except Exception as ex:  # outside VVV/VVVX coverage or service failure
        v = None
        out.update(virac_N=0, virac_z=np.nan, virac_note=repr(ex)[:100])

    if plot:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 7, figsize=(28, 4))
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
            vin = (np.abs(v['pmRA'] - pm0[0]) < 0.75) & (np.abs(v['pmDE'] - pm0[1]) < 0.75)
            ax[3].scatter(v['x'][vin], v['y'][vin], s=4, c='k')
            ax[3].add_patch(plt.Circle((0, 0), r_ap, fill=False, ec='r')); ax[3].set_aspect('equal')
            ax[3].set_xlim(R_OUT, -R_OUT); ax[3].set_ylim(-R_OUT, R_OUT)
            ax[3].set_title(f"VIRAC2 same-PM stars, z={out.get('virac_z')}")
            ext = [bins[0][0], bins[0][-1], bins[1][0], bins[1][-1]]
            ax[4].imshow(zmap.T, origin='lower', extent=ext, cmap='RdBu_r', vmin=-5, vmax=5, aspect='auto')
            ax[4].plot(*pm0, 'k+', ms=15)
            ax[4].set_title('VIRAC2 PM excess, ap - ann (+ = Gaia PM)'); ax[4].set_xlabel('pmra'); ax[4].set_ylabel('pmdec')
            jk = v['Jmag'] - v['Ksmag']
            vap_, vann_ = v['r'] < r_ap, (v['r'] > R_ANN) & (v['r'] < R_OUT)
            ax[5].scatter(jk[vin & vann_], v['Ksmag'][vin & vann_], s=2, c='0.7')
            ax[5].scatter(jk[vin & vap_], v['Ksmag'][vin & vap_], s=8, c='r'); ax[5].invert_yaxis()
            ax[5].set_xlabel('J-Ks'); ax[5].set_title('VIRAC2 CMD, same-PM: ap (red), annulus')
            rr = np.arange(0, R_OUT + 0.01, 0.5)
            area = np.pi * np.diff(rr ** 2)
            dv = np.histogram(v['r'][vin], rr)[0] / area
            dg = np.histogram(r[inpm & incmd], rr)[0] / area
            ax[6].step(rr[1:], dv / max(dv[-6:].mean(), 1e-3), 'k-', label='VIRAC2 same-PM')
            ax[6].step(rr[1:], dg / max(dg[-6:].mean(), 1e-3), 'r-', label='Gaia PM+CMD')
            ax[6].axhline(1, color='0.6', lw=0.5)
            ax[6].set_xlabel("r (')"); ax[6].set_ylabel('density / outer'); ax[6].legend(fontsize=7)
            ax[6].set_title('radial profiles')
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
