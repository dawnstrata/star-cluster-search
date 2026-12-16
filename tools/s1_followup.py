"""Follow-up of candidate S1 with VIRAC2 (+ Gaia): PM-excess width, centre/size, field-subtracted near-IR CMD.

Cluster vs patchy extinction: a cluster's PM excess is narrow (internal dispersion + errors, <~0.5 mas/yr);
a low-extinction patch admits extra distant *field* stars, whose excess follows the broad field PM distribution.
The same measurements are made at the 30 random positions of results/virac_null_S1.csv for comparison.
Writes results/s1_followup.png and results/s1_followup.json.
"""
import csv, json, os, sys
import numpy as np
from astropy.coordinates import SkyCoord
import astropy.units as u
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))
import vet
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

ROOT = os.path.join(os.path.dirname(__file__), '..')
L0, B0, PM0 = 6.6521, -1.8899, np.array([-0.84, -2.63])  # PM = VIRAC2 median of aperture stars
NAME = 'S1'
if len(sys.argv) > 1:   # tools/s1_followup.py NAME l b pmra pmdec
    NAME = sys.argv[1]; L0, B0 = float(sys.argv[2]), float(sys.argv[3]); PM0 = np.array([float(sys.argv[4]), float(sys.argv[5])])
TAG = 's1' if NAME == 'S1' else NAME
RAP, RIN, ROUT = 2.26, 4.0, 8.0
RINGS = [0, 0.5, 1.0, 1.5, 2.5, 4.0]


def measure(l, b, fetch=True, centre_fit=False):
    c = SkyCoord(l=l * u.deg, b=b * u.deg, frame='galactic').icrs
    v = vet.virac_cone(c.ra.deg, c.dec.deg, ROUT / 60)
    x, y = vet.offsets(v['RAJ2000'], v['DEJ2000'], c.ra.deg, c.dec.deg)
    r = np.hypot(x, y)
    sc = RAP ** 2 / (ROUT ** 2 - RIN ** 2)
    ap, ann = r < RAP, (r > RIN) & (r < ROUT)
    dpm = np.hypot(v['pmRA'] - PM0[0], v['pmDE'] - PM0[1])
    exc = []
    for a, bb in zip(RINGS[:-1], RINGS[1:]):
        m = (dpm >= a) & (dpm < bb)
        area = np.pi * (bb ** 2 - a ** 2)
        exc.append(((m & ap).sum() - (m & ann).sum() * sc) / area)  # excess stars per (mas/yr)^2
    return dict(v=v, x=x, y=y, r=r, ap=ap, ann=ann, sc=sc, dpm=dpm, exc=np.array(exc))


s1 = measure(L0, B0)
null = []
for rw in list(csv.DictReader(open(os.path.join(ROOT, 'results', f'virac_null_{NAME}.csv'))))[:15]:
    try:
        null.append(measure(float(rw['l']), float(rw['b'])))
    except RuntimeError as e:
        print('skip null position', rw['l'], rw['b'], str(e)[:80])
nul = np.array([n['exc'] for n in null])
# centre and size from same-PM (dpm < 0.75) stars
v, x, y = s1['v'], s1['x'], s1['y']
sel = s1['dpm'] < 0.75
bg = (sel & s1['ann']).sum() / (np.pi * (ROUT ** 2 - RIN ** 2))  # per arcmin^2
cx, cy = 0.0, 0.0
for _ in range(5):
    rr = np.hypot(x - cx, y - cy); w = sel & (rr < 2.0)
    cx, cy = np.mean(x[w]), np.mean(y[w])
rr = np.hypot(x - cx, y - cy)
edges = np.arange(0, 6.01, 0.5)
prof = np.array([(sel & (rr >= a) & (rr < b_)).sum() / (np.pi * (b_ ** 2 - a ** 2)) for a, b_ in zip(edges[:-1], edges[1:])])
cum = np.cumsum([(sel & (rr >= a) & (rr < b_)).sum() - bg * np.pi * (b_ ** 2 - a ** 2) for a, b_ in zip(edges[:-1], edges[1:])])
ntot = cum[edges[1:] <= 4.0].max()
rh = float(np.interp(ntot / 2, cum, edges[1:]))
cc = SkyCoord(l=L0 * u.deg, b=B0 * u.deg, frame='galactic').icrs
cnew = cc.spherical_offsets_by(cx * u.arcmin, cy * u.arcmin)
g = cnew.galactic
# field-subtracted CMD
ap2 = sel & (rr < 2.0); ann2 = sel & (rr > RIN) & (rr < ROUT); sc2 = 2.0 ** 2 / (ROUT ** 2 - RIN ** 2)
jk = v['Jmag'] - v['Ksmag']
kb, cb = np.arange(10, 15.51, 0.5), np.arange(0.4, 2.61, 0.2)
H = np.histogram2d(v['Ksmag'][ap2], jk[ap2], bins=(kb, cb))[0] - sc2 * np.histogram2d(v['Ksmag'][ann2], jk[ann2], bins=(kb, cb))[0]
res = dict(centre_l=round(g.l.deg, 4), centre_b=round(g.b.deg, 4), centre_ra=round(cnew.ra.deg, 5), centre_dec=round(cnew.dec.deg, 5),
           offset_arcmin=[round(cx, 2), round(cy, 2)], r_half_arcmin=round(rh, 2), n_excess_within_4arcmin=round(float(ntot), 1),
           bg_density_per_arcmin2=round(float(bg), 2),
           pm_excess_rings=RINGS, s1_excess_per_pm_area=[round(e, 2) for e in s1['exc']],
           null_mean=[round(e, 2) for e in nul.mean(0)], null_std=[round(e, 2) for e in nul.std(0)],
           excess_fraction_within_0p5=round(float(s1['exc'][0] * np.pi * 0.25 / max(np.sum(s1['exc'] * np.pi * np.diff(np.array(RINGS) ** 2)), 1)), 3),
           pm_med_core=f"{np.median(v['pmRA'][sel & (rr < 1.5)]):+.2f},{np.median(v['pmDE'][sel & (rr < 1.5)]):+.2f}",
           cmd_excess_peak=dict(zip(['Ks', 'J-Ks'], [float(kb[np.unravel_index(H.argmax(), H.shape)[0]] + 0.25),
                                                    float(cb[np.unravel_index(H.argmax(), H.shape)[1]] + 0.1)])))
json.dump(res, open(os.path.join(ROOT, 'results', f'{TAG}_followup.json'), 'w'), indent=1)
print(json.dumps(res, indent=1))
fig, ax = plt.subplots(1, 3, figsize=(15, 4.3))
mid = 0.5 * (np.array(RINGS[:-1]) + np.array(RINGS[1:]))
ax[0].errorbar(mid, nul.mean(0), nul.std(0), fmt='s', c='0.5', label='15 random positions (mean ± sd)')
ax[0].plot(mid, s1['exc'], 'ro-', label=NAME)
ax[0].axhline(0, c='k', lw=0.5); ax[0].set_xlabel(f'|PM - PM_{NAME}| (mas/yr)'); ax[0].set_ylabel('aperture excess per (mas/yr)²')
ax[0].legend(fontsize=8); ax[0].set_title('VIRAC2: is the PM excess narrow (cluster) or broad (field)?')
ax[1].step(edges[1:], prof, 'k-', where='pre'); ax[1].axhline(bg, c='r', ls='--', label='background')
ax[1].set_xlabel("r from fitted centre (')"); ax[1].set_ylabel('same-PM stars per arcmin²'); ax[1].legend(fontsize=8)
ax[1].set_title(f'VIRAC2 same-PM radial profile, r_h ≈ {rh:.1f}\'')
im = ax[2].imshow(H, origin='upper', extent=[cb[0], cb[-1], kb[-1], kb[0]], aspect='auto', cmap='RdBu_r', vmin=-np.abs(H).max(), vmax=np.abs(H).max())
ax[2].set_xlabel('J - Ks'); ax[2].set_ylabel('Ks'); ax[2].set_title("Field-subtracted CMD, same-PM, r < 2'"); plt.colorbar(im, ax=ax[2])
fig.suptitle(f'{NAME} follow-up: centre l={g.l.deg:.3f} b={g.b.deg:.3f}'); fig.tight_layout()
fig.savefig(os.path.join(ROOT, 'results', f'{TAG}_followup.png'), dpi=110)
