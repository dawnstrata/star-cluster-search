"""Check the old-population loci (src/cmdfilter.py) against Gaia CMDs of calibration GCs outside the pilot area.

Members: within 3' (6' for NGC 6397), PM within 1 mas/yr of Vasiliev & Baumgardt (2021). Reddening and distance
modulus from Harris (2010): E(BP-RP) = 1.34 E(B-V); A_G = 1.9 E(BP-RP); DM = (m-M)_V - 3.1 E(B-V).
Writes results/check_loci.png and prints the median colour offset of members from the locus.
"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))
import cmdfilter, net
from catalogs import load_known
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

CAL = {  # name: (feh key, Harris ID, cone radius arcmin)
    'NGC 6397': ('mp', 'NGC 6397', 6), 'NGC 6752': ('mp', 'NGC 6752', 4),
    'NGC 6352': ('mr', 'NGC 6352', 3), 'NGC 6304': ('mr', 'NGC 6304', 3)}
h = net.vizier_table('VII/202/catalog', ['ID', 'RAJ2000', 'DEJ2000', 'E(B-V)', '(m-M)V'])
vb = net.vizier_table('J/MNRAS/505/5978/tablea1', ['Name', 'pmRA', 'pmDE'])
fig, axs = plt.subplots(1, 4, figsize=(15, 4.5))
for ax, (name, (feh, hid, rad)) in zip(axs, CAL.items()):
    i = list(h['ID']).index(hid); j = [k for k, n in enumerate(vb['Name']) if n.replace('_', ' ') == name][0]
    from astropy.coordinates import SkyCoord; import astropy.units as u
    cc = SkyCoord(h['RAJ2000'][i], h['DEJ2000'][i], unit=(u.hourangle, u.deg)); ra, dec = cc.ra.deg, cc.dec.deg
    ebv, mmv = float(h['E(B-V)'][i]), float(h['(m-M)V'][i])
    ebr = 1.34 * ebv; dm = mmv - 3.1 * ebv
    d, src = net.gaia_cone(ra, dec, rad / 60, gmax=19.5)
    pa, pd = float(vb['pmRA'][j]), float(vb['pmDE'][j])
    m = np.hypot(d['pmra'] - pa, d['pmdec'] - pd) < 1.0
    mg = d['phot_g_mean_mag'][m] - dm - cmdfilter.R_G * ebr; c0 = d['bp_rp'][m] - ebr
    ax.scatter(c0, mg, s=2, c='k', alpha=0.5)
    loc = cmdfilter.LOCI[feh]
    for w in (-cmdfilter.HALF_WIDTH, 0, cmdfilter.HALF_WIDTH):
        ax.plot(loc[:, 1] + w, loc[:, 0], 'r-' if w == 0 else 'r:')
    (h1, h2), (c1, c2) = cmdfilter.HB[feh]
    ax.add_patch(plt.Rectangle((c1, h1), c2 - c1, h2 - h1, fill=False, ec='b'))
    sel = (mg > loc[0, 0]) & (mg < 3.0) & (c0 > np.interp(mg, loc[:, 0], loc[:, 1]) - 0.6)
    off = np.nanmedian(c0[sel] - np.interp(mg[sel], loc[:, 0], loc[:, 1]))
    inwin = cmdfilter.window_mask(d['phot_g_mean_mag'][m], d['bp_rp'][m], feh, dm, ebr)
    ax.set_title(f'{name} [{feh}] off={off:+.2f} in-window={inwin.mean():.2f}', fontsize=9)
    ax.set_xlim(-0.3, 3); ax.set_ylim(5, -3.5); ax.set_xlabel('(BP-RP)0'); ax.set_ylabel('M_G')
    print(f'{name}: members={m.sum()} RGB median colour offset {off:+.3f}; fraction of PM members in window {inwin.mean():.2f} ({src})')
fig.tight_layout(); fig.savefig(os.path.join(os.path.dirname(__file__), '..', 'results', 'check_loci.png'), dpi=110)
