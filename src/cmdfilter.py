"""Old-population colour-magnitude windows in Gaia (G, BP-RP).

Approximate 12-Gyr red-giant-branch + horizontal-branch loci (M_G vs intrinsic BP-RP), hand-built from typical
PARSEC/MIST isochrone shapes and re-anchored on Gaia CMDs of NGC 6397 / NGC 6752 (metal-poor) and NGC 6352 /
NGC 6304 (metal-rich) in tools/check_loci.py (none of them is in the pilot area). They are deliberately coarse: the window half-width (0.3 mag in colour)
and the reddening grid step (0.5 mag) are wider than the locus errors, and the filter only has to prefer old-giant
colours over the blue foreground disk main sequence that dominates plane fields.

Reddening: A_G = R_G * E(BP-RP) with R_G = 1.9 (giants; this is the weakest assumption at E(BP-RP) > 3, where
the Gaia extinction law is non-linear; again absorbed by the wide windows).
"""
import numpy as np

R_G = 1.9
HALF_WIDTH = 0.30

# (M_G, (BP-RP)_0) along the RGB from tip to subgiant branch
LOCI = {
    # v2 (2026-12-16): re-anchored on Gaia DR3 PM members of NGC 6752/6397 (mp) and NGC 6352/6304 (mr), see
    # tools/check_loci.py. v1 was 0.1 (mp) to 0.3-0.4 (mr, upper RGB) mag too red.
    'mp': np.array([(-2.9, 1.62), (-2.0, 1.37), (-1.0, 1.19), (0.0, 1.07), (1.0, 0.99), (2.0, 0.93),
                    (3.0, 0.85), (3.5, 0.74), (4.0, 0.64)]),
    'mr': np.array([(-2.5, 2.10), (-2.0, 1.85), (-1.0, 1.48), (0.0, 1.26), (1.0, 1.15), (2.0, 1.06),
                    (3.0, 0.96), (3.6, 0.86), (4.0, 0.80)]),
}
# horizontal branch boxes (M_G range, colour range), intrinsic. mp box reaches M_G = 1.8 for the blue HB tail.
HB = {'mp': ((0.2, 1.8), (-0.1, 0.80)), 'mr': ((0.1, 1.0), (0.95, 1.35))}

DMS = (14.0, 15.0)                       # 6.3 and 10 kpc; +-0.5 mag absorbed by window + giant-branch slope
EBRS = tuple(np.arange(0.5, 4.01, 0.5))  # E(BP-RP)


def passes():
    """List of (name, feh, dm, ebr). The first is the no-CMD pass."""
    out = [('all', None, None, None)]
    for feh in ('mp', 'mr'):
        for dm in DMS:
            for e in EBRS:
                out.append((f'{feh}_dm{dm:.0f}_e{e:.1f}', feh, dm, e))
    return out


def window_mask(g, bprp, feh, dm, ebr, extra_width=None):
    """True for stars whose (G, BP-RP) lies within the reddened, shifted old-population locus window."""
    if feh is None:
        return np.ones(len(g), bool)
    w = HALF_WIDTH if extra_width is None else extra_width
    mg = g - dm - R_G * ebr
    c0 = bprp - ebr
    loc = LOCI[feh]
    ok = np.isfinite(bprp) & (mg >= loc[0, 0]) & (mg <= loc[-1, 0])
    col = np.interp(mg, loc[:, 0], loc[:, 1])
    m = ok & (np.abs(c0 - col) < w)
    (h1, h2), (c1, c2) = HB[feh]
    m |= np.isfinite(bprp) & (mg >= h1) & (mg <= h2) & (c0 >= c1) & (c0 <= c2)
    return m


def synth_old_population(n, feh, dm, ebr, gmax, rng):
    """Draw n giants/HB stars brighter than gmax from a crude old-population luminosity function along the locus.

    The giant-branch LF of an old population rises roughly as dN/dM_G ~ 10**(0.3 M_G); 15% are put on the HB.
    """
    loc = LOCI[feh]
    mg_max = min(loc[-1, 0], gmax - dm - R_G * ebr)
    if mg_max <= loc[0, 0]:
        return np.array([]), np.array([])
    mg_grid = np.linspace(loc[0, 0], mg_max, 400)
    pdf = 10 ** (0.3 * mg_grid)
    cdf = np.cumsum(pdf) / pdf.sum()
    n_hb = rng.binomial(n, 0.15)
    (h1, h2), (c1, c2) = HB[feh]
    mg = np.interp(rng.random(n - n_hb), cdf, mg_grid)
    col = np.interp(mg, loc[:, 0], loc[:, 1]) + rng.normal(0, 0.04, len(mg))
    mg_hb = rng.uniform(h1, min(h2, gmax - dm - R_G * ebr), n_hb) if h1 < gmax - dm - R_G * ebr else np.array([])
    col_hb = rng.uniform(c1, c2, len(mg_hb))
    mg = np.concatenate([mg, mg_hb]); col = np.concatenate([col, col_hb])
    g = mg + dm + R_G * ebr
    bprp = col + ebr + rng.normal(0, 0.05 + 0.1 * np.clip(g - 17, 0, None), len(g))  # differential reddening + noise
    return g, bprp
