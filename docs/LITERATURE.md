# Literature check: known clusters, candidate lists and under-searched regions

Written 2026-12-16 as a short orientation before the pilot; it is not a full review.

**How references were checked.** References marked ✓ were confirmed in this session, either through a web
search hit (abstract or ADS/arXiv page) or by reading the VizieR table the pipeline downloads. The rest are cited
from memory, with journal and volume believed correct; check them before anything is published.

## 1. Catalogues we match every detection against

These are built into `catalogs/known_clusters.csv` by `src/catalogs.py`, about 25 000 rows and 2 MB.

| Catalogue | What it is | VizieR | Rows |
|---|---|---|---|
| Harris (1996), 2010 edition ✓ | Classical Milky Way globular cluster (GC) list | VII/202 | 147 |
| Vasiliev & Baumgardt (2021), MNRAS 505, 5978 ✓ | Gaia EDR3 mean proper motions (PMs) for GCs, including post-Harris discoveries such as Gran 1 | J/MNRAS/505/5978 | 170 |
| Hunt & Reffert (2023), A&A 673, A114 ✓ | Blind HDBSCAN search of all of Gaia DR3: 7167 clusters, 2387 new, 134 GCs recovered; about a few thousand may be unbound moving groups | J/A+A/673/A114 | 7167 |
| Hunt & Reffert (2024), A&A 686, A42 ✓ | Masses and Jacobi radii for those clusters. 79% are compatible with bound clusters; the census is complete only within about 1.8 kpc for M > 230 M☉ | – | – |
| Cantat-Gaudin et al. (2020), A&A 640, A1 ✓ | Gaia DR2 open clusters (OCs) with ages and distances | J/A+A/640/A1 | 2017 |
| Castro-Ginard et al. (2022), A&A 661, A118 ✓ | 628 new OCs from Gaia EDR3, mostly in the plane | J/A+A/661/A118 | 628 |
| He et al. (2022, ApJS 260, 8; 2023, ApJS 264, 8; 2023, ApJS 267, 34) ✓ (tables) | Further Gaia DR3 OC searches (the CWNU and related lists) | J/ApJS/… | 4282 |
| Bica et al. (2019), AJ 157, 12 ✓ | 10 978 clusters, associations and candidates from optical and infrared surveys, including the VVV and 2MASS candidate lists up to 2018 (Minni, FSR, Mercer, Camargo, …) | J/AJ/157/12 | 10 978 |
| SIMBAD (CfA mirror) ✓ | Every cluster-type object (`Cl*, GlC, OpC, C?*, Gl?, As*, Cl?, MGr, St*`) in the searched region. This catches discoveries after 2019; it is queried separately because SIMBAD TAP was often "too busy" | – | `catalogs/simbad_clusters_region.csv` |

### Bulge and disk GC discoveries and candidates since the large catalogues

- **Minniti et al. (2017)** ✓, ApJL 849, L24, reported 22 VVV GC candidates in the bulge.
  - A wider compilation of 84 "Minni" candidates (Minni 1–84) comes from stellar overdensities, RR Lyrae
    groupings and Type II Cepheid groupings, as described by Gran et al. (2019) ✓, A&A 628, A45.
  - **Palma et al. (2019)** ✓, MNRAS 487, 3140, used VVV and Gaia DR2 on the 22 candidates. They kept 17 as
    possibly real and discarded 5.
  - **Gran et al. (2019)** ✓ confirmed only 2 of the candidates they tested as co-moving groups at the
    nominal positions. **This is the main warning for this project:** most published stellar-overdensity
    candidates in the bulge do not survive a PM test.
- **Garro et al. (2020)**, A&A 642, L19, reported Garro 01, a low-luminosity GC in the far disk found with
  VVVX + Gaia.
- **Garro et al. (2022a)** ✓, A&A 658, A120 (arXiv:2112.13591), characterised 12 low-luminosity GC candidates
  and found the sample to be a mix of open and globular clusters.
- **Garro et al. (2022b)** ✓, A&A 662, A95, reported Garro 02, a metal-poor, old, low-luminosity GC in the bulge.
- **Garro et al. (2024)** ✓, arXiv:2407.10823, reported Garro 03, a distant, metal-rich, intermediate-age disk
  cluster. Its nature (old OC or young GC) still needs spectroscopy.
- **Garro et al. (2026)** ✓, A&A (arXiv:2609.24811), reported Garro 04 from VVVX.
  - It is a 5 ± 2 Gyr, [Fe/H] ≈ −0.5 disk cluster whose GC or OC status is unresolved.
  - This is the most recent discovery found in this check. It may not yet be in SIMBAD.
- **Gran et al. (2022)**, MNRAS 509, 4962, reported Gran 1–5: bulge GCs found as PM-selected overdensities
  in VVV + Gaia EDR3.
  - This is the closest published analogue of this pipeline. Gran 1 and the others are in Vasiliev &
    Baumgardt (2021) or SIMBAD.
- **Camargo (2018)**, ApJ 860, L27, and **Camargo & Minniti (2019)**, MNRAS 484, L90, reported Camargo
  1102–1109, near-IR GC candidates in the bulge and disk.
  - Gaia follow-up of several of them is ambiguous.
- **Ryu & Lee (2018)**, ApJL 863, L38, reported RLGC 1–2.
- **Obasi et al. (2021)**: FSR 19 and FSR 25.
- **Fernández-Trincado et al. (2021–2022)**: Patchick 125/126 and others. These were found by amateur
  inspection of Gaia PMs, which shows how much is still visible to simple PM-sky searches.
- A compilation of about 37 recently analysed GCs is attributed to **Bica et al. (2024)**, as cited in a 2024
  A&A paper found in the search. I have not seen it directly.

### Satellites and halo objects

These are relevant as method analogues and to show where the plane is not covered:

- **DES** (Drlica-Wagner et al. 2015, ApJ 813, 109) and **DELVE** (Mau et al. 2020, ApJ 890, 136;
  Drlica-Wagner et al. 2021, ApJS 256, 2) found ultra-faint satellites and faint halo star clusters with
  isochrone matched filters.
- These surveys avoid |b| ≲ 10–15°, so their matched-filter machinery has essentially **not** been run on the
  plane.
- **Koposov et al. (2017)**, MNRAS 470, 2702, found Gaia 1 and Gaia 2 from Gaia DR1 source counts. This shows
  that even bright, nearby objects can hide behind bright stars and crowding.

## 2. Where the sky is genuinely under-searched

1. **|b| ≲ 2° in the inner Galaxy (|l| ≲ 30°).**
   - Extinction (A_V ≫ 10) removes most stars from Gaia, so Gaia-only blind searches, including Hunt &
     Reffert's, are incomplete there.
   - Hunt & Reffert note their census is complete only within about 1.8 kpc even for moderately massive
     clusters.
   - The empirical Gaia DR3 selection function (Cantat-Gaudin et al. 2023, A&A 669, A55) drops sharply in
     crowded bulge fields at G ≳ 19–20.
   - Near-IR surveys see through the dust, but they have been searched mainly by eye or by star counts, with
     PM confirmation case by case: VVV/VVVX (Minniti et al. 2010) for 295° < l < 10°, and UKIDSS GPS
     (Lucas et al. 2008) for the northern plane.
   - VVV PMs (VIRAC2; Smith et al. 2025, MNRAS 536, 3707; public at ESO and VizieR II/387) now make a *systematic* near-IR
     PM-sky search possible. To our knowledge, no systematic PM + CMD matched-filter search over the whole
     VVVX area has been published. **This is the best long-term target.**
2. **Northern inner plane, 10° < l < 60°, |b| < 2°**, outside VVV.
   - The cover here is 2MASS (shallow), UKIDSS GPS (no PMs in the main release) and GLIMPSE (Mercer et al.
     2005 found clusters like Mercer 5 and GLIMPSE01/02 by eye).
   - Gaia sees only the near side.
3. **Bulge windows at moderate latitude, 2° < |b| < 6°.**
   - Gaia works well here and the area has been heavily inspected (VVV; Gran et al. 2019, 2022).
   - **This is where we pilot:** known GCs give a strong validation set, but we should expect few or no
     genuinely new objects.
4. **DECaPS / DECaPS2** (Schlafly et al. 2018; Saydjari et al. 2023) optical photometry of the southern plane
   to about 23 mag. It is deeper than Gaia but has no PMs. We know of no systematic matched-filter old-cluster
   search in it, which makes it a possible second-stage catalogue.

**Bottom line for design.**
- A Gaia-only PM + CMD search can reproduce Gran- and Patchick-type discoveries at |b| ≳ 1.5–2°. That regime
  is heavily searched, so most "new" Gaia peaks there will be noise, unbound groupings or already listed.
- Real discovery room is behind the dust: near-IR PMs (VIRAC2) and DECaPS photometry. The pipeline is
  written so the catalogue layer can be swapped. See the README "Next steps".
