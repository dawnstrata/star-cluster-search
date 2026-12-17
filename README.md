# Searching the Milky Way bulge for hidden star clusters with Gaia proper motions: pilot, validation and null result

A streamed, tile-by-tile search of **Gaia DR3** for compact, co-moving groups of old stars: globular-cluster-like
objects hidden by dust and crowding in the Galactic plane and bulge. Every peak above a low threshold is
recorded, for the real data and for a control. A candidate is listed only with the false-alarm rate measured at
its significance. Null results are reported as results.

![validation](results/validation.png)

**Status as of 2026-12-16 (pilot only).** Machine-readable totals are in
[`results/summary.json`](results/summary.json).

- **Pilot area:** 37 HEALPix tiles (nside 64) covering **31 deg²** of the bulge at l = 1–11°, b ≈ −4.5 to −1°.
  9.2 million Gaia stars were searched (G < 19.5, RUWE < 1.4, parallax consistent with d ≳ 4 kpc).
- **Data volume:** 1.8 GB of Gaia rows was streamed and discarded. 20 MB of results was kept.
- **Validation, known clusters:** all **7/7** catalogued globular clusters in the area were recovered blind
  (z = 8–37). **6/7** clear the control-calibrated threshold; Djorg 2, at z = 8.3, does not.
- **Validation, injections:** 108 synthetic old clusters were injected into real tiles. At the z-only threshold,
  recovery is 90% (19/21) at 70 member stars with G < 19.5, 60% (6/10) at 45, and ≲30% at 30 or fewer.
- **Result: no significant excess of new clusters.**
  - **z-only selection:** 3 unmatched search peaks vs 1 control peak (z ≥ 9.75).
  - **Proper-motion-concentration cut added:** 1 search peak vs 1 control peak (z ≥ 9.5, Q ≥ 3).
  - Below threshold (9.5 > z ≥ 8.5, Q ≥ 3): 4 search vs 4 control.
- **One candidate is worth follow-up:** **S1 at (l, b) = (6.652°, −1.890°)**. Its significance equals the
  expected false-alarm count, so **it is a candidate, not a discovery.** See below.
- **Update (2026-12-16 night): S1 confirmed as a real compact co-moving group with VIRAC2, but young, not new as a
  population.**
  - **VIRAC2 near-IR proper motions** (independent instrument and epochs): z = 7.3, above all 30 random nearby
    positions (max 2.6).
  - **Narrow PM excess** (cluster-like), r_h ≈ 1′, and a young-looking near-IR sequence.
  - **Same PM and parallax (0.37 mas) as the known young cluster HSC_100** (Hunt & Reffert 2023), whose catalogued
    centre is 25.6′ away. Best reading: a compact core or companion of that young complex, not a globular cluster.
- **New: near-IR (VIRAC2) pilot of the dusty strip** l = 2–10°, |b| ≲ 1.5–2°, 28.5 deg², 13.3 million stars,
  where Gaia is blind.
  - All 5 known globulars in the strip were found blind (UKS 1, Terzan 5 and 2MASS-GC02 at z = 37; VVV CL001 at
    11; Gran 5 at 7.5).
  - **No new globular-cluster candidates.** Peaks at the bulge's mean PM (patchy extinction) dominate.
  - Five peaks at distinct, disc-like PMs: two belong to known structures (the Lagoon Nebula population; He et al.
    cluster 2189).
  - **One good new young-cluster candidate, IR7.374+0.619,** confirmed independently by Gaia. See
    [Near-IR strip](#near-ir-virac2-pilot-of-the-dusty-strip).
- **Gaia extension (2026-12-17 night): two more bulge fields, 74 deg², 15.8 M stars, null.** 13 of 14 known GCs
  were recovered blind. The only excess (8 peaks in the west field) sits exactly at the Galactic-centre reflex PM,
  so it is bulge giants seen through dust holes, not clusters. See
  [Gaia extension](#gaia-extension-two-more-bulge-fields-null).

## Using this if you are searching too

- **Avoid or deliberately re-search the pilot fields.** `scan/tiles/<tile>.json` holds every peak with z ≥ 4.5
  for the search and for its control, together with the configuration used.
  - The tile id is the HEALPix nside = 64 nested ICRS index.
  - A deeper or differently tuned search of the same tiles is a direct test of the null result.
- **Check your candidates against ours, including the rejected ones.**
  - [`results/vet_search.csv`](results/vet_search.csv) and [`results/vet_control.csv`](results/vet_control.csv)
    list the second-look diagnostics.
  - The plots are in `results/vet_plots/`.
- **Use the false-alarm curve** ([`results/fa_curve.csv`](results/fa_curve.csv)). It answers how many peaks a
  PM + CMD matched filter throws up by chance in 31 deg² of bulge.
  - About 13 000 peaks reach z ≥ 4.5.
  - About 15 reach z ≥ 8.5.
  - About 1 reaches z ≥ 9.5–10, in the search and the control alike.
- **Reuse the merged known-cluster table.** [`catalogs/known_clusters.csv`](catalogs/known_clusters.csv) merges
  Harris, Vasiliev & Baumgardt, Hunt & Reffert, Cantat-Gaudin, Castro-Ginard, He et al. and Bica et al.: 25 389
  rows in 2 MB.
  - SIMBAD cluster-type objects in the pilot region are in `catalogs/simbad_clusters_region.csv`.
  - Sources and caveats are in [`docs/LITERATURE.md`](docs/LITERATURE.md).

## What we learned that should make future searches faster

1. **Query Gaia by HEALPix source_id range, not by cone.**
   - ESA's TAP refuses anonymous results over 50 000 rows, and its sync endpoint aborts at about 60 s.
   - In the bulge, a 0.25° cone took longer than that even through the async endpoint.
   - `source_id BETWEEN p·2³⁵·256 AND …` over an nside-256 pixel hits the primary key. It returns about 10–30k
     rows in 2–8 s.
   - The quality and parallax cuts go into the ADQL too, which halves the data streamed.
   - A tile took a median of 68 s, network included. The pilot took 44 min of tile time.
2. **Assume every mirror will fail at some point.**
   - In one afternoon we saw: CDS (VizieR and SIMBAD) down; GAVO dropping TLS handshakes; ESA async jobs aborted;
     SIMBAD's CfA mirror "too busy".
   - VIRAC (VVV near-IR proper motions, VizieR II/364) returned no rows from the CfA mirror.
   - `src/net.py` retries everything with backoff and fails over ESA → CfA VizieR → GAVO → CDS.
3. **Calibrate the old-population CMD window on clusters outside the search area before searching.**
   - Our first, isochrone-shaped loci were 0.1 mag (metal-poor) to 0.3–0.4 mag (metal-rich upper RGB) too red.
   - Gaia members of NGC 6397, 6752, 6352 and 6304 fixed this (`tools/check_loci.py`,
     [`results/check_loci.png`](results/check_loci.png)).
   - We found it after starting the pilot, so we restarted the pilot from scratch so that every tile uses the
     same filter.
4. **The dominant false positive is a sky overdensity with field-like motions**, most likely an extinction
   window.
   - A PM-sky matched filter fires on these because there are simply more stars at every PM.
   - The *PM-concentration ratio* Q separates them. Q is the aperture excess inside the PM box, divided by the
     aperture excess at all PMs times the field's fraction in that box.
   - Known GCs have Q = 5–270. The two strongest unmatched peaks have Q ≈ 2, and one of them also appears in the
     control at the same position.
5. **Shuffled-PM controls need care.**
   - We permute PMs among stars in the same 30′ cell and 1-mag G bin. This keeps large-scale PM structure and the
     PM–magnitude relation, and destroys clustering on cluster scales.
   - Two artefacts follow, and both must be handled symmetrically in search and control:
     - A real cluster's *sky* footprint survives the shuffle.
     - A rich cluster with an unusual PM leaves a step in that PM's density at the shuffle-cell edge, which shows
       up as fake peaks 15–35′ away. NGC 6544, at −18.6 mas/yr, did this.
   - Our fix is to treat a peak as known if a catalogued GC with the same PM lies within 30′.
   - After the fix, the control still has slightly *more* high-z peaks than the search, so it is conservative.
6. **Multiple testing sets the bar.**
   - 33 CMD passes × 2 sky scales × about 10⁶ sky-PM cells per tile give tens of thousands of z ≥ 4.5 peaks.
   - Only z ≳ 9.5–10 is rare enough (≈1 per 31 deg²) to report.
   - Nominal Poisson significances mean nothing here. Only the control rate does.
7. **The PM-concentration cut costs completeness.**
   - Injected clusters take their bulk PM from a random field star, so many sit on the field's PM peak, where a
     cluster is indistinguishable from a dust window.
   - There, Q ≥ 3 drops completeness at 70 members from 90% to 57%.
   - Clusters with distinctive PMs are unaffected, as Terzan 12 (Q = 269) and Terzan 10 (Q = 169) show.
8. **VVV DR2 aperture photometry is a weak second check in crowded fields.**
   - Near-IR star counts are less affected by dust. However, the VVV DR2 catalogue loses stars in dense cores: the
     Ks < 14 excess of known GCs was only z = 1–15.
   - A near-IR *proper-motion* catalogue (VIRAC / VIRAC2) would be a much stronger independent test, but it was
     not reachable during this pilot.

## Method

**Data.**
- **Gaia DR3** `gaia_source`, streamed per tile and kept only in memory.
  - Cuts: G < 19.5; five- or six-parameter astrometry; RUWE < 1.4; parallax − 2σ < 0.25 mas, i.e. consistent
    with d ≳ 4 kpc. The parallax cut aims the search at bulge and far-disk objects and sheds the nearby disk.
- **Tiles:** HEALPix nside 64 (0.84 deg²). Each tile is fetched as its 16 nside-256 pixels plus a one-pixel ring
  (about 14′ margin), and only peaks whose centre lies inside the tile are kept.

**Detector** (`src/search.py`).
- **4-D histogram** in (x, y, μ_α*, μ_δ): 1′ sky pixels and 0.5 mas/yr PM bins, on a gnomonic-like Galactic
  projection about the tile centre.
- **Signal:** N = counts in a 2′ or 4′ sky box × a 1.5 × 1.5 mas/yr PM box.
- **Background:** B = counts in a 16′ × 3.5 mas/yr box, with the aperture removed and the rest scaled by volume.
- **Significance:** z = Gaussian-equivalent Poisson tail of N given B. A peak needs N ≥ 8 and N − B ≥ 4.
- **Passes:** one with no CMD cut, plus 32 old-population CMD windows (`src/cmdfilter.py`).
  - Metal-poor and metal-rich 12-Gyr RGB + HB loci, calibrated as described in "What we learned".
  - Distance moduli 14 and 15; E(BP−RP) = 0.5–4.0 in steps of 0.5; A_G = 1.9 E(BP−RP); half-width 0.3 mag.
- **Merging:** peaks from all passes and scales are merged within 2.5′ and 1.5 mas/yr, keeping the highest z.
- **Diagnostics per peak:** sky-only excess, PM-concentration ratio Q, median G and colour.

**Control.**
- Every tile is searched a second time after a local PM shuffle (30′ cells, 1-mag bins).
- The same diagnostics are computed for the control peaks.
- Peaks in both search and control are matched against the known-cluster table. The match radius is the
  catalogue size, clipped to 3–10′; the 30′ same-PM GC rule above also applies.

**Thresholds.**
- Thresholds are fixed from the control *before* looking at what the search peaks are: the lowest z at which the
  whole pilot's control has ≤ 1 unmatched peak.
- That gives z ≥ 9.75 for the z-only selection, and z ≥ 9.5 when Q ≥ 3 is also required.

**Completeness** (`src/inject.py`).
- Synthetic clusters were injected into 6 real pilot tiles, 108 in total.
- Each has 8–70 member stars with G < 19.5, drawn from the old-population loci at random DM (13.5–15.5) and
  E(BP−RP) (0.5–3.5).
- Profiles are projected Plummer with r_h = 0.5′, 1′ or 2′.
- The bulk PM is copied from a random field star. Per-star PM scatter equals the tile's Gaia errors at that G,
  plus 0.1 mas/yr intrinsic.
- Clusters are placed ≥ 6′ from known clusters. The unchanged detector is then run on the tile.

**Vetting** (`src/vet.py`).
- A fresh 8′ Gaia cone measures:
  - the PM-box excess, with and without the CMD window;
  - the mean parallax of the PM-selected aperture stars against the annulus;
  - the radial profile.
- VVV DR2 (VizieR II/348) gives the Ks < 14 and Ks < 15.5 star-count excess and the J−Ks CMD.
- The vetting is run identically on search peaks, control peaks and the 9 known GCs whose catalogue positions
  fall in the pilot box.

## Validation

**Known globular clusters in the pilot tiles** ([`results/known_recovery.csv`](results/known_recovery.csv)):

| GC | z | Q | best pass |
|---|---|---|---|
| NGC 6553 | 37.0 | 85 | all |
| NGC 6544 | 37.0 | 5.3 | all |
| Terzan 12 | 32.6 | 269 | all |
| Terzan 9 | 23.7 | 64 | all |
| Terzan 10 | 20.3 | 169 | all |
| NGC 6540 | 12.1 | 15 | metal-poor CMD window |
| Djorg 2 | 8.3 | 36 | metal-poor CMD window (*below threshold*) |

- Recovered PMs agree with Vasiliev & Baumgardt (2021): the peak PM is within 0.42 mas/yr (one 0.5 mas/yr bin), and the median PM of the selected aperture stars is within 0.13 mas/yr.
- Of 31 Hunt & Reffert (2023) clusters in the tiles, 13 have a peak at z ≥ 6 and 4 clear the threshold. Most of
  them are nearby open clusters, which the parallax cut deliberately removes.

**Completeness at the z-only threshold (z ≥ 9.75)**, as recovered / injected:

| members with G < 19.5 | 8 | 12 | 16 | 20 | 30 | 45 | 70 |
|---|---|---|---|---|---|---|---|
| recovered | 0/14 | 1/13 | 2/12 | 6/22 | 4/16 | 6/10 | 19/21 |

With Q ≥ 3 (and z ≥ 9.5), the 70-member bin falls to 12/21 (the full row is in `results/summary.json`). Bins
hold 10–22 injections each, so uncertainties are ±10–15 percentage points.

## Pilot candidates and their fate

These are all unmatched peaks at z ≥ 8.5. Nothing below is a confirmed cluster.

| id | l, b (deg) | PM (mas/yr) | z | Q | Gaia PM-box excess (vet) | sky-only excess | parallax (mas) ap / field | VVV Ks<14 | verdict |
|---|---|---|---|---|---|---|---|---|---|
| **S1** | 6.652, −1.890 | (−0.75, −2.75) | 10.0 | 10.2 | z = 7.1 (11.4 with CMD) | none (−2.1) | 0.37 (no parallax cut; 0.196 was biased by the search's cut) | none (−0.6) | **real compact young group; same PM/parallax as known HSC_100 (see update)** |
| S2 | 3.304, −1.039 | (0.25, −1.25) | 11.6 | 1.7 | 6.1 | +11.2 | 0.30 / 0.26 | +3.9 | sky overdensity at field PM; **also found by the control at the same spot**: not a cluster |
| S3 | 3.637, −1.189 | (−0.25, −1.75) | 10.6 | 2.2 | 8.0 | +17.8 | 0.28 / 0.26 | +4.8 | sky overdensity at field PM: not a cluster |
| S4, S5, S7 | 9.07, −2.26; 7.76, −2.16; 8.46, −2.19 | ≈(−3.5, −6.5) | 8.6–9.2 | 3.5–4.3 | 3.6–5.3 | +9 to +10 | ≈0.05–0.11 | none | below threshold. Three peaks at one PM along a 1.4° strip point to large-scale bulge structure, not clusters |
| S6 | 7.879, −1.324 | (−0.25, −1.75) | 8.6 | 5.8 | 4.2 | +7.5 | 0.28 / 0.28 | none | below threshold, field PM: not a cluster |

**S1** is RA, Dec = 18h07m52.4s, −24°08′02″.

What supports it:
- 44 red (BP−RP ≈ 2.5–3.5), G = 17–19.5 stars share one PM inside r ≈ 2′.
- They are centrally concentrated, with the radial profile rising inside 1′ (`results/vet_plots/search_l6.652_b-1.890.png`).
- There is no excess at all PMs, which is what a co-moving group, not a dust window, would show.
- Their parallax is consistent with the far side of the disk or the bulge.
- SIMBAD lists no cluster within 3.6′. It lists only many long-period-variable candidates (common throughout the
  bulge) and an OH/IR star (MSX6C G006.6143−01.9021) 2.4′ away.

Against it:
- It is the single search peak above the Q ≥ 3 threshold, and the control produced exactly one such peak.
- VVV DR2 shows no near-IR count excess.
- Its PM lies close to the disk field's PM mode.

**Test that would settle it:**
- VIRAC2 near-IR PMs (an independent instrument and epochs), or Gaia DR4. Look for a clump at the same PM offset
  from the field and a consistent RGB in Ks vs J−Ks.
- Our `src/vet.py` already has the VIRAC code path. It only needs a reachable VIRAC service.

**Null result:**
- Over 31 deg² of the bulge at 1° ≲ |b| ≲ 4.5°, a Gaia DR3 PM + CMD matched filter finds no unmatched compact
  co-moving group above the level expected from the control.
- At the z-only threshold, the search is 90% complete for clusters with about 70 giants/HB stars brighter than
  G = 19.5. For clusters with ≲ 30 such stars it is ≲ 30% complete.
- This region is already heavily inspected (VVV; Gran et al. 2019, 2022), and the null result is consistent with
  that.

## Caveats

- **Pilot only.** 31 deg² in one of the *most*-searched parts of the sky. See [`docs/LITERATURE.md`](docs/LITERATURE.md) for where the room is.
- **The Gaia-only selection is blind to the dustiest plane, |b| ≲ 1°.** It also cannot reach clusters fainter or
  more reddened than G = 19.5 allows.
- **The parallax cut removes everything nearer than about 4 kpc.** Old open clusters in the near disk are
  invisible to this configuration by design.
- **The CMD windows are coarse.**
  - They come from 2 metallicities, 2 distance moduli and a constant A_G/E(BP−RP) = 1.9.
  - The extinction law is non-linear at E(BP−RP) > 3.
  - The windows were calibrated on four GCs with Harris (2010) reddening. NGC 6304 sits 0.11 mag off.
- **The injections are idealised.** Synthetic members have Gaia-like PM errors but no crowding-dependent
  incompleteness or blending. Real clusters in dense cores lose more stars than injected ones, so completeness is
  optimistic.
- **The control is local and slightly conservative.** It does not reproduce every systematic. In particular,
  Gaia scanning-law patterns are not shuffled, because positions are kept.
- **The literature check is short.** The Garro 04 / Gran / Patchick positions come via SIMBAD.
  `docs/LITERATURE.md` marks which references were verified in this session.

## Reproduce

```bash
cd star_cluster_search
python3.11 -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python src/catalogs.py               # known-cluster table (VizieR), ~2 MB
.venv/bin/python src/catalogs.py simbad        # SIMBAD clusters in the pilot region (retries if busy)
.venv/bin/python tools/check_loci.py           # CMD loci vs calibration GCs
.venv/bin/python src/search.py --lrange 1 11 --brange -4.5 -1.5     # pilot (resumable; ~45-60 min)
.venv/bin/python src/inject.py --tiles 28779 28866 28882 28889 29064 29089 --rounds 6 --per-round 3
.venv/bin/python src/analyze.py                # thresholds from controls, recovery, completeness, candidates
.venv/bin/python src/vet.py results/vet_targets_search.csv results/vet_search.csv --plots --tag search
```

The inject and vet steps draw random numbers and fetch live services. Mirror differences can change individual
rows slightly, but they should not change the conclusions.

## Near-IR (VIRAC2) pilot of the dusty strip

The same detector, control and diagnostics, run on **VIRAC2** absolute proper motions (VVV/VVVX; Smith et al. 2025,
MNRAS 536, 3707; VizieR II/387) ([`src/search_ir.py`](src/search_ir.py)). The selection keeps Ks < 15.5,
UWE < 1.5 and a PM error < 1.5 mas/yr, with no parallax cut. The colour windows are 0.6-mag J−Ks slices, plus "no J"
and "all". Results are in [`results/ir/`](results/ir/), and tile JSONs in `scan/tiles_ir/`.

- **Area:** 34 tiles, 28.5 deg², l = 2–10°, b ≈ −1.5 to +2°. 13.3 million stars; 2.9 GB was streamed and discarded.
- **Known globulars:** all 5 were found blind (z = 7.5–37). At the control-calibrated threshold, 3/5 pass:
  VVV CL001 (z = 11.1) and Gran 5 (7.5) fall just below.
- **Thresholds:** the shuffled control is much noisier here than in the Gaia fields.
  - **z-only:** no threshold gives ≤ 1 unmatched control peak.
  - **With the PM-concentration cut Q ≥ 3:** the threshold is z ≥ 11.25, with 55 search peaks against 0 control.
- **Those 55 peaks are mostly not clusters.** 50 of them lie at the bulge's mean PM (≈ (−3.6, −6.6) mas/yr),
  strung along low-extinction lanes. This is the "dust window" failure mode, shifted to Q ≈ 3–5 in the near-IR.
  Treat a near-IR peak at the bulge mean PM as extinction structure unless it is very concentrated.
- **Injections** (60, synthetic old giant populations in Ks, J−Ks): only clusters with ≳ 45 giants (Ks < 15.5)
  pass the threshold (6/18). The near-IR search, as configured, is far less sensitive than the Gaia search
  further from the plane.
- **The five peaks at distinct PMs, vetted with Gaia and VIRAC2:**

| peak | PM (mas/yr) | z (det) | VIRAC2 vet z | Gaia vet z | Gaia plx (mas) | verdict |
|---|---|---|---|---|---|---|
| IR8.537−0.246 | (−0.7, −1.4) | 22.7 | 14.4 | 0.5 (Gaia blind) | — | compact co-moving group in a dusty star-forming field; Ryu 628 (IR cluster, no PM) 4.2′ away. **Candidate, possibly Ryu 628** |
| IR3.593+0.264 | (−0.8, −1.5) | 15.7 | 7.9 | 0.5 (Gaia blind) | — | weaker; Cmg 470 6′ away. Candidate |
| IR5.977−0.924 | (+1.4, −1.7) | 13.4 | 11.3 | 5.2 | 0.47 | Lagoon Nebula (M8 / NGC 6530) population. **Known association** |
| IR8.356+0.024 | (−0.6, −1.4) | 12.6 | 6.4 | 13.8 | 0.26 | same PM as He et al. cluster 2189 (8′ away, r = 3′). **Probably known** |
| **IR7.374+0.619** | **(−1.95, −4.60)** | 11.5 | 4.4 (null max 2.4) | **14.0** | **0.24 ± 0.02** | **new young-cluster candidate** (below) |

**IR7.374+0.619** (RA, Dec = 269.9839°, −22.2770°):
- **Narrow PM excess** in VIRAC2: 36 per (mas/yr)² within 0.5 mas/yr, against a null of −1 ± 9. The excess
  vanishes beyond 1 mas/yr. A cluster shows this; an extinction window does not.
- **Compact:** r_h ≈ 1.2′, with ~47 excess same-PM stars.
- **Seen independently in Gaia DR3** at z = 14, with parallax 0.24 ± 0.02 mas (≈ 4 kpc).
- Its field-subtracted near-IR sequence is near-vertical at J−Ks ≈ 1.1, Ks = 12.5–15.
- It sits inside an active star-forming complex: the HII region GAL 007.39+00.67 (3.4′), IR bubbles, and many
  Hi-GAL and JCMT dense clumps 1–4′ away. **No star cluster is catalogued within 6′.** The nearest is HSC_106, at
  6.3′ and with a different PM.
- **Reading:** a probably uncatalogued young cluster associated with that HII region. Plot:
  [`results/IR7.374+0.619_followup.png`](results/IR7.374+0.619_followup.png).

**Lessons from the near-IR pilot:**
- The VizieR CfA mirror, the only reachable VIRAC2 service, went down twice for about 2 h during the run. Make the
  pipeline stop and resume, rather than fail tile after tile.
- **Parallax cuts bias candidate parallaxes.** S1's 0.196 mas came from the search's own d ≳ 4 kpc cut; without
  the cut it is 0.37 mas.
- Near-IR peaks at the bulge mean PM are extinction structure. Distinct-PM peaks are where the clusters are,
  and in the plane they are young.

## Gaia extension: two more bulge fields (null)

The Gaia pipeline was run unchanged on two new fields. Each was analysed separately, with its own threshold calibrated
on its own shuffled-PM control (≤ 1 unmatched control peak). The SIMBAD cluster list was extended to cover both.

| field | tiles | area | stars | known GCs recovered | threshold (Q ≥ 3) | peaks above, search / control | verdict |
|---|---|---|---|---|---|---|---|
| west, l −10° to 1°, b −4.5° to −1° | 46 | 38.6 deg² | 9.0 M | 8 / 9 (NGC 6380, Ton 2, NGC 6522, 6453, 6528, Djorg 1, Gran 1, Terzan 6) | z ≥ 9.0 | 8 / 1 | null (see below) |
| north, l 1° to 11°, b +1° to +4.5° | 42 | 35.3 deg² | 6.8 M | 5 / 5 (NGC 6401, Pal 6, NGC 6440, Terzan 5, Gran 5) | z ≥ 10.5 | 0 / 1 | null |

The 8 peaks in the west field look like an excess at first. They are not clusters. All 8 lie in one patch
(l 351–354.5°, b −1.6° to −2.9°), all have PM within 0.6 mas/yr of (−3.25, −5.75), and all are red giants
(median BP−RP ≈ 2.9, G ≈ 18.6). That PM is the reflex motion of the Galactic centre (Sgr A*: −3.16, −5.59 mas/yr),
so these are bulge giants seen through holes in the dust. The disc foreground in the same cones has a median PM
near (−1.9, −4.0). The shuffled-PM control keeps the PM distribution within each 30′ cell, so it cannot cancel PM
structure that changes on scales smaller than a cell. It is the same failure seen in the VIRAC2 strip, where 50 of 55
peaks sat at the bulge mean PM.

**Lesson.** In bulge fields, veto (or model separately) the Sgr A* reflex PM cell before thresholding. A PM-dependent
background model would handle this better than a shuffled control.

Outputs: `results/gaia_west/`, `results/gaia_north/` (summary.json, FA curve, known recovery, candidates,
validation.png).

### Does a bulge-PM veto rescue the threshold? (mostly no)

`src/analyze.py --veto-pm=pmra,pmdec,r` drops every peak, in search and control alike, within r mas/yr of a given
PM. Each region was re-analysed with the Sgr A* reflex PM (−3.16, −5.59) vetoed at r = 1.0 and r = 2.5 mas/yr
(≈ the bulge's PM dispersion at 8 kpc). Outputs: `results/veto/`, `results/veto25/`.

| region | threshold Q ≥ 3, no veto | r = 2.5 veto | candidates above, r = 2.5 | known GCs recovered, r = 2.5 |
|---|---|---|---|---|
| Gaia pilot (l 1–11, b −4.5 to −1) | 9.5 | 9.5 | 1: **S1** only | 5 / 7 |
| Gaia west | 9.0 | 9.0 | 0 (the 8 bulge-reflex peaks are gone) | 6 / 9 |
| Gaia north | 10.5 | 10.5 | 0 | 3 / 5 |
| VIRAC2 strip | 11.25 | 10.0 | 13 | 3 / 5 |

- **In Gaia, the veto cleanly removes the false excess.** S1, the known young group, is then the only peak left in
  74 + 31 deg².
- **In the VIRAC2 strip it does not help.** The 13 surviving peaks mostly sit at the disc foreground's mean PM,
  (−0.75 … −0.25, −1.75 … −1.25), or on the far edge of the bulge cloud, near (−5, −8). The only one at a distinct PM
  is the Lagoon population. The real problem is that extinction modulates *every* populous PM cell on arcminute
  scales.
- **The veto costs GCs** whose PM lies near the bulge mean (e.g. Terzan 6, Gran 5). So it is a diagnostic, not a
  fix.
- **What would fix it:** a background model where the expected count in each PM cell scales with the local total
  star density on the same spatial scale as the box, rather than a 30′ shuffle.

## A local-ratio background: lower thresholds, same null (`--bg ratio`)

The box background (16′ × 3.5 mas/yr) cannot follow extinction holes on arcminute scales. Bulge giants seen through
those holes produce most of the high-z control peaks, and that drives the thresholds up to z ≈ 10–11.

`src/search.py --bg ratio` instead takes the *shape* of the PM distribution from the big sky box, and the
*normalisation* from the same small aperture at neighbouring PMs (a 6.5 mas/yr window minus the PM box). A dust hole
raises every PM cell in the aperture together, so it cancels.

Two fixes were needed, both found by looking at the candidate list and both applied identically to search and
control:
- **Box fallback.** Where the neighbouring-PM normalisation rests on fewer than 20 stars, the box estimate is used
  instead (`ratio_min`). Otherwise B is often 0, and 8 stars become "z = 12".
- **`analyze.py --min-n 12`.** This drops unmatched peaks of fewer than 12 stars, which sit in the far PM tails where
  every background estimate is ≈ 0. The injections do not record N, so completeness at n ≤ 12 is an upper bound.

All 125 tiles were re-streamed with the guarded ratio background (`scan/tiles_ratio/`), and 108 clusters were
re-injected (`results/ratio/injections.csv`). Results are in `results/ratio_n12/{pilot,west,north}/`.

| field | threshold z (control ≤ 1), box → ratio | known GCs recovered at threshold | unmatched candidates |
|---|---|---|---|
| pilot | 9.75 → **8.0** | 6/7 | 1: **S1** (= young HSC_100, recovered blind again) |
| west | 11.0 → **7.25** | 8/9 | 3: two are NGC 6404 (5.3′, same PM) and HSC_2977 (11′, same PM) recovered blind; one at the bulge-reflex PM |
| north | 10.5 → **7.25** | 5/5 | 2: one 4′ from UBC 1007 (PM off by 0.7 mas/yr); one unexplained |

Completeness at threshold (pilot injection tiles) is 13/22 at 70 members, 9/12 at 45, 5/12 at 20 and 4/15 at 16.
The box background gave 12/21, 7/10, 7/22 and 0/12 at its higher thresholds. So the gain is lower thresholds and
better recovery of 16–45-member clusters, not a new population.

The two unexplained peaks are:
- **(l, b) = (350.88, −4.36)**: 13 stars, PM (−3.75, −6.25), BP−RP 3.0. It is 0.9 mas/yr from the Sgr A* reflex
  PM, so it is most likely another bulge window.
- **(9.18, +1.54)**: 16 stars, PM (+1.25, +0.75), G ≈ 18.1, BP−RP 2.1, Q = 14. It is 8′ from UFMG 75, but at a
  different PM.

The control allows up to one such peak per field, so neither is a detection. In VIRAC2 there is no near-IR peak at the
second one's PM. The nearest VIRAC2 peak (z = 10, 74 stars, PM (+0.75, −0.25)) is UFMG 75 itself, so the Gaia peak
is most likely a fringe of UFMG 75 or noise. **The ratio background changes the thresholds, not the conclusion: no new globular cluster in 105 deg² of
the Gaia bulge.**

## Next steps (not done)

1. **Near-IR thresholds per PM region:** exclude or down-weight the bulge-mean PM cell, then re-derive the threshold
   and completeness for distinct-PM peaks only.
2. **Follow up IR7.374+0.619 and IR8.537−0.246:** deeper near-IR imaging and spectroscopy of the bright members, a
   radial velocity, and the HII region's kinematic distance.
3. **Scale the Gaia search** to the rest of the VVVX footprint at |b| > 1° (≈300 deg², ≈7 h), with per-region
   thresholds.
4. **Add a rotation control:** rotate PM vectors by a random angle about the local field mean.

## Files

- `src/net.py`: retrying, failover catalogue access
- `src/search.py`: tiles, detector, control
- `src/cmdfilter.py`: old-population CMD windows and synthetic populations
- `src/inject.py`: completeness injections
- `src/analyze.py`: thresholds, recovery, candidate lists and figure
- `src/vet.py`: second-look diagnostics (Gaia + VVV)
- `src/catalogs.py`: known-cluster table
- `tools/check_loci.py`: CMD calibration
- `scan/tiles/*.json`: per-tile peaks for search and control (14 MB)
- `results/`: summary, curves, recovery, injections, candidate and control lists, vetting tables and plots
- `docs/LITERATURE.md`: catalogues, candidate lists and under-searched regions

## Credits

Craig Walton (ORCID [0000-0003-2659-644X](https://orcid.org/0000-0003-2659-644X)). Pipeline written with Claude.

This work uses data from the ESA mission Gaia, processed by the Gaia DPAC. It also uses VVV DR2 data products
from ESO programme 179.B-2002, and the VizieR and SIMBAD services of CDS, Strasbourg, and their CfA mirrors.
