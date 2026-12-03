# Vertical waves in the solar neighbourhood with Gaia DR4

> **The primary version of this report is the PDF, [report.pdf](report.pdf)**, which has the figures and captions inline.
> This Markdown version has the same content, with links to the figures.

*A repeat and extension of Bennett & Bovy (2019, MNRAS 482, 1417; "BB19") one day after Gaia DR4.
Status: internal report, not a paper draft. Everything below was produced by the code in this repository
(`scripts/`, `vwaves/`); numbers are in `results/`.*

## Summary

1. **The DR2 vertical wave holds up in Gaia DR4.** The north–south number-count asymmetry
   A(z) in the 250 pc solar cylinder, measured with the BB19 method on DR4 data, matches the DR2
   measurement point for point (figs. [asymmetry](figs/asymmetry_dr2_vs_dr4.png), [summary](figs/summary.png)):
   * A > 0 (more stars in the north) at |z| ≈ 0.1–0.27 kpc, peaking at +0.035–0.045;
   * a deep minimum A ≈ −0.09 at |z| ≈ 0.42–0.46 kpc;
   * a maximum A ≈ +0.06–0.07 at |z| ≈ 0.63–0.69 kpc;
   * smaller oscillations beyond, with A ≈ −0.06 at 1.4–1.7 kpc in the deeper G < 17 sample.

   DR4 and DR2 never disagree by more than ≈ 0.02 in A. With DR4's magnitude limits the same
   wave can be measured in cylinders centred up to 0.75 kpc from the Sun (§5.4).
2. **Solar offset from the mid-plane.** The BB19 procedure on DR4 data gives
   z⊙ = 18.4 ± 0.4 pc (two-component sech² fits that include the asymmetry, median over 16
   colour bins, bootstrap error); see §3.2 for the full set of numbers.
   * Applying the identical DR2 selection to DR4 data (G < 17, ϖ/σ > 5) gives 19.1 ± 0.8 pc.
   * BB19 found 20.8 ± 0.3 pc.
   * Individual colour bins scatter by ±1.5–2 pc, more than their statistical errors (≈ 1 pc).
     So z⊙ defined this way carries a model systematic at the ±1–2 pc level.
   * The systematic variants in §3.5 move the result between 17.4 and 19.8 pc
     (rms 0.55 pc). The largest shifts come from a RUWE < 1.4 cut (+1.4 pc) and from the dust
     scale height (−1.1 pc for 80 pc).

   **DR4 gives z⊙ = 18.4 ± 0.4 (stat) ± 0.6 (sys) pc, about 2.4 pc (≈ 3σ) below the BB19 value.**
3. **Mean vertical velocity in the solar cylinder.** The 2.3 million Gaia DR4 RV stars within
   250 pc (in projection) of the Sun reproduce the DR2 ⟨v_z⟩(z) pattern with ≈ 1.6× smaller
   errors. One difference: DR2 had a small positive excess (+0.3–0.5 km/s) near z ≈ 0, which is
   not in DR4.
   * The even ("bending") part of v_z falls from −0.3 km/s near the plane to −1.7 km/s at
     |z| ≈ 0.45–0.55 kpc, i.e. where A(z) is most negative, and recovers by |z| ≈ 1 kpc.
   * The odd ("breathing") part is small (+0.1–0.2 km/s) for |z| < 0.6 kpc. It rises to
     +1.1–1.4 km/s (expansion) at |z| ≈ 0.8–0.9 kpc.
   * APOGEE DR17, GALAH DR4 and SDSS-V/MWM DR19 RVs combined with DR4 astrometry give the same
     pattern independently.
   * The DR4 RVs agree with the three ground-based surveys to ≲ 0.2 km/s for 8.5 < G_RVS < 15.
     They are 0.2–0.5 km/s low for G_RVS < 8.5 (see the [RV comparison](figs/rv_zeropoint.png)).
     Such an offset could fake breathing at the ≲ 0.2 km/s level at most.
4. **New with DR4 (extensions).**
   * The (z, v_z) phase spiral is seen at high signal-to-noise in ⟨v_φ⟩ residuals from R ≈ 7 to
     10.5 kpc and over ±10° in azimuth. It changes shape with radius: tightly wound inside the solar
     circle, more open and stronger outside, with ⟨v_φ⟩ amplitudes of 1.6–2 km/s at R = 7.5–8.5 kpc
     and 3–4 km/s at R = 9–10 kpc.
   * The bending velocity near the plane rises steeply outside R ≈ 9.7 kpc: from ≈ 0 to
     +1.7 km/s at R ≈ 10.9 kpc (the warp). It also has an azimuthal gradient of
     ≈ +0.06 km/s/deg (−1.5 km/s at φ = −21°, +0.8 km/s at φ = +11°).
   * The vertical-velocity wave in the solar cylinder (the bending minimum at |z| ≈ 0.5 kpc) is
     present at all R = 6.5–9.5 kpc but shifts in height and amplitude ([vz vs R](figs/vz_z_vs_R.png)).
   * In 250 pc cylinders centred up to 0.75 kpc from the Sun (stars at |b| > 15° only), the
     number-count asymmetry varies **strongly with Galactocentric radius but hardly with azimuth**
     ([patches](figs/patches.png)). At |z| ≈ 0.63 kpc, A grows from −0.03 (0.75 kpc inwards) through
     +0.06 (Sun) to +0.17 (0.75 kpc outwards). Over ±0.75 kpc in Y it stays at +0.045–0.063.
     The minimum near |z| ≈ 0.42 kpc becomes shallower outwards, from −0.09 to −0.03.
     The local mid-plane, fitted with the profile shape fixed, lies 10–19 pc lower towards the inner
     Galaxy (X = +0.5–0.75 kpc) than at the Sun. This value is partly degenerate with the changing
     A(z), because the near-plane region is excluded, and may be affected by dust (§5.4), so it is
     not a measured corrugation.
5. **Selection and uncertainties specific to DR4** (§2). These need care in any follow-up.
   * About 7–9% of G < 14 sources in DR4 `gaia_source` have **no parallax**. This is the
     documented loss of astrometry for ~3M non-single-star sources. The fraction differs by
     ≈ 1% between north and south. We correct the counts to first order with
     completeness weights. Without them z⊙ is 0.6 pc higher; A(z) is unchanged.
   * The parallax bias is larger than in DR3: the quasar median is −46 μas. We apply the
     per-source `tentative_parallax_bias`. Leaving it out lowers z⊙ by 0.3 pc and changes A(z)
     by ≤ 0.01.
   * At high latitude, all-source counts are smooth to G ≈ 19 and then show a kink at G ≈ 19; the
     faint turnover is at G ≈ 20.5–21. A BP−RP colour is present for > 98% of sources to G = 18,
     and parallax precision allows ϖ/σ > 10 to ≈ 1.2 kpc for G ≲ 17. The baseline therefore uses
     7 < G < 18.5 and ϖ/σ > 10, with completeness limits in z computed per colour bin.

**Bottom line:** the vertical wave seen in Gaia DR2 is confirmed by DR4 with the same amplitude and
phase in both density and velocity. DR4 lowers z⊙ by ≈ 2 pc. It also makes the radial and azimuthal
structure of the wave accessible, both in density (off-centre cylinders) and in phase space.

---

## 1. Data

### 1.1 Gaia DR4 (released 2026-12-02)

Archive TAP services were unusable on 2026-12-03:
* ESA returned HTTP 429;
* the ARI, AIP and CDS mirrors failed or were in maintenance.

All Gaia data therefore come from the ESA bulk-download CDN (`cdn.gea.esac.esa.int/Gaia/gdr4/`):

* **`GaiaSourceWithRv`**: all 1788 files (29 GB), MD5-verified; 84,325,724 sources with a DR4 RV.
  The compact RV sample keeps the 73.7M with ϖ/σ_ϖ > 3. The kinematic analyses use the
  **63.7M with ϖ/σ_ϖ > 5, RUWE < 1.4, not flagged `rv_assumed_sb2`** (`scripts/build_rv_sample.py`,
  `vwaves/samples.py`).
* **`GaiaSource`** (586 GB, 2,813 files): instead of downloading it, `scripts/extract_gaia_source.py`
  reads 14 columns of every file with HTTP range requests (~100 GB transferred, 31 min).
  * It processed **all 2,000,033,276 rows**, exactly the documented size of `gaia_source`.
  * It kept 184,456,044 sources with ϖ/σ > 3 and either ϖ > 0.667 mas, or ϖ > 0.4 mas with
    cos b/ϖ < 0.35 kpc.
  * It also histogrammed G for *all* sources per HEALPix level-5 pixel: all sources, those with a
    parallax, those with BP−RP, and those with an RV. These histograms are used for completeness.
* **Total Galactic extinction map** (`total_galactic_extinction_map_opt`, HEALPix level 9), used
  for the extinction correction (§2.4).

DR4 facts used here, taken from the DR4 documentation:

| Quantity | DR4 |
|---|---|
| Reference epoch | J2017.5 (DR3: J2016.0) |
| Astrometric solutions | no 5-parameter solutions; `astrometric_params = 95` is the standard 6p solution |
| Parallax correction | corrected ϖ = `parallax − tentative_parallax_bias` (Lindegren et al. 2026 recipe; quasar median −46 μas) |
| Photometric quality | no `phot_bp_rp_excess_factor` |
| RVs | published for G_RVS ≤ 16; for G_RVS > 14 only template Teff 3700–6500 K |

### 1.2 Ground-based spectroscopic RVs

Stars are matched to the DR4 RV sample by source_id, using the surveys' Gaia DR3 IDs; DR3 and DR4
source_ids are identical for the vast majority of these bright stars. The spectroscopic RV then
replaces the Gaia RV in v_z.

| Survey | Quality cuts | Stars | Matched to DR4 RV sample | Within 500 pc (in plane) |
|---|---|---|---|---|
| APOGEE DR17 (allStarLite) | no duplicates, VSCATTER < 1, S/N > 50 | 538,878 | 380,900 | 129,328 |
| GALAH DR4 (allstar 240705) | flag_sp = 0, S/N(ccd3) > 30, e_rv < 1 | 631,746 | 482,336 | 140,414 |
| SDSS-V MWM DR19 APOGEE (astra 0.6.0, astraMWMLite) | S/N > 50, std_v_rad < 1, e_v_rad < 0.5 | 812,739 | 587,591 | 190,513 |

### 1.3 Conventions

| Quantity | Adopted value |
|---|---|
| R₀ | 8.275 kpc |
| (U, V, W)⊙ | (11.1, 12.24, 7.25) km/s; W⊙ = 7.25 km/s as in BB19 |
| v_T⊙ | 251.5 km/s (Sgr A* proper motion) |
| Distances | 1/ϖ (corrected parallax) |
| z | Z + z⊙ with z⊙ = 20.8 pc for the kinematics |

Changing z⊙ to 18.4 pc moves points by 2.4 pc, which is negligible compared with the 25–50 pc bins.
φ is measured from the Sun–Galactic-centre line, positive in the direction of rotation.

## 2. Selection function and uncertainties

### 2.1 Magnitude completeness of `gaia_source`

The left panel of [completeness_G](figs/completeness_G.png) shows dN/dG for all 2.0e9 sources at
|b| > 30°, 50° and 70°.
* Counts rise smoothly up to G ≈ 19.
* A small kink appears at G ≈ 19 in every latitude cut. Its origin is unknown; it may be a
  processing or filtering boundary.
* The turnover (50% of a power-law extrapolation) is at G ≈ 21.1.

The completeness requirements of the number-count analysis are stricter than "being in the
catalogue": a star needs a parallax, a colour and ϖ/σ above a threshold. Fractions at |b| > 30°
(right panel):

| G | 6.5–9 | 9–12 | 12–14 | 14–16 | 16–17 | 17–18 | 19 | 20 |
|---|---|---|---|---|---|---|---|---|
| fraction with parallax (b > 30°) | 0.909 | 0.929 | 0.937 | 0.963 | 0.988 | 0.997 | 0.998 | 0.98 |
| fraction with parallax (b < −30°) | 0.910 | 0.934 | 0.948 | 0.973 | 0.993 | 0.998 | | |
| fraction with BP−RP | ≥ 0.998 | 0.996 | 0.995 | 0.993 | 0.989 | 0.98 | 0.96 | 0.86 |

**The 7–9% of bright sources without a parallax is new and important.**
* The number matches the DR4 known issue: about 3M NSS sources whose astrometry is null in
  `gaia_source` and must be taken from the NSS tables.
* These are binaries, so the incompleteness depends on distance.
* It also differs by about 1% between the north and the south, because scan coverage differs.

At fixed colour, G maps onto distance, so this incompleteness feeds directly into the sech² shape
and, at the 1% level, into A(z). We weight every star by 1/f_ϖ(G, HEALPix level-2 pixel)
(baseline). This assumes the missing stars follow the colour–magnitude distribution of the rest,
which is only approximately true because binaries are over-luminous. We quantify the effect in §3.5.
The proper fix is to put back the NSS parallaxes from `nss_two_body_orbit` and
`nss_acceleration_astro` (~4 GB) together with a second pass over `gaia_source` for these sources'
photometry; this was not done here.

### 2.2 Parallax precision → distance completeness

Percentiles of σ_ϖ at |b| > 30° are in `results/plx_err_percentiles.txt` and
[completeness_plx_rv](figs/completeness_plx_rv.png):

| G | 12 | 15 | 16 | 17 | 18 | 19 | 20 |
|---|---|---|---|---|---|---|---|
| median σ_ϖ (mas) | 0.007 | 0.021 | 0.033 | 0.055 | 0.098 | 0.18 | 0.40 |
| 95th percentile σ_ϖ (mas) | 0.048 | 0.074 | 0.077 | 0.099 | 0.145 | 0.29 | 0.96 |

The 95th/99th percentiles at the bright end are dominated by binaries and other poor astrometric
fits. For each colour–magnitude bin we require that the *faintest* star in the bin passes
ϖ/σ_ϖ > 10 at the 95th-percentile σ_ϖ for its apparent magnitude, including 0.15 mag of extinction
margin. This, together with the faint limit G < 18.5, sets z_max. Separately, z_min is where the
*brightest* star becomes fainter than G = 7, exactly as in BB19.

The resulting limits:
* blue bins (BP−RP = 0.7–1.0): z_max ≈ 1.1–1.25 kpc;
* red bins: z_max = 0.4–0.8 kpc.

This is more conservative than BB19's 2.08 kpc cap. The deeper DR2-style selection (G < 17,
ϖ/σ > 5) on DR4 data reaches 2 kpc and is shown alongside.

### 2.3 RV sample selection

* DR4 RVs exist for G_RVS ≤ 16. At G_RVS > 14 they are restricted to Teff ≈ 3700–6500 K and to a
  low outlier probability.
* The fraction of nearby stars with an RV is close to 1 along the main sequence down to
  M_G ≈ 8–9 within 250 pc and drops beyond ([completeness_plx_rv](figs/completeness_plx_rv.png), right).
* The selection is purely photometric and spectral, not kinematic, so median velocities are
  unbiased. However, the population mix changes with |z| (more giants and thick-disc stars at
  large |z|).
* We test for this by splitting on G_RVS (< 12 vs ≥ 12) and on colour (§4.2).

### 2.4 Extinction

BB19 ignored extinction. In the DR4 baseline we deredden with a plane-parallel dust layer:
* the dust has scale height h_d = 120 pc, with the Sun inside the layer;
* a star at height Z receives a fraction 1 − exp(−|Z|/h_d) of the total column A₀ in its direction
  from the DR4 TGE map;
* the column is capped at the slab value (1 mag/kpc local density) at low |b|;
* A_G = 0.86 A₀ and E(BP−RP) = 0.44 A₀.

At |b| > 30° the total column is A₀ ≈ 0.03–0.1 mag, so the correction is small. We vary h_d
(80/160 pc) and also switch it off (§3.5).

### 2.5 Uncertainties

* Poisson errors per colour bin are similar to DR2 for the stars near the plane, because DR2 was
  already complete there. DR4's gains are in completeness, depth and the parallax bias.
* We use the asymmetry-error formula σ_A² = 4 n₊ n₋ /(n₊ + n₋)³. The BB19 code used half this
  variance, so its per-bin errors were √2 too small; this does not affect the bootstrap errors on
  the combined A(z).
* Combined A(z) errors are bootstrap errors of the median over colour bins, as in BB19.
* z⊙ errors are bootstrap errors of the median over colour bins. Per-bin MCMC errors
  (emcee, flat priors) agree with Hessian errors (≈ 1 pc per bin).
* Systematics are assessed with the variants in §3.5.

## 3. Number counts: repeating BB19

### 3.1 Colour–magnitude bins
As in BB19:
1. Take stars within 250 pc with ϖ/σ > 10 and BP/RP flux S/N > 20.
2. In each 0.1-mag BP−RP bin, fit a Gaussian to the main-sequence peak in M_G.
3. Count stars within ±2σ of that peak.

The DR2 bins covered BP−RP = 0.7–2.1. In DR4 we extend to 2.3; bins 2.3–2.6 fail the completeness
requirement (z_max < z_min + 0.3 kpc). See [cmd_bins](figs/cmd_bins.png).

### 3.2 Solar offset z⊙

Two-component sech² fits with a Poisson likelihood, in z bins of 25/20/15/10 pc (blue to red), as
in BB19 ([counts_fits](figs/counts_fits.png); the residuals show the wave directly).

| Sample | bins | z⊙ sech² (median ± bootstrap) | z⊙ incl. A(z) | scatter between bins |
|---|---|---|---|---|
| Gaia DR2 (BB19) | 14 | 20.8 ± 0.3 (paper value incl. A) | 20.8 ± 0.3 | — |
| DR4, BB19 selection (G 7–17, ϖ/σ > 5, no extinction, no ϖ-bias, ≤ 2.08 kpc) | 13 | 18.3 ± 0.9 | 19.1 ± 0.8 | 1.8–2.2 pc |
| **DR4 baseline** (G 7–18.5, ϖ/σ > 10, extinction, ϖ-bias, ϖ-completeness weights) | 16 | 18.3 ± 0.3 | **18.4 ± 0.4** | 1.5–1.9 pc |

Per-bin values are in [zsun_vs_colour](figs/zsun_vs_colour.png).
* Bins with BP−RP = 0.7, 1.5 and 2.2 sit low: 14–15 pc for the pure sech² fits.
* Including the asymmetry in the fit brings the bins closer together.
* The remaining 1.5 pc bin-to-bin scatter (χ²/ν ≈ 2–3) shows that the result depends on the
  density model at this level.

The ≈ 2 pc difference from BB19 is not from DR4 data quality alone. With the BB19 selection the
DR4 data give 19.1 pc; the remaining ≈ 0.7–1 pc between DR2 and DR4 data at the same selection is
within the errors. The lower value is close to the 17 ± 2 pc recommended by Karim & Mamajek (2017).

### 3.3 Asymmetry A(z)
See [asymmetry_dr2_vs_dr4](figs/asymmetry_dr2_vs_dr4.png). The DR4 baseline A(z) (about the DR4 z⊙):

| |z| (kpc) | 0.06 | 0.14 | 0.22 | 0.30 | 0.38 | 0.42 | 0.46 | 0.54 | 0.63 | 0.69 | 0.75 | 0.87 | 1.00 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| A (DR4 baseline) | 0.012 | 0.035 | 0.034 | −0.004 | −0.078 | −0.091 | −0.089 | −0.033 | 0.061 | 0.055 | 0.024 | 0.007 | 0.060 |
| A (DR2, BB19) | 0.024 | 0.043 | 0.036 | −0.006 | −0.083 | −0.095 | −0.099 | −0.040 | 0.045 | 0.048 | 0.029 | −0.005 | 0.024 |

* Bootstrap errors are 0.003–0.008 at |z| < 0.8 kpc.
* The zero crossings are at |z| ≈ 0.30 kpc and ≈ 0.57 kpc, the same as in DR2.
* With the deeper BB19 selection, DR4 also confirms the negative A ≈ −0.06 at 1.4–1.7 kpc.
* The colour bins agree with each other (small points in the figure), as expected for a
  dynamical signal and not for a selection artefact.

### 3.4 Asymmetry-corrected refit
Refitting each colour bin with n(z) → n_sech²(z)[1 + sgn(z) A(|z|)], where A is a spline through
the combined A(z), gives z⊙ = 18.4 ± 0.4 pc (baseline) and 19.1 ± 0.8 pc (BB19 selection).

### 3.5 Systematic variants (DR4 baseline, one change at a time)
Values are z⊙ in pc (median over colour bins ± bootstrap error). The last two columns are the
combined A at |z| = 0.42 and 0.63 kpc. Results are in `results/counts_variants.json` and
[counts_variants](figs/counts_variants.png).

| Variant | bins | z⊙ (sech²) | z⊙ (incl. A) | A(0.42) | A(0.63) |
|---|---|---|---|---|---|
| baseline | 16 | 18.3 ± 0.3 | 18.4 ± 0.4 | −0.091 | 0.061 |
| G < 17.5 | 14 | 18.2 ± 0.7 | 18.5 ± 0.4 | −0.092 | 0.067 |
| G < 19.5 | 17 | 18.2 ± 0.3 | 18.3 ± 0.4 | −0.091 | 0.062 |
| no parallax-completeness weights | 16 | 18.7 ± 0.5 | 19.0 ± 0.4 | −0.090 | 0.062 |
| G > 6 | 16 | 18.3 ± 0.4 | 18.5 ± 0.4 | −0.087 | 0.058 |
| G > 8 | 16 | 18.4 ± 0.3 | 18.8 ± 0.4 | −0.089 | 0.056 |
| ϖ/σ > 5 | 16 | 18.4 ± 0.9 | 18.3 ± 0.6 | −0.090 | 0.062 |
| ϖ/σ > 20 | 15 | 18.8 ± 1.2 | 18.9 ± 0.5 | −0.091 | — |
| RUWE < 1.4 | 16 | 20.0 ± 0.5 | 19.8 ± 0.4 | −0.087 | 0.057 |
| no extinction correction | 16 | 19.0 ± 0.6 | 18.8 ± 0.7 | −0.087 | 0.059 |
| dust h_d = 80 pc | 16 | 17.8 ± 0.4 | 17.4 ± 0.4 | −0.091 | 0.049 |
| dust h_d = 160 pc | 16 | 18.8 ± 0.5 | 18.3 ± 0.4 | −0.089 | 0.062 |
| no parallax-bias correction | 16 | 17.7 ± 0.3 | 18.2 ± 0.4 | −0.093 | 0.052 |
| R_cyl = 150 pc | 17 | 17.2 ± 0.5 | 18.0 ± 0.5 | −0.082 | 0.049 |
| R_cyl = 350 pc | 15 | 18.8 ± 0.6 | 18.9 ± 0.4 | −0.089 | 0.063 |
| MS ±1.5σ instead of ±2σ | 17 | 17.9 ± 0.3 | 17.8 ± 0.3 | −0.093 | 0.054 |
| σ_ϖ 99th instead of 95th percentile | 0 | — | — | — | — |

The 99th-percentile σ_ϖ, which is dominated by binaries, leaves no colour bin complete over
≥ 0.3 kpc at ϖ/σ > 10, so that variant is empty.

* **A(z) is very robust:** its minimum is −0.082 to −0.093 and its maximum +0.05 to +0.07 in every
  variant.
* **z⊙ ranges from 17.4 to 19.8 pc** (rms 0.55 pc).
* The **RUWE < 1.4** cut moves z⊙ up by 1.4 pc. RUWE-based removal of binaries depends on the
  scanning law and therefore differs between north and south. This is why the baseline does not
  cut on RUWE, as in BB19, but it shows that astrometric-quality cuts can bias z⊙ at the 1 pc level.
* The **dust scale height** matters at the ±0.5–1 pc level.
* We therefore quote **z⊙ = 18.4 ± 0.4 (stat) ± 0.6 (sys) pc**.

## 4. Vertical velocities: repeating BB19

### 4.1 Gaia RV sample in the 250 pc cylinder
See [vz_cylinder_dr2_vs_dr4](figs/vz_cylinder_dr2_vs_dr4.png). The sample is 2,298,501 stars, and
the bins are BB19's (25 pc for |Z| < 0.5 kpc, 100 pc beyond).
* Agreement with DR2 is good overall: χ² = 246 for 50 bins. DR2 errors are 1.6× larger (median).
* The main differences are at Z ≈ −0.3 to +0.05 kpc, where DR2 had ⟨v_z⟩ ≈ +0.3–0.5 km/s and DR4
  has −0.2 to −0.6 km/s. This is most likely the DR2 RV and astrometry systematics for bright stars.
* The dip to ≈ −2 km/s at |Z| ≈ 0.45 kpc on both sides, found in DR2, is confirmed.

### 4.2 Bending and breathing; robustness
See [vz_bend_breath_variants](figs/vz_bend_breath_variants.png) and [summary](figs/summary.png). The
decomposition uses 50 pc bins in mid-plane z.

| |z| (kpc) | 0.075 | 0.225 | 0.375 | 0.475 | 0.575 | 0.675 | 0.775 | 0.875 | 0.975 |
|---|---|---|---|---|---|---|---|---|---|
| bending (km/s) | −0.34 | −0.06 | −1.06 | −1.70 | −1.53 | −0.62 | −0.38 | −1.12 | −0.02 |
| breathing (km/s) | +0.23 | +0.14 | +0.13 | +0.11 | +0.10 | +0.30 | +0.58 | +1.37 | +0.57 |
| error (km/s) | 0.03 | 0.06 | 0.08 | 0.12 | 0.15 | 0.17 | 0.24 | 0.28 | 0.38 |

* The pattern is insensitive to the parallax cut (ϖ/σ > 10), to the stars' colour (BP−RP < 1 or
  ≥ 1), to G_RVS (< 12 or ≥ 12) and to the cylinder radius (500 pc). Differences are within the
  errors where the subsamples have enough stars.
* The absolute bending level depends on W⊙ (±0.3–0.5 km/s); its shape with z does not.
* The bending minimum (|z| ≈ 0.45–0.55 kpc) coincides with the A(z) minimum. The breathing maximum
  (|z| ≈ 0.85 kpc) lies beyond the A(z) maximum.

### 4.3 Spectroscopic surveys and the RV zero point
See [vz_spectroscopic](figs/vz_spectroscopic.png) and [rv_zeropoint](figs/rv_zeropoint.png).
* APOGEE DR17, GALAH DR4 and MWM DR19 RVs (with DR4 astrometry) within 500 pc give the same
  ⟨v_z⟩(z) as the Gaia RVs: −0.1 to −0.6 km/s for |z| < 0.3 kpc and −1.3 to −1.9 km/s at
  |z| ≈ 0.45–0.65 kpc on both sides. Their errors are 0.2–0.5 km/s per 100 pc bin.
* Median RV(Gaia DR4) − RV(survey) over all matched stars is −0.07 (APOGEE DR17), −0.00 (GALAH DR4)
  and −0.05 km/s (MWM). As a function of G_RVS the difference is:
  * −0.2 to −0.5 km/s for G_RVS < 8.5;
  * within ±0.1 km/s at 9–12;
  * −0.15 km/s at 12.5–13.5;
  * +0.1–0.2 km/s at 14–15.
* A zero-point offset δ enters v_z as δ sin b, which is odd in z. It can therefore mimic breathing
  at up to ≈ 0.2 km/s for the brightest stars. The near-plane breathing of +0.2 km/s is at this
  level, but the +1.1–1.4 km/s breathing at |z| ≈ 0.85 kpc is not.

## 5. Extensions possible with DR4

### 5.1 The local phase spiral
See [phasespiral_local](figs/phasespiral_local.png). 6.6M RV stars within 500 pc (in projection);
residuals are taken with respect to the average on rings of r = √(z² + (v_z/60 km/s/kpc)²).
* The one-armed spiral is visible in density, ⟨v_φ⟩ and ⟨v_R⟩.
* The ⟨v_φ⟩ residual has an amplitude of ≈ 1.8 km/s (noise-subtracted rms over 0.15 < r < 0.7).
* Its outer wraps reach |z| ≈ 1 kpc and |v_z| ≈ 50 km/s.

### 5.2 Radial and azimuthal dependence of the phase spiral
See [phasespiral_vs_R](figs/phasespiral_vs_R.png) (|φ| < 5°) and [phasespiral_vs_phi](figs/phasespiral_vs_phi.png)
(|R − R₀| < 0.25 kpc).

| R (kpc) | 6.5 | 7.0 | 7.5 | 8.0 | 8.5 | 9.0 | 9.5 | 10.0 | 10.5 |
|---|---|---|---|---|---|---|---|---|---|
| N stars (M) | 0.78 | 1.65 | 3.24 | 5.30 | 5.07 | 2.59 | 1.10 | 0.42 | 0.19 |
| ⟨v_φ⟩ spiral amplitude (km/s) | (5.0)* | 2.1 | 1.6 | 1.8 | 2.1 | 3.1 | 3.8 | 3.5 | 3.1 |

\*At R = 6.5 kpc the residual is dominated by selection (dust lanes at low |b|), not by a clear spiral.

* The spiral is tightly wound at R ≲ 8 kpc and progressively more open and stronger (in ⟨v_φ⟩)
  from R = 8.5 to 10 kpc. This is the radial dependence expected if the
  winding is set by the vertical frequency.
* In azimuth the spiral is clear for |φ| ≤ 10°; beyond that the RV sample at d ≳ 1.5 kpc
  near the plane is too incomplete.
* The density-contrast amplitudes are not reliable away from the Sun: the RV-sample selection
  imprints z-structure, notably dust and the asymmetric volume coverage. Only the kinematic
  (⟨v_φ⟩) maps should be used quantitatively there.

### 5.3 ⟨v_z⟩(z) as a function of R and φ; face-on maps
See [vz_z_vs_R](figs/vz_z_vs_R.png), [vz_z_vs_phi](figs/vz_z_vs_phi.png) and [vz_faceon](figs/vz_faceon.png).

* Near-plane (|z| < 0.3 kpc) bending velocity versus R: −1.2 (R = 6.1), −0.6 (6.9), −0.2 (7.4),
  −0.1 (8.1–8.6), 0.0 (8.9), −0.3 (9.4–9.6), +0.3 (9.9), +1.0 (10.1), +1.3 (10.4) and +1.7 km/s
  (10.6–10.9 kpc). The steep outer rise is the warp; the inner negative values continue the gradient.
* Versus φ there is a smooth gradient of ≈ +0.06 km/s/deg: −1.5 km/s at φ = −21° and +0.8 km/s at
  +11°. A tilt of the adopted Galactic plane would need to be ≈ 0.8° to produce this, so the
  gradient is physical. It is qualitatively consistent with the large-scale vertical-velocity
  maps from Gaia DR3.
* In the R–z plane, the solar-cylinder bending wave (minimum at |z| ≈ 0.45–0.6 kpc) persists from
  R ≈ 6.5 to 9.5 kpc. Outside R ≈ 9.5 kpc it gives way to the large positive warp signal at all
  heights. The breathing pattern changes sign across R₀ at |z| ≳ 0.7 kpc: positive inside, negative
  just outside.

### 5.4 Number counts in off-centre cylinders
Method:
* 250 pc cylinders are centred on a grid of (X₀, Y₀) with 0.25 kpc spacing, up to 0.75 kpc from the
  Sun (29 cylinders; `analysis_counts.py patches`, [patches](figs/patches.png)).
* Only stars with |b| > 15° are used: z_min ≥ (D + 0.25 kpc) tan 15°, i.e. 0.07–0.27 kpc. This
  avoids the low-latitude dust lanes. Because every sight line is at |b| > 15°, the full DR4
  total-extinction column is applied without a cap.
* An earlier version used |b| > 10° and the capped column. It gave unphysical mid-plane offsets of
  ~100 pc towards the anticentre (Taurus/Perseus), showing how dust-sensitive this is.
* Without the near-plane region, a five-parameter sech² fit is unconstrained. We therefore fix the
  shape (H₁, f, H₂) of each colour bin to its solar-cylinder fit and fit only the normalisation and
  the offset.

**A(z) about the solar-cylinder mid-plane** (common reference z⊙ = 18.4 pc), inverse-variance
combination over colour bins:

| Cylinder centre (kpc) | X = −0.75 | −0.50 | −0.25 | 0 | +0.25 | +0.50 | +0.75 |
|---|---|---|---|---|---|---|---|
| A(0.42 kpc), along X (Y = 0) | −0.034 | −0.063 | −0.088 | −0.092 | −0.093 | −0.076 | −0.059 |
| A(0.63 kpc), along X (Y = 0) | +0.170 | +0.127 | +0.100 | +0.062 | +0.036 | +0.019 | −0.027 |

| Cylinder centre (kpc) | Y = −0.75 | −0.50 | −0.25 | 0 | +0.25 | +0.50 | +0.75 |
|---|---|---|---|---|---|---|---|
| A(0.42 kpc), along Y (X = 0) | −0.100 | −0.100 | −0.093 | −0.092 | −0.087 | −0.085 | −0.066 |
| A(0.63 kpc), along Y (X = 0) | +0.053 | +0.049 | +0.059 | +0.062 | +0.063 | +0.045 | +0.045 |

Errors are 0.004–0.011.
* **The vertical density wave changes rapidly with Galactocentric radius:** over 1.5 kpc in R the
  positive lobe at |z| ≈ 0.6 kpc goes from absent to +0.17. **It is nearly constant along the
  direction of rotation** over the same 1.5 kpc. This matches expectations for a phase-mixing
  perturbation, whose winding is set by ν(R) and which is stretched along the orbits. It also
  matches the outward-strengthening ⟨v_φ⟩ phase spiral in §5.2.
* The **local mid-plane** fitted with fixed shape is −10 to −19 pc relative to the solar cylinder at
  X = +0.5 to +0.75 kpc, and within ±5 pc for X ≤ 0. Caveats:
  * this offset is degenerate with the changing A(z) at |z| ≈ 0.1–0.3 kpc, because the plane itself
    is excluded;
  * the inner-Galaxy sight lines pass the Ophiuchus/Aquila-rift dust (b ≈ +15–20°), which the 2D map
    may not fully correct.

  We therefore do **not** claim a measured corrugation from this.
* The dust caveat applies less to A(z) at |z| ≳ 0.5 kpc, where all sight lines are at |b| ≳ 30°.
  There the radial trend is smooth and monotonic.

## 6. Caveats and suggested next steps

1. **Restore the ~3M NSS parallaxes.** Take them from `nss_two_body_orbit` and
   `nss_acceleration_astro`, plus their photometry from a second `gaia_source` pass, instead of
   statistical weighting.
2. **Build a proper DR4 selection function.** Use the published `commanded_scan_law` and
   `onboard_detection_*` products, or an updated `gaiaunlimited`. This matters in particular for
   the off-centre cylinders and for going below G = 7 or above G = 19. The kink at G ≈ 19 in the
   high-latitude counts should be understood before using fainter stars.
3. **Replace the slab dust model with a 3D dust map** (e.g., Edenhofer et al. 2024) for the
   off-centre cylinders, where low-latitude sight lines matter.
4. **Define z⊙ less model-dependently.** It is degenerate with A(z) at |z| ≲ 0.25 kpc, where
   A ≈ +0.01–0.04. A joint fit of a smooth model plus a perturbation, or a direct symmetry-point
   estimate, would help.
5. **Quantify the phase spiral** (e.g., a fit of a winding model to the ⟨v_φ⟩ maps) and relate
   its winding versus R to the A(z) and ⟨v_z⟩(z) waves.
6. **Check the DR4 RV zero point** once the DR4 RV validation paper (Katz et al., in prep.)
   appears, especially at G_RVS < 8.5.
