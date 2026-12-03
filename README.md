# vertical-waves-dr4

Vertical waves in the solar neighbourhood with Gaia DR4: a repeat and extension of
[Bennett & Bovy (2019, MNRAS 482, 1417; arXiv:1809.03507)](https://arxiv.org/abs/1809.03507)
([Gaia DR2 code](https://github.com/morganb-phys/VWaves-GaiaDR2)).

## 📄 Paper (PDF): [The vertical wave in the solar neighborhood with Gaia DR4](paper/vertical-wave-solar-neighborhood-gaia-dr4.pdf)

Draft (AASTeX), PDF at [paper/vertical-wave-solar-neighborhood-gaia-dr4.pdf](paper/vertical-wave-solar-neighborhood-gaia-dr4.pdf).
This paper repeats the Bennett & Bovy (2019) analysis with Gaia DR4 and ground-based radial
velocities. It does not cover the extensions in the report below. Source: `paper/ms.tex`,
`paper/body.tex`, `paper/backmatter.tex`. Build with `cd paper && make`. Regenerate the
figures with `make figures`. Every reference is checked against NASA ADS in
[paper/CITATIONS.md](paper/CITATIONS.md).

The full analysis report, which includes the extensions (z⊙ by sky patch, vertical
velocities against R and φ, the phase spiral), is
[report/report.pdf](report/report.pdf), with a Markdown version in
[report/REPORT.md](report/REPORT.md).

## Layout

- `vwaves/`: a small library of coordinates, the number-count model and fits, statistics,
  and loaders for the Gaia DR4 samples and for APOGEE DR17, GALAH DR4 and SDSS-V MWM DR19
  radial velocities.
- `scripts/`: data download and extraction, and the analyses.
  1. `download_rv_product.sh` downloads the full `GaiaSourceWithRv` bulk product (29 GB,
     MD5-verified).
  2. `extract_gaia_source.py` reads selected columns of the full 586 GB `GaiaSource` bulk
     product with HTTP range requests (no full download) and keeps the nearby stars. It
     also makes magnitude histograms of *all* 2.0e9 sources for the completeness checks.
  3. `build_rv_sample.py` and `build_dens_sample.py` build the compact samples.
  4. The analyses are `analysis_completeness.py`, `analysis_counts.py`
     (`baseline|variants|patches`), `analysis_velocity.py` and `analysis_phasespace.py`.
     The report figures come from `plot_patches.py` and `plot_summary.py`.
  5. Paper-only scripts:
     - `paper_velocity.py` reruns the velocities with the DR4 z⊙ (writes
       `results/zsun18.4/`).
     - `paper_data.py` writes the figure inputs to `results/paper_data.npz`.
     - `allsource_nearby.py` (all 2817 `AllSourceAstrometry` files) and `counts_gaiasource_test.py` test how the sources missing
       from `gaia_source` (but present in `all_source_astrometry`) affect the results.
- `results/`: numerical results (JSON, text, npz).
- `paper/figures/`: paper figures, made by `make_figures.py`.
- `report/figs/`: report figures.
- `reference/bb19/`: the Gaia DR2 results of BB19, for comparison.

## Reproducing

The data are kept outside the repository, in `VWAVES_DATA` (default
`/geir_data/scr/bovy/vertical-waves-dr4/data`). Besides numpy, scipy, astropy and
matplotlib, you need `pyarrow`, `emcee` and `healpy`.

```
scripts/download_rv_product.sh $VWAVES_DATA
python scripts/extract_gaia_source.py $VWAVES_DATA/gaia_source 16     # ~30 min, ~100 GB transferred
python scripts/build_rv_sample.py && python scripts/build_dens_sample.py
# spectroscopic catalogues into $VWAVES_DATA/spec (see report)
python scripts/analysis_completeness.py
python scripts/analysis_counts.py baseline && python scripts/analysis_counts.py variants
python scripts/analysis_counts.py patches && python scripts/plot_patches.py
python scripts/analysis_velocity.py
python scripts/analysis_phasespace.py
python scripts/plot_summary.py
# paper
python scripts/paper_velocity.py && python scripts/paper_data.py
python scripts/allsource_nearby.py $VWAVES_DATA/allsource 2817 16   # all 2817 files
python scripts/counts_gaiasource_test.py
cd paper && make figures && make
```
