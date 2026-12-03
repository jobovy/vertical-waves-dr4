# vertical-waves-dr4

Vertical waves in the solar neighbourhood with Gaia DR4: a repeat and extension of
[Bennett & Bovy (2019, MNRAS 482, 1417; arXiv:1809.03507)](https://arxiv.org/abs/1809.03507)
([Gaia DR2 code](https://github.com/morganb-phys/VWaves-GaiaDR2)).

**Report: [report/report.pdf](report/report.pdf)** (LaTeX source `report/report.tex`; build with
`cd report && pdflatex report.tex && pdflatex report.tex`). A Markdown version is in
[report/REPORT.md](report/REPORT.md).

## Layout

- `vwaves/` — small library: coordinates, number-count model and fits, statistics, loaders
  (Gaia DR4 samples; APOGEE DR17, GALAH DR4, SDSS-V MWM DR19 radial velocities).
- `scripts/` — data download/extraction and the analyses:
  1. `download_rv_product.sh` — full `GaiaSourceWithRv` bulk product (29 GB, MD5-verified).
  2. `extract_gaia_source.py` — reads selected columns of the full 586 GB `GaiaSource` bulk
     product with HTTP range requests (no full download) and keeps nearby stars, plus
     magnitude histograms of *all* 2.0e9 sources for completeness checks.
  3. `build_rv_sample.py`, `build_dens_sample.py` — compact samples.
  4. `analysis_completeness.py`, `analysis_counts.py` (`baseline|variants|patches`),
     `analysis_velocity.py`, `analysis_phasespace.py`; figures `plot_patches.py`, `plot_summary.py`.
- `results/` — numerical results (JSON/text) and logs; `report/figs/` — figures.
- `reference/bb19/` — the Gaia DR2 results of BB19 for comparison.

## Reproducing

Data live outside the repository (`VWAVES_DATA`, default
`/geir_data/scr/bovy/vertical-waves-dr4/data`); `pyarrow`, `emcee`, `healpy` are needed in
addition to numpy/scipy/astropy/matplotlib.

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
```
