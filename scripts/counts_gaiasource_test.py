"""Sensitivity of z_sun and A(z) to the sources that are missing from Gaia DR4
gaia_source but present in all_source_astrometry, which are concentrated at low
Galactic latitude.

Variants of the DR4 baseline:
  * |b| > 10 deg and |b| > 15 deg: raise z_min of every colour bin such that all
    stars in the cylinder at |Z| > z_min have |b| above the limit;
  * all_source weights: weight every star by 1 / (1 - f), with f the fraction of
    stars with parallax > 2 mas and parallax/error > 10 in all_source_astrometry
    that are not in gaia_source and are not flagged as duplicated sources, as a
    function of HEALPix level-3 pixel (from allsource_nearby.py).

Usage: python counts_gaiasource_test.py [bmin|weights|all]
Writes results/counts_gaiasource_test.json.
"""
import json
import os
import sys

import numpy

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vwaves import config  # noqa: E402
import analysis_counts as AC  # noqa: E402

NEARBY = os.path.join(config.DATADIR, "allsource", "allsource_nearby.parquet")


def allsource_fraction(level=3):
    import pyarrow.parquet as pq

    t = pq.read_table(NEARBY, columns=["source_id", "in_gaia_source", "parallax", "parallax_error",
                                       "duplicated_source"])
    plx = t["parallax"].to_numpy(zero_copy_only=False).astype(float)
    pe = t["parallax_error"].to_numpy(zero_copy_only=False).astype(float)
    ing = numpy.asarray(t["in_gaia_source"].to_numpy(zero_copy_only=False), dtype=bool)
    dup = numpy.asarray(t["duplicated_source"].to_numpy(zero_copy_only=False), dtype=bool)
    pix = (t["source_id"].to_numpy() >> (35 + 2 * (12 - level))).astype(numpy.int64)
    m = (plx > 2.0) & (plx / pe > 10.0) & ~(~ing & dup)
    npix = 12 * 4 ** level
    tot = numpy.bincount(pix[m], minlength=npix).astype(float)
    miss = numpy.bincount(pix[m & ~ing], minlength=npix).astype(float)
    with numpy.errstate(invalid="ignore", divide="ignore"):
        f = numpy.where(tot > 50, miss / tot, 0.0)
    return numpy.clip(f, 0.0, 0.5), tot, miss


def summary(name, comb, res):
    A = comb["A_final"]
    z = numpy.array(A["zmid"])
    a = numpy.array(A["A_med"])
    return dict(name=name, nbins=len(res["bins"]), zsun=comb["zsun_median"], zsun_err=comb["zsun_median_err"],
                zsun_asym=comb["zsun_asym_median"], zsun_asym_err=comb["zsun_asym_median_err"],
                A_zmid=z.tolist(), A=a.tolist(), A_err=A["A_med_err"])


def main(which="all"):
    out = {}
    fout = os.path.join(config.RESDIR, "counts_gaiasource_test.json")
    if os.path.exists(fout):
        out = json.load(open(fout))
    cfg = dict(AC.BASE)
    P = AC.prepare(cfg)
    mgr = AC.ms_bins(cfg, P)
    runs = []
    if which in ("bmin", "all"):
        runs += [("|b|>10 deg", dict(bmin=10.0)), ("|b|>15 deg", dict(bmin=15.0))]
    if which in ("weights", "all"):
        runs += [("all_source weights", dict(weights=True))]
    for name, opt in runs:
        Pw = P
        if opt.get("weights"):
            f, tot, miss = allsource_fraction()
            pix = (AC.load()["source_id"][P["idx"]] >> (35 + 2 * (12 - 3))).astype(numpy.int64)
            Pw = dict(P)
            Pw["w"] = (P["w"] / (1.0 - f[pix])).astype(numpy.float32)
            print(f"all_source weights: mean missing fraction {miss.sum() / tot.sum():.4f}, "
                  f"weights > 1.05 for {numpy.mean(Pw['w'] / P['w'] > 1.05):.4f} of stars", flush=True)
        res = AC.run_cylinder(cfg, Pw, mgr, bmin=opt.get("bmin"), label=name)
        comb = AC.combine(res, refit=True)
        out[name] = summary(name, comb, res)
        print(f"{name}: zsun {comb['zsun_median'] * 1e3:.2f}+-{comb['zsun_median_err'] * 1e3:.2f}, incl. A "
              f"{comb['zsun_asym_median'] * 1e3:.2f}+-{comb['zsun_asym_median_err'] * 1e3:.2f}, "
              f"{len(res['bins'])} bins", flush=True)
        json.dump(out, open(fout, "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "all")
