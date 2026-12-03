"""Fraction of all Gaia DR4 sources that are in gaia_source, as a function of G
and position on the sky.

gaia_source (2.0e9 rows) is the subset of the 2.8e9 sources in the all_source_*
tables that has high-quality astrometry and photometry. This script reads three
columns (source_id, in_gaia_source, phot_g_mean_mag) of every file of the
AllSourcePhotometry bulk product with HTTP range requests and writes, per file,
histograms of G (the same bins as extract_gaia_source.py) per HEALPix level-5
pixel for all sources and for those in gaia_source; then sums them into
<out>/allsource_ghist_hp5.npz.

Usage: python allsource_ghist.py <outdir> [nthreads]   (resumable)
"""
import os
import sys
import time

import numpy

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import extract_gaia_source as E  # noqa: E402

BASE = "https://cdn.gea.esac.esa.int/Gaia/gdr4/All-source/AllSourcePhotometry/"
COLS = ["source_id", "in_gaia_source", "phot_g_mean_mag"]
NPIX = 12 * 4 ** 5


def one(item, outdir):
    import pyarrow.parquet as pq

    path, size = item
    name = os.path.basename(path).replace(".parquet", "")
    fout = os.path.join(outdir, "hist", name + ".npz")
    if os.path.exists(fout):
        return name, -1
    f = pq.ParquetFile(E.RangeFile(BASE + path, size), pre_buffer=True)
    t = f.read(columns=COLS)
    sid = t["source_id"].to_numpy(zero_copy_only=False)
    ing = t["in_gaia_source"].to_numpy(zero_copy_only=False)
    ing = numpy.asarray(ing, dtype=object)
    ing = numpy.array([bool(x) if x is not None else False for x in ing]) if ing.dtype == object else ing.astype(bool)
    g = t["phot_g_mean_mag"].to_numpy(zero_copy_only=False).astype(float)
    hp5 = (sid >> (35 + 2 * (12 - 5))).astype(numpy.int64)
    gi = numpy.floor((g - E.GBINS[0]) / 0.05)
    good = numpy.isfinite(gi) & (gi >= 0) & (gi < E.NG)
    idx = hp5 * E.NG + numpy.where(good, gi, 0).astype(numpy.int64)
    out = {}
    for key, mm in [("all", good), ("ings", good & ing)]:
        out[key] = numpy.bincount(idx[mm], minlength=NPIX * E.NG).reshape(NPIX, E.NG)
    keep = numpy.flatnonzero(out["all"].sum(1))
    numpy.savez_compressed(fout + ".tmp.npz", pix=keep, nrows=len(g), nnog=int((~numpy.isfinite(g)).sum()),
                           nings=int(ing.sum()), **{k: v[keep].astype(numpy.int32) for k, v in out.items()})
    os.replace(fout + ".tmp.npz", fout)
    return name, len(g)


def main(outdir, nthreads=16):
    from concurrent.futures import ThreadPoolExecutor

    os.makedirs(os.path.join(outdir, "hist"), exist_ok=True)
    lines = E._get(BASE + "_data_file_sizes.txt").text.split("\n")
    items = [(p.lstrip("./"), int(s)) for p, s in (l.split() for l in lines if l.strip()) if s.isdigit()]
    # process the files in a random order so that partial results sample the whole sky
    todo = [items[i] for i in numpy.random.default_rng(1).permutation(len(items))]
    t0 = time.time()
    done = 0
    with ThreadPoolExecutor(nthreads) as ex:
        for name, n in ex.map(lambda it: one(it, outdir), todo):
            done += 1
            if done % 100 == 0:
                print(f"{done}/{len(items)} files, {time.time() - t0:.0f} s", flush=True)
    tot = {"all": numpy.zeros((NPIX, E.NG), numpy.int64), "ings": numpy.zeros((NPIX, E.NG), numpy.int64)}
    nrows = nings = nnog = 0
    for p, _ in items:
        h = numpy.load(os.path.join(outdir, "hist", os.path.basename(p).replace(".parquet", ".npz")))
        for k in tot:
            tot[k][h["pix"]] += h[k]
        nrows += int(h["nrows"])
        nings += int(h["nings"])
        nnog += int(h["nnog"])
    numpy.savez_compressed(os.path.join(outdir, "allsource_ghist_hp5.npz"), gbins=E.GBINS, nrows=nrows, nings=nings,
                           nnog=nnog, **tot)
    print(f"done: {nrows} rows, {nings} in gaia_source, {nnog} without G, {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 16)
