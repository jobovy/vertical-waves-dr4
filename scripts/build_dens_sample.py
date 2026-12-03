"""Concatenate the per-file selections extracted from gaia_source into one
compact sample with corrected parallaxes and the total-extinction A0 at each
star's position (Gaia DR4 total_galactic_extinction_map_opt, HEALPix level 9).

Output: <DATADIR>/samples/dens_sample.parquet and the summed magnitude
histograms <DATADIR>/samples/ghist_hp5.npz
"""
import glob
import os
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy
import pyarrow as pa
import pyarrow.parquet as pq

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from vwaves import config  # noqa: E402

GS = os.path.join(config.DATADIR, "gaia_source")


def one(f):
    t = pq.read_table(f)
    c = {k: t[k].to_numpy(zero_copy_only=False) for k in t.column_names}
    plx = c["parallax"] - numpy.nan_to_num(c["tentative_parallax_bias"])
    out = dict(source_id=c["source_id"], l=c["l"].astype(numpy.float32), b=c["b"].astype(numpy.float32),
               plx=plx.astype(numpy.float32), plx_raw=c["parallax"].astype(numpy.float32),
               plx_err=c["parallax_error"].astype(numpy.float32), G=c["phot_g_mean_mag"].astype(numpy.float32),
               bp_rp=c["bp_rp"].astype(numpy.float32), ruwe=c["ruwe"].astype(numpy.float32),
               astrometric_params=c["astrometric_params"].astype(numpy.int16),
               unreliable=numpy.nan_to_num(numpy.array(c["unreliable_astrometry"], dtype=float), nan=-1).astype(numpy.int8),
               bp_foe=c["phot_bp_mean_flux_over_error"].astype(numpy.float32),
               rp_foe=c["phot_rp_mean_flux_over_error"].astype(numpy.float32),
               has_rv=numpy.isfinite(c["radial_velocity"]))
    return out


def main():
    files = sorted(glob.glob(os.path.join(GS, "sel", "*.parquet")))
    print(len(files), "files")
    with ThreadPoolExecutor(16) as ex:
        res = list(ex.map(one, files))
    cols = {k: numpy.concatenate([r[k] for r in res]) for k in res[0]}
    del res
    print("rows", len(cols["G"]))
    # extinction from the total Galactic extinction map (level 9 nested)
    tge = pq.read_table(os.path.join(config.DATADIR, "tge", "TotalGalacticExtinctionMapOpt_001.parquet"),
                        columns=["healpix_id", "a0_median"]).to_pandas()
    a0map = numpy.full(12 * 4 ** 9, numpy.nan, dtype=numpy.float32)
    a0map[tge["healpix_id"].values] = tge["a0_median"].values
    cols["a0_total"] = a0map[(cols["source_id"] >> (35 + 2 * (12 - 9))).astype(numpy.int64)]
    os.makedirs(config.SAMPLEDIR, exist_ok=True)
    pq.write_table(pa.table(cols), os.path.join(config.SAMPLEDIR, "dens_sample.parquet"), compression="zstd")
    # histograms
    hfiles = sorted(glob.glob(os.path.join(GS, "hist", "*.npz")))
    assert len(hfiles) == len(files) == 2813, (len(hfiles), len(files))
    ng = None
    tot = {}
    nrows = 0
    for f in hfiles:
        h = numpy.load(f)
        if ng is None:
            gb = h["gbins"]
            ng = len(gb) - 1
            for k in ["all", "plx", "bprp", "rv"]:
                tot[k] = numpy.zeros((12 * 4 ** 5, ng), dtype=numpy.int64)
        nrows += int(h["nrows"])
        for k in tot:
            tot[k][h["pix"]] += h[k]
    print("total rows in gaia_source", nrows)
    numpy.savez_compressed(os.path.join(config.SAMPLEDIR, "ghist_hp5.npz"), gbins=gb, nrows=nrows, **tot)


if __name__ == "__main__":
    main()
