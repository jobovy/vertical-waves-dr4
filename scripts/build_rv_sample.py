"""Build the compact Gaia DR4 RV sample from the downloaded GaiaSourceWithRv
product: all sources with parallax_over_error > 3, selected columns.
Output: <DATADIR>/samples/rv_sample.parquet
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

COLS = ["source_id", "ra", "dec", "l", "b", "parallax", "parallax_error", "pmra", "pmdec", "pmra_error",
        "pmdec_error", "pmra_pmdec_corr", "parallax_pmra_corr", "parallax_pmdec_corr", "radial_velocity",
        "radial_velocity_error", "radial_velocity_origin", "rv_invalid_reason", "rv_single_outlier_probability",
        "rv_renormalised_gof", "rv_assumed_sb2", "has_systemic_rv", "rv_nb_transits", "rv_expected_sig_to_noise",
        "grvs_mag", "phot_g_mean_mag", "bp_rp", "ruwe", "astrometric_params", "unreliable_astrometry",
        "tentative_parallax_bias", "astrometry_origin", "teff", "logg", "mh", "ag", "ebpminrp",
        "distance_gspphot"]


def one(f):
    t = pq.read_table(f, columns=COLS)
    plx = t["parallax"].to_numpy(zero_copy_only=False)
    poe = plx / t["parallax_error"].to_numpy(zero_copy_only=False)
    m = numpy.nan_to_num(poe, nan=-1) > 3
    return t.filter(pa.array(m)), t.num_rows


def main():
    files = sorted(glob.glob(os.path.join(config.DATADIR, "GaiaSourceWithRv", "data", "*", "*", "*.parquet")))
    print(len(files), "files")
    with ThreadPoolExecutor(16) as ex:
        res = list(ex.map(one, files))
    ntot = sum(r[1] for r in res)
    print("total rows", ntot)
    assert ntot == 84325724, ntot
    tab = pa.concat_tables([r[0] for r in res])
    # dictionary-encode string columns to save space
    os.makedirs(config.SAMPLEDIR, exist_ok=True)
    pq.write_table(tab, os.path.join(config.SAMPLEDIR, "rv_sample.parquet"), compression="zstd")
    print("kept", tab.num_rows)


if __name__ == "__main__":
    main()
